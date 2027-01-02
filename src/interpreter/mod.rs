use std::cell::RefCell;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::time::{Duration, Instant};

use calamine::{open_workbook_auto, Data, Reader};
use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::release::Release;
use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{compare_cells, default_format, Cell, Dataset, VariableMeta};
use crate::errors::{error_to_rc, rc_err, subcommand_err};
use crate::expression::{evaluate, EvalEnv};
use crate::lexer::prepare_lines;
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::output::{println, LogFormat, OutputHub, TeeLog};
use crate::mi::{sq_to_matrix, vec_to_row_matrix, MiRng, MiState};
use crate::regression::{
    chi2_sf, compute_lincom, compute_wald_test, expand_rhs_design, expand_rhs_design_with_cons, f_sf, fit_areg,
    fit_fractional_mle,
    fit_clogit, fit_glm_gamma_log, fit_heckman, fit_mlogit_mle,
    fit_nbreg_mle, fit_newey, fit_ologit_mle, fit_ols, fit_oprobit_mle, fit_poisson_mle, fit_prais,
    fit_qreg, fit_rreg, fit_sureg, fit_tobit_mle, fit_truncreg_mle,
    fit_zinb_mle, fit_zip_mle, invert_matrix, normal_cdf, normal_inv_cdf, t_inv_two_sided,
    t_two_sided_p, FittedRegression, ModelKind, SuregEqSpec, VceMode, WeightKind, WeightSpec,
};


mod programming;
mod data;
mod io;
mod summary;
mod estimation;
mod postest;
mod mi;
mod survey_causal;
mod survival_ts;
mod resampling;
mod graphics_cmd;
mod gs_cmd;
mod coef_table;
mod base_cmds;
mod bma_cmds;
mod irt_cmds;
mod cm_cmds;
mod erm_cmds;
mod me_cmds;
mod ml;
mod mata_host;
mod tab_object;
mod options;
mod parser;
pub(crate) use parser::{strip_windows_verbatim_prefix, strip_windows_verbatim_str};
mod pk_cmds;
mod prefix_cmds;
mod diag_cmds;
mod extra_est;
mod iv_cmds;
pub(crate) mod table_collect;
mod forecast;
mod dm_utils;
mod fin_cmds;
mod ts_models_cmd;
mod fmm_cmds;
mod dsge_cmds;
mod irf_cmds;
mod bayes_cmds;
mod bayes_prefix;
mod bayes_ts_select;
mod st;
mod xt;
mod lasso_cmds;
mod spatial_cmds;
mod meta_cmds;
mod sem_cmds;
mod mv_cmds;
mod mv_factor;
mod mv_models;
mod mv_cluster;
mod mv_ca;
mod mv_mds;
mod mv_discrim;
pub(crate) use parser::parse_stata_hex_float;
#[cfg(test)]
mod tests;

use self::options::*;
use self::parser::*;
pub(crate) use self::parser::{parse_paren_option, split_comma, split_option_tokens, split_qualifiers};

/// Copy the upper triangle of a square matrix into its lower triangle.
pub(super) fn symmetrize_from_upper(m: &mut [Vec<f64>]) {
    let n = m.len();
    debug_assert!(m.iter().all(|r| r.len() == n));
    for i in 1..n {
        let (upper, lower) = m.split_at_mut(i);
        let row_i = &mut lower[0];
        for (j, upper_row) in upper.iter().enumerate() {
            row_i[j] = upper_row[i];
        }
    }
}

/// Replace both triangles of a square matrix with their element-wise average.
pub(super) fn symmetrize_average(m: &mut [Vec<f64>]) {
    let n = m.len();
    debug_assert!(m.iter().all(|r| r.len() == n));
    for i in 1..n {
        let (upper, lower) = m.split_at_mut(i);
        let row_i = &mut lower[0];
        for (j, upper_row) in upper.iter_mut().enumerate() {
            let avg = 0.5 * (row_i[j] + upper_row[i]);
            row_i[j] = avg;
            upper_row[i] = avg;
        }
    }
}
pub(crate) use self::parser::render_smcl as render_smcl_pub;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StataVersion {
    V19,
}

impl StataVersion {
    pub const SUPPORTED_LIST: &'static str = "19";

    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim() {
            "19" | "19.0" => Ok(Self::V19),
            other => Err(format!(
                "unsupported --stata-version '{other}'; currently supported versions: {}",
                Self::SUPPORTED_LIST
            )),
        }
    }

    pub fn as_f64(self) -> f64 {
        match self {
            Self::V19 => 19.0,
        }
    }
}

const DEFAULT_WEBUSE_URL: &str = "https://www.stata-press.com/data/r19/";

pub struct RunOptions {
    pub workdir: PathBuf,
    pub ignore_cd: bool,
    pub username: String,
    pub quiet: bool,
    pub stata_version: StataVersion,
    pub allow_gui_noop: bool,
    pub sandbox: bool,
    pub max_obs: usize,
    pub max_loop_iters: usize,
    pub timeout_secs: Option<u64>,
    pub adopath: Vec<PathBuf>,
    pub no_profile: bool,
}

#[derive(Debug, Clone, Default)]
pub struct ReplVarInfo {
    pub name: String,
    pub storage_type: String,
    pub format: String,
    pub label: String,
}

#[derive(Debug, Clone, Default)]
pub struct ReplFrameInfo {
    pub name: String,
    pub active: bool,
    pub n_obs: usize,
    pub n_vars: usize,
}

#[derive(Debug, Clone, Default)]
pub struct ReplSnapshot {
    pub cwd: PathBuf,
    pub sandbox: bool,
    pub workdir: PathBuf,
    pub stata_version: f64,
    pub current_frame: String,
    pub has_dataset: bool,
    pub n_obs: usize,
    pub n_vars: usize,
    pub data_changed: bool,
    pub last_rc: i32,
    pub vars: Vec<ReplVarInfo>,
    pub frames: Vec<ReplFrameInfo>,
    pub value_labels: Vec<String>,
    pub locals: Vec<(String, String)>,
    pub globals: Vec<(String, String)>,
    pub scalars: Vec<(String, String)>,
    pub matrices: Vec<(String, usize, usize)>,
    pub programs: Vec<String>,
    pub r_names: Vec<String>,
    pub e_names: Vec<String>,
    pub s_names: Vec<String>,
    pub r_scalars: Vec<(String, String)>,
    pub e_scalars: Vec<(String, String)>,
    pub s_scalars: Vec<(String, String)>,
    pub panel_var: Option<String>,
    pub time_var: Option<String>,
    pub adopath_count: usize,
    pub max_obs: usize,
    pub max_loop_iters: usize,
    pub open_logs_count: usize,
    pub cmdlog_open: bool,
}

#[derive(Debug, Clone)]
enum Stmt {
    Command(String),
    If {
        condition: String,
        then_body: Vec<Stmt>,
        else_body: Vec<Stmt>,
    },
    ForEach {
        header: String,
        body: Vec<Stmt>,
    },
    ForValues {
        header: String,
        body: Vec<Stmt>,
    },
    While {
        condition: String,
        body: Vec<Stmt>,
    },
    ProgramDefine {
        name: String,
        rclass: bool,
        eclass: bool,
        sclass: bool,
        sortpreserve: bool,
        body: Vec<Stmt>,
    },
    PrefixBlock {
        capture: bool,
        quiet: Option<bool>,
        body: Vec<Stmt>,
    },
    MacroPrefixedBlock {
        prefix: String,
        body: Vec<Stmt>,
    },
    Input {
        header: String,
        data_lines: Vec<String>,
    },
    MataBlock(Vec<String>),
    FrameBlock {
        frame_name: String,
        body: Vec<Stmt>,
    },
    DyngenBlock {
        body: Vec<Stmt>,
        qualifiers: String,
        by_prefix: Option<String>,
    },
}

#[derive(Debug, Clone)]
pub(super) struct UserProgram {
    rclass: bool,
    eclass: bool,
    sclass: bool,
    sortpreserve: bool,
    body: Vec<Stmt>,
    ado_namespace: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Flow {
    Normal,
    Exit(i32),
    Break,
    Continue,
}

#[derive(Debug, Clone)]
struct Grouping {
    key_columns: Vec<usize>,
    group_of_row: Vec<usize>,
    groups: Vec<Vec<usize>>,
    position: Vec<usize>,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct Qualifiers {
    pub(crate) condition: Option<String>,
    pub(crate) in_range: Option<String>,
}

const MAX_NESTING_DEPTH: usize = 32;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(crate) struct XtAbsorbState {
    #[serde(with = "crate::xt::serde_panel_f64_map")]
    pub panel_u: HashMap<crate::xt::PanelKey, f64>,
    #[serde(with = "crate::xt::serde_opt_vec")]
    pub obs_d: Vec<Option<f64>>,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub(super) struct XtEstState {
    last_quadchk: Option<crate::xt::QuadchkSpec>,
    last_xt_nonlinear: Option<xt::nonlinear::XtNonlinearMeta>,
    last_xtmlogit: Option<xt::mlogit::XtmlogitMeta>,
    last_xt_count_cens: Option<xt::count_cens::XtCountCensMeta>,
    last_xtstreg: Option<xt::surv_heckman::XtstregMeta>,
    last_st_model: Option<crate::st::StModelState>,
    last_xtheckman: Option<xt::surv_heckman::XtheckmanMeta>,
    last_dpd: Option<crate::xt::dynamic::DpdResult>,
    last_xtvar: Option<crate::xt::dynamic::XtvarResult>,
    last_xt_absorb: Option<XtAbsorbState>,
}

impl XtEstState {
    fn is_empty(&self) -> bool {
        self.last_quadchk.is_none()
            && self.last_xt_nonlinear.is_none()
            && self.last_xtmlogit.is_none()
            && self.last_xt_count_cens.is_none()
            && self.last_xtstreg.is_none()
            && self.last_st_model.is_none()
            && self.last_xtheckman.is_none()
            && self.last_dpd.is_none()
            && self.last_xtvar.is_none()
            && self.last_xt_absorb.is_none()
    }

    fn sample_mask(&self) -> Option<Vec<bool>> {
        if let Some(ref m) = self.last_xt_nonlinear {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_xtmlogit {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_xt_count_cens {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_xtstreg {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_st_model {
            let mask = match m {
                crate::st::StModelState::Stcox(x) => x.sample_mask.clone(),
                crate::st::StModelState::Streg(x) => x.sample_mask.clone(),
                crate::st::StModelState::Stcrreg(x) => x.sample_mask.clone(),
                crate::st::StModelState::Stintreg(x) => x.sample_mask.clone(),
                crate::st::StModelState::Stintcox(x) => x.sample_mask.clone(),
                crate::st::StModelState::Stmgintcox(x) => x.sample_mask.clone(),
            };
            return Some(mask);
        }
        if let Some(ref m) = self.last_xtheckman {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_dpd {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_xtvar {
            return Some(m.sample_mask.clone());
        }
        if let Some(ref m) = self.last_quadchk {
            return Some(m.mask.clone());
        }
        None
    }
}

#[derive(Debug, Clone)]
pub(super) struct StoredEclassData {
    pub(super) e_results: HashMap<String, Cell>,
    pub(super) e_matrices: HashMap<String, StataMatrix>,
    pub(super) b_coefs: Option<HashMap<String, f64>>,
    pub(super) se_coefs: Option<HashMap<String, f64>>,
    pub(super) regression: Option<FittedRegression>,
    pub(super) e_sample: Option<Vec<bool>>,
    pub(super) bayes: Option<crate::bayes::BayesResult>,
    pub(super) lasso: Option<crate::lasso::LassoState>,
    pub(super) arima: Option<crate::interpreter::ts_models_cmd::LastArimaState>,
    pub(super) capm: Option<crate::interpreter::fin_cmds::LastCapmState>,
    pub(super) arch: Option<crate::interpreter::ts_models_cmd::LastArchState>,
    pub(super) irt: Option<crate::irt::IrtFittedModel>,
    pub(super) fmm: Option<crate::fmm::FmmResult>,
    pub(super) sem: Option<crate::sem::SemFitResult>,
    pub(super) gsem: Option<crate::sem::GsemFitResult>,
    pub(super) choice_model: Option<crate::choice::ChoiceModelState>,
    pub(super) dsge: Option<crate::dsge::DsgeEstimation>,
    pub(super) erm: Option<crate::erm::ErmFittedModel>,
    pub(super) me: Option<crate::me::MeFittedModel>,
    pub(super) mi_est_cache: Option<crate::mi::rubin::MiEstCache>,
    pub(super) xt_state: XtEstState,
    pub(super) meta_reg: Option<crate::meta::regress::MetaRegResult>,
    pub(super) meta_me: Option<crate::meta::meregress::MetaMeResult>,
    pub(super) meta_mv: Option<crate::meta::mvregress::MetaMvResult>,
    pub(in crate::interpreter) mv_state: crate::interpreter::mv_cmds::MvState,
    pub(in crate::interpreter) spatial_model: Option<spatial_cmds::SpatialModel>,
}

#[derive(Debug, Clone)]
pub(super) struct StoredEclass(pub(super) Box<StoredEclassData>);

impl StoredEclass {
    #[inline(never)]
    pub(super) fn new(data: StoredEclassData) -> Self {
        Self(Box::new(data))
    }

    #[inline(never)]
    pub(super) fn from_regression(reg: &FittedRegression) -> Self {
        Self(Box::new(StoredEclassData {
            e_results: reg.to_e_results(),
            e_matrices: HashMap::new(),
            b_coefs: Some(reg.coef_map()),
            se_coefs: Some(reg.se_map()),
            regression: Some(reg.clone()),
            e_sample: Some(reg.sample_mask.clone()),
            bayes: None,
            lasso: None,
            arima: None,
            capm: None,
            arch: None,
            irt: None,
            fmm: None,
            sem: None,
            gsem: None,
            choice_model: None,
            dsge: None,
            erm: None,
            me: None,
            mi_est_cache: None,
            xt_state: XtEstState::default(),
            meta_reg: None,
            meta_me: None,
            meta_mv: None,
            mv_state: crate::interpreter::mv_cmds::MvState::default(),
            spatial_model: None,
        }))
    }
}

impl std::ops::Deref for StoredEclass {
    type Target = StoredEclassData;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl std::ops::DerefMut for StoredEclass {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

#[derive(Debug, Clone)]
struct PostFileHandle {
    path: PathBuf,
    variables: Vec<VariableMeta>,
    rows: Vec<Vec<Cell>>,
}

#[derive(Clone, Default)]
struct SvyStage {
    su: String,
    strata: Option<String>,
    fpc: Option<String>,
    weight: Option<String>,
}

#[derive(Clone, Default)]
struct SvyDesign {
    psu: Option<String>,
    strata: Option<String>,
    pweight: Option<String>,
    wtype: Option<String>,
    fpc: Option<String>,
    vce: Option<String>,
    singleunit: Option<String>,
    dof: Option<f64>,
    stages: Vec<SvyStage>,
    pweight_is_overall: bool,
}

#[derive(Debug, Clone)]
struct FpState {
    terms: Vec<String>,
}

#[derive(Debug, Clone)]
struct IvqrState {
    estimator: String,
    depvar: String,
    endog_name: String,
    endog_label: String,
    n_obs: usize,
    quantiles: Vec<f64>,
    // Per-quantile results: (coef_vec, vcov, dual_lo, dual_hi)
    q_coefs: Vec<Vec<f64>>,
    q_ses: Vec<Vec<f64>>,
    q_dual_ci: Vec<(f64, f64)>,
    // Data snapshot for multiplier bootstrap in `estat endogeffects`
    y: Vec<f64>,
    w_mat: Vec<Vec<f64>>,
    #[allow(dead_code)]
    psi_mat: Vec<Vec<f64>>,
}

#[derive(Debug, Clone)]
struct DemandsysState {
    #[allow(dead_code)]
    model: String,
    price_vars: Vec<String>,
    exp_var: String,
    demo_vars: Vec<String>,
    labels: Vec<String>,
    alpha0: f64,
    params: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    g: usize,
    d: usize,
}

#[derive(Debug, Clone)]
struct ExactModelState {
    #[allow(dead_code)]
    cmd: String,
    depvar: String,
    exposure: Option<String>,
    term_names: Vec<String>,
    pmfs: Vec<Vec<(f64, f64)>>, // per term: (t_val, ln_weight)
    t_obs: Vec<f64>,
    is_mue: Vec<bool>,
    midp: bool,
    irr: bool,
    n_obs: usize,
    // Saved for `exlogistic` postestimation (`estat predict`):
    exl_cells: Vec<(Vec<i64>, usize)>,
    exl_y_tot: usize,
    exl_t_obs_all: Vec<i64>,
    exl_default_x0: Vec<i64>,
}

#[derive(Debug, Clone)]
struct BoxCoxState {
    depvar: String,
    th: f64,
    sample_mask: Vec<bool>,
    xb: Vec<Option<f64>>,
    res: Vec<f64>,
    y_vals: Vec<Option<f64>>,
}

type InterpreterSnapshot = (usize, String, String, Option<Dataset>, Option<SvyDesign>);

pub struct Interpreter {
    dataset: Option<Dataset>,
    cwd: PathBuf,
    options: RunOptions,
    globals: HashMap<String, String>,
    locals: HashMap<String, String>,
    r_results: HashMap<String, Cell>,
    e_results: HashMap<String, Cell>,
    s_results: HashMap<String, Cell>,
    scalars: HashMap<String, Cell>,
    matrices: HashMap<String, StataMatrix>,
    r_matrices: HashMap<String, StataMatrix>,
    e_matrices: HashMap<String, StataMatrix>,
    programs: HashMap<String, UserProgram>,
    ado_loaded_programs: std::collections::HashSet<String>,
    ado_subroutines: HashMap<String, HashMap<String, UserProgram>>,
    active_ado_ns: Vec<Option<String>>,
    staged_return: Option<HashMap<String, Cell>>,
    staged_r_matrices: Option<HashMap<String, StataMatrix>>,
    staged_ereturn: Option<HashMap<String, Cell>>,
    staged_e_matrices: Option<HashMap<String, StataMatrix>>,
    staged_sreturn: Option<HashMap<String, Cell>>,
    program_raw_args: Option<String>,
    output: Rc<RefCell<OutputHub>>,
    cmd_log: Option<CmdLog>,
    default_logtype: LogFormat,
    logmsg: bool,
    open_files: HashMap<String, fs::File>,
    rng_state: RefCell<crate::rng::Mt64>,
    b_coefs: Option<HashMap<String, f64>>,
    se_coefs: Option<HashMap<String, f64>>,
    last_regression: Option<FittedRegression>,
    mi_est_cache: Option<crate::mi::rubin::MiEstCache>,
    last_dsge: Option<crate::dsge::DsgeEstimation>,
    active_irf_key: Option<String>,
    irf_store: HashMap<String, HashMap<String, irf_cmds::FreqIrfSet>>,
    named_graphs: HashMap<String, String>,
    cleared_graphs: std::collections::HashSet<String>,
    last_test_rq: Option<(Vec<Vec<f64>>, Vec<f64>)>,
    last_boxcox: Option<BoxCoxState>,
    last_fp: Option<FpState>,
    last_exact: Option<ExactModelState>,
    last_demandsys: Option<DemandsysState>,
    last_ivqr: Option<IvqrState>,
    e_sample: Option<Vec<bool>>,
    mv_state: mv_cmds::MvState,
    last_bma: Option<crate::bma::BmaResult>,
    last_lasso: Option<crate::lasso::LassoState>,
    last_capm: Option<fin_cmds::LastCapmState>,
    last_arima: Option<ts_models_cmd::LastArimaState>,
    last_arch: Option<ts_models_cmd::LastArchState>,
    last_irt: Option<crate::irt::IrtFittedModel>,
    last_dif: Option<crate::irt::DifResult>,
    last_fmm: Option<crate::fmm::FmmResult>,
    last_sem: Option<crate::sem::SemFitResult>,
    last_gsem: Option<crate::sem::GsemFitResult>,
    last_choice_model: Option<crate::choice::ChoiceModelState>,
    last_erm: Option<crate::erm::ErmFittedModel>,
    last_me: Option<crate::me::MeFittedModel>,
    last_meta_reg: Option<crate::meta::regress::MetaRegResult>,
    last_meta_me: Option<crate::meta::meregress::MetaMeResult>,
    last_meta_mv: Option<crate::meta::mvregress::MetaMvResult>,
    svy_design: Option<SvyDesign>,
    last_graph_svg: Option<String>,
    transmap: std::collections::BTreeMap<String, String>,
    translator_settings: std::collections::BTreeMap<String, std::collections::BTreeMap<String, String>>,
    printers: std::collections::BTreeMap<String, (String, String)>,
    stored_estimates: HashMap<String, FittedRegression>,
    held_estimates: HashMap<String, Option<FittedRegression>>,
    stored_eclass: HashMap<String, StoredEclass>,
    stored_eclass_order: Vec<String>,
    held_eclass: HashMap<String, Option<StoredEclass>>,
    held_restore_stack: Vec<Vec<String>>,
    postfiles: HashMap<String, PostFileHandle>,
    timers: HashMap<usize, (f64, u64, Option<std::time::Instant>)>,
    panel_var: Option<String>,
    time_var: Option<String>,
    default_type: VariableType,
    temp_counter: usize,
    temp_files: Vec<PathBuf>,
    program_tempvars: Vec<Vec<String>>,
    program_tempnames: Vec<Vec<String>>,
    last_rc: i32,
    /// Confidence level (percent) in effect for the current command: `level(#)` option or `set level`
    level: f64,
    default_level: f64,
    default_clevel: f64,
    last_bayes: Option<crate::bayes::BayesResult>,
    last_quadchk: Option<crate::xt::QuadchkSpec>,
    quadchk_init_override: Option<Vec<f64>>,
    last_xt_nonlinear: Option<xt::nonlinear::XtNonlinearMeta>,
    last_xtmlogit: Option<xt::mlogit::XtmlogitMeta>,
    last_xt_count_cens: Option<xt::count_cens::XtCountCensMeta>,
    last_xtstreg: Option<xt::surv_heckman::XtstregMeta>,
    last_st_model: Option<crate::st::StModelState>,
    last_xtheckman: Option<xt::surv_heckman::XtheckmanMeta>,
    last_dpd: Option<crate::xt::dynamic::DpdResult>,
    last_xtvar: Option<crate::xt::dynamic::XtvarResult>,
    last_xt_absorb: Option<XtAbsorbState>,
    xt_irf_sets: HashMap<String, crate::xt::dynamic::XtIrfSet>,
    active_irf_file: Option<PathBuf>,
    bayes_irf_sets: HashMap<String, bayes_cmds::BayesIrfSet>,
    active_version: f64,
    caller_version: f64,
    caller_locals_stack: Vec<HashMap<String, String>>,
    held_returns: HashMap<String, HashMap<String, Cell>>,
    depth: usize,
    loading_ado: Option<String>,
    /// A progress-dots line (`_dots`) is open and must be terminated before other output.
    dots_open: bool,
    /// Programs defined with uppercase letters (e.g. `Display`): Stata command names are
    /// case-sensitive, so these must not be shadowed by same-named built-ins.
    mixed_case_programs: std::collections::HashSet<String>,
    active_groups: Option<Grouping>,
    active_by_rows: Option<Vec<bool>>,
    preserves: Vec<(Option<Dataset>, Option<SvyDesign>)>,
    snapshots: Vec<InterpreterSnapshot>,
    mi: MiState,
    frames: HashMap<String, Option<Dataset>>,
    current_frame: String,
    deadline: Option<Instant>,
    mata: Option<crate::mata::Mata>,
    tab_objects: HashMap<String, tab_object::TabObj>,
    class_arrays: HashMap<String, Vec<String>>,
    putexcel_state: Option<io::PutExcelState>,
    ml_state: Option<ml::MlModelState>,
    constraints: HashMap<usize, String>,
    data_changed: bool,
    webuse_url: String,
    more_on: bool,
    pagesize: usize,
    linesize: usize,
    tracedepth: usize,
    httpproxy: bool,
    httpproxyhost: String,
    httpproxyport: u16,
    rng_kind: String,
    rngstream: u32,
    rng_streams: HashMap<u32, crate::rng::Mt64>,
    rng_stream_base_seed: u64,
    rngseed_mt64s: String,
    command_history: Vec<String>,
    forecast_models: forecast::ForecastState,
    collections: table_collect::CollectionStore,
    collect_settings: table_collect::CollectSettings,
    spatial: Box<spatial_cmds::SpatialState>,
}

struct CmdLog {
    path: PathBuf,
    canon_path: PathBuf,
    file: std::io::LineWriter<fs::File>,
    paused: bool,
}

impl Drop for Interpreter {
    fn drop(&mut self) {
        self.output.borrow_mut().flush_all();
        if let Some(ref mut cl) = self.cmd_log {
            use std::io::Write;
            let _ = cl.file.flush();
        }
        for path in &self.temp_files {
            let _ = fs::remove_file(path);
        }
    }
}

fn line_is_cmdlog(line: &str) -> bool {
    let mut rest = line.trim();
    loop {
        if let Some((_, after)) = strip_colon_prefix(rest) {
            rest = after;
            continue;
        }
        if let Some(after) = strip_prefix_word(rest, "capture")
            .or_else(|| strip_prefix_word(rest, "captur"))
            .or_else(|| strip_prefix_word(rest, "captu"))
            .or_else(|| strip_prefix_word(rest, "capt"))
            .or_else(|| strip_prefix_word(rest, "cap"))
            .or_else(|| strip_prefix_word(rest, "quietly"))
            .or_else(|| strip_prefix_word(rest, "quietl"))
            .or_else(|| strip_prefix_word(rest, "quiet"))
            .or_else(|| strip_prefix_word(rest, "quie"))
            .or_else(|| strip_prefix_word(rest, "qui"))
            .or_else(|| strip_prefix_word(rest, "noisily"))
            .or_else(|| strip_prefix_word(rest, "noisil"))
            .or_else(|| strip_prefix_word(rest, "noisi"))
            .or_else(|| strip_prefix_word(rest, "nois"))
            .or_else(|| strip_prefix_word(rest, "noi"))
            .or_else(|| strip_prefix_word(rest, "no"))
            .or_else(|| strip_prefix_word(rest, "n"))
            .or_else(|| strip_prefix_word(rest, "novarabbrev"))
            .or_else(|| strip_prefix_word(rest, "varabbrev"))
            .or_else(|| strip_prefix_word(rest, "break").filter(|a| !a.trim().is_empty()))
        {
            rest = after.trim_start_matches(':').trim_start();
            continue;
        }
        break;
    }
    let first = split_word(rest).0;
    first.split(',').next().unwrap_or("").eq_ignore_ascii_case("cmdlog")
}

fn contains_cmdlog_statement(stmts: &[Stmt]) -> bool {
    stmts.iter().any(|stmt| match stmt {
        Stmt::Command(line) => line_is_cmdlog(line),
        Stmt::If {
            then_body,
            else_body,
            ..
        } => contains_cmdlog_statement(then_body) || contains_cmdlog_statement(else_body),
        Stmt::ForEach { body, .. }
        | Stmt::ForValues { body, .. }
        | Stmt::While { body, .. }
        | Stmt::PrefixBlock { body, .. }
        | Stmt::MacroPrefixedBlock { body, .. }
        | Stmt::FrameBlock { body, .. }
        | Stmt::DyngenBlock { body, .. } => contains_cmdlog_statement(body),
        Stmt::ProgramDefine { .. } | Stmt::Input { .. } | Stmt::MataBlock(_) => false,
    })
}

/// Recognized Stata command families that Dodo deliberately does not implement.
/// Checked only after user programs and .ado files fail to resolve, so users can
/// still define their own programs with these names.
fn unimplemented_subsystem_hint(cmd: &str) -> Option<&'static str> {
    match cmd {
        "h2o" | "h2oframe" | "_h2oframe" | "h2oml" | "h2omlest" | "h2omlestat"
        | "h2omlexplore" | "h2omlgof" | "h2omlgraph" | "h2omlpostestframe"
        | "h2omlpredict" | "h2omlselect" | "h2omltree" => Some("Machine Learning using H2O"),
        _ => None,
    }
}

impl Interpreter {
    pub fn new(options: RunOptions) -> Self {
        crate::dataset::set_varabbrev(true);
        coef_table::reset_display_settings();
        let cwd = strip_windows_verbatim_prefix(options.workdir.clone());
        let active_version = options.stata_version.as_f64();
        let mut globals = HashMap::new();
        globals.insert("S_level".to_string(), "95".to_string());
        Self {
            dataset: None,
            cwd,
            options,
            globals,
            locals: HashMap::new(),
            r_results: HashMap::new(),
            e_results: HashMap::new(),
            s_results: HashMap::new(),
            scalars: HashMap::new(),
            matrices: HashMap::new(),
            r_matrices: HashMap::new(),
            e_matrices: HashMap::new(),
            programs: HashMap::new(),
            ado_loaded_programs: std::collections::HashSet::new(),
            ado_subroutines: HashMap::new(),
            active_ado_ns: Vec::new(),
            staged_return: None,
            staged_r_matrices: None,
            staged_ereturn: None,
            staged_e_matrices: None,
            staged_sreturn: None,
            program_raw_args: None,
            output: Rc::new(RefCell::new(OutputHub::new())),
            cmd_log: None,
            default_logtype: LogFormat::Smcl,
            logmsg: true,
            open_files: HashMap::new(),
            rng_state: RefCell::new(crate::rng::Mt64::default()),
            b_coefs: None,
            se_coefs: None,
            last_regression: None,
            mi_est_cache: None,
            last_dsge: None,
            active_irf_key: None,
            irf_store: HashMap::new(),
            named_graphs: HashMap::new(),
            cleared_graphs: std::collections::HashSet::new(),
            last_test_rq: None,
            last_boxcox: None,
            last_fp: None,
            last_exact: None,
            last_demandsys: None,
            last_ivqr: None,
            e_sample: None,
            mv_state: mv_cmds::MvState::default(),
            last_bma: None,
            last_lasso: None,
            last_capm: None,
            last_arima: None,
            last_arch: None,
            last_irt: None,
            last_dif: None,
            last_fmm: None,
            last_sem: None,
            last_gsem: None,
            last_choice_model: None,
            last_erm: None,
            last_me: None,
            last_meta_reg: None,
            last_meta_me: None,
            last_meta_mv: None,
            svy_design: None,
            last_graph_svg: None,
            transmap: std::collections::BTreeMap::new(),
            translator_settings: Self::default_translator_settings(),
            printers: {
                let mut m = std::collections::BTreeMap::new();
                m.insert("prn".to_string(), ("ps".to_string(), "lpr < @".to_string()));
                m
            },
            stored_estimates: HashMap::new(),
            held_estimates: HashMap::new(),
            stored_eclass: HashMap::new(),
            stored_eclass_order: Vec::new(),
            held_eclass: HashMap::new(),
            held_restore_stack: Vec::new(),
            postfiles: HashMap::new(),
            timers: HashMap::new(),
            panel_var: None,
            time_var: None,
            default_type: VariableType::Float,
            temp_counter: 0,
            temp_files: Vec::new(),
            program_tempvars: Vec::new(),
            program_tempnames: Vec::new(),
            last_rc: 0,
            level: 95.0,
            default_level: 95.0,
            default_clevel: 95.0,
            last_bayes: None,
            last_quadchk: None,
            quadchk_init_override: None,
            last_xt_nonlinear: None,
            last_xtmlogit: None,
            last_xt_count_cens: None,
            last_xtstreg: None,
            last_st_model: None,
            last_xtheckman: None,
            last_dpd: None,
            last_xtvar: None,
            last_xt_absorb: None,
            xt_irf_sets: HashMap::new(),
            active_irf_file: None,
            bayes_irf_sets: HashMap::new(),
            active_version,
            caller_version: active_version,
            caller_locals_stack: Vec::new(),
            held_returns: HashMap::new(),
            depth: 0,
            loading_ado: None,
            dots_open: false,
            mixed_case_programs: std::collections::HashSet::new(),
            active_groups: None,
            active_by_rows: None,
            preserves: Vec::new(),
            snapshots: Vec::new(),
            mi: MiState::default(),
            frames: HashMap::new(),
            current_frame: "default".to_string(),
            deadline: None,
            mata: Some(crate::mata::Mata::new()),
            tab_objects: HashMap::new(),
            class_arrays: HashMap::new(),
            putexcel_state: None,
            ml_state: None,
            constraints: HashMap::new(),
            data_changed: false,
            webuse_url: DEFAULT_WEBUSE_URL.to_string(),
            more_on: false,
            pagesize: 24,
            linesize: 80,
            tracedepth: 32000,
            httpproxy: false,
            httpproxyhost: String::new(),
            httpproxyport: 8080,
            rng_kind: "mt64".to_string(),
            rngstream: 1,
            rng_streams: HashMap::new(),
            rng_stream_base_seed: crate::rng::DEFAULT_SEED,
            rngseed_mt64s: String::new(),
            command_history: Vec::new(),
            forecast_models: forecast::ForecastState::default(),
            collections: table_collect::CollectionStore::default(),
            collect_settings: table_collect::CollectSettings::default(),
            spatial: Box::default(),
        }
    }

    /// Record an error message and return code into active logs, tee log, and `@Results`
    /// without duplicating it to stdout (callers print to stderr).
    pub fn log_error(&self, err: &str) {
        let rc = error_to_rc(err);
        let msg = crate::errors::strip_rc(err);
        self.output
            .borrow_mut()
            .record_logs_only(&format!("{msg}\nr({rc});\n"));
    }

    /// Check whether `canon` is already open in `open_logs`, `tee_log`, or `cmd_log`.
    pub(super) fn is_log_path_open(&self, canon: &Path) -> bool {
        {
            let out = self.output.borrow();
            if out.open_logs.iter().any(|l| l.canon_path == canon) {
                return true;
            }
            if out
                .tee_log
                .as_ref()
                .is_some_and(|t| t.canon_path == canon)
            {
                return true;
            }
        }
        self.cmd_log
            .as_ref()
            .is_some_and(|c| c.canon_path == canon)
    }

    fn arm_deadline(&mut self) -> bool {
        if self.deadline.is_none() {
            if let Some(secs) = self.options.timeout_secs {
                self.deadline = Some(Instant::now() + Duration::from_secs(secs));
                return true;
            }
        }
        false
    }

    pub fn begin_timeout_budget(&mut self) -> bool {
        self.arm_deadline()
    }

    pub fn end_timeout_budget(&mut self, armed: bool) {
        if armed {
            self.deadline = None;
        }
    }

    /// Start a cross-platform plain-text CLI tee log (writes header to file only, not stdout).
    pub fn start_tee_log(&mut self, raw_path: &str, append: bool) -> Result<PathBuf, String> {
        let path = self.resolve_path(raw_path)?;
        let canon = crate::output::canonical_target_path(&path);
        if self.is_log_path_open(&canon) {
            return Err(rc_err(
                604,
                format!("log file {} already open", path.display()),
            ));
        }
        let mut file = crate::output::open_log_file(&path, append)
            .map_err(|err| rc_err(603, format!("file {} could not be opened: {err}", path.display())))?;
        let canon = path.canonicalize().unwrap_or(canon);
        if self.is_log_path_open(&canon) {
            return Err(rc_err(
                604,
                format!("log file {} already open", path.display()),
            ));
        }
        let timestamp = crate::output::current_log_timestamp();
        let header = format!(
            "{}\n      name:  <session>\n       log:  {}\n  log type:  text\n opened on:  {timestamp}\n\n",
            "-".repeat(79),
            path.display()
        );
        use std::io::Write;
        file.write_all(header.as_bytes())
            .map_err(|err| rc_err(603, format!("file {} could not be written: {err}", path.display())))?;
        file.flush()
            .map_err(|err| rc_err(603, format!("file {} could not be flushed: {err}", path.display())))?;
        self.output.borrow_mut().tee_log = Some(TeeLog {
            path: path.clone(),
            canon_path: canon,
            file,
        });
        Ok(path)
    }

    /// Close and flush any active CLI tee log, writing a plain-text footer to the file only.
    pub fn finish_tee_log(&mut self) {
        let tee_opt = self.output.borrow_mut().tee_log.take();
        if let Some(mut tee) = tee_opt {
            let timestamp = crate::output::current_log_timestamp();
            use std::io::Write;
            let _ = write!(
                tee.file,
                "\n      name:  <session>\n       log:  {}\n  log type:  text\n closed on:  {timestamp}\n{}\n",
                tee.path.display(),
                "-".repeat(79)
            );
            let _ = tee.file.flush();
        }
    }

    /// Locate `profile.do` if startup loading is enabled.
    pub fn find_profile_do(&self) -> Option<PathBuf> {
        if self.options.no_profile {
            return None;
        }
        if let Some(val) = std::env::var_os("DODO_NO_PROFILE") {
            let s = val.to_string_lossy();
            if !s.is_empty() && s != "0" {
                return None;
            }
        }
        let workdir_canon = self.options.workdir.canonicalize().ok();
        let allowed_in_sandbox = |p: &Path| -> bool {
            if !self.options.sandbox {
                return true;
            }
            match (&workdir_canon, p.canonicalize().ok()) {
                (Some(wd), Some(cp)) => cp.starts_with(wd),
                _ => false,
            }
        };
        if let Some(custom) = std::env::var_os("DODO_PROFILE") {
            if !custom.is_empty() {
                let raw = PathBuf::from(custom);
                let p = if raw.is_absolute() {
                    raw
                } else {
                    self.options.workdir.join(raw)
                };
                if p.is_file() && allowed_in_sandbox(&p) {
                    return Some(p);
                }
            }
        }
        let local = self.options.workdir.join("profile.do");
        if local.is_file() && allowed_in_sandbox(&local) {
            return Some(local);
        }
        if !self.options.sandbox {
            for dir in &self.options.adopath {
                let candidate = dir.join("profile.do");
                if candidate.is_file() {
                    return Some(candidate);
                }
            }
            if let Some(home) = crate::output::home_dir() {
                let dodo_prof = home.join(".dodo").join("profile.do");
                if dodo_prof.is_file() {
                    return Some(dodo_prof);
                }
                let home_prof = home.join("profile.do");
                if home_prof.is_file() {
                    return Some(home_prof);
                }
            }
        }
        None
    }

    /// Execute `profile.do` if found, preserving globals, settings, open logs, dataset, and programs.
    pub fn run_profile(&mut self) -> Result<Option<PathBuf>, String> {
        let Some(path) = self.find_profile_do() else {
            return Ok(None);
        };
        self.run_profile_path(&path)?;
        Ok(Some(path))
    }

    /// Execute a specific `profile.do` path, preserving globals, settings, open logs, dataset, and programs.
    pub fn run_profile_path(&mut self, path: &Path) -> Result<(), String> {
        let _out_guard = crate::output::activate(Rc::clone(&self.output));
        let armed = self.arm_deadline();
        let res = (|| {
            let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
            let text = String::from_utf8_lossy(&bytes);
            let lines = prepare_lines(&text);
            let mut index = 0usize;
            let statements = parse_statements(&lines, &mut index, false, 0)?;
            let saved_locals = std::mem::take(&mut self.locals);
            self.depth += 1;
            let exec_res = self.exec_block(&statements);
            self.depth -= 1;
            self.locals = saved_locals;
            match exec_res? {
                Flow::Normal | Flow::Exit(0) => Ok(()),
                Flow::Exit(code) => Err(rc_err(code, format!("profile.do exited with status {code}"))),
                Flow::Break => Err("break is only allowed inside a loop".to_string()),
                Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
            }
        })();
        if armed {
            self.deadline = None;
        }
        res
    }

    fn exec_top_level_with_cmdlog(
        &mut self,
        lines: &[String],
        items: &[SpannedStmts],
    ) -> Result<Flow, String> {
        for (stmts, span) in items {
            if self.depth == 0 && !contains_cmdlog_statement(stmts) {
                if let Some(ref mut cl) = self.cmd_log {
                    if !cl.paused {
                        use std::io::Write;
                        for raw_line in &lines[span.clone()] {
                            let _ = writeln!(cl.file, "{raw_line}");
                        }
                        let _ = cl.file.flush();
                    }
                }
            }
            let flow = self.exec_block(stmts)?;
            if !matches!(flow, Flow::Normal) {
                return Ok(flow);
            }
        }
        Ok(Flow::Normal)
    }

    pub fn run_file(&mut self, path: &Path) -> Result<(), String> {
        let _out_guard = crate::output::activate(Rc::clone(&self.output));
        let armed = self.arm_deadline();
        let res = (|| {
            let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
            let text = String::from_utf8_lossy(&bytes);
            let lines = prepare_lines(&text);
            let items = parse_top_level_with_spans(&lines)?;
            self.locals.clear();
            match self.exec_top_level_with_cmdlog(&lines, &items)? {
                Flow::Normal | Flow::Exit(0) => Ok(()),
                Flow::Exit(code) => Err(rc_err(code, format!("do-file exited with status {code}"))),
                Flow::Break => Err("break is only allowed inside a loop".to_string()),
                Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
            }
        })();
        if armed {
            self.deadline = None;
        }
        res
    }

    /// Execute an interactive REPL snippet, keeping dataset, macros, scalars,
    /// matrices, frames, and programs alive across turns. Returns `Ok(true)` if
    /// the user invoked `exit`.
    pub fn exec_snippet(&mut self, text: &str) -> Result<bool, String> {
        let _out_guard = crate::output::activate(Rc::clone(&self.output));
        let armed = self.arm_deadline();
        let res = (|| {
            let lines = prepare_lines(text);
            let items = parse_top_level_with_spans(&lines)?;
            match self.exec_top_level_with_cmdlog(&lines, &items)? {
                Flow::Normal => Ok(false),
                Flow::Exit(_) => Ok(true),
                Flow::Break => Err("break is only allowed inside a loop".to_string()),
                Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
            }
        })();
        if armed {
            self.deadline = None;
        }
        res
    }

    /// Atomically write the current in-memory dataset to a `.dta` file without
    /// modifying `data_changed`, `S_FN`, stored results, or open log files.
    /// Returns `Ok(false)` when no dataset is loaded in memory.
    pub fn snapshot_dta(&self, raw_path: &str) -> Result<bool, String> {
        let Some(dataset) = self.dataset.as_ref() else {
            return Ok(false);
        };
        let path = self.resolve_path(raw_path)?;
        if let Some(parent) = path.parent() {
            if !parent.exists() {
                return Err(format!("directory not found: {}", parent.display()));
            }
        }
        let temp_path = temp_save_path(&path);
        if let Err(error) = dataset.to_dta(&temp_path) {
            let _ = fs::remove_file(&temp_path);
            return Err(error);
        }
        if let Ok(file) = fs::File::open(&temp_path) {
            let _ = file.sync_all();
        }
        if let Err(error) = fs::rename(&temp_path, &path) {
            let _ = fs::remove_file(&temp_path);
            return Err(format!("{}: {error}", path.display()));
        }
        Ok(true)
    }

    /// Resolve and run a `.do` file from the interactive REPL, enforcing `--sandbox`
    /// and `.do` extension fallback identically to `do <filename>`.
    pub fn run_repl_do(&mut self, raw: &str) -> Result<(), String> {
        let clean = raw.trim().trim_matches('"');
        if clean.is_empty() {
            return Err(rc_err(198, ".run requires a filename"));
        }
        let mut path = self.resolve_path(clean)?;
        if !path.is_file() && path.extension().is_none() {
            let with_do = self.resolve_path(&format!("{clean}.do"))?;
            if with_do.is_file() {
                path = with_do;
            }
        }
        self.run_file(&path)
    }

    /// Read-only snapshot of live interpreter state for the interactive REPL
    /// (prompt, tab completion, and dot-commands).
    pub fn repl_snapshot(&self) -> ReplSnapshot {
        let mut vars = Vec::new();
        let mut value_labels = Vec::new();
        let (has_dataset, n_obs, n_vars) = if let Some(ds) = self.dataset.as_ref() {
            for v in &ds.variables {
                vars.push(ReplVarInfo {
                    name: v.name.clone(),
                    storage_type: storage_type_label(v.storage_type),
                    format: v.format.clone(),
                    label: v.label.clone(),
                });
            }
            for vl in &ds.value_labels {
                value_labels.push(vl.name().to_string());
            }
            value_labels.sort();
            (true, ds.row_count(), ds.variables.len())
        } else {
            (false, 0, 0)
        };

        let mut frames = Vec::with_capacity(self.frames.len() + 1);
        frames.push(ReplFrameInfo {
            name: self.current_frame.clone(),
            active: true,
            n_obs,
            n_vars,
        });
        for (name, ds_opt) in &self.frames {
            if name == &self.current_frame {
                continue;
            }
            let (fo, fv) = ds_opt
                .as_ref()
                .map(|d| (d.row_count(), d.variables.len()))
                .unwrap_or((0, 0));
            frames.push(ReplFrameInfo {
                name: name.clone(),
                active: false,
                n_obs: fo,
                n_vars: fv,
            });
        }
        frames.sort_by(|a, b| a.name.cmp(&b.name));

        let mut locals: Vec<(String, String)> = self
            .locals
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        locals.sort_by(|a, b| a.0.cmp(&b.0));

        let mut globals: Vec<(String, String)> = self
            .globals
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        globals.sort_by(|a, b| a.0.cmp(&b.0));

        let mut scalars: Vec<(String, String)> = self
            .scalars
            .iter()
            .map(|(k, v)| (k.clone(), format_cell_for_display(v)))
            .collect();
        scalars.sort_by(|a, b| a.0.cmp(&b.0));

        let mut matrices: Vec<(String, usize, usize)> = self
            .matrices
            .iter()
            .map(|(k, m)| (k.clone(), m.rows, m.cols))
            .collect();
        matrices.sort_by(|a, b| a.0.cmp(&b.0));

        let mut programs: Vec<String> = self.programs.keys().cloned().collect();
        programs.sort();

        let collect_results = |scalars_map: &HashMap<String, Cell>,
                               mats_map: Option<&HashMap<String, StataMatrix>>| {
            let mut names: Vec<String> = scalars_map.keys().cloned().collect();
            let mut items: Vec<(String, String)> = scalars_map
                .iter()
                .map(|(k, v)| (k.clone(), format_cell_for_display(v)))
                .collect();
            if let Some(mm) = mats_map {
                for (k, m) in mm {
                    if !names.contains(k) {
                        names.push(k.clone());
                    }
                    items.push((k.clone(), format!("[{}x{}]", m.rows, m.cols)));
                }
            }
            names.sort();
            items.sort_by(|a, b| a.0.cmp(&b.0));
            (names, items)
        };

        let (r_names, r_scalars) = collect_results(&self.r_results, Some(&self.r_matrices));
        let (e_names, e_scalars) = collect_results(&self.e_results, Some(&self.e_matrices));
        let (s_names, s_scalars) = collect_results(&self.s_results, None);

        ReplSnapshot {
            cwd: self.cwd.clone(),
            sandbox: self.options.sandbox,
            workdir: self.options.workdir.clone(),
            stata_version: self.active_version,
            current_frame: self.current_frame.clone(),
            has_dataset,
            n_obs,
            n_vars,
            data_changed: self.data_changed,
            last_rc: self.last_rc,
            vars,
            frames,
            value_labels,
            locals,
            globals,
            scalars,
            matrices,
            programs,
            r_names,
            e_names,
            s_names,
            r_scalars,
            e_scalars,
            s_scalars,
            panel_var: self.panel_var.clone(),
            time_var: self.time_var.clone(),
            adopath_count: self.options.adopath.len(),
            max_obs: self.options.max_obs,
            max_loop_iters: self.options.max_loop_iters,
            open_logs_count: self.output.borrow().open_logs.len(),
            cmdlog_open: self.cmd_log.is_some(),
        }
    }

    fn exec_block(&mut self, statements: &[Stmt]) -> Result<Flow, String> {
        for statement in statements {
            if let Some(dl) = self.deadline {
                if Instant::now() > dl {
                    return Err("execution timed out (--timeout-secs exceeded)".to_string());
                }
            }
            match statement {
                Stmt::Command(line) => {
                    let flow = self
                        .exec_command_line_impl(line, self.options.quiet, true)
                        .map_err(|err| {
                            if err.contains("unexpected end of expression") {
                                format!("{err} (at: {line})")
                            } else {
                                err
                            }
                        })?;
                    if !matches!(flow, Flow::Normal) {
                        return Ok(flow);
                    }
                }
                Stmt::If {
                    condition,
                    then_body,
                    else_body,
                } => {
                    let expanded_cond = self.expand_macros(condition);
                    let first = if let Some(ds) = self.dataset.as_ref().filter(|d| d.row_count() > 0) {
                        let env = self.row_env(ds, 0);
                        evaluate(&expanded_cond, &env)
                    } else {
                        let env = self.scalar_env();
                        evaluate(&expanded_cond, &env)
                    };
                    let value = match first {
                        Ok(v) => v,
                        Err(err) => {
                            // Some legacy ado files (e.g. `mvmeta_lmata.ado`) write
                            // `if "`mac'"!=""` where `mac` itself contains double quotes.
                            // Retry with compound quotes around plain `"`macro'"` tokens.
                            let upgraded = Self::upgrade_quoted_macros_in_cond(condition);
                            if upgraded != *condition {
                                let exp2 = self.expand_macros(&upgraded);
                                let second = if let Some(ds) = self.dataset.as_ref().filter(|d| d.row_count() > 0) {
                                    let env = self.row_env(ds, 0);
                                    evaluate(&exp2, &env)
                                } else {
                                    let env = self.scalar_env();
                                    evaluate(&exp2, &env)
                                };
                                second.map_err(|_| format!("{err} (in if `{condition}`)"))?
                            } else {
                                return Err(format!("{err} (in if `{condition}`)"));
                            }
                        }
                    };
                    let body = if value.truthy() { then_body } else { else_body };
                    let flow = self.exec_block(body)?;
                    if !matches!(flow, Flow::Normal) {
                        return Ok(flow);
                    }
                }
                Stmt::ForEach { header, body } => {
                    let expanded = self.expand_macros(header);
                    let (variable, items) = self.foreach_items(&expanded)?;
                    for item in items {
                        self.locals.insert(variable.clone(), item);
                        let flow = self.exec_block(body)?;
                        match flow {
                            Flow::Normal => {}
                            Flow::Continue => continue,
                            Flow::Break => break,
                            other => return Ok(other),
                        }
                    }
                }
                Stmt::ForValues { header, body } => {
                    let expanded = self.expand_macros(header);
                    let (variable, items) = self.forvalues_items(&expanded)?;
                    for item in items {
                        self.locals.insert(variable.clone(), item);
                        let flow = self.exec_block(body)?;
                        match flow {
                            Flow::Normal => {}
                            Flow::Continue => continue,
                            Flow::Break => break,
                            other => return Ok(other),
                        }
                    }
                }
                Stmt::While { condition, body } => {
                    let max_iters = self.options.max_loop_iters;
                    let mut iters = 0usize;
                    loop {
                        let expanded = self.expand_macros(condition);
                        let env = self.scalar_env();
                        if !evaluate(&expanded, &env)?.truthy() {
                            break;
                        }
                        iters += 1;
                        if iters > max_iters {
                            return Err(format!("while loop iteration limit ({max_iters}) exceeded"));
                        }
                        let flow = self.exec_block(body)?;
                        match flow {
                            Flow::Normal => {}
                            Flow::Continue => continue,
                            Flow::Break => break,
                            other => return Ok(other),
                        }
                    }
                }
                Stmt::ProgramDefine {
                    name,
                    rclass,
                    eclass,
                    sclass,
                    sortpreserve,
                    body,
                } => {
                    let key = name.clone();
                    if key.to_ascii_lowercase() != key {
                        self.mixed_case_programs.insert(key.clone());
                    }
                    if self.programs.contains_key(&key) && self.loading_ado.is_none() {
                        return Err(format!("program '{name}' already defined"));
                    }
                    let prog = UserProgram {
                        rclass: *rclass,
                        eclass: *eclass,
                        sclass: *sclass,
                        sortpreserve: *sortpreserve,
                        body: body.clone(),
                        ado_namespace: self.loading_ado.clone(),
                    };
                    if let Some(ref ado_ns) = self.loading_ado {
                        if key == *ado_ns {
                            self.programs.insert(key, prog);
                        } else {
                            self.ado_subroutines
                                .entry(ado_ns.clone())
                                .or_default()
                                .insert(key, prog);
                        }
                    } else {
                        self.programs.insert(key, prog);
                    }
                }
                Stmt::Input { header, data_lines } => {
                    self.exec_input(header, data_lines)?;
                }
                Stmt::MataBlock(lines) => {
                    self.exec_mata(lines, self.options.quiet)?;
                }
                Stmt::PrefixBlock {
                    capture,
                    quiet,
                    body,
                } => {
                    let saved_quiet = self.options.quiet;
                    if let Some(q) = quiet {
                        self.options.quiet = *q;
                    }
                    let res = self.exec_block(body);
                    self.options.quiet = saved_quiet;
                    if *capture {
                        self.last_rc = match &res {
                            Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => 0,
                            Ok(Flow::Exit(code)) => *code,
                            Err(msg) => {
                                if *quiet == Some(false) {
                                    eprintln!("{}", crate::errors::strip_rc(msg));
                                    self.log_error(msg);
                                }
                                error_to_rc(msg)
                            }
                        };
                    } else {
                        let flow = res?;
                        if !matches!(flow, Flow::Normal) {
                            return Ok(flow);
                        }
                    }
                }
                Stmt::MacroPrefixedBlock { prefix, body } => {
                    let expanded = self.expand_macros(prefix);
                    let mut capture = false;
                    let mut quiet: Option<bool> = None;
                    for tok in expanded.split_whitespace() {
                        match tok.to_ascii_lowercase().as_str() {
                            "cap" | "capt" | "captu" | "captur" | "capture" => capture = true,
                            "qui" | "quie" | "quiet" | "quietl" | "quietly" => quiet = Some(true),
                            "n" | "no" | "noi" | "nois" | "noisi" | "noisil" | "noisily" => {
                                quiet = Some(false)
                            }
                            _ => {}
                        }
                    }
                    let saved_quiet = self.options.quiet;
                    if let Some(q) = quiet {
                        self.options.quiet = q;
                    }
                    let res = self.exec_block(body);
                    self.options.quiet = saved_quiet;
                    if capture {
                        self.last_rc = match &res {
                            Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => 0,
                            Ok(Flow::Exit(code)) => *code,
                            Err(msg) => {
                                if quiet == Some(false) {
                                    eprintln!("{}", crate::errors::strip_rc(msg));
                                    self.log_error(msg);
                                }
                                error_to_rc(msg)
                            }
                        };
                    } else {
                        let flow = res?;
                        if !matches!(flow, Flow::Normal) {
                            return Ok(flow);
                        }
                    }
                }
                Stmt::FrameBlock { frame_name, body } => {
                    let expanded = self.expand_macros(frame_name);
                    let target = expanded.trim().to_string();
                    let prev_frame = self.current_frame.clone();
                    if target != prev_frame {
                        self.exec_frame_change(&target)?;
                    }
                    let res = self.exec_block(body);
                    if target != prev_frame {
                        let _ = self.exec_frame_change(&prev_frame);
                    }
                    let flow = res?;
                    if !matches!(flow, Flow::Normal) {
                        return Ok(flow);
                    }
                }
                Stmt::DyngenBlock {
                    body,
                    qualifiers,
                    by_prefix,
                } => {
                    self.exec_dyngen(body, qualifiers, by_prefix.as_deref())?;
                }
            }
        }
        Ok(Flow::Normal)
    }

    fn forvalues_items(&self, header: &str) -> Result<(String, Vec<String>), String> {
        let header = header.trim();
        let rest = strip_forvalues_prefix(header)
            .ok_or_else(|| format!("invalid forvalues: {header}"))?
            .trim();
        let eq_pos = rest
            .find('=')
            .ok_or_else(|| format!("forvalues requires '=': {header}"))?;
        let variable = rest[..eq_pos].trim();
        if variable.is_empty() {
            return Err("forvalues requires a loop variable".to_string());
        }
        let range = rest[eq_pos + 1..].trim();
        let items = parse_forvalues_range(range)?;
        Ok((variable.to_string(), items))
    }

    fn foreach_items(&self, header: &str) -> Result<(String, Vec<String>), String> {
        let header = header
            .strip_prefix("foreach ")
            .ok_or_else(|| format!("invalid foreach: {header}"))?
            .trim();
        let (variable, remainder) = split_word(header);
        if variable.is_empty() {
            return Err("foreach requires a macro name".to_string());
        }
        let remainder = remainder.trim_start();
        let (kind, rest) = split_word(remainder);
        let items = match kind.to_ascii_lowercase().as_str() {
            "in" => parse_foreach_list(rest)?,
            "of" => {
                let (list_kind, list_arg) = split_word(rest.trim_start());
                match list_kind.to_ascii_lowercase().as_str() {
                    "loc" | "loca" | "local" => {
                        let name = list_arg.trim();
                        let value = self.locals.get(name).cloned().unwrap_or_default();
                        parse_foreach_list(&value)?
                    }
                    "gl" | "glo" | "glob" | "globa" | "global" => {
                        let name = list_arg.trim();
                        let value = self.globals.get(name).cloned().unwrap_or_default();
                        parse_foreach_list(&value)?
                    }
                    "var" | "varl" | "varli" | "varlis" | "varlist" => {
                        let dataset = self
                            .dataset
                            .as_ref()
                            .ok_or_else(|| "no data in memory".to_string())?;
                        expand_varlist_columns(dataset, list_arg.trim())?
                            .into_iter()
                            .map(|c| dataset.variables[c].name.clone())
                            .collect()
                    }
                    "num" | "numl" | "numli" | "numlis" | "numlist" => parse_numlist(list_arg.trim())?,
                    "new" | "newl" | "newli" | "newlis" | "newlist" => split_names(list_arg.trim()),
                    other => return Err(format!("foreach of {other} is not implemented")),
                }
            }
            other => {
                return Err(format!(
                    "invalid foreach syntax (expected 'in' or 'of', found '{other}'): {header}"
                ))
            }
        };
        Ok((variable.to_string(), items))
    }

    fn exec_command_line(&mut self, line: &str, inherited_quiet: bool) -> Result<Flow, String> {
        self.exec_command_line_impl(line, inherited_quiet, false)
    }

    fn exec_command_line_impl(
        &mut self,
        line: &str,
        inherited_quiet: bool,
        echo_command: bool,
    ) -> Result<Flow, String> {
        let expanded = self.expand_macros(line);
        if echo_command
            && !inherited_quiet
            && self.active_ado_ns.is_empty()
            && self.caller_locals_stack.is_empty()
        {
            let trimmed = expanded.trim();
            if !trimmed.is_empty() && !trimmed.starts_with('*') && !trimmed.starts_with("//") {
                self.output.borrow_mut().record_command_echo(trimmed);
            }
        }
        let mut rest = expanded.trim().to_string();
        let mut capture = false;
        let mut quiet = inherited_quiet;

        loop {
            // colon forms: `quietly: cmd`, `qui:cmd`, `capture: cmd`, `noisily: cmd`
            if let Some((kind, after)) = strip_colon_prefix(&rest) {
                match kind {
                    'c' => {
                        capture = true;
                        quiet = true;
                    }
                    'q' => quiet = true,
                    _ => quiet = false,
                }
                rest = after.to_string();
                continue;
            }
            let lower = rest.to_ascii_lowercase();
            if let Some(after) = strip_prefix_word(&rest, "capture")
                .or_else(|| strip_prefix_word(&rest, "captur"))
                .or_else(|| strip_prefix_word(&rest, "captu"))
                .or_else(|| strip_prefix_word(&rest, "capt"))
                .or_else(|| strip_prefix_word(&rest, "cap"))
            {
                capture = true;
                quiet = true; // `capture` suppresses output (use `capture noisily` to see it)
                rest = after.to_string();
                continue;
            }
            let _ = lower;
            if let Some(after) = strip_prefix_word(&rest, "novarabbrev")
                .or_else(|| strip_prefix_word(&rest, "varabbrev"))
                .or_else(|| {
                    strip_prefix_word(&rest, "break")
                        .filter(|a| !a.trim().is_empty())
                })
            {
                rest = after.trim_start_matches(':').trim_start().to_string();
                continue;
            }
            if let Some(after) = strip_prefix_word(&rest, "quietly")
                .or_else(|| strip_prefix_word(&rest, "quietl"))
                .or_else(|| strip_prefix_word(&rest, "quiet"))
                .or_else(|| strip_prefix_word(&rest, "quie"))
                .or_else(|| strip_prefix_word(&rest, "qui"))
            {
                quiet = true;
                rest = after.to_string();
                continue;
            }
            if let Some(after) = strip_prefix_word(&rest, "noisily")
                .or_else(|| strip_prefix_word(&rest, "noisil"))
                .or_else(|| strip_prefix_word(&rest, "noisi"))
                .or_else(|| strip_prefix_word(&rest, "nois"))
                .or_else(|| strip_prefix_word(&rest, "noi"))
                .or_else(|| strip_prefix_word(&rest, "no"))
                .or_else(|| strip_prefix_word(&rest, "n"))
            {
                quiet = false;
                rest = after.to_string();
                continue;
            }
            break;
        }

        let result = self.exec_command(&rest, quiet);
        if capture {
            self.last_rc = match &result {
                Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => 0,
                Ok(Flow::Exit(code)) => *code,
                Err(msg) => {
                    let code = error_to_rc(msg);
                    if !quiet {
                        println!("{}", crate::errors::strip_rc(msg));
                        println!("r({code});");
                    }
                    code
                }
            };
            Ok(Flow::Normal)
        } else {
            result
        }
    }

    fn exec_command(&mut self, line: &str, quiet: bool) -> Result<Flow, String> {
        let trimmed_line = line.trim_start();
        if trimmed_line.is_empty() || trimmed_line.starts_with('*') || trimmed_line.starts_with("//") {
            if trimmed_line.starts_with('*') {
                self.command_history.push(trimmed_line.to_string());
            }
            return Ok(Flow::Normal);
        }
        // `level(#)` is applied centrally only for the estimation commands whose output tables
        // honour it; every other command (and any user program or ado-file, whose `syntax`
        // may even declare a `level()` option) keeps full ownership of its own option.
        let first = line
            .split(|c: char| c.is_whitespace() || c == ',')
            .find(|w| !w.is_empty())
            .unwrap_or("")
            .to_ascii_lowercase();
        let level = if matches!(
            first.as_str(),
            "regress"
                | "reg"
                | "regr"
                | "regre"
                | "regres"
                | "logit"
                | "probit"
                | "poisson"
                | "xtreg"
                | "xtregar"
                | "xtgls"
                | "xtpcse"
                | "xtrc"
                | "xtivreg"
                | "xthtaylor"
                | "xtfrontier"
                | "xtabond"
                | "xtdpd"
                | "xtdpdsys"
                | "xtvar"
                | "areg"
                | "qreg"
                | "bsqreg"
                | "sqreg"
                | "rreg"
                | "ivregress"
                | "ivtobit"
                | "newey"
                | "ologit"
                | "oprobit"
                | "mlogit"
                | "nbreg"
                | "gnbreg"
                | "tobit"
                | "stcox"
                | "streg"
                | "stcrreg"
                | "stintreg"
                | "stintcox"
                | "stmgintcox"
                | "xtlogit"
                | "xtprobit"
                | "xtcloglog"
                | "xtologit"
                | "xtoprobit"
                | "xtmlogit"
                | "xtnbreg"
                | "xtpoisson"
                | "xttobit"
                | "xtintreg"
                | "xtstreg"
                | "xtheckman"
                | "truncreg"
                | "clogit"
                | "zip"
                | "zinb"
                | "glm"
                | "heckman"
                | "intreg"
                | "hetregress"
                | "heckprobit"
                | "hetprobit"
                | "cpoisson"
                | "hetoprobit"
                | "heckoprobit"
                | "cmclogit"
                | "cmmixlogit"
                | "cmxtmixlogit"
                | "cmmprobit"
                | "cmrologit"
                | "cmroprobit"
                | "nlogit"
        ) && !self.programs.contains_key(&first)
        {
            parse_level_option(line)?
        } else {
            None
        };
        let saved = self.level;
        let saved_quiet = self.options.quiet;
        self.level = level.unwrap_or(self.default_level);
        self.options.quiet = quiet;
        let result = self.exec_command_inner(line, quiet);
        self.options.quiet = saved_quiet;
        self.level = saved;
        result
    }

    fn exec_command_inner(&mut self, line: &str, quiet: bool) -> Result<Flow, String> {
        let line = line.trim();
        if line.is_empty() {
            return Ok(Flow::Normal);
        }
        if self.dots_open && !line.starts_with("_dots") {
            println!();
            self.dots_open = false;
        }
        if !line.to_ascii_lowercase().starts_with("#review") {
            self.command_history.push(line.to_string());
        } else {
            self.command_history.push(line.to_string());
            let args = line["#review".len()..].trim();
            self.exec_review(args, quiet)?;
            return Ok(Flow::Normal);
        }
        if line.starts_with('.') {
            self.exec_dot_command(line, quiet)?;
            return Ok(Flow::Normal);
        }
        let assert_paren = line.len() > 7
            && line
                .get(..7)
                .is_some_and(|head| head.eq_ignore_ascii_case("assert("));
        let uassert_paren = line.len() > 8
            && line
                .get(..8)
                .is_some_and(|head| head.eq_ignore_ascii_case("_assert("));
        let mata_colon = line.len() > 5 && line.get(..5).is_some_and(|head| head.eq_ignore_ascii_case("mata:"));
        let (command, rest) = if let Some(shell_rest) = line.strip_prefix('!') {
            ("shell", shell_rest)
        } else if assert_paren {
            ("assert", &line[6..])
        } else if uassert_paren {
            ("_assert", &line[7..])
        } else if mata_colon {
            ("mata", &line[5..])
        } else {
            let (raw_cmd, raw_rest) = split_word(line);
            if let Some(comma_pos) = raw_cmd.find(',') {
                (&line[..comma_pos], &line[comma_pos..])
            } else {
                (raw_cmd, raw_rest)
            }
        };
        let raw_command = command.to_string();
        let command = command.to_ascii_lowercase();
        let rest = rest.trim_start();
        if self.mixed_case_programs.contains(&raw_command) {
            if let Some(prog) = self.lookup_user_program(&raw_command) {
                return self.call_user_program(&prog, rest, quiet);
            }
        }
        // Inside an ado-file, private subroutines defined in that ado take precedence
        // over ado-implemented commands such as `line` (Stata [P] program).
        if let Some(Some(ns)) = self.active_ado_ns.last() {
            if let Some(prog) = self
                .ado_subroutines
                .get(ns)
                .and_then(|subs| subs.get(&raw_command))
                .cloned()
            {
                return self.call_user_program(&prog, rest, quiet);
            }
        }
        // Handle recursive `do`/`run`/`include` before entering the large command
        // dispatch match so deep do-file nesting keeps stack frames minimal.
        if matches!(command.as_str(), "do" | "run" | "include") {
            let (main_part, opts_part) = split_comma(rest);
            let raw = strip_quotes(main_part.trim());
            if raw.is_empty() {
                return Err(format!("{command} requires a filename"));
            }
            let opts = split_option_tokens(opts_part);
            let use_adopath = opts.iter().any(|o| o.eq_ignore_ascii_case("adopath"));
            let nostop = opts.iter().any(|o| o.eq_ignore_ascii_case("nostop"));
            let mut path = self.resolve_path(raw)?;
            if !path.is_file() && path.extension().is_none() {
                let with_do = self.resolve_path(&format!("{raw}.do"))?;
                if with_do.is_file() {
                    path = with_do;
                }
            }
            if !path.is_file() && use_adopath {
                let first = raw
                    .chars()
                    .next()
                    .map(|c| c.to_ascii_lowercase().to_string());
                for dir in &self.options.adopath {
                    let c1 = dir.join(raw);
                    if c1.is_file() {
                        path = c1;
                        break;
                    }
                    if let Some(ref f) = first {
                        let c2 = dir.join(f).join(raw);
                        if c2.is_file() {
                            path = c2;
                            break;
                        }
                    }
                }
            }
            self.run_nested(&path, quiet || command == "run", command == "include", nostop)?;
            return Ok(Flow::Normal);
        }

        let outcome = self.dispatch_command(&command, &raw_command, rest, quiet);
        if outcome.is_ok() {
            match command.as_str() {
                "clear" | "use" | "u" | "us" | "sysuse" | "webuse" | "save" | "sa" | "sav" => {
                    self.data_changed = false;
                }
                "generate" | "gen" | "ge" | "g" | "replace" | "egen" | "drop" | "keep"
                | "rename" | "ren" | "sort" | "gsort" | "input" | "append" | "merge"
                | "collapse" | "reshape" | "xpose" | "recode" | "destring" | "tostring" | "encode"
                | "decode" | "char" | "note" | "notes" | "note:"
                | "notes:" | "compress" | "order" | "recast" | "mvencode" | "mvdecode"
                | "expand" | "expandcl" | "duplicates" | "fillin" | "tsfill" | "tsappend" | "split"
                | "separate" | "xtset" | "tsset" | "svyset" | "range" => {
                    self.data_changed = true;
                }
                "label" | "la" | "lab" => {
                    let sub = rest.split_whitespace().next().unwrap_or("").to_ascii_lowercase();
                    let display_only = matches!(
                        sub.as_str(),
                        "list" | "li" | "l" | "dir" | "directory" | "bookmark" | "bookmarks"
                            | "books" | "language" | "lang"
                    );
                    if !display_only {
                        self.data_changed = true;
                    }
                }
                "set" if rest.trim_start().to_ascii_lowercase().starts_with("obs") => {
                    self.data_changed = true;
                }
                _ => {}
            }
        }
        outcome
    }

    #[inline(never)]
    fn dispatch_command(
        &mut self,
        command: &str,
        raw_command: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<Flow, String> {
        match command {
            "by" => {
                self.exec_by(rest, false, quiet)?;
                Ok(Flow::Normal)
            }
            "bysort" | "bys" => {
                self.exec_by(rest, true, quiet)?;
                Ok(Flow::Normal)
            }
            "break" => Ok(Flow::Break),
            "continue" => {
                if rest.split_whitespace().any(|word| word.trim_matches(',').eq_ignore_ascii_case("break")) {
                    Ok(Flow::Break)
                } else {
                    Ok(Flow::Continue)
                }
            }
            "egen" => {
                self.exec_egen(rest)?;
                Ok(Flow::Normal)
            }
            "xtile" => {
                self.exec_xtile_dm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "levelsof" | "levels" => {
                self.exec_levelsof(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tsset" => {
                self.exec_xtset(rest, quiet, false)?;
                Ok(Flow::Normal)
            }
            "xtset" => {
                self.exec_xtset(rest, quiet, true)?;
                Ok(Flow::Normal)
            }
            "format" | "forma" | "form" | "for" | "fo" => {
                self.exec_format(rest)?;
                Ok(Flow::Normal)
            }
            "expand" => {
                self.exec_expand(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "expandcl" => {
                self.exec_expandcl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "drawnorm" => {
                self.exec_drawnorm(rest)?;
                Ok(Flow::Normal)
            }
            "corr2data" => {
                self.exec_corr2data(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "recast" => {
                self.exec_recast(rest)?;
                Ok(Flow::Normal)
            }
            "rename" | "ren" => {
                self.exec_rename(rest)?;
                Ok(Flow::Normal)
            }
            "assert" | "_assert" => {
                self.exec_assert(rest)?;
                Ok(Flow::Normal)
            }
            "assertnested" => {
                self.exec_assertnested(rest)?;
                Ok(Flow::Normal)
            }
            "bcal" => {
                self.exec_bcal(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "labelbook" => {
                self.exec_labelbook(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pctile" => {
                self.exec_pctile_dm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "infix" => {
                self.exec_infix(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "vl" => {
                self.exec_vl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hexdump" => {
                self.exec_hexdump(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "changeeol" => {
                self.exec_changeeol(rest)?;
                Ok(Flow::Normal)
            }
            "checksum" => {
                self.exec_checksum(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dir" | "ls" => {
                self.exec_dir(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "insobs" => {
                self.exec_insobs(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "zipfile" => {
                self.exec_zipfile(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "unzipfile" => {
                self.exec_unzipfile(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "shell" | "!" => {
                self.exec_shell(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bmaregress" | "bmareg" => {
                self.exec_bmaregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bmacoefsample" => {
                self.exec_bmacoefsample(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bmagraph" => {
                self.exec_bmagraph(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bmapredict" => {
                self.exec_bmapredict(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bmastats" => {
                self.exec_bmastats(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "irt" => {
                self.exec_irt(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "irt," => {
                self.exec_irt(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "irtgraph" => {
                self.exec_irtgraph(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "diflogistic" => {
                self.exec_diflogistic(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "diflogistic," => {
                self.exec_diflogistic(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "difmh" => {
                self.exec_difmh(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "difmh," => {
                self.exec_difmh(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "cmset" => {
                self.exec_cmset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmsample" => {
                self.exec_cmsample(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmchoiceset" => {
                self.exec_cmchoiceset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmsummarize" | "cmsummariz" | "cmsummari" | "cmsummar" | "cmsumma" | "cmsumm"
            | "cmsum" => {
                self.exec_cmsummarize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmtab" => {
                self.exec_cmtab(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmclogit" => {
                self.exec_cmclogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmmixlogit" => {
                self.exec_cmmixlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmxtmixlogit" => {
                self.exec_cmxtmixlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmmprobit" => {
                self.exec_cmmprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmrologit" => {
                self.exec_cmrologit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cmroprobit" => {
                self.exec_cmroprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nlogitgen" => {
                self.exec_nlogitgen(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nlogittree" => {
                self.exec_nlogittree(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nlogit" => {
                self.exec_nlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "splitsample" => {
                self.exec_splitsample(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cross" => {
                self.exec_cross(rest)?;
                Ok(Flow::Normal)
            }
            "snapshot" => {
                self.exec_snapshot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cap" | "capt" | "captu" | "captur" | "capture" => {
                if rest.trim().is_empty() {
                    self.last_rc = 0;
                    Ok(Flow::Normal)
                } else {
                    match self.exec_command_line(rest, true) {
                        Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => {
                            self.last_rc = 0;
                        }
                        Ok(Flow::Exit(code)) => {
                            self.last_rc = code;
                        }
                        Err(msg) => {
                            self.last_rc = error_to_rc(&msg);
                        }
                    }
                    Ok(Flow::Normal)
                }
            }
            "qui" | "quie" | "quiet" | "quietl" | "quietly" => {
                if rest.trim().is_empty() {
                    Ok(Flow::Normal)
                } else {
                    self.exec_command_line(rest, true)
                }
            }
            "n" | "no" | "noi" | "nois" | "noisi" | "noisil" | "noisily" => {
                if rest.trim().is_empty() {
                    Ok(Flow::Normal)
                } else {
                    self.exec_command_line(rest, false)
                }
            }
            "preserve" => {
                if !rest.trim().is_empty() {
                    return Err(format!("preserve arguments are not implemented: {}", rest.trim()));
                }
                self.preserves
                    .push((self.dataset.clone(), self.svy_design.clone()));
                Ok(Flow::Normal)
            }
            "restore" => {
                let (_, opts) = split_comma(rest);
                let mut cancel_not = false;
                let mut re_preserve = false;
                for opt in split_option_tokens(opts) {
                    if opt.eq_ignore_ascii_case("not") {
                        cancel_not = true;
                    } else if opt.eq_ignore_ascii_case("preserve") {
                        re_preserve = true;
                    } else {
                        return Err(format!("restore options are not implemented: {opt}"));
                    }
                }
                let Some((dataset, svy_design)) = self.preserves.pop() else {
                    return Err("no preserved dataset to restore".to_string());
                };
                if !cancel_not {
                    if re_preserve {
                        self.preserves.push((dataset.clone(), svy_design.clone()));
                    }
                    self.dataset = dataset;
                    self.svy_design = svy_design;
                    if let Some(ds_ref) = self.dataset.clone() {
                        self.hydrate_mi_from_characteristics(&ds_ref);
                    } else {
                        self.mi.reset();
                    }
                }
                Ok(Flow::Normal)
            }
            "version" | "vers" => self.exec_version(rest, quiet),
            "describe" | "describ" | "descri" | "descr" | "desc" | "des" | "de" | "d" => {
                self.exec_describe(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "inspect" | "inspec" | "inspe" | "insp" | "ins" => {
                self.exec_inspect(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "set" => {
                self.exec_set(rest)?;
                Ok(Flow::Normal)
            }
            "clear" => {
                match rest.trim().to_ascii_lowercase().as_str() {
                    "" => {
                        self.dataset = None;
                        self.mi.reset();
                        self.panel_var = None;
                        self.time_var = None;
                        self.data_changed = false;
                    }
                    "mata" => {
                        if let Some(m) = self.mata.as_mut() {
                            m.clear_globals();
                        }
                    }
                    "results" => {
                        self.r_results.clear();
                        self.r_matrices.clear();
                        self.e_results.clear();
                        self.e_matrices.clear();
                        self.s_results.clear();
                        self.last_regression = None;
                        self.mi_est_cache = None;
                        self.last_lasso = None;
                        self.last_capm = None;
                        self.last_arima = None;
                        self.last_arch = None;
                        self.last_irt = None;
                        self.last_dif = None;
                        self.last_fmm = None;
                        self.last_sem = None;
                        self.last_gsem = None;
                        self.last_dsge = None;
                        self.last_erm = None;
                        self.last_me = None;
                        self.clear_xt_est_state();
                        self.last_meta_reg = None;
                        self.last_meta_me = None;
                        self.last_meta_mv = None;
                    }
                    "matrix" => {
                        self.matrices.clear();
                    }
                    "frames" => {
                        self.frames.clear();
                        self.current_frame = "default".to_string();
                        self.dataset = None;
                    }
                    "programs" => {
                        self.programs.clear();
                        self.mixed_case_programs.clear();
                        self.ado_loaded_programs.clear();
                        self.ado_subroutines.clear();
                    }
                    "all" | "*" => {
                        self.dataset = None;
                        self.mi.reset();
                        self.frames.clear();
                        self.current_frame = "default".to_string();
                        self.r_results.clear();
                        self.r_matrices.clear();
                        self.e_results.clear();
                        self.e_matrices.clear();
                        self.s_results.clear();
                        self.scalars.clear();
                        self.matrices.clear();
                        self.last_regression = None;
                        self.mi_est_cache = None;
                        self.last_lasso = None;
                        self.last_capm = None;
                        self.last_arima = None;
                        self.last_arch = None;
                        self.last_irt = None;
                        self.last_dif = None;
                        self.last_fmm = None;
                        self.last_sem = None;
                        self.last_gsem = None;
                        self.last_choice_model = None;
                        self.last_dsge = None;
                        self.last_erm = None;
                        self.last_me = None;
                        self.clear_xt_est_state();
                        self.xt_irf_sets.clear();
                        self.last_meta_reg = None;
                        self.last_meta_me = None;
                        self.last_meta_mv = None;
                        self.cleared_graphs.extend(self.named_graphs.keys().cloned());
                        self.named_graphs.clear();
                        self.irf_store.clear();
                        self.bayes_irf_sets.clear();
                        self.active_irf_key = None;
                        self.active_irf_file = None;
                        self.panel_var = None;
                        self.time_var = None;
                        self.programs.clear();
                        self.mixed_case_programs.clear();
                        self.ado_loaded_programs.clear();
                        self.ado_subroutines.clear();
                        self.clear_all_collections();
                        if let Some(m) = self.mata.as_mut() {
                            m.clear_globals();
                        }
                    }
                    "rngstream" => {
                        self.rng_streams.clear();
                        self.rngstream = 1;
                        self.rng_kind = "mt64".to_string();
                        self.rngseed_mt64s.clear();
                    }
                    "collect" => {
                        self.clear_all_collections();
                    }
                    other => {
                        return Err(rc_err(198, format!("clear {other} not allowed")));
                    }
                }
                Ok(Flow::Normal)
            }
            "cls" => Ok(Flow::Normal),
            "cscript" => {
                // `[P] cscript`: reset Stata state for certification scripts (preserving adopath).
                self.dataset = None;
                self.r_results.clear();
                self.r_matrices.clear();
                self.e_results.clear();
                self.e_matrices.clear();
                self.s_results.clear();
                self.scalars.clear();
                self.matrices.clear();
                self.last_regression = None;
                self.last_lasso = None;
                self.last_capm = None;
                self.last_arima = None;
                self.last_arch = None;
                self.last_irt = None;
                self.last_dif = None;
                self.last_fmm = None;
                self.last_sem = None;
                self.last_gsem = None;
                self.last_choice_model = None;
                self.last_dsge = None;
                self.last_erm = None;
                self.last_me = None;
                self.last_meta_reg = None;
                self.last_meta_me = None;
                self.last_meta_mv = None;
                self.cleared_graphs.extend(self.named_graphs.keys().cloned());
                self.named_graphs.clear();
                self.irf_store.clear();
                self.bayes_irf_sets.clear();
                self.active_irf_key = None;
                self.active_irf_file = None;
                self.panel_var = None;
                self.time_var = None;
                for name in self.ado_loaded_programs.drain() {
                    self.programs.remove(&name);
                    self.mixed_case_programs.remove(&name);
                }
                self.ado_subroutines.clear();
                if !quiet {
                    let title = rest.trim();
                    println!("--- BEGIN {title} ---");
                }
                Ok(Flow::Normal)
            }
            "discard" => {
                // In Stata [P] discard, drop automatically loaded ado programs,
                // preserving user-defined programs defined in the active do-file.
                for name in self.ado_loaded_programs.drain() {
                    self.programs.remove(&name);
                    self.mixed_case_programs.remove(&name);
                }
                self.ado_subroutines.clear();
                self.r_results.clear();
                self.r_matrices.clear();
                self.e_results.clear();
                self.e_matrices.clear();
                self.e_sample = None;
                self.s_results.clear();
                self.last_regression = None;
                self.last_lasso = None;
                self.last_capm = None;
                self.last_arima = None;
                self.last_arch = None;
                self.last_irt = None;
                self.last_dif = None;
                self.last_fmm = None;
                self.last_sem = None;
                self.last_gsem = None;
                self.last_choice_model = None;
                self.last_dsge = None;
                self.last_erm = None;
                self.last_me = None;
                self.last_meta_reg = None;
                self.last_meta_me = None;
                self.last_meta_mv = None;
                Ok(Flow::Normal)
            }
            "ds" => {
                let (main, options) = split_comma(rest);
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
                let mut invert = false;
                let mut alpha = false;
                let mut has_type: Option<String> = None;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "not" {
                        invert = true;
                    } else if low == "alpha" {
                        alpha = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["has"]) {
                        let inner_low = inner.trim().to_ascii_lowercase();
                        let mut parts = inner_low.split_whitespace();
                        if let Some(first) = parts.next() {
                            if matches!(first, "t" | "ty" | "typ" | "type") {
                                let rest_t: Vec<&str> = parts.collect();
                                has_type = Some(rest_t.join(" "));
                            }
                        }
                    }
                }
                let all_names: Vec<String> = ds.variables.iter().map(|v| v.name.clone()).collect();
                let base_list: Vec<String> = if main.trim().is_empty() {
                    all_names.clone()
                } else {
                    let cols = expand_varlist_columns(ds, main.trim())?;
                    if cols.is_empty() {
                        return Err(rc_err(111, format!("variable {} not found", main.trim())));
                    }
                    cols.into_iter()
                        .map(|idx| ds.variables[idx].name.clone())
                        .collect()
                };
                let mut selected: Vec<String> = if invert {
                    let excluded: std::collections::HashSet<String> =
                        base_list.iter().map(|s| s.to_ascii_lowercase()).collect();
                    all_names
                        .into_iter()
                        .filter(|n| !excluded.contains(&n.to_ascii_lowercase()))
                        .collect()
                } else {
                    base_list
                };
                if let Some(ref ht) = has_type {
                    let wanted: Vec<&str> = ht.split_whitespace().collect();
                    selected.retain(|name| {
                        let Some(idx) = ds.variable_index(name) else {
                            return false;
                        };
                        let st = ds.variables[idx].storage_type;
                        let is_str = matches!(
                            st,
                            VariableType::FixedString(_) | VariableType::LongString
                        );
                        wanted.iter().any(|&w| match w {
                            "numeric" | "num" => !is_str,
                            "string" | "str" => is_str,
                            "strl" => matches!(st, VariableType::LongString),
                            "str#" => matches!(st, VariableType::FixedString(_)),
                            "byte" => matches!(st, VariableType::Byte),
                            "int" => matches!(st, VariableType::Int),
                            "long" => matches!(st, VariableType::Long),
                            "float" => matches!(st, VariableType::Float),
                            "double" => matches!(st, VariableType::Double),
                            other if other.starts_with("str") => {
                                if let Ok(len) = other[3..].parse::<u16>() {
                                    matches!(st, VariableType::FixedString(w) if w == len)
                                } else {
                                    false
                                }
                            }
                            _ => true,
                        })
                    });
                }
                if alpha {
                    selected.sort_by_key(|s| s.to_ascii_lowercase());
                }
                let joined = selected.join(" ");
                self.r_results.insert("varlist".to_string(), Cell::String(joined.clone()));
                if !quiet && !selected.is_empty() {
                    let max_w = selected.iter().map(|s| s.len()).max().unwrap_or(1);
                    let col_w = max_w + 2;
                    let ncols = (80 / col_w).max(1);
                    let nrows = selected.len().div_ceil(ncols);
                    for r in 0..nrows {
                        let mut line = String::new();
                        for c in 0..ncols {
                            let idx = c * nrows + r;
                            if idx >= selected.len() {
                                break;
                            }
                            if c + 1 == ncols || (c + 1) * nrows + r >= selected.len() {
                                line.push_str(&selected[idx]);
                            } else {
                                line.push_str(&format!("{:<width$}", selected[idx], width = col_w));
                            }
                        }
                        println!("{line}");
                    }
                }
                Ok(Flow::Normal)
            }
            "cd" => {
                if self.options.ignore_cd {
                    return Ok(Flow::Normal);
                }
                let raw = strip_quotes(rest.trim());
                let target = self.resolve_path(raw)?;
                if target.is_dir() {
                    self.cwd = strip_windows_verbatim_prefix(std::fs::canonicalize(&target).unwrap_or(target));
                    Ok(Flow::Normal)
                } else {
                    Err(format!("directory not found: {}", target.display()))
                }
            }
            "pwd" => {
                if !quiet {
                    println!("{}", self.cwd.display());
                }
                Ok(Flow::Normal)
            }
            "about" => {
                if !quiet {
                    println!(
                        "Stata/SE {} (Dodo runtime)",
                        format_stata_number(self.options.stata_version.as_f64())
                    );
                }
                Ok(Flow::Normal)
            }
            "sysdir" => {
                let (sub, after) = split_word(rest.trim());
                match sub.to_ascii_lowercase().as_str() {
                    "" | "list" => {
                        if !quiet {
                            println!("   STATA:  {}", self.cwd.display());
                            println!("    BASE:  {}", self.cwd.display());
                            println!("    SITE:  {}", self.cwd.display());
                            println!("    PLUS:  {}", self.cwd.display());
                            println!("PERSONAL:  {}", self.cwd.display());
                            println!("OLDPLACE:  {}", self.cwd.display());
                        }
                    }
                    "set" => {
                        let (_, path_part) = split_word(after.trim());
                        let p = strip_quotes(path_part.trim());
                        if !p.is_empty() {
                            if let Ok(resolved) = self.resolve_path(p) {
                                self.options.adopath.push(resolved);
                            }
                        }
                    }
                    _ => {}
                }
                Ok(Flow::Normal)
            }
            "sysuse" => {
                self.exec_sysuse(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "webuse" => {
                self.exec_webuse(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lmbuild" => Ok(Flow::Normal),
            "use" | "u" | "us" => {
                let (main, options) = split_comma(rest);
                // Support both `use filename [if] [in] [, clear nolabel]`
                // and `use [varlist] [if] [in] using filename [, clear nolabel]`.
                let (keep_varlist, raw_path, qualifiers) =
                    if let Ok((before_using, after_using)) = split_using_clause(main) {
                        let (varlist_part, q_before) = split_qualifiers(&before_using)?;
                        let (path_part, q_after) = split_qualifiers(&after_using)?;
                        let qualifiers = Qualifiers {
                            condition: q_before.condition.or(q_after.condition),
                            in_range: q_before.in_range.or(q_after.in_range),
                        };
                        let varlist = varlist_part.trim().to_string();
                        (
                            if varlist.is_empty() { None } else { Some(varlist) },
                            strip_quotes(path_part.trim()).to_string(),
                            qualifiers,
                        )
                    } else {
                        let (path_part, qualifiers) = split_qualifiers(main)?;
                        (None, strip_quotes(path_part.trim()).to_string(), qualifiers)
                    };
                if raw_path.is_empty() {
                    return Err("use requires a filename".to_string());
                }
                let mut clear = false;
                let mut nolabel = false;
                for option in split_option_tokens(options) {
                    if option.eq_ignore_ascii_case("clear") {
                        clear = true;
                    } else if option.eq_ignore_ascii_case("nolabel") {
                        nolabel = true;
                    } else {
                        return Err(format!("use option is not implemented: {option}"));
                    }
                }
                let has_data = self
                    .dataset
                    .as_ref()
                    .is_some_and(|d| !d.variables.is_empty() || !d.rows.is_empty());
                if has_data && self.data_changed && !clear {
                    return Err(rc_err(4, "no; dataset in memory has changed since last saved"));
                }
                let mut path = self.resolve_path(&raw_path)?;
                if path.extension().is_none() {
                    path.set_extension("dta");
                }
                let mut dataset = Dataset::from_dta(&path)?;
                if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
                    let mask = self.selected_mask(&dataset, &qualifiers)?;
                    let filtered: Vec<Vec<Cell>> = dataset
                        .rows
                        .into_iter()
                        .enumerate()
                        .filter_map(|(i, r)| if mask[i] { Some(r) } else { None })
                        .collect();
                    dataset.rows = filtered;
                }
                if let Some(ref vlist) = keep_varlist {
                    let cols = expand_varlist_columns(&dataset, vlist)?;
                    dataset.retain_variables(&cols)?;
                }
                if nolabel {
                    dataset.value_labels.clear();
                    for v in &mut dataset.variables {
                        v.value_label.clear();
                    }
                }
                if !quiet {
                    if !dataset.dataset_label.is_empty() {
                        println!("({})", dataset.dataset_label);
                    }
                    println!("({} observations, {} variables)", dataset.row_count(), dataset.variables.len());
                }
                self.globals
                    .insert("S_FN".to_string(), path.display().to_string());
                self.time_var = dataset
                    .characteristics
                    .iter()
                    .find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == "_TStvar")
                    .or_else(|| dataset.characteristics.iter().find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == "tis"))
                    .map(|c| c.value().trim().to_string())
                    .filter(|s| !s.is_empty());
                self.panel_var = dataset
                    .characteristics
                    .iter()
                    .find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == "_TSpanel")
                    .or_else(|| dataset.characteristics.iter().find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == "iis"))
                    .map(|c| c.value().trim().to_string())
                    .filter(|s| !s.is_empty());
                self.globals
                    .insert("S_FN".to_string(), path.display().to_string());
                self.hydrate_svy_from_characteristics(&dataset);
                self.hydrate_mi_from_characteristics(&dataset);
                self.dataset = Some(dataset);
                Ok(Flow::Normal)
            }
            "save" | "sa" | "sav" => {
                let (main, options) = split_comma(rest);
                let raw_path_owned = {
                    let p = strip_quotes(main.trim());
                    if p.is_empty() {
                        self.globals.get("S_FN").cloned().unwrap_or_default()
                    } else {
                        p.to_string()
                    }
                };
                let raw_path = raw_path_owned.as_str();
                if raw_path.is_empty() {
                    return Err(rc_err(198, "save requires a filename"));
                }
                let mut replace = false;
                let mut emptyok = false;
                for option in split_option_tokens(options) {
                    if option.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if option.eq_ignore_ascii_case("emptyok") {
                        emptyok = true;
                    } else if matches!(
                        option.to_ascii_lowercase().as_str(),
                        "o" | "or" | "orp" | "orph" | "orpha" | "orphan" | "orphans" | "all"
                    ) {
                        // accepted
                    } else {
                        return Err(format!("save option is not implemented: {option}"));
                    }
                }
                let mut path = self.resolve_path(raw_path)?;
                if path.extension().is_none() {
                    path.set_extension("dta");
                }
                if path.exists() && !replace {
                    let shown = if path.extension().is_some() && !raw_path.contains('.') {
                        format!("{raw_path}.dta")
                    } else {
                        path.file_name()
                            .map(|n| n.to_string_lossy().into_owned())
                            .unwrap_or_else(|| raw_path.to_string())
                    };
                    return Err(rc_err(602, format!("file {shown} already exists")));
                }
                if let Some(parent) = path.parent() {
                    if !parent.exists() {
                        return Err(format!("directory not found: {}", parent.display()));
                    }
                }
                let empty_ds;
                let dataset = if let Some(ds) = self.dataset.as_ref() {
                    ds
                } else if emptyok {
                    empty_ds = Dataset {
                        release: Release::V118,
                        byte_order: ByteOrder::LittleEndian,
                        dataset_label: String::new(),
                        timestamp: None,
                        variables: Vec::new(),
                        rows: Vec::new(),
                        value_labels: Vec::new(),
                        characteristics: Vec::new(),
                        sort_order: Vec::new(),
                    sort_preserve_tags: Vec::new(),
                    };
                    &empty_ds
                } else {
                    return Err("no data in memory to save".to_string());
                };
                let temp_path = temp_save_path(&path);
                if let Err(error) = dataset.to_dta(&temp_path) {
                    let _ = fs::remove_file(&temp_path);
                    return Err(error);
                }
                if let Ok(file) = fs::File::open(&temp_path) {
                    let _ = file.sync_all();
                }
                if let Err(error) = fs::rename(&temp_path, &path) {
                    let _ = fs::remove_file(&temp_path);
                    return Err(format!("{}: {error}", path.display()));
                }
                self.globals
                    .insert("S_FN".to_string(), path.display().to_string());
                self.data_changed = false;
                if !quiet {
                    let shown = if main.trim().is_empty() {
                        path.file_name()
                            .map(|n| n.to_string_lossy().into_owned())
                            .unwrap_or_else(|| raw_path.to_string())
                    } else if path.extension().is_some() && !raw_path.contains('.') {
                        format!("{raw_path}.dta")
                    } else {
                        raw_path.to_string()
                    };
                    println!("file {shown} saved");
                }
                Ok(Flow::Normal)
            }
            "g" | "ge" | "gen" | "gene" | "gener" | "genera" | "generat" | "generate" => {
                self.exec_generate(rest)?;
                Ok(Flow::Normal)
            }
            "replace" | "rep" => {
                self.exec_replace(rest)?;
                Ok(Flow::Normal)
            }
            "drop" => {
                self.exec_drop(rest)?;
                Ok(Flow::Normal)
            }
            "keep" => {
                self.exec_keep(rest)?;
                Ok(Flow::Normal)
            }
            "count" | "cou" => {
                let count = self.count_rows(rest)?;
                self.r_results.clear();
                self.r_results
                    .insert("N".to_string(), Cell::Number(count as f64));
                if !quiet {
                    println!("  {count}");
                }
                Ok(Flow::Normal)
            }
            "summarize" | "sum" | "su" | "summ" => {
                self.exec_summarize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabulate" | "tab" | "ta" => {
                self.exec_tabulate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tab1" => {
                self.exec_tab1(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tab2" => {
                self.exec_tab2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabi" => {
                self.exec_tabi(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "list" | "li" | "l" => {
                self.exec_list(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "duplicates" => {
                self.exec_duplicates(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "destring" => {
                self.exec_destring(rest)?;
                Ok(Flow::Normal)
            }
            "tostring" => {
                self.exec_tostring(rest)?;
                Ok(Flow::Normal)
            }
            "encode" => {
                self.exec_encode(rest)?;
                Ok(Flow::Normal)
            }
            "decode" => {
                self.exec_decode(rest)?;
                Ok(Flow::Normal)
            }
            "recode" => {
                self.exec_recode(rest)?;
                Ok(Flow::Normal)
            }
            "reshape" => {
                self.exec_reshape(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stack" => {
                self.exec_stack(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xpose" => {
                self.exec_xpose(rest)?;
                Ok(Flow::Normal)
            }
            "import" => {
                self.exec_import(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "insheet" => {
                self.exec_insheet(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "export" => {
                self.exec_export(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "outsheet" => {
                self.exec_outsheet(rest)?;
                Ok(Flow::Normal)
            }
            "filefilter" => {
                self.exec_filefilter(rest)?;
                Ok(Flow::Normal)
            }
            "clonevar" => {
                self.exec_clonevar(rest)?;
                Ok(Flow::Normal)
            }
            "isid" => {
                self.exec_isid(rest)?;
                Ok(Flow::Normal)
            }
            "mvencode" => {
                self.exec_mvencode(rest)?;
                Ok(Flow::Normal)
            }
            "mvdecode" => {
                self.exec_mvdecode(rest)?;
                Ok(Flow::Normal)
            }
            "_nostrl" => {
                let (main, _) = split_comma(rest);
                if let Some(ds) = self.dataset.as_ref() {
                    for name in split_names(main.trim()) {
                        if let Ok(idx) = ds.column_index(&name) {
                            if ds.variables[idx].storage_type == VariableType::LongString {
                                return Err(rc_err(
                                    109,
                                    format!("strL variable '{name}' not allowed"),
                                ));
                            }
                        }
                    }
                }
                Ok(Flow::Normal)
            }
            "confirm" | "conf" | "confi" | "confir" => {
                self.exec_confirm(rest)?;
                Ok(Flow::Normal)
            }
            "mkdir" => {
                let (main, _options) = split_comma(rest);
                let raw = strip_quotes(main.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "mkdir requires a directory name"));
                }
                let path = self.resolve_path(raw)?;
                if path.exists() {
                    return Err(rc_err(
                        693,
                        format!("could not create directory {raw}; already exists"),
                    ));
                }
                fs::create_dir(&path)
                    .map_err(|err| rc_err(693, format!("could not create directory {raw}: {err}")))?;
                Ok(Flow::Normal)
            }
            "rmdir" => {
                let (main, _options) = split_comma(rest);
                let raw = strip_quotes(main.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "rmdir requires a directory name"));
                }
                let path = self.resolve_path(raw)?;
                fs::remove_dir(&path)
                    .map_err(|err| rc_err(693, format!("could not remove directory {raw}: {err}")))?;
                Ok(Flow::Normal)
            }
            "copy" => {
                let (main, options) = split_comma(rest);
                let args = split_quoted_tokens(main.trim());
                if args.len() != 2 {
                    return Err(rc_err(198, "copy requires source and destination paths"));
                }
                let replace = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                if Self::is_url(&args[0]) {
                    let mut dst = self.resolve_path(&args[1])?;
                    if dst.is_dir() {
                        let path_part = args[0].split(['?', '#']).next().unwrap_or(&args[0]);
                        let after_scheme = path_part
                            .split_once("://")
                            .map(|(_, rest)| rest)
                            .unwrap_or(path_part);
                        let raw_seg = after_scheme
                            .split_once('/')
                            .map(|(_, p)| p.rsplit('/').next().unwrap_or(""))
                            .unwrap_or("");
                        let seg = Path::new(raw_seg)
                            .file_name()
                            .and_then(|s| s.to_str())
                            .filter(|s| !s.is_empty() && *s != "." && *s != "..")
                            .unwrap_or("download");
                        dst = self.confine_to_sandbox(dst.join(seg), &args[1])?;
                    }
                    if fs::symlink_metadata(&dst).is_ok() && !replace {
                        return Err(rc_err(602, format!("file {} already exists", dst.display())));
                    }
                    self.download_url(&args[0], &dst)?;
                    return Ok(Flow::Normal);
                }
                let src = self.resolve_path(&args[0])?;
                let mut dst = self.resolve_path(&args[1])?;
                if dst.is_dir() {
                    let fname = src
                        .file_name()
                        .ok_or_else(|| rc_err(601, format!("invalid source path: {}", src.display())))?;
                    dst = dst.join(fname);
                }
                if dst.exists() && !replace {
                    return Err(rc_err(602, format!("file {} already exists", dst.display())));
                }
                let same_file = src == dst
                    || matches!(
                        (fs::canonicalize(&src), fs::canonicalize(&dst)),
                        (Ok(sc), Ok(dc)) if sc == dc
                    );
                if same_file {
                    return Err(rc_err(
                        602,
                        format!("cannot copy file {} onto itself", src.display()),
                    ));
                }
                fs::copy(&src, &dst)
                    .map_err(|err| rc_err(601, format!("copy {} {}: {err}", src.display(), dst.display())))?;
                Ok(Flow::Normal)
            }
            "erase" | "rm" => {
                let raw = strip_quotes(rest.trim());
                if raw.is_empty() {
                    return Err("erase requires a filename".to_string());
                }
                let path = self.resolve_path(raw)?;
                fs::remove_file(&path).map_err(|_| rc_err(601, format!("file {raw} not found")))?;
                Ok(Flow::Normal)
            }
            "type" | "ty" | "typ" | "cat" => {
                self.exec_type(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "putexcel" => {
                self.exec_putexcel(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "infile" => {
                self.exec_infile(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "outfile" => {
                self.exec_outfile(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "append" => {
                self.exec_append(rest)?;
                Ok(Flow::Normal)
            }
            "collapse" => {
                self.exec_collapse(rest)?;
                Ok(Flow::Normal)
            }
            "merge" => {
                self.exec_merge(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "joinby" => {
                self.exec_joinby(rest)?;
                Ok(Flow::Normal)
            }
            "correlate" | "cor" | "corr" | "corre" | "correl" | "correla" | "correlat" => {
                self.exec_correlate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pwcorr" => {
                self.exec_pwcorr(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "spset" | "spmatrix" | "spgenerate" | "spdistance" | "spbalance" | "spcompress"
            | "spregress" | "spivregress" | "spxtregress" | "spshape2dta" | "grmap" => {
                self.exec_spatial_cmd(command, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "regress" | "reg" | "regr" | "regre" | "regres" | "_regress" => {
                self.exec_regress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "areg" => {
                self.exec_areg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rreg" => {
                self.exec_rreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "qreg" | "_qreg" => {
                self.exec_qreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bsqreg" => {
                self.exec_bsqreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sqreg" => {
                self.exec_sqreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dfbeta" => {
                self.exec_dfbeta(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "margins" => {
                self.exec_margins(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mi" => {
                self.exec_mi(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "u_mi_impute_user_setup" => {
                self.exec_u_mi_impute_user_setup(rest)?;
                Ok(Flow::Normal)
            }
            "frame" | "frames" => {
                self.exec_frame(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mkf" => {
                self.exec_frame(&format!("create {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "cwf" => {
                self.exec_frame_change(rest.trim())?;
                Ok(Flow::Normal)
            }
            "pwf" => {
                self.r_results.clear();
                self.r_results.insert(
                    "currentframe".to_string(),
                    Cell::String(self.current_frame.clone()),
                );
                if !quiet {
                    println!("  (current frame is {})", self.current_frame);
                }
                Ok(Flow::Normal)
            }
            "bootstrap" | "bs" => {
                self.exec_bootstrap(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bstat" => {
                self.exec_bstat(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesboot" => {
                self.exec_bayesboot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayes" => {
                self.exec_bayes_prefix(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayes:" => {
                self.exec_bayes_prefix(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "bayes," => {
                self.exec_bayes_prefix(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "bayesmh" => {
                self.exec_bayesmh(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lasso" => {
                self.exec_lasso_cmd(crate::lasso::LassoCmdKind::Lasso, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "elasticnet" => {
                self.exec_lasso_cmd(crate::lasso::LassoCmdKind::Elasticnet, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sqrtlasso" => {
                self.exec_lasso_cmd(crate::lasso::LassoCmdKind::Sqrtlasso, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dsregress" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Dsregress, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dslogit" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Dslogit, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dspoisson" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Dspoisson, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "poregress" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Poregress, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pologit" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Pologit, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "popoisson" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Popoisson, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "poivregress" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Poivregress, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xporegress" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Xporegress, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xpologit" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Xpologit, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xpopoisson" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Xpopoisson, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xpoivregress" => {
                self.exec_lasso_inference(crate::lasso::LassoCmdKind::Xpoivregress, format!("{raw_command} {rest}").trim(), rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lassoknots" => {
                self.exec_lassoknots(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lassocoef" => {
                self.exec_lassocoef(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lassoinfo" => {
                self.exec_lassoinfo(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lassogof" => {
                self.exec_lassogof(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lassoselect" => {
                self.exec_lassoselect(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "coefpath" => {
                self.exec_lasso_plot("coefpath", rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cvplot" => {
                self.exec_lasso_plot("cvplot", rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bicplot" => {
                self.exec_lasso_plot("bicplot", rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesstats" => {
                let is_bma = matches!(
                    self.e_results.get("cmd"),
                    Some(Cell::String(s)) if s == "bmaregress"
                ) && self
                    .last_bma
                    .as_ref()
                    .and_then(|b| b.coef_samples.as_ref())
                    .is_some();
                if is_bma {
                    self.exec_bma_bayesstats(rest, quiet)?;
                } else {
                    self.exec_bayesstats(rest, quiet)?;
                }
                Ok(Flow::Normal)
            }
            "bayestest" => {
                self.exec_bayestest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesgraph" => {
                self.exec_bayesgraph(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayespredict" => {
                self.exec_bayespredict(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesselect" => {
                self.exec_bayesselect(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesvarstable" => {
                self.exec_bayesvarstable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fmm" => {
                self.exec_fmm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fmm:" => {
                self.exec_fmm(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "fmm," => {
                self.exec_fmm(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "sem" => {
                self.exec_sem(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sem," => {
                self.exec_sem(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "gsem" => {
                self.exec_gsem(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "gsem," => {
                self.exec_gsem(&format!(", {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "ssd" => {
                self.exec_ssd(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "meta" => {
                self.exec_meta(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lcstats" => {
                self.exec_lcstats(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesfcast" => {
                self.exec_bayesfcast(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bayesirf" => {
                self.exec_bayesirf(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bootstrap:" | "bs:" => {
                self.exec_bootstrap(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "simulate" | "simul" => {
                self.exec_simulate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "simulate:" | "simul:" => {
                self.exec_simulate(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "statsby" => {
                self.exec_statsby(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "statsby:" => {
                self.exec_statsby(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "rolling" => {
                self.exec_rolling(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rolling:" => {
                self.exec_rolling(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "bsample" => {
                self.exec_bsample(rest)?;
                Ok(Flow::Normal)
            }
            "ipolate" => {
                self.exec_ipolate(rest)?;
                Ok(Flow::Normal)
            }
            "_pctile" => {
                self.exec_pctile(rest)?;
                Ok(Flow::Normal)
            }
            "fillin" => {
                self.exec_fillin(rest)?;
                Ok(Flow::Normal)
            }
            "tsfill" => {
                self.exec_tsfill(rest)?;
                Ok(Flow::Normal)
            }
            "tsappend" => {
                self.exec_tsappend(rest)?;
                Ok(Flow::Normal)
            }
            "tsreport" => {
                self.exec_tsreport(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "finreturns" => {
                self.exec_finreturns(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "finportfolio" => {
                self.exec_finportfolio(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "finsummarize" => {
                self.exec_finsummarize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "finregress" => {
                self.exec_finregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "finvalrisk" => {
                self.exec_finvalrisk(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "arima" => {
                self.exec_arima(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "arimasoc" => {
                self.exec_arimasoc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "arch" => {
                self.exec_arch(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "split" => {
                self.exec_split(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "separate" => {
                self.exec_separate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mark" => {
                self.exec_mark(rest)?;
                Ok(Flow::Normal)
            }
            "markout" => {
                self.exec_markout(rest)?;
                Ok(Flow::Normal)
            }
            "marksample" => {
                self.exec_marksample(rest)?;
                Ok(Flow::Normal)
            }
            "char" => {
                self.exec_char(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mlopts" => {
                self.exec_mlopts(rest)?;
                Ok(Flow::Normal)
            }
            "_vce_parse" => {
                self.exec_vce_parse(rest)?;
                Ok(Flow::Normal)
            }
            "cumul" => {
                self.exec_cumul(rest)?;
                Ok(Flow::Normal)
            }
            "ameans" | "amean" | "amea" | "ame" | "gmeans" | "gmean" | "gmea" | "hmeans"
            | "hmean" | "hmea" => {
                self.exec_ameans(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "iri" => {
                self.exec_iri(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ir" => {
                self.exec_ir(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "csi" => {
                self.exec_csi(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cs" => {
                self.exec_cs(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cci" => {
                self.exec_cci(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mcc" => {
                self.exec_mcc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mcci" => {
                self.exec_mcci(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cc" => {
                self.exec_cc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabodds" | "tabodd" | "tabod" | "tabo" => {
                self.exec_tabodds(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mhodds" | "mhodd" | "mhod" | "mho" => {
                self.exec_mhodds(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bitest" | "bites" | "bite" | "bit" => {
                self.exec_bitest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bitesti" => {
                self.exec_bitesti(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "brier" | "brie" | "bri" => {
                self.exec_brier(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "centile" | "centil" | "centi" | "cent" | "cen" => {
                self.exec_centile(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cusum" | "cusu" => {
                self.exec_cusum(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dotplot" | "dotplo" | "dotpl" | "dotp" => {
                self.exec_dotplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dstdize" | "dstdiz" | "dstdi" => {
                self.exec_dstdize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "istdize" | "istdiz" | "istdi" => {
                self.exec_istdize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "esize" | "esiz" => {
                self.exec_esize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "esizei" => {
                self.exec_esizei(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "parse" => {
                self.exec_stata5_parse(rest)?;
                Ok(Flow::Normal)
            }
            "if" => {
                let if_line = format!("if {rest}");
                if let Some((cond, cmd)) = split_single_line_if(&if_line) {
                    let mut inner = Stmt::Command(cmd);
                    let mut stack = vec![cond];
                    while let Stmt::Command(ref c) = inner {
                        if strip_if_prefix(c).is_some() && split_single_line_if(c).is_some() {
                            let (c2, cmd2) = split_single_line_if(c).unwrap();
                            stack.push(c2);
                            inner = Stmt::Command(cmd2);
                        } else {
                            break;
                        }
                    }
                    let mut cur = inner;
                    while let Some(c_cond) = stack.pop() {
                        cur = Stmt::If {
                            condition: c_cond,
                            then_body: vec![cur],
                            else_body: Vec::new(),
                        };
                    }
                    let saved_quiet = self.options.quiet;
                    self.options.quiet = quiet;
                    let res = self.exec_block(std::slice::from_ref(&cur));
                    self.options.quiet = saved_quiet;
                    res
                } else {
                    Err(rc_err(198, format!("invalid if syntax: {if_line}")))
                }
            }
            "_get_diopts" => {
                self.exec_get_diopts(rest)?;
                Ok(Flow::Normal)
            }
            "_get_gropts" => {
                self.exec_get_gropts(rest)?;
                Ok(Flow::Normal)
            }
            "_prefix_command" => {
                self.exec_prefix_command(rest)?;
                Ok(Flow::Normal)
            }
            "_prefix_clear" => {
                self.exec_prefix_clear(rest)?;
                Ok(Flow::Normal)
            }
            "_prefix_explist" => {
                self.exec_prefix_explist(rest)?;
                Ok(Flow::Normal)
            }
            "_prefix_expand" => {
                self.exec_prefix_expand(rest)?;
                Ok(Flow::Normal)
            }
            "_prefix_footnote" => Ok(Flow::Normal),
            "_get_eformopts" => {
                self.exec_get_eformopts(rest)?;
                Ok(Flow::Normal)
            }
            "_get_mldiopts" => {
                self.exec_get_mldiopts(rest)?;
                Ok(Flow::Normal)
            }
            "constraint" | "constrai" | "constrain" | "constr" | "const" | "cons" | "con" => {
                self.exec_constraint(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ml" => {
                self.exec_ml(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mleval" => {
                self.exec_mleval(rest)?;
                Ok(Flow::Normal)
            }
            "mlsum" => {
                self.exec_mlsum(rest)?;
                Ok(Flow::Normal)
            }
            "mlvecsum" => {
                self.exec_mlvecsum(rest)?;
                Ok(Flow::Normal)
            }
            "mlmatsum" => {
                self.exec_mlmatsum(rest)?;
                Ok(Flow::Normal)
            }
            "_vce_parserun" => {
                self.exec_vce_parserun(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "_nobs" => {
                self.exec_nobs(rest)?;
                Ok(Flow::Normal)
            }
            "_fv_check_depvar" => {
                self.exec_fv_check_depvar(rest)?;
                Ok(Flow::Normal)
            }
            "opts_exclusive" => {
                self.exec_opts_exclusive(rest)?;
                Ok(Flow::Normal)
            }
            "unopvarlist" => {
                self.exec_unopvarlist(rest)?;
                Ok(Flow::Normal)
            }
            "_ms_parse_parts" => {
                self.exec_ms_parse_parts(rest)?;
                Ok(Flow::Normal)
            }
            "_ms_findomitted" => {
                self.exec_ms_findomitted(rest)?;
                Ok(Flow::Normal)
            }
            "_rmcoll" | "_rmcollright" => {
                self.exec_rmcoll(rest)?;
                Ok(Flow::Normal)
            }
            "fvexpand" => {
                self.exec_fvexpand(rest)?;
                Ok(Flow::Normal)
            }
            "fvrevar" => {
                self.exec_fvrevar(rest)?;
                Ok(Flow::Normal)
            }
            "_coef_table_header" => {
                self.exec_coef_table_header(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "_coef_table" | "_prefix_display" => {
                self.exec_coef_table(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "_dots" => {
                self.exec_dots(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "_xtreg_chk_cl2" => {
                self.exec_xtreg_chk_cl2(rest)?;
                Ok(Flow::Normal)
            }
            "_iv_parse" => {
                self.exec_iv_parse(rest)?;
                Ok(Flow::Normal)
            }
            "mata:" | "mata" => {
                let code = rest.trim();
                let code = code.strip_prefix(':').map(str::trim_start).unwrap_or(code);
                if !code.is_empty() {
                    if let Err(e) = self.exec_mata(&[code.to_string()], quiet) {
                        // host shims for ado-files Dodo special-cases (estout helpers);
                        // otherwise report the real Mata error
                        if self.exec_mata_inline(code).is_err() {
                            return Err(e);
                        }
                    }
                }
                Ok(Flow::Normal)
            }
            "ivregress" => {
                self.exec_ivregress_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ivtobit" => {
                self.exec_ivtobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtreg" => {
                self.exec_xtreg_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xttest0" => {
                self.exec_xttest0(quiet)?;
                Ok(Flow::Normal)
            }
            "xtregar" => {
                self.exec_xtregar_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtgls" => {
                self.exec_xtgls_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtpcse" => {
                self.exec_xtpcse(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtrc" => {
                self.exec_xtrc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "factor" => {
                mv_factor::exec_factor_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "factormat" => {
                mv_factor::exec_factormat_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "alpha" => {
                self.exec_alpha_mv(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hotelling" | "hotel" | "hot" => {
                self.exec_hotelling(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mvtest" => {
                self.exec_mvtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pca" => {
                mv_models::exec_pca_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pcamat" => {
                mv_models::exec_pcamat_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "canon" => {
                mv_models::exec_canon_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "manova" => {
                mv_models::exec_manova_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "manovatest" => {
                mv_models::exec_manovatest(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "procrustes" => {
                mv_models::exec_procrustes_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ca" => {
                mv_ca::exec_ca_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "camat" => {
                mv_ca::exec_camat_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mca" => {
                mv_ca::exec_mca_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mds" => {
                mv_mds::exec_mds_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mdslong" => {
                mv_mds::exec_mdslong_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mdsmat" => {
                mv_mds::exec_mdsmat_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "discrim" => {
                mv_discrim::exec_discrim_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "candisc" => {
                mv_discrim::exec_candisc_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "biplot" | "loadingplot" | "scoreplot" | "screeplot" | "scree" | "cabiplot" | "caprojection" | "mcaplot" | "mcaprojection" | "mdsconfig" | "mdsshepard" | "procoverlay" => {
                mv_cmds::exec_mv_plot(self, command, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rotatemat" => {
                mv_cmds::exec_rotatemat_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rotate" => {
                mv_cmds::exec_rotate_cmd(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "varsoc" => {
                self.exec_varsoc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dfuller" => {
                self.exec_dfuller(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pperron" => {
                self.exec_pperron(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "var" => {
                self.exec_var(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dsge" => {
                self.exec_dsge(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dsgenl" => {
                self.exec_dsgenl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "irf" => {
                self.exec_irf(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "meglm" => {
                self.exec_me_command(crate::me::MeCommand::Meglm, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "melogit" | "meqrlogit" => {
                self.exec_me_command(crate::me::MeCommand::Melogit, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "meprobit" => {
                self.exec_me_command(crate::me::MeCommand::Meprobit, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mecloglog" => {
                self.exec_me_command(crate::me::MeCommand::Mecloglog, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "meologit" => {
                self.exec_me_command(crate::me::MeCommand::Meologit, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "meoprobit" => {
                self.exec_me_command(crate::me::MeCommand::Meoprobit, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mepoisson" | "meqrpoisson" => {
                self.exec_me_command(crate::me::MeCommand::Mepoisson, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "menbreg" => {
                self.exec_me_command(crate::me::MeCommand::Menbreg, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "metobit" => {
                self.exec_me_command(crate::me::MeCommand::Metobit, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "meintreg" => {
                self.exec_me_command(crate::me::MeCommand::Meintreg, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mestreg" => {
                self.exec_me_command(crate::me::MeCommand::Mestreg, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "menl" => {
                self.exec_menl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stcurve" => {
                if self.active_me().is_some() {
                    self.exec_stcurve_me(rest, quiet)?;
                } else if self.last_st_model.is_some() {
                    self.exec_stcurve_st(rest, quiet)?;
                } else {
                    self.exec_stcurve_xt(rest, quiet)?;
                }
                Ok(Flow::Normal)
            }
            "xtivreg" => {
                self.exec_xtivreg_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xthtaylor" => {
                self.exec_xthtaylor(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtfrontier" => {
                self.exec_xtfrontier(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "svyset" => {
                self.exec_svyset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "svy" | "svy:" | "svy," => {
                self.exec_svy(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "teffects" => {
                self.exec_teffects(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "eregress" | "xteregress" | "eintreg" | "xteintreg" | "eprobit" | "xteprobit"
            | "eoprobit" | "xteoprobit" => {
                self.exec_erm_cmd(command, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "erm_estat" => {
                self.exec_erm_estat(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "didregress" => {
                self.exec_didregress(rest, false, quiet)?;
                Ok(Flow::Normal)
            }
            "xtdidregress" => {
                self.exec_didregress(rest, true, quiet)?;
                Ok(Flow::Normal)
            }
            "svmat" => {
                self.exec_svmat(rest)?;
                Ok(Flow::Normal)
            }
            "mkmat" => {
                self.exec_mkmat(rest)?;
                Ok(Flow::Normal)
            }
            "putmata" => {
                self.exec_putmata(rest)?;
                Ok(Flow::Normal)
            }
            "getmata" => {
                self.exec_getmata(rest)?;
                Ok(Flow::Normal)
            }
            "datasignature" | "datasig" | "_datasignature" => {
                self.exec_datasignature(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cf" => {
                self.exec_cf(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cluster" | "clust" | "clus" => {
                mv_cluster::exec_cluster(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "clustermat" => {
                mv_cluster::exec_clustermat(self, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rcof" => {
                let trimmed = rest.trim();
                let (cmd_str, cmp_rest) = if let Some(after_cq) = trimmed.strip_prefix("`\"") {
                    let end = skip_compound_quote(trimmed.as_bytes(), 0)
                        .ok_or_else(|| "rcof: unterminated compound quote".to_string())?;
                    let inner = &trimmed[2..end - 2];
                    let _ = after_cq;
                    (inner.to_string(), trimmed[end..].trim())
                } else if let Some(after_q) = trimmed.strip_prefix('"') {
                    let close = after_q
                        .find('"')
                        .ok_or_else(|| "rcof: unterminated string".to_string())?;
                    (after_q[..close].to_string(), after_q[close + 1..].trim())
                } else {
                    return Err("rcof requires a quoted command string".to_string());
                };
                let (op, num_str) = if let Some(r) = cmp_rest.strip_prefix("==") {
                    ("==", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix("!=") {
                    ("!=", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix("~=") {
                    ("!=", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix("<=") {
                    ("<=", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix(">=") {
                    (">=", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix('<') {
                    ("<", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix('>') {
                    (">", r.trim())
                } else if let Some(r) = cmp_rest.strip_prefix('=') {
                    ("==", r.trim())
                } else {
                    return Err(format!("rcof: expected comparison operator in '{rest}'"));
                };
                let expected: i32 = num_str
                    .split_whitespace()
                    .next()
                    .and_then(|s| s.parse::<i32>().ok())
                    .ok_or_else(|| format!("rcof: expected integer return code in '{rest}'"))?;
                let actual = match self.exec_command_line(&cmd_str, true) {
                    Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => 0,
                    Ok(Flow::Exit(c)) => c,
                    Err(msg) => error_to_rc(&msg),
                };
                self.last_rc = actual;
                let ok = match op {
                    "==" => actual == expected,
                    "!=" => actual != expected,
                    "<=" => actual <= expected,
                    ">=" => actual >= expected,
                    "<" => actual < expected,
                    ">" => actual > expected,
                    _ => false,
                };
                if !ok {
                    return Err(rc_err(
                        9,
                        format!("rcof: command returned {actual}, expected {op} {expected}"),
                    ));
                }
                Ok(Flow::Normal)
            }
            "unab" | "tsunab" | "fvunab" => {
                self.exec_unab(rest)?;
                Ok(Flow::Normal)
            }
            "query" | "qu" => {
                self.exec_query(rest, quiet);
                Ok(Flow::Normal)
            }
            "set_defaults" => {
                self.exec_set_defaults(rest, quiet);
                Ok(Flow::Normal)
            }
            "update" => {
                self.exec_update(rest, quiet);
                Ok(Flow::Normal)
            }
            "view" => {
                self.exec_view(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "translate" => {
                self.exec_translate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "transmap" => {
                self.exec_transmap(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "translator" => {
                self.exec_translator(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "printer" => {
                self.exec_printer(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "print" => {
                self.exec_print(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtlogit" => {
                self.exec_xtlogit_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtprobit" => {
                self.exec_xtprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtcloglog" => {
                self.exec_xtcloglog_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtologit" => {
                self.exec_xtologit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtoprobit" => {
                self.exec_xtoprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtmlogit" => {
                self.exec_xtmlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtnbreg" => {
                self.exec_xtnbreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtpoisson" => {
                self.exec_xtpoisson_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xttobit" => {
                self.exec_xttobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtintreg" => {
                self.exec_xtintreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtstreg" => {
                self.exec_xtstreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtheckman" => {
                self.exec_xtheckman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "newey" => {
                self.exec_newey(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "prais" => {
                self.exec_prais(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sureg" => {
                self.exec_sureg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mvreg" => {
                self.exec_mvreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sts" => {
                self.exec_sts_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ltable" => {
                self.exec_ltable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stci" => {
                self.exec_stci(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stir" => {
                self.exec_stir(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stmc" => {
                self.exec_stmc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stptime" => {
                self.exec_stptime(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stcoxkm" => {
                self.exec_stcoxkm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stdes" | "stdescribe" => {
                self.exec_stdescribe_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stsum" => {
                self.exec_stsum_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "st" => {
                self.exec_st_display(quiet)?;
                Ok(Flow::Normal)
            }
            "streset" => {
                self.exec_streset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "st_is" => {
                self.exec_st_is(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "st_show" => {
                self.exec_st_show(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "st_ct" => {
                self.exec_st_ct(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stvary" => {
                self.exec_stvary(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stfill" => {
                self.exec_stfill(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stgen" => {
                self.exec_stgen(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stjoin" => {
                self.exec_stjoin(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stbase" => {
                self.exec_stbase(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ct" => {
                self.exec_ct_display(quiet)?;
                Ok(Flow::Normal)
            }
            "ctset" => {
                self.exec_ctset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cttost" => {
                self.exec_cttost(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "snapspan" => {
                self.exec_snapspan(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sttocc" => {
                self.exec_sttocc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sttoct" => {
                self.exec_sttoct(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "strate" => {
                self.exec_strate_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lrtest" => {
                self.exec_lrtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stmh" => {
                self.exec_stmh_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stsplit" => {
                self.exec_stsplit_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stphplot" => {
                self.exec_stphplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "estat" => {
                if self.exec_spatial_estat(rest, quiet)? {
                    return Ok(Flow::Normal);
                }
                self.exec_estat(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hausman" => {
                self.exec_hausman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "postfile" => {
                self.exec_postfile(rest)?;
                Ok(Flow::Normal)
            }
            "post" => {
                self.exec_post(rest)?;
                Ok(Flow::Normal)
            }
            "postclose" => {
                self.exec_postclose(rest)?;
                Ok(Flow::Normal)
            }
            "misstable" => {
                self.exec_misstable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "contract" => {
                self.exec_contract(rest)?;
                Ok(Flow::Normal)
            }
            "pause" => Ok(Flow::Normal),
            "timer" => {
                let (sub, arg) = split_word(rest.trim());
                let sub_low = sub.to_ascii_lowercase();
                let arg_trim = arg.trim();
                match sub_low.as_str() {
                    "clear" => {
                        if arg_trim.is_empty() {
                            self.timers.clear();
                        } else if let Ok(id) = arg_trim.parse::<usize>() {
                            self.timers.remove(&id);
                        } else {
                            return Err(rc_err(198, format!("invalid timer number: {arg_trim}")));
                        }
                    }
                    "on" => {
                        let id: usize = arg_trim
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid timer number: {arg_trim}")))?;
                        let entry = self.timers.entry(id).or_insert((0.0, 0, None));
                        if entry.2.is_none() {
                            entry.2 = Some(std::time::Instant::now());
                        }
                    }
                    "off" => {
                        let id: usize = arg_trim
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid timer number: {arg_trim}")))?;
                        if let Some(entry) = self.timers.get_mut(&id) {
                            if let Some(start) = entry.2.take() {
                                entry.0 += start.elapsed().as_secs_f64();
                                entry.1 += 1;
                            }
                        }
                    }
                    "list" | "l" | "li" | "lis" => {
                        // Stata `[P] timer list` adds r(t#)/r(nt#) without clearing existing r().
                        let ids: Vec<usize> = if arg_trim.is_empty() {
                            let mut ks: Vec<usize> = self.timers.keys().copied().collect();
                            ks.sort_unstable();
                            ks
                        } else {
                            let id: usize = arg_trim.parse().map_err(|_| {
                                rc_err(198, format!("invalid timer number: {arg_trim}"))
                            })?;
                            vec![id]
                        };
                        for id in ids {
                            if let Some(&(elapsed, count, running)) = self.timers.get(&id) {
                                let total = elapsed
                                    + running.map(|s| s.elapsed().as_secs_f64()).unwrap_or(0.0);
                                self.r_results
                                    .insert(format!("t{id}"), Cell::Number(total));
                                self.r_results
                                    .insert(format!("nt{id}"), Cell::Number(count as f64));
                                if !quiet && !self.options.quiet {
                                    println!("{id:>4}: {total:>10.2} / {count:>6}");
                                }
                            }
                        }
                    }
                    other => {
                        return Err(subcommand_err("timer", other));
                    }
                }
                Ok(Flow::Normal)
            }
            "_ms_build_info" => {
                // `[P] _ms_build_info matrix [weight] [if] [in]`: attaches metadata to a matrix stripe.
                Ok(Flow::Normal)
            }
            "_ms_lf_info" => {
                let (_main, opts) = split_comma(rest.trim());
                let mut target = "e(b)".to_string();
                if !opts.is_empty() {
                    for tok in split_option_tokens(opts) {
                        let t = tok.trim();
                        if let Some(open) = t.find('(') {
                            if t.ends_with(')') {
                                let oname = t[..open].trim().to_ascii_lowercase();
                                let oval = t[open + 1..t.len() - 1].trim();
                                if oname.len() >= 3 && "matrix".starts_with(&oname) {
                                    target = strip_quotes(oval).to_string();
                                }
                            }
                        }
                    }
                }
                self.r_results.clear();
                self.r_matrices.clear();
                if let Some(mat) = resolve_matrix(
                    &target,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) {
                    let mut eq_groups: Vec<(String, Vec<String>, bool)> = Vec::new();
                    for j in 0..mat.cols {
                        let eq = mat.col_eqs.get(j).cloned().unwrap_or_default();
                        let cn = mat
                            .col_names
                            .get(j)
                            .cloned()
                            .unwrap_or_else(|| format!("c{}", j + 1));
                        let need_new = eq_groups.last().map(|(e, _, _)| e != &eq).unwrap_or(true);
                        if need_new {
                            eq_groups.push((eq, Vec::new(), false));
                        }
                        let grp = eq_groups.last_mut().unwrap();
                        if cn == "_cons" {
                            grp.2 = true;
                        } else {
                            grp.1.push(cn);
                        }
                    }
                    self.r_results
                        .insert("k_lf".to_string(), Cell::Number(eq_groups.len() as f64));
                    for (idx, (eq, vars, has_cons)) in eq_groups.into_iter().enumerate() {
                        let k_idx = idx + 1;
                        let total_k = vars.len() + usize::from(has_cons);
                        self.r_results
                            .insert(format!("eq{k_idx}"), Cell::String(eq));
                        self.r_results.insert(
                            format!("k{k_idx}"),
                            Cell::Number(total_k as f64),
                        );
                        self.r_results.insert(
                            format!("cons{k_idx}"),
                            Cell::Number(if has_cons { 1.0 } else { 0.0 }),
                        );
                        self.r_results.insert(
                            format!("varlist{k_idx}"),
                            Cell::String(vars.join(" ")),
                        );
                    }
                }
                Ok(Flow::Normal)
            }
            "xi" | "xi:" => self.exec_xi(rest, command == "xi:", quiet),
            "tabdisp" => {
                self.exec_tabdisp(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "_matrix_table" => {
                let (mname, _) = split_comma(rest.trim());
                let mname = mname.trim();
                if !mname.is_empty() && !quiet {
                    let _ = self.exec_matrix(&format!("list {mname}"), quiet);
                }
                Ok(Flow::Normal)
            }
            "_xt" => {
                let (_main, options) = split_comma(rest.trim());
                let trequired = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("trequired") || o.eq_ignore_ascii_case("treq"));
                let ivar = self
                    .panel_var
                    .clone()
                    .ok_or_else(|| rc_err(459, "panel variable not set; use xtset varname"))?;
                if trequired && self.time_var.is_none() {
                    return Err(rc_err(459, "time variable not set; use xtset panelvar timevar"));
                }
                self.r_results.clear();
                self.r_results.insert("ivar".to_string(), Cell::String(ivar));
                if let Some(ref tv) = self.time_var {
                    self.r_results.insert("tvar".to_string(), Cell::String(tv.clone()));
                }
                Ok(Flow::Normal)
            }
            "_getcovcorr" => {
                let (main, options) = split_comma(rest.trim());
                let mname = main.trim();
                let mut check_mode = "psd".to_string();
                let mut tol = 1e-8_f64;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["check"]) {
                        check_mode = inner.trim().to_ascii_lowercase();
                    } else if let Some(inner) = parse_paren_option(&opt, &["tol", "tolerance"]) {
                        if let Ok(v) = inner.trim().parse::<f64>() {
                            tol = v;
                        }
                    }
                }
                let mat = resolve_matrix(
                    mname,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
                .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
                if mat.rows != mat.cols {
                    return Err(rc_err(505, "matrix not symmetric"));
                }
                let n = mat.rows;
                let mut sym = vec![vec![0.0; n]; n];
                for (i, row) in sym.iter_mut().enumerate() {
                    for (j, cell) in row.iter_mut().enumerate() {
                        let a = mat.data[i * n + j];
                        let b = mat.data[j * n + i];
                        if !a.is_finite() || !b.is_finite() {
                            return Err(rc_err(504, "matrix has missing values"));
                        }
                        *cell = 0.5 * (a + b);
                    }
                }
                let (eigs, _) = crate::regression::jacobi_eigen_symmetric(&sym);
                let min_eig = eigs.into_iter().fold(f64::INFINITY, f64::min);
                let ok = if check_mode == "pd" {
                    min_eig > tol
                } else {
                    min_eig >= -tol
                };
                if !ok {
                    return Err(rc_err(506, "matrix not positive definite"));
                }
                Ok(Flow::Normal)
            }
            "_ms_omit_info" => {
                let (main, _opts) = split_comma(rest.trim());
                let mname = main.trim();
                let target = if mname.is_empty() { "e(b)" } else { mname };
                self.r_results.clear();
                self.r_matrices.clear();
                if let Some(mat) = resolve_matrix(
                    target,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) {
                    let k = mat.cols;
                    let mut omit_flags = vec![0.0f64; k];
                    let mut k_omit = 0usize;
                    let reg_ref = if target.eq_ignore_ascii_case("e(b)") {
                        self.last_regression.as_ref()
                    } else {
                        None
                    };
                    for (j, cn) in mat.col_names.iter().enumerate() {
                        let stripe_omitted = cn.split('#').any(|part| {
                            if let Some((op, _)) = part.rsplit_once('.') {
                                let ol = op.to_ascii_lowercase();
                                ol == "o"
                                    || ol.ends_with("o")
                                    || ol.ends_with("b")
                                    || ol.contains(".o")
                                    || ol.contains(".b")
                            } else {
                                false
                            }
                        });
                        let reg_omitted = reg_ref.is_some_and(|reg| {
                            reg.coefs.get(j).copied().is_some_and(|b| b == 0.0)
                                && reg.ses.get(j).copied().is_some_and(|s| s == 0.0 || s.is_nan())
                        });
                        if stripe_omitted || reg_omitted {
                            omit_flags[j] = 1.0;
                            k_omit += 1;
                        }
                    }
                    if let Some(reg) = reg_ref {
                        k_omit = k_omit.max(reg.coefs.len().saturating_sub(reg.rank));
                    }
                    let mut om = StataMatrix::new(1, k, omit_flags);
                    om.set_col_names(&mat.col_names);
                    om.set_col_eqs(&mat.col_eqs);
                    self.r_matrices.insert("omit".to_string(), om);
                    self.r_results
                        .insert("k_omit".to_string(), Cell::Number(k_omit as f64));
                } else {
                    let k_omit = self
                        .last_regression
                        .as_ref()
                        .map(|reg| reg.coefs.len().saturating_sub(reg.rank))
                        .unwrap_or(0);
                    self.r_results
                        .insert("k_omit".to_string(), Cell::Number(k_omit as f64));
                }
                Ok(Flow::Normal)
            }
            "logit" | "logit_10" => {
                self.exec_binary_mle(rest, quiet, ModelKind::Logit)?;
                Ok(Flow::Normal)
            }
            "logistic" => {
                self.exec_logistic(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fracreg" => {
                self.exec_fracreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "probit" | "probit_10" => {
                self.exec_binary_mle(rest, quiet, ModelKind::Probit)?;
                Ok(Flow::Normal)
            }
            "cloglog" => {
                self.exec_binary_mle(rest, quiet, ModelKind::Cloglog)?;
                Ok(Flow::Normal)
            }
            "poisson" | "pois" | "poisson_10" => {
                self.exec_poisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ologit" => {
                self.exec_ologit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mlogit" => {
                self.exec_mlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "clogit" => {
                self.exec_clogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nbreg" => {
                self.exec_nbreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "gnbreg" => {
                self.exec_gnbreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tobit" => {
                self.exec_tobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "truncreg" => {
                self.exec_truncreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "zip" => {
                self.exec_zip(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "zinb" => {
                self.exec_zinb(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "heckman" => {
                self.exec_heckman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "intreg" => {
                self.exec_intreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hetregress" => {
                self.exec_hetregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "heckprobit" => {
                self.exec_heckprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hetprobit" => {
                self.exec_hetprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cpoisson" => {
                self.exec_cpoisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hetoprobit" => {
                self.exec_hetoprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "heckoprobit" => {
                self.exec_heckoprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "biprobit" => {
                self.exec_biprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "betareg" => {
                self.exec_betareg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "binreg" => {
                self.exec_binreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "heckpoisson" => {
                self.exec_heckpoisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "churdle" => {
                self.exec_churdle(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "frontier" => {
                self.exec_frontier(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "boxcox" => {
                self.exec_boxcox(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ivprobit" => {
                self.exec_ivprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ivfprobit" => {
                self.exec_ivfprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ivpoisson" => {
                self.exec_ivpoisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "gmm" => {
                self.exec_gmm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fp" => {
                self.exec_fp(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cfregress" => {
                self.exec_cfregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cfprobit" => {
                self.exec_cfprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "demandsys" => {
                self.exec_demandsys(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ivqregress" => {
                self.exec_ivqregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "reg3" => {
                self.exec_reg3(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "forecast" | "forecas" | "foreca" | "forec" => {
                self.exec_forecast(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "expoisson" => {
                self.exec_expoisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "exlogistic" => {
                self.exec_exlogistic(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stset" => {
                self.exec_stset_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stcox" => {
                self.exec_stcox_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "streg" => {
                self.exec_streg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stcrreg" => {
                self.exec_stcrreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stintreg" => {
                self.exec_stintreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stintcox" => {
                self.exec_stintcox(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stmgintcox" => {
                self.exec_stmgintcox(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stintphplot" => {
                self.exec_stintphplot(rest, false, quiet)?;
                Ok(Flow::Normal)
            }
            "stintcoxnp" => {
                self.exec_stintphplot(rest, true, quiet)?;
                Ok(Flow::Normal)
            }
            "mixed" | "xtmixed" => {
                self.exec_me_command(crate::me::MeCommand::Mixed, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "oprobit" => {
                self.exec_oprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "glm" => {
                self.exec_glm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nlcom" => {
                self.exec_nlcom(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "testnl" => {
                self.exec_testnl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "contrast" => {
                self.exec_contrast(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ranksum" => {
                self.exec_ranksum(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "signrank" => {
                self.exec_signrank(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "signtest" => {
                self.exec_signtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "oneway" => {
                self.exec_oneway(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "anova" | "anov" | "ano" => {
                self.exec_anova(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "kwallis" => {
                self.exec_kwallis(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "spearman" => {
                self.exec_spearman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ktau" => {
                self.exec_ktau(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sdtest" => {
                self.exec_sdtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sdtesti" => {
                self.exec_sdtesti(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "robvar" => {
                self.exec_robvar(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sktest" => {
                self.exec_sktest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ksmirnov" => {
                self.exec_ksmirnov(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "swilk" => {
                self.exec_swilk(rest, quiet, false)?;
                Ok(Flow::Normal)
            }
            "sfrancia" => {
                self.exec_swilk(rest, quiet, true)?;
                Ok(Flow::Normal)
            }
            "lincom" => {
                self.exec_lincom(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "test" => {
                self.exec_test(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "testparm" => {
                self.exec_testparm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "predict" => {
                if self.exec_spatial_predict(rest)? {
                    return Ok(Flow::Normal);
                }
                self.exec_predict(rest)?;
                Ok(Flow::Normal)
            }
            "_predict" => {
                self.exec_low_level_predict(rest)?;
                Ok(Flow::Normal)
            }
            "ttest" => {
                self.exec_ttest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ttesti" => {
                self.exec_ttesti(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ci" => {
                self.exec_ci(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "icc" => {
                self.exec_icc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fvset" => {
                self.exec_fvset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cnsreg" => {
                self.exec_cnsreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "eivreg" => {
                self.exec_eivreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dydx" => {
                self.exec_dydx_integ(rest, false, quiet)?;
                Ok(Flow::Normal)
            }
            "integ" => {
                self.exec_dydx_integ(rest, true, quiet)?;
                Ok(Flow::Normal)
            }
            "range" => {
                self.exec_range(rest)?;
                Ok(Flow::Normal)
            }
            "ztest" => {
                self.exec_ztest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ztesti" => {
                self.exec_ztesti(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "prtesti" => {
                self.exec_prtesti(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cii" => {
                self.exec_cii(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "matlist" => {
                self.exec_matlist(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mean" => {
                self.exec_mean(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "total" => {
                self.exec_total(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "loneway" => {
                self.exec_loneway(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "power" => {
                self.exec_power(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ciwidth" => {
                self.exec_ciwidth(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "gsbounds" => {
                self.exec_gsbounds(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "gsdesign" => {
                self.exec_gsdesign(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "prtest" => {
                self.exec_prtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "estimates" | "est" | "esti" | "_estimates" | "_est" => {
                self.exec_estimates(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "est_expand" => {
                self.exec_est_expand(rest)?;
                Ok(Flow::Normal)
            }
            "_return" => {
                self.exec_underscore_return(rest)?;
                Ok(Flow::Normal)
            }
            "_on_colon_parse" => {
                self.exec_on_colon_parse(rest)?;
                Ok(Flow::Normal)
            }
            "_parse" => {
                self.exec_underscore_parse(rest)?;
                Ok(Flow::Normal)
            }
            "_getfilename" => {
                let raw = strip_quotes(strip_quotes(rest.trim()));
                let basename = Path::new(raw)
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or(raw)
                    .to_string();
                self.r_results
                    .insert("filename".to_string(), Cell::String(basename));
                Ok(Flow::Normal)
            }
            "c_local" => {
                self.exec_c_local(rest)?;
                Ok(Flow::Normal)
            }
            "gettoken" => {
                self.exec_gettoken(rest)?;
                Ok(Flow::Normal)
            }
            "tokenize" | "token" | "tok" => {
                self.exec_tokenize(rest)?;
                Ok(Flow::Normal)
            }
            "macro" | "mac" => {
                self.exec_macro_cmd(rest)?;
                Ok(Flow::Normal)
            }
            "file" => {
                self.exec_file(rest)?;
                Ok(Flow::Normal)
            }
            "matrix" | "mat" => {
                let (mw, mafter) = split_word(rest.trim());
                if matches!(mw.to_ascii_lowercase().as_str(), "dissim" | "dissimilarity") {
                    mv_models::exec_matrix_dissimilarity(self, mafter, quiet)?;
                } else {
                    self.exec_matrix(rest, quiet)?;
                }
                Ok(Flow::Normal)
            }
            "mat_capp" => {
                self.exec_mat_capp(rest)?;
                Ok(Flow::Normal)
            }
            "numlist" => {
                let (main, options) = split_comma(rest);
                let opt_toks = split_option_tokens(options);
                let missingok = opt_toks.iter().any(|o| {
                    let low = o.to_ascii_lowercase();
                    low == "miss"
                        || low == "missing"
                        || low == "missingok"
                        || low == "missingoka"
                        || low == "missingokay"
                });
                let do_sort = opt_toks.iter().any(|o| o.eq_ignore_ascii_case("sort"));
                let mut items = parse_numlist_with_missing(strip_quotes(main.trim()), missingok)?;
                if do_sort {
                    items.sort_by(|a, b| {
                        let key = |s: &str| -> (u8, f64, String) {
                            if s == "." {
                                (1, 0.0, String::new())
                            } else if let Some(ext) = s.strip_prefix('.') {
                                (2, 0.0, ext.to_string())
                            } else {
                                (0, s.parse::<f64>().unwrap_or(0.0), String::new())
                            }
                        };
                        let ka = key(a);
                        let kb = key(b);
                        ka.0.cmp(&kb.0)
                            .then_with(|| ka.1.total_cmp(&kb.1))
                            .then_with(|| ka.2.cmp(&kb.2))
                    });
                }
                self.r_results
                    .insert("numlist".to_string(), Cell::String(items.join(" ")));
                Ok(Flow::Normal)
            }
            "error" | "err" => {
                let code_str = rest.trim();
                let env = self.scalar_env();
                let code = if let Ok(Cell::Number(n)) = evaluate(code_str, &env) {
                    n as i32
                } else {
                    code_str.parse::<i32>().unwrap_or(198)
                };
                if code == 0 {
                    Ok(Flow::Normal)
                } else {
                    Err(rc_err(code, format!("error {code}")))
                }
            }
            "which" => {
                self.exec_which(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "findfile" => {
                let (main, opts) = split_comma(rest);
                let fname = strip_quotes(main.trim());
                if fname.is_empty() {
                    return Err(rc_err(198, "findfile requires a filename"));
                }
                let mut search_dirs: Vec<PathBuf> = Vec::new();
                for opt in split_option_tokens(opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["path"]) {
                        for part in strip_quotes(inner.trim()).split(';') {
                            let p = part.trim();
                            if !p.is_empty() {
                                search_dirs.push(PathBuf::from(p));
                            }
                        }
                    }
                }
                let mut found: Option<PathBuf> = None;
                if search_dirs.is_empty() {
                    let direct = self.cwd.join(fname);
                    if direct.is_file() {
                        found = Some(direct);
                    } else {
                        search_dirs = self.options.adopath.clone();
                    }
                }
                if found.is_none() {
                    let first = fname
                        .chars()
                        .next()
                        .map(|c| c.to_ascii_lowercase().to_string());
                    for dir in &search_dirs {
                        let cand = dir.join(fname);
                        if cand.is_file() {
                            found = Some(cand);
                            break;
                        }
                        if let Some(ref f) = first {
                            let cand2 = dir.join(f).join(fname);
                            if cand2.is_file() {
                                found = Some(cand2);
                                break;
                            }
                        }
                    }
                }
                match found {
                    Some(p) => {
                        let s = p.display().to_string();
                        if !quiet {
                            println!("{s}");
                        }
                        self.r_results.insert("fn".to_string(), Cell::String(s));
                        Ok(Flow::Normal)
                    }
                    None => Err(rc_err(601, format!("file {fname} not found"))),
                }
            }
            "adopath" => {
                self.exec_adopath(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "codebook" => {
                self.exec_codebook(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dtable" => {
                self.exec_dtable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "etable" => {
                self.exec_etable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            cmd if parser::canonical_xt_summary_cmd(cmd).is_some() => {
                match parser::canonical_xt_summary_cmd(cmd).unwrap() {
                    "xtdescribe" => self.exec_xtdescribe_v2(rest, quiet)?,
                    "xtsum" => self.exec_xtsum(rest, quiet)?,
                    "xttab" => self.exec_xttab(rest, quiet)?,
                    "xttrans" => self.exec_xttrans(rest, quiet)?,
                    "xtdata" => self.exec_xtdata(rest, quiet)?,
                    "xtline" => self.exec_xtline(rest, quiet)?,
                    "quadchk" => self.exec_quadchk(rest, quiet)?,
                    _ => unreachable!(),
                }
                Ok(Flow::Normal)
            }
            "xtunitroot" => {
                self.exec_xtunitroot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtcointtest" => {
                self.exec_xtcointtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtabond" => {
                self.exec_xtabond(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtdpd" => {
                self.exec_xtdpd(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtdpdsys" => {
                self.exec_xtdpdsys(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtvar" => {
                self.exec_xtvar(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtvarsoc" => {
                self.exec_xtvarsoc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "varwle" => {
                self.exec_varwle(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "vargranger" => {
                self.exec_vargranger(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "varstable" => {
                self.exec_varstable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabstat" => {
                self.exec_tabstat(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "table" => {
                self.exec_table_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "collect" | "collect:" | "collect," => {
                if command == "collect:" {
                    self.exec_collect_prefix("", rest, quiet)?;
                } else if command == "collect," {
                    self.exec_collect(&format!(",{rest}"), quiet)?;
                } else {
                    self.exec_collect(rest, quiet)?;
                }
                Ok(Flow::Normal)
            }
            "label" | "lab" | "la" => {
                self.exec_label(rest)?;
                Ok(Flow::Normal)
            }
            "global" | "globa" | "glob" | "glo" | "gl" => {
                let (raw_name, raw_value) = split_word(rest);
                if raw_name.is_empty() {
                    return Err("global requires a name".to_string());
                }
                let owned_value: String;
                let (name, colon_attached, value) = if let Some(stripped) = raw_name.strip_suffix(':') {
                    (stripped, true, raw_value)
                } else if let Some(eq_pos) = raw_name.find('=') {
                    let after_eq_in_word = &raw_name[eq_pos + 1..];
                    owned_value = if after_eq_in_word.is_empty() {
                        format!("= {}", raw_value.trim())
                    } else if raw_value.trim().is_empty() {
                        format!("= {after_eq_in_word}")
                    } else {
                        format!("= {after_eq_in_word} {}", raw_value.trim())
                    };
                    (&raw_name[..eq_pos], false, owned_value.as_str())
                } else {
                    (raw_name, false, raw_value)
                };
                let value = value.trim();
                let val = if colon_attached {
                    self.eval_extended_macro_fn(value)?
                } else if let Some(after_eq) = value.strip_prefix('=') {
                    let env = self.scalar_env();
                    match evaluate(after_eq.trim(), &env)? {
                        Cell::Number(number) => format_stata_number(number),
                        Cell::String(text) => text,
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                    }
                } else if let Some(after_colon) = value.strip_prefix(':') {
                    self.eval_extended_macro_fn(after_colon.trim())?
                } else {
                    normalize_macro_rhs(value)
                };
                if val.is_empty() {
                    self.globals.remove(name);
                } else {
                    self.globals.insert(name.to_string(), val);
                }
                Ok(Flow::Normal)
            }
            "local" | "loc" | "loca" => {
                let (raw_name, raw_value) = split_word(rest);
                if raw_name.is_empty() {
                    return Err("local requires a name".to_string());
                }
                let owned_value: String;
                let (name, colon_attached, value) = if let Some(col_pos) = raw_name.find(':') {
                    let after_col = &raw_name[col_pos + 1..];
                    owned_value = if after_col.is_empty() {
                        raw_value.trim().to_string()
                    } else if raw_value.trim().is_empty() {
                        after_col.to_string()
                    } else {
                        format!("{after_col} {}", raw_value.trim())
                    };
                    (&raw_name[..col_pos], true, owned_value.as_str())
                } else if let Some(eq_pos) = raw_name.find('=') {
                    let after_eq_in_word = &raw_name[eq_pos + 1..];
                    owned_value = if after_eq_in_word.is_empty() {
                        format!("= {}", raw_value.trim())
                    } else if raw_value.trim().is_empty() {
                        format!("= {after_eq_in_word}")
                    } else {
                        format!("= {after_eq_in_word} {}", raw_value.trim())
                    };
                    (&raw_name[..eq_pos], false, owned_value.as_str())
                } else {
                    (raw_name, false, raw_value)
                };
                if let Some(target_raw) = name.strip_prefix("++") {
                    let target = if target_raw.is_empty() {
                        raw_value.trim()
                    } else {
                        target_raw
                    };
                    let cur: i64 = self
                        .locals
                        .get(target)
                        .and_then(|s| s.trim().parse::<i64>().ok())
                        .unwrap_or(0);
                    self.locals.insert(target.to_string(), (cur + 1).to_string());
                    return Ok(Flow::Normal);
                }
                if let Some(target_raw) = name.strip_prefix("--") {
                    let target = if target_raw.is_empty() {
                        raw_value.trim()
                    } else {
                        target_raw
                    };
                    let cur: i64 = self
                        .locals
                        .get(target)
                        .and_then(|s| s.trim().parse::<i64>().ok())
                        .unwrap_or(0);
                    self.locals.insert(target.to_string(), (cur - 1).to_string());
                    return Ok(Flow::Normal);
                }
                let value = value.trim();
                let value = if colon_attached {
                    self.eval_extended_macro_fn(value)?
                } else if let Some(after_eq) = value.strip_prefix('=') {
                    let env = self.scalar_env();
                    match evaluate(after_eq.trim(), &env)? {
                        Cell::Number(number) => format_stata_number(number),
                        Cell::String(text) => text,
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                    }
                } else if let Some(after_colon) = value.strip_prefix(':') {
                    self.eval_extended_macro_fn(after_colon.trim())?
                } else {
                    normalize_macro_rhs(value)
                };
                self.locals.insert(name.to_string(), value);
                Ok(Flow::Normal)
            }
            "scalar" | "sca" | "scal" | "scala" => {
                self.exec_scalar(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tempfile" => {
                let base_tmp = if self.options.sandbox {
                    let dir = self.options.workdir.join(".dodo-tmp");
                    fs::create_dir_all(&dir)
                        .map_err(|err| format!("could not create sandbox temp dir: {err}"))?;
                    dir
                } else {
                    std::env::temp_dir()
                };
                for name in split_names(rest) {
                    self.temp_counter += 1;
                    let path = base_tmp.join(format!(
                        "dodo-tmp-{}-{}.dta",
                        std::process::id(),
                        self.temp_counter
                    ));
                    self.locals.insert(name, path.display().to_string());
                    self.temp_files.push(path);
                }
                Ok(Flow::Normal)
            }
            "tempvar" => {
                for name in split_names(rest) {
                    self.temp_counter += 1;
                    let generated = format!("__00{:04}", self.temp_counter);
                    if let Some(frame) = self.program_tempvars.last_mut() {
                        frame.push(generated.clone());
                    }
                    self.locals.insert(name, generated);
                }
                Ok(Flow::Normal)
            }
            "tempname" => {
                for name in split_names(rest) {
                    self.temp_counter += 1;
                    let generated = format!("__00{:04}", self.temp_counter);
                    if let Some(frame) = self.program_tempnames.last_mut() {
                        frame.push(generated.clone());
                    }
                    self.locals.insert(name, generated);
                }
                Ok(Flow::Normal)
            }
            "program" | "pr" | "prog" => {
                self.exec_program_cmd(rest)?;
                Ok(Flow::Normal)
            }
            "args" => {
                for (idx, name) in split_names(rest).into_iter().enumerate() {
                    let val = self
                        .locals
                        .get(&(idx + 1).to_string())
                        .cloned()
                        .unwrap_or_default();
                    self.locals.insert(name, val);
                }
                Ok(Flow::Normal)
            }
            "syntax" => {
                self.exec_syntax(rest)?;
                Ok(Flow::Normal)
            }
            "return" | "ret" => {
                self.exec_return(rest)?;
                Ok(Flow::Normal)
            }
            "ereturn" | "eret" => {
                self.exec_ereturn(rest)?;
                Ok(Flow::Normal)
            }
            "sreturn" | "sret" => {
                self.exec_sreturn(rest)?;
                Ok(Flow::Normal)
            }
            "display" | "di" | "dis" | "disp" | "displ" | "displa" => {
                let rendered = self.format_display(rest)?;
                if !quiet {
                    let line = render_smcl(&rendered);
                    println!("{line}");
                }
                Ok(Flow::Normal)
            }
            "exit" | "exi" | "ex" => {
                let (main, opts) = split_comma(rest);
                let clear = opts
                    .split_whitespace()
                    .any(|w| w.eq_ignore_ascii_case("clear"));
                let force_stata = opts
                    .split_whitespace()
                    .any(|w| w.eq_ignore_ascii_case("stata"));
                let expr = main.trim();
                // Per Stata [R] exit / [P] exit, `exit` without `, clear` only refuses
                // to discard unsaved changes when leaving Stata itself (interactive or `, STATA`);
                // inside a do-file or program without `, STATA`, bare `exit` terminates cleanly.
                if expr.is_empty()
                    && force_stata
                    && !clear
                    && self.dataset.is_some()
                    && self.data_changed
                {
                    return Err(rc_err(
                        4,
                        "no; dataset in memory has changed since last saved",
                    ));
                }
                if clear {
                    self.dataset = None;
                    self.data_changed = false;
                }
                let code = if expr.is_empty() {
                    0
                } else if let Ok(n) = expr.parse::<i32>() {
                    n
                } else {
                    let env = self.scalar_env();
                    match evaluate(expr, &env)? {
                        Cell::Number(n) => n as i32,
                        _ => 0,
                    }
                };
                Ok(Flow::Exit(code))
            }
            "sort" => {
                self.exec_sort(rest, false)?;
                Ok(Flow::Normal)
            }
            "gsort" => {
                self.exec_sort(rest, true)?;
                Ok(Flow::Normal)
            }
            "order" => {
                self.exec_order(rest)?;
                Ok(Flow::Normal)
            }
            "move" => {
                let parts = split_names(rest.trim());
                if parts.len() != 2 {
                    return Err("move requires exactly two variable names".to_string());
                }
                let place_after = self.dataset.as_ref().is_some_and(|ds| {
                    matches!(
                        (ds.column_index(&parts[0]), ds.column_index(&parts[1])),
                        (Ok(i1), Ok(i2)) if i1 < i2
                    )
                });
                let dir = if place_after { "after" } else { "before" };
                self.exec_order(&format!("{}, {dir}({})", parts[0], parts[1]))?;
                Ok(Flow::Normal)
            }
            "compress" => {
                let (main, options) = split_comma(rest);
                for opt in split_option_tokens(options) {
                    if opt.eq_ignore_ascii_case("nocoalesce")
                        || opt.eq_ignore_ascii_case("coalesce")
                    {
                        // accepted: Dodo stores fixed/long strings directly without strL pools
                    } else {
                        return Err(format!("compress option is not implemented: {opt}"));
                    }
                }
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let cols: Vec<usize> = if main.trim().is_empty() {
                    (0..dataset.variables.len()).collect()
                } else {
                    expand_varlist_columns(dataset, main.trim())?
                };
                let type_bytes = |t: VariableType| -> usize {
                    match t {
                        VariableType::Byte => 1,
                        VariableType::Int => 2,
                        VariableType::Long | VariableType::Float => 4,
                        VariableType::Double => 8,
                        VariableType::FixedString(w) => w as usize,
                        VariableType::LongString => 8,
                    }
                };
                let before_types: Vec<(String, VariableType)> = cols
                    .iter()
                    .map(|&c| (dataset.variables[c].name.clone(), dataset.variables[c].storage_type))
                    .collect();
                let n_rows = dataset.row_count();
                dataset.compress_columns(&cols);
                let mut bytes_saved: usize = 0;
                let mut any_changed = false;
                for (&c, (vname, old_t)) in cols.iter().zip(before_types.iter()) {
                    let new_t = dataset.variables[c].storage_type;
                    if new_t != *old_t {
                        any_changed = true;
                        let old_b = type_bytes(*old_t);
                        let new_b = type_bytes(new_t);
                        if old_b > new_b {
                            bytes_saved += (old_b - new_b) * n_rows;
                        }
                        if !quiet {
                            println!(
                                "  variable {vname} was {} now {}",
                                storage_type_label(*old_t),
                                storage_type_label(new_t)
                            );
                        }
                    }
                }
                if any_changed {
                    self.data_changed = true;
                }
                if !quiet {
                    println!(
                        "  ({} bytes saved)",
                        coef_table::fmt_int_commas(bytes_saved)
                    );
                }
                Ok(Flow::Normal)
            }
            "frlink" => {
                self.exec_frlink(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "frget" => {
                self.exec_frget(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fralias" => {
                self.exec_fralias(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "frunalias" => {
                self.exec_frunalias(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lookfor" | "lookfo" | "lookf" | "look" => {
                self.exec_lookfor(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sample" => {
                self.exec_sample(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "log" => {
                self.exec_log(rest)?;
                Ok(Flow::Normal)
            }
            "cmdlog" => {
                self.exec_cmdlog(rest)?;
                Ok(Flow::Normal)
            }
            "notes" | "note" | "notes:" | "note:" => {
                self.exec_notes(command, rest, quiet)?;
                Ok(Flow::Normal)
            }
            "histogram" | "hist" => {
                if let Err(err) = self.exec_histogram(rest, quiet) {
                    if self.options.allow_gui_noop {
                        self.register_noop_graph_name(rest);
                        if !quiet {
                            println!("[dodo] skipping GUI/graph command: {command}");
                        }
                    } else {
                        return Err(err);
                    }
                }
                Ok(Flow::Normal)
            }
            "scatter" | "sc" => {
                if let Err(err) = self.exec_twoway(&format!("scatter {rest}"), quiet) {
                    if self.options.allow_gui_noop {
                        self.register_noop_graph_name(rest);
                        if !quiet {
                            println!("[dodo] skipping GUI/graph command: {command}");
                        }
                    } else {
                        return Err(err);
                    }
                }
                Ok(Flow::Normal)
            }
            "line" => {
                if let Err(err) = self.exec_twoway(&format!("line {rest}"), quiet) {
                    if self.options.allow_gui_noop {
                        self.register_noop_graph_name(rest);
                        if !quiet {
                            println!("[dodo] skipping GUI/graph command: {command}");
                        }
                    } else {
                        return Err(err);
                    }
                }
                Ok(Flow::Normal)
            }
            "tsline" => {
                if let Err(err) = self.exec_tsline(rest, quiet) {
                    if self.options.allow_gui_noop {
                        self.register_noop_graph_name(rest);
                        if !quiet {
                            println!("[dodo] skipping GUI/graph command: {command}");
                        }
                    } else {
                        return Err(err);
                    }
                }
                Ok(Flow::Normal)
            }
            "twoway" | "tw" => {
                if let Err(err) = self.exec_twoway(rest, quiet) {
                    if self.options.allow_gui_noop {
                        self.register_noop_graph_name(rest);
                        if !quiet {
                            println!("[dodo] skipping GUI/graph command: {command}");
                        }
                    } else {
                        return Err(err);
                    }
                }
                Ok(Flow::Normal)
            }
            "graph" | "gr" => {
                self.exec_graph(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "help" => {
                let topic = rest.trim();
                if !quiet {
                    if topic.is_empty() {
                        println!("Usage: help <command>   (e.g. help xtreg, help teffects, help svy)");
                    } else {
                        println!("{}", crate::help::format_help(topic));
                    }
                }
                Ok(Flow::Normal)
            }
            "pkexamine" => {
                self.exec_pkexamine(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pkcollapse" => {
                self.exec_pkcollapse(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pkshape" => {
                self.exec_pkshape(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pkcross" => {
                self.exec_pkcross(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pkequiv" => {
                self.exec_pkequiv(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pksumm" => {
                self.exec_pksumm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "jackknife" | "jknife" | "jk" => {
                self.exec_jackknife(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "jackknife:" | "jknife:" | "jk:" => {
                self.exec_jackknife(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "permute" => {
                self.exec_permute(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "wildbootstrap" | "wildboot" => {
                self.exec_wildbootstrap(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rwgen" => {
                self.exec_rwgen(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nestreg" => {
                self.exec_nestreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nestreg:" => {
                self.exec_nestreg(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "stepwise" | "sw" => {
                self.exec_stepwise(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stepwise:" | "sw:" => {
                self.exec_stepwise(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "suest" => {
                self.exec_suest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "predictnl" => {
                self.exec_predictnl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pwcompare" => {
                self.exec_pwcompare(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pwmean" => {
                self.exec_pwmean(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lv" => {
                self.exec_lv(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stem" => {
                self.exec_stem(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ladder" => {
                self.exec_ladder(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "gladder" => {
                self.exec_gladder(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "qladder" => {
                self.exec_qladder(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pnorm" => {
                self.exec_pnorm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "qnorm" => {
                self.exec_qnorm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lnskew0" => {
                self.exec_lnskew0(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bcskew0" => {
                self.exec_bcskew0(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pcorr" => {
                self.exec_pcorr(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "median" => {
                self.exec_median(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "symmetry" => {
                self.exec_symmetry(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "symmi" => {
                self.exec_symmi(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "runtest" => {
                self.exec_runtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nptrend" => {
                self.exec_nptrend(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "kapwgt" => {
                self.exec_kapwgt(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "kap" | "kappa" => {
                self.exec_kap(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tetrachoric" => {
                self.exec_tetrachoric(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "orthog" => {
                self.exec_orthog(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "orthpoly" => {
                self.exec_orthpoly(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "compare" | "comp" => {
                self.exec_compare(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "makespline" => {
                self.exec_makespline(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mkspline" => {
                self.exec_mkspline(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "linktest" => {
                self.exec_linktest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lroc" => {
                self.exec_lroc(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lsens" => {
                self.exec_lsens(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "roctab" => {
                self.exec_roctab(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "roccomp" => {
                self.exec_roccomp(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rocgold" => {
                self.exec_rocgold(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "proportion" | "prop" => {
                self.exec_proportion(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ratio" => {
                self.exec_ratio(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "vwls" => {
                self.exec_vwls(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "iqreg" => {
                self.exec_iqreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tnbreg" => {
                self.exec_tnbreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tpoisson" => {
                self.exec_tpoisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "scobit" => {
                self.exec_scobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mprobit" => {
                self.exec_mprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "slogit" => {
                self.exec_slogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ziologit" => {
                self.exec_ziologit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "zioprobit" => {
                self.exec_zioprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rocfit" => {
                self.exec_rocfit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rocreg" => {
                self.exec_rocreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtgee" => {
                self.exec_xtgee_v2(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "reri" => {
                self.exec_reri(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nl" => {
                self.exec_nl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nlsur" => {
                self.exec_nlsur(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mlexp" => {
                self.exec_mlexp(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "npregress" => {
                self.exec_npregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "npgraph" => {
                self.exec_npgraph(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mfp" => {
                self.exec_mfp(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mfp:" => {
                self.exec_mfp(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "fracplot" => {
                self.exec_fracplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "fracpred" => {
                self.exec_fracpred(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "kdensity" => {
                self.exec_kdensity(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lowess" => {
                self.exec_lowess(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lpoly" => {
                self.exec_lpoly(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rvfplot" => {
                self.exec_rvfplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "avplot" => {
                self.exec_avplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "avplots" => {
                self.exec_avplots(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cprplot" => {
                self.exec_cprplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "acprplot" => {
                self.exec_acprplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rvpplot" => {
                self.exec_rvpplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "lvr2plot" => {
                self.exec_lvr2plot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cchart" => {
                self.exec_cchart(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pchart" => {
                self.exec_pchart(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rchart" => {
                self.exec_rchart(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xchart" => {
                self.exec_xchart(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "shewhart" => {
                self.exec_shewhart(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "serrbar" => {
                self.exec_serrbar(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "smooth" => {
                self.exec_smooth(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "spikeplot" => {
                self.exec_spikeplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sunflower" => {
                self.exec_sunflower(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "marginsplot" => {
                self.exec_marginsplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rocplot" | "rocregplot" => {
                self.exec_rocplot(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "browse" | "br" | "edit" | "ed" | "qqplot" | "varmanage" => {
                if self.options.allow_gui_noop {
                    if command == "qqplot" {
                        self.register_noop_graph_name(rest);
                    }
                    if !quiet {
                        println!("[dodo] skipping GUI/graph command: {command}");
                    }
                    Ok(Flow::Normal)
                } else {
                    Err(format!(
                        "GUI/graph command '{command}' is not supported in headless mode (pass --allow-gui-noop to skip)"
                    ))
                }
            }
            _ => {
                let (raw_eff_cmd, eff_cmd, eff_rest_owned);
                let eff_rest = if let Some(stripped) = command.strip_suffix(':') {
                    raw_eff_cmd = raw_command.strip_suffix(':').unwrap_or(stripped).to_string();
                    eff_cmd = stripped.to_string();
                    eff_rest_owned = format!(": {rest}");
                    eff_rest_owned.as_str()
                } else {
                    raw_eff_cmd = raw_command.to_string();
                    eff_cmd = command.to_string();
                    rest
                };
                if let Some(prog) = self
                    .lookup_user_program(&raw_eff_cmd)
                    .or_else(|| self.lookup_user_program(&eff_cmd))
                {
                    self.call_user_program(&prog, eff_rest, quiet)
                } else if (raw_eff_cmd != eff_cmd && self.try_load_ado(&raw_eff_cmd)?)
                    || self.try_load_ado(&eff_cmd)?
                {
                    let prog = self
                        .programs
                        .get(&raw_eff_cmd)
                        .or_else(|| self.programs.get(&eff_cmd))
                        .cloned()
                        .ok_or_else(|| {
                            format!("ado-file for '{eff_cmd}' did not define program '{eff_cmd}'")
                        })?;
                    self.call_user_program(&prog, eff_rest, quiet)
                } else if let Some(subsystem) = unimplemented_subsystem_hint(&eff_cmd) {
                    Err(rc_err(
                        199,
                        format!(
                            "{subsystem} is currently not implemented in Dodo (command: {eff_cmd})"
                        ),
                    ))
                } else {
                    Err(rc_err(199, format!("command {command} is unrecognized")))
                }
            }
        }
    }

    fn try_load_ado(&mut self, command: &str) -> Result<bool, String> {
        let filename = format!("{command}.ado");
        let mut found: Option<PathBuf> = None;
        for dir in &self.options.adopath {
            let candidate = dir.join(&filename);
            if candidate.is_file() {
                found = Some(candidate);
                break;
            }
            // Also check single-letter subdirectory convention (e.g. ado/e/esttab.ado) used by SSC.
            if let Some(first_ch) = command.chars().next() {
                let sub = dir.join(first_ch.to_string()).join(&filename);
                if sub.is_file() {
                    found = Some(sub);
                    break;
                }
            }
        }
        let Some(ado_path) = found else {
            return Ok(false);
        };
        let saved_loading_ado = self.loading_ado.replace(command.to_string());
        self.active_ado_ns.push(Some(command.to_string()));
        let run_res = self.run_nested(&ado_path, true, false, false);
        self.active_ado_ns.pop();
        self.loading_ado = saved_loading_ado;
        run_res?;
        if self.programs.contains_key(command) {
            self.ado_loaded_programs.insert(command.to_string());
            Ok(true)
        } else {
            Ok(false)
        }
    }

    pub(super) fn lookup_user_program(&self, name: &str) -> Option<UserProgram> {
        if let Some(Some(ns)) = self.active_ado_ns.last() {
            if let Some(prog) = self.ado_subroutines.get(ns).and_then(|m| m.get(name)) {
                return Some(prog.clone());
            }
        }
        if let Some(prog) = self.programs.get(name) {
            return Some(prog.clone());
        }
        let lower = name.to_ascii_lowercase();
        if lower != name {
            if let Some(Some(ns)) = self.active_ado_ns.last() {
                if let Some(prog) = self.ado_subroutines.get(ns).and_then(|m| m.get(&lower)) {
                    return Some(prog.clone());
                }
            }
            if let Some(prog) = self.programs.get(&lower) {
                return Some(prog.clone());
            }
        }
        None
    }

    fn run_nested(
        &mut self,
        path: &Path,
        quiet: bool,
        share_locals: bool,
        nostop: bool,
    ) -> Result<(), String> {
        if self.depth >= MAX_NESTING_DEPTH {
            return Err(format!(
                "do-file nesting limit ({MAX_NESTING_DEPTH}) exceeded while running {}",
                path.display()
            ));
        }
        self.depth += 1;
        let result = (|| {
            let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
            let text = String::from_utf8_lossy(&bytes);
            let lines = prepare_lines(&text);
            let mut index = 0usize;
            let statements = parse_statements(&lines, &mut index, false, 0)?;
            let saved_locals = if share_locals {
                None
            } else {
                Some(std::mem::take(&mut self.locals))
            };
            let saved_quiet = self.options.quiet;
            self.options.quiet = quiet || self.options.quiet;
            let outcome = if nostop {
                let mut flow = Flow::Normal;
                for stmt in &statements {
                    match self.exec_block(std::slice::from_ref(stmt)) {
                        Ok(Flow::Normal) => {}
                        Ok(other) => {
                            flow = other;
                            break;
                        }
                        Err(err) => {
                            let rc = error_to_rc(&err);
                            let msg = crate::errors::strip_rc(&err);
                            if !self.options.quiet {
                                println!("{msg}");
                                println!("r({rc});");
                            }
                            self.last_rc = rc;
                        }
                    }
                }
                Ok(flow)
            } else {
                self.exec_block(&statements)
            };
            self.options.quiet = saved_quiet;
            if let Some(prev) = saved_locals {
                self.locals = prev;
            }
            match outcome? {
                Flow::Normal | Flow::Exit(0) => Ok(()),
                Flow::Exit(code) => Err(rc_err(code, format!("do-file {} exited with status {code}", path.display()))),
                Flow::Break => Err("break is only allowed inside a loop".to_string()),
                Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
            }
        })();
        self.depth -= 1;
        result
    }

    fn clear_xt_est_state(&mut self) {
        self.last_quadchk = None;
        self.last_xt_nonlinear = None;
        self.last_xtmlogit = None;
        self.last_xt_count_cens = None;
        self.last_xtstreg = None;
        self.last_st_model = None;
        self.last_xtheckman = None;
        self.last_dpd = None;
        self.last_xtvar = None;
        self.last_xt_absorb = None;
    }

    fn snapshot_xt_est_state(&self) -> XtEstState {
        XtEstState {
            last_quadchk: self.last_quadchk.clone(),
            last_xt_nonlinear: self.last_xt_nonlinear.clone(),
            last_xtmlogit: self.last_xtmlogit.clone(),
            last_xt_count_cens: self.last_xt_count_cens.clone(),
            last_xtstreg: self.last_xtstreg.clone(),
            last_st_model: self.last_st_model.clone(),
            last_xtheckman: self.last_xtheckman.clone(),
            last_dpd: self.last_dpd.clone(),
            last_xtvar: self.last_xtvar.clone(),
            last_xt_absorb: self.last_xt_absorb.clone(),
        }
    }

    fn restore_xt_est_state(&mut self, st: XtEstState) {
        self.last_quadchk = st.last_quadchk;
        self.last_xt_nonlinear = st.last_xt_nonlinear;
        self.last_xtmlogit = st.last_xtmlogit;
        self.last_xt_count_cens = st.last_xt_count_cens;
        self.last_xtstreg = st.last_xtstreg;
        self.last_st_model = st.last_st_model;
        self.last_xtheckman = st.last_xtheckman;
        self.last_dpd = st.last_dpd;
        self.last_xtvar = st.last_xtvar;
        self.last_xt_absorb = st.last_xt_absorb;
    }

    pub(super) fn store_fitted_regression(&mut self, fitted: FittedRegression) {
        self.e_matrices.clear();
        self.e_sample = None;
        self.r_results
            .insert("level".to_string(), Cell::Number(self.level));
        self.last_regression = Some(fitted);
        self.last_me = None;
        self.last_lasso = None;
        self.last_test_rq = None;
        self.clear_xt_est_state();
    }

    fn scalar_env(&self) -> EvalEnv<'_> {
        let mut env = EvalEnv::scalar(&self.options.username, &self.cwd);
        env.dataset = self.dataset.as_ref();
        env.adopath = &self.options.adopath;
        let mut env = env
            .with_r_results(&self.r_results)
            .with_e_results(
                &self.e_results,
                self.e_sample
                    .as_deref()
                    .or_else(|| self.last_regression.as_ref().map(|r| r.sample_mask.as_slice())),
            )
            .with_s_results(&self.s_results)
            .with_scalars(&self.scalars)
            .with_est_coefs(self.b_coefs.as_ref(), self.se_coefs.as_ref())
            .with_rng(&self.rng_state)
            .with_rc(self.last_rc)
            .with_versions(self.options.stata_version.as_f64(), self.active_version);
        env.caller_version = self.caller_version;
        env.rng_kind = &self.rng_kind;
        env.rngstream = self.rngstream;
        env.rngseed_mt64s = &self.rngseed_mt64s;
        env.frames = Some(&self.frames);
        env.staged_return = self.staged_return.as_ref();
        env.staged_ereturn = self.staged_ereturn.as_ref();
        env.staged_sreturn = self.staged_sreturn.as_ref();
        env.matrices = Some(&self.matrices);
        env.r_matrices = Some(&self.r_matrices);
        env.e_matrices = Some(&self.e_matrices);
        env.last_regression = self.last_regression.as_ref();
        env.panel_var = self.panel_var.as_deref();
        env.time_var = self.time_var.as_deref();
        env.replay = self
            .locals
            .get("0")
            .map(|a| a.trim().is_empty() || a.trim_start().starts_with(','))
            .unwrap_or(true);
        env.in_by = self.active_by_rows.is_some() || self.active_groups.is_some();
        env.current_frame = self.current_frame.as_str();
        env.noisily = !self.options.quiet;
        env.data_changed = self.data_changed;
        env.filename = self.globals.get("S_FN").map(String::as_str).unwrap_or("");
        env.level = self.default_level;
        env.clevel = self.default_clevel;
        env.collect_settings = Some(&self.collect_settings);
        env.linesize = self.linesize;
        env.tracedepth = self.tracedepth;
        env.logtype = self.default_logtype.as_str();
        env.logmsg = self.logmsg;
        env.sandbox = self.options.sandbox;
        env.workdir = &self.options.workdir;
        env.allow_file_io = true;
        env
    }

    fn exec_version(&mut self, rest: &str, quiet: bool) -> Result<Flow, String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            if !quiet {
                println!("version {}", format_stata_number(self.active_version));
            }
            return Ok(Flow::Normal);
        }

        if let Some(colon_pos) = trimmed.find(':') {
            let ver_part = trimmed[..colon_pos].trim();
            let cmd_part = trimmed[colon_pos + 1..].trim();
            let version_num = self.parse_requested_version(ver_part)?;
            let previous = self.active_version;
            self.active_version = version_num;
            let result = self.exec_command_line(cmd_part, quiet);
            self.active_version = previous;
            return result;
        }

        let version_num = self.parse_requested_version(trimmed)?;
        self.active_version = version_num;
        Ok(Flow::Normal)
    }

    fn parse_requested_version(&self, raw: &str) -> Result<f64, String> {
        let (main, _) = split_comma(raw);
        let token = main.trim();
        let requested = token
            .parse::<f64>()
            .map_err(|_| format!("invalid version number '{token}'"))?;
        let runtime_version = self.options.stata_version.as_f64();
        if !requested.is_finite() || requested <= 0.0 {
            return Err(format!("invalid version number '{token}'"));
        }
        if requested >= runtime_version + 1.0 {
            return Err(format!(
                "version {} not supported; running Stata {}",
                format_stata_number(requested),
                format_stata_number(runtime_version)
            ));
        }
        Ok(requested)
    }

    fn row_env<'a>(&'a self, dataset: &'a Dataset, row: usize) -> EvalEnv<'a> {
        let env = if let Some(groups) = &self.active_groups {
            let group_id = groups.group_of_row.get(row).copied().unwrap_or(0);
            let rows = groups.groups.get(group_id).map(Vec::as_slice);
            let position = groups.position.get(row).copied();
            let size = rows.map(|values| values.len());
            EvalEnv::row_grouped(
                dataset,
                row,
                &self.options.username,
                &self.cwd,
                rows,
                position,
                size,
            )
        } else {
            EvalEnv::row(dataset, row, &self.options.username, &self.cwd)
        };
        let mut env = env
            .with_r_results(&self.r_results)
            .with_e_results(
                &self.e_results,
                self.e_sample
                    .as_deref()
                    .or_else(|| self.last_regression.as_ref().map(|r| r.sample_mask.as_slice())),
            )
            .with_s_results(&self.s_results)
            .with_scalars(&self.scalars)
            .with_est_coefs(self.b_coefs.as_ref(), self.se_coefs.as_ref())
            .with_rng(&self.rng_state)
            .with_rc(self.last_rc)
            .with_versions(self.options.stata_version.as_f64(), self.active_version);
        env.caller_version = self.caller_version;
        env.rng_kind = &self.rng_kind;
        env.rngstream = self.rngstream;
        env.rngseed_mt64s = &self.rngseed_mt64s;
        env.frames = Some(&self.frames);
        env.staged_return = self.staged_return.as_ref();
        env.staged_ereturn = self.staged_ereturn.as_ref();
        env.staged_sreturn = self.staged_sreturn.as_ref();
        env.matrices = Some(&self.matrices);
        env.r_matrices = Some(&self.r_matrices);
        env.e_matrices = Some(&self.e_matrices);
        env.last_regression = self.last_regression.as_ref();
        env.panel_var = self.panel_var.as_deref();
        env.time_var = self.time_var.as_deref();
        env.replay = self
            .locals
            .get("0")
            .map(|a| a.trim().is_empty() || a.trim_start().starts_with(','))
            .unwrap_or(true);
        env.in_by = self.active_by_rows.is_some() || self.active_groups.is_some();
        env.current_frame = self.current_frame.as_str();
        env.noisily = !self.options.quiet;
        env.data_changed = self.data_changed;
        env.filename = self.globals.get("S_FN").map(String::as_str).unwrap_or("");
        env.level = self.default_level;
        env.clevel = self.default_clevel;
        env.collect_settings = Some(&self.collect_settings);
        env.linesize = self.linesize;
        env.tracedepth = self.tracedepth;
        env.logtype = self.default_logtype.as_str();
        env.logmsg = self.logmsg;
        env.sandbox = self.options.sandbox;
        env.workdir = &self.options.workdir;
        env.allow_file_io = true;
        env
    }

    pub(super) fn selected_mask(&self, dataset: &Dataset, qualifiers: &Qualifiers) -> Result<Vec<bool>, String> {
        let row_count = dataset.row_count();
        let mut mask = vec![true; row_count];
        if let Some(condition) = &qualifiers.condition {
            for (row, selected) in mask.iter_mut().enumerate() {
                let env = self.row_env(dataset, row);
                *selected = evaluate(condition, &env)?.truthy();
            }
        }
        if let Some(range) = &qualifiers.in_range {
            let (start, end) = parse_in_range(range, row_count)?;
            for (row, selected) in mask.iter_mut().enumerate() {
                if row < start || row > end {
                    *selected = false;
                }
            }
        }
        if let Some(by_rows) = &self.active_by_rows {
            for (row, selected) in mask.iter_mut().enumerate() {
                if !by_rows.get(row).copied().unwrap_or(false) {
                    *selected = false;
                }
            }
        }
        Ok(mask)
    }

    fn exec_which(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let raw_cmd = strip_quotes(main.trim()).to_ascii_lowercase();
        if raw_cmd.is_empty() {
            return Err("which requires a command name".to_string());
        }
        let stem = raw_cmd.strip_suffix(".ado").unwrap_or(&raw_cmd);
        let has_ext = raw_cmd.contains('.');
        if !has_ext && is_builtin_command(stem) {
            if !quiet {
                println!("built-in command:  {stem}");
            }
            return Ok(());
        }
        if !has_ext && self.programs.contains_key(stem) {
            if !quiet {
                println!("program in memory: {stem}");
            }
            return Ok(());
        }
        let filename = if has_ext {
            raw_cmd.clone()
        } else {
            format!("{raw_cmd}.ado")
        };
        for dir in &self.options.adopath {
            let direct = dir.join(&filename);
            let found = if direct.is_file() {
                Some(direct)
            } else if let Some(first_ch) = stem.chars().next() {
                let sub = dir.join(first_ch.to_string()).join(&filename);
                sub.is_file().then_some(sub)
            } else {
                None
            };
            if let Some(path) = found {
                if !quiet {
                    println!("{}", path.display());
                    if let Ok(content) = fs::read_to_string(&path) {
                        for line in content.lines() {
                            if line.starts_with("*!") {
                                println!("{line}");
                            }
                        }
                    }
                }
                return Ok(());
            }
        }
        if !quiet {
            println!("command {raw_cmd} not found as either built-in or ado-file");
        }
        Err(rc_err(
            111,
            format!("command {raw_cmd} not found as either built-in or ado-file"),
        ))
    }

    fn exec_adopath(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            if !quiet {
                for (i, dir) in self.options.adopath.iter().enumerate() {
                    println!("  [{}] {}", i + 1, dir.display());
                }
            }
            return Ok(());
        }
        let (op, dir_raw) = split_word(trimmed);
        let dir_str = strip_quotes(dir_raw.trim());
        match op {
            "+" => {
                if !dir_str.is_empty() {
                    let path = self.resolve_path(dir_str)?;
                    if !self.options.adopath.contains(&path) {
                        self.options.adopath.push(path);
                    }
                }
                Ok(())
            }
            "++" => {
                if !dir_str.is_empty() {
                    let path = self.resolve_path(dir_str)?;
                    self.options.adopath.retain(|p| p != &path);
                    self.options.adopath.insert(0, path);
                }
                Ok(())
            }
            "-" => {
                if let Ok(idx) = dir_str.parse::<usize>() {
                    if idx >= 1 && idx <= self.options.adopath.len() {
                        self.options.adopath.remove(idx - 1);
                    }
                } else if !dir_str.is_empty() {
                    if let Ok(path) = self.resolve_path(dir_str) {
                        self.options.adopath.retain(|p| p != &path);
                    }
                }
                Ok(())
            }
            _ => Ok(()),
        }
    }

    fn exec_review(&self, args: &str, quiet: bool) -> Result<(), String> {
        if quiet {
            return Ok(());
        }
        let toks: Vec<&str> = args.split_whitespace().collect();
        let total = self.command_history.len();
        let (start_num, count) = match toks.len() {
            0 => (total, total),
            1 => (toks[0].parse::<usize>().unwrap_or(total), 10),
            _ => (
                toks[0].parse::<usize>().unwrap_or(total),
                toks[1].parse::<usize>().unwrap_or(10),
            ),
        };
        let start_idx = total.saturating_sub(start_num);
        let stop_idx = (start_idx + count).min(total);
        for i in start_idx..stop_idx {
            let num = total - i;
            println!("{num:>5}  {}", self.command_history[i]);
        }
        Ok(())
    }

    fn exec_query(&mut self, rest: &str, quiet: bool) {
        let topic = rest.trim().trim_start_matches(',').trim().to_ascii_lowercase();
        if topic.starts_with("born") {
            // 19 Nov 2025, as days since 1 Jan 1960. Store it even when output is suppressed.
            self.globals.insert("S_1".to_string(), "24064".to_string());
            if quiet {
                return;
            }
            println!("19 Nov 2025 (Dodo runtime)");
            return;
        }
        if quiet {
            return;
        }
        let show_all = topic.is_empty();
        if show_all || topic.starts_with("mem") {
            println!("Memory settings");
            println!("    set maxvar          5000");
            println!("    set niceness        5");
            println!("    set min_memory      0");
            println!("    set max_memory      .");
            println!("    set segmentsize     32m");
            println!();
        }
        if show_all || topic.starts_with("out") {
            let more_s = if self.more_on { "on" } else { "off" };
            println!("Output settings");
            println!("    set more            {more_s}");
            println!("    set rmsg            off");
            println!("    set dp              period");
            println!("    set linesize        {}", self.linesize);
            println!("    set pagesize        {}", self.pagesize);
            println!("    set logtype         {}", self.default_logtype.as_str());
            println!("    set logmsg          {}", if self.logmsg { "on" } else { "off" });
            println!("    set level           {}", coef_table::fmt_level(self.default_level));
            if let Some(cf) = coef_table::get_cformat() {
                println!("    set cformat         {cf}");
            } else {
                println!("    set cformat         %9.0g");
            }
            println!();
        }
        if show_all || topic.starts_with("rng") {
            println!("RNG settings");
            println!("    set rng             {}", self.rng_kind);
            println!("    set rngstream       {}", self.rngstream);
            println!();
        }
        if show_all || topic.starts_with("net") {
            let proxy_s = if self.httpproxy { "on" } else { "off" };
            println!("Network settings");
            println!("    set httpproxy       {proxy_s}");
            println!("    set httpproxyhost   {}", self.httpproxyhost);
            println!("    set httpproxyport   {}", self.httpproxyport);
            println!();
        }
        if show_all || topic.starts_with("oth") {
            let ec_s = if coef_table::get_emptycells_drop() { "drop" } else { "keep" };
            let sec_s = if coef_table::get_show_emptycells() { "on" } else { "off" };
            let so_s = if coef_table::get_show_omitted() { "on" } else { "off" };
            let sb_s = match coef_table::get_show_baselevels() {
                2 => "all",
                1 => "on",
                _ => "off",
            };
            let fvl_s = if coef_table::get_fvlabel() { "on" } else { "off" };
            let fvw = coef_table::get_fvwrap();
            let fvwo_s = coef_table::get_fvwrapon();
            println!("Other settings");
            println!("    set emptycells      {ec_s}");
            println!("    set showemptycells  {sec_s}");
            println!("    set showomitted     {so_s}");
            println!("    set showbaselevels  {sb_s}");
            println!("    set fvlabel         {fvl_s}");
            println!("    set fvwrap          {fvw}");
            println!("    set fvwrapon        {fvwo_s}");
            println!("    set varabbrev       {}", if crate::dataset::varabbrev_enabled() { "on" } else { "off" });
            let proxy_s = if self.httpproxy { "on" } else { "off" };
            println!("    set httpproxy       {proxy_s}");
            if !self.httpproxyhost.is_empty() {
                println!("    set httpproxyhost   {}", self.httpproxyhost);
            }
            println!("    set httpproxyport   {}", self.httpproxyport);
        }
    }

    fn exec_set_defaults(&mut self, rest: &str, quiet: bool) {
        let topic = rest.trim().to_ascii_lowercase();
        match topic.as_str() {
            "trace" => {
                self.tracedepth = 32000;
                if !quiet {
                    println!("-> set trace off");
                    println!("-> set tracedepth 32000");
                    println!("-> set traceexpand on");
                    println!("-> set tracesep on");
                    println!("-> set traceindent on");
                    println!("-> set tracenumber off");
                    println!("-> set tracehilite");
                }
            }
            _ => {
                self.more_on = false;
                self.pagesize = 24;
                self.linesize = 80;
                self.default_level = 95.0;
                self.default_logtype = LogFormat::Smcl;
                self.logmsg = true;
                coef_table::reset_display_settings();
                if !quiet {
                    println!("-> set more off");
                    println!("-> set linesize 80");
                    println!("-> set pagesize 24");
                    println!("-> set level 95");
                }
            }
        }
        if !quiet {
            println!("(preferences reset)");
        }
    }

    fn exec_update(&mut self, _rest: &str, quiet: bool) {
        let dir_exe = std::env::current_exe()
            .ok()
            .and_then(|p| p.parent().map(|d| d.display().to_string()))
            .unwrap_or_else(|| "/usr/local/bin".to_string());
        self.r_results.clear();
        self.r_results.insert("name_exe".to_string(), Cell::String("dodo".to_string()));
        self.r_results.insert("inst_exe".to_string(), Cell::Number(20251119.0));
        self.r_results.insert("inst_ado".to_string(), Cell::Number(20251119.0));
        self.r_results.insert("dir_exe".to_string(), Cell::String(dir_exe.clone()));
        self.r_results.insert("avbl_exe".to_string(), Cell::Missing);
        if !quiet {
            println!("Update status");
            println!("    Last check for updates:  19 Nov 2025");
            println!("    New update available:    none");
            println!();
            println!("Current update level");
            println!("    Stata executable         19 Nov 2025 ({dir_exe})");
            println!("    Ado-file updates         19 Nov 2025");
        }
    }

    fn exec_view(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (file_part, _opts) = split_comma(rest.trim());
        let raw = strip_quotes(file_part.trim());
        if raw.is_empty() {
            return Err("view requires a filename".to_string());
        }
        let path = self.resolve_path(raw)?;
        let content = fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        if !quiet {
            for line in content.lines() {
                println!("{}", render_smcl(line));
            }
        }
        Ok(())
    }

    fn default_translator_settings() -> std::collections::BTreeMap<String, std::collections::BTreeMap<String, String>> {
        use std::collections::BTreeMap;
        let mut all = BTreeMap::new();
        let names = [
            "smcl2ps", "log2ps", "txt2ps", "Viewer2ps", "Results2ps",
            "smcl2prn", "log2prn", "txt2prn", "Results2prn", "Viewer2prn",
            "smcl2txt", "smcl2log", "Results2txt", "Viewer2txt",
            "smcl2pdf", "log2pdf", "txt2pdf", "Results2pdf", "Viewer2pdf",
        ];
        for name in names {
            let mut opts = BTreeMap::new();
            if name.ends_with("2ps") || name.ends_with("2prn") || name.ends_with("2pdf") {
                opts.insert("header".to_string(), "on".to_string());
                opts.insert("headertext".to_string(), String::new());
                opts.insert("logo".to_string(), "on".to_string());
                opts.insert("user".to_string(), String::new());
                opts.insert("projecttext".to_string(), String::new());
                opts.insert("cmdnumber".to_string(), "on".to_string());
                opts.insert("fontsize".to_string(), "9".to_string());
                opts.insert("pagesize".to_string(), "letter".to_string());
                opts.insert("pagewidth".to_string(), "8.50".to_string());
                opts.insert("pageheight".to_string(), "11.00".to_string());
                opts.insert("lmargin".to_string(), "1.00".to_string());
                opts.insert("rmargin".to_string(), "1.00".to_string());
                opts.insert("tmargin".to_string(), "1.00".to_string());
                opts.insert("bmargin".to_string(), "1.00".to_string());
                opts.insert("scheme".to_string(), "monochrome".to_string());
                if name.ends_with("2ps") {
                    // Documented smcl2ps/log2ps/txt2ps defaults (Stata 19 [R] translate, p. 10)
                    opts.insert("cust1_result_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust1_standard_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust1_error_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust1_input_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust1_link_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust1_hilite_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust2_result_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust2_standard_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust2_error_color".to_string(), "255    0   0".to_string());
                    opts.insert("cust2_input_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust2_link_color".to_string(), "0   0 255".to_string());
                    opts.insert("cust2_hilite_color".to_string(), "0   0   0".to_string());
                    opts.insert("cust1_result_bold".to_string(), "on".to_string());
                    opts.insert("cust1_standard_bold".to_string(), "off".to_string());
                    opts.insert("cust1_error_bold".to_string(), "on".to_string());
                    opts.insert("cust1_input_bold".to_string(), "off".to_string());
                    opts.insert("cust1_link_bold".to_string(), "off".to_string());
                    opts.insert("cust1_hilite_bold".to_string(), "on".to_string());
                    opts.insert("cust2_result_bold".to_string(), "on".to_string());
                    opts.insert("cust2_standard_bold".to_string(), "off".to_string());
                    opts.insert("cust2_error_bold".to_string(), "on".to_string());
                    opts.insert("cust2_input_bold".to_string(), "off".to_string());
                    opts.insert("cust2_link_bold".to_string(), "off".to_string());
                    opts.insert("cust2_hilite_bold".to_string(), "on".to_string());
                    opts.insert("cust1_link_underline".to_string(), "on".to_string());
                    opts.insert("cust1_hilite_underline".to_string(), "off".to_string());
                    opts.insert("cust2_link_underline".to_string(), "on".to_string());
                    opts.insert("cust2_hilite_underline".to_string(), "off".to_string());
                }
            }
            all.insert(name.to_string(), opts);
        }
        all
    }

    fn canonical_translator_name(&self, name: &str) -> Option<String> {
        self.translator_settings
            .keys()
            .find(|k| k.eq_ignore_ascii_case(name))
            .cloned()
    }

    fn resolve_transmap_ext(&self, ext: &str) -> String {
        let low = ext.trim().trim_start_matches('.').to_ascii_lowercase();
        let dot = format!(".{low}");
        if let Some(mapped) = self.transmap.get(&dot) {
            mapped.trim_start_matches('.').to_string()
        } else {
            low
        }
    }

    fn exec_transmap(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "define" | "def" => {
                let toks = split_names(after);
                if toks.is_empty() {
                    return Err(crate::errors::rc_err(198, "transmap define requires an extension"));
                }
                let src_raw = toks[0].trim().to_ascii_lowercase();
                let src = if src_raw.starts_with('.') { src_raw } else { format!(".{src_raw}") };
                if toks.len() == 1 {
                    self.transmap.remove(&src);
                } else {
                    let dst_raw = toks[1].trim().to_ascii_lowercase();
                    let dst = if dst_raw.starts_with('.') { dst_raw } else { format!(".{dst_raw}") };
                    self.transmap.insert(src, dst);
                }
                Ok(())
            }
            "query" | "q" | "" => {
                let ext = after.trim();
                self.r_results.clear();
                if !ext.is_empty() {
                    let mapped = self.resolve_transmap_ext(ext);
                    let dot_ext = if ext.starts_with('.') { ext.to_ascii_lowercase() } else { format!(".{}", ext.to_ascii_lowercase()) };
                    if !quiet {
                        println!("{dot_ext:<12} .{mapped}");
                    }
                    self.r_results.insert("suffix".to_string(), Cell::String(mapped));
                } else if !quiet {
                    if self.transmap.is_empty() {
                        println!("(no extension mappings defined)");
                    } else {
                        for (k, v) in &self.transmap {
                            println!("{k:<12} {v}");
                        }
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("transmap", other)),
        }
    }

    fn exec_translator(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "query" | "q" | "" => {
                let name = after.trim();
                self.r_results.clear();
                if name.is_empty() {
                    if !quiet {
                        for tname in self.translator_settings.keys() {
                            println!("{tname}");
                        }
                    }
                    return Ok(());
                }
                let canon = self
                    .canonical_translator_name(name)
                    .ok_or_else(|| crate::errors::rc_err(111, format!("translator {name} not found")))?;
                if let Some(opts) = self.translator_settings.get(&canon) {
                    for (k, v) in opts {
                        self.r_results.insert(k.clone(), Cell::String(v.clone()));
                        if !quiet {
                            println!("{k:>20}   {v}");
                        }
                    }
                }
                Ok(())
            }
            "set" => {
                let (tname, rest2) = split_word(after.trim());
                let (opt, val) = split_word(rest2.trim());
                if tname.is_empty() || opt.is_empty() {
                    return Err(crate::errors::rc_err(198, "translator set requires translator name, option, and value"));
                }
                let canon = self
                    .canonical_translator_name(tname)
                    .ok_or_else(|| crate::errors::rc_err(111, format!("translator {tname} not found")))?;
                let opt_low = opt.to_ascii_lowercase();
                let val_clean = strip_quotes(val.trim()).to_string();
                let val_fmt = if matches!(opt_low.as_str(), "lmargin" | "rmargin" | "tmargin" | "bmargin" | "pagewidth" | "pageheight") {
                    val_clean.parse::<f64>().map(|x| format!("{x:.2}")).unwrap_or(val_clean)
                } else {
                    val_clean
                };
                if let Some(opts) = self.translator_settings.get_mut(&canon) {
                    opts.insert(opt_low.clone(), val_fmt.clone());
                }
                if !quiet {
                    println!("{opt_low:>20}   {val_fmt}");
                }
                Ok(())
            }
            "reset" => {
                let name = after.trim();
                let canon = self
                    .canonical_translator_name(name)
                    .ok_or_else(|| crate::errors::rc_err(111, format!("translator {name} not found")))?;
                let defaults = Self::default_translator_settings();
                if let Some(def_opts) = defaults.get(&canon) {
                    self.translator_settings.insert(canon, def_opts.clone());
                }
                Ok(())
            }
            other => Err(subcommand_err("translator", other)),
        }
    }

    fn exec_printer(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "define" | "def" => {
                let (pname, rest2) = split_word(after.trim());
                if pname.is_empty() {
                    return Err(crate::errors::rc_err(198, "printer define requires a printer name"));
                }
                let key = pname.to_ascii_lowercase();
                if rest2.trim().is_empty() {
                    self.printers.remove(&key);
                } else {
                    let (suffix, cmd) = split_word(rest2.trim());
                    let suf = suffix.to_ascii_lowercase();
                    if suf != "ps" && suf != "txt" {
                        return Err(crate::errors::rc_err(198, format!("printer format must be ps or txt, got '{suffix}'")));
                    }
                    let cmd_clean = strip_quotes(cmd.trim()).to_string();
                    self.printers.insert(key, (suf, cmd_clean));
                }
                Ok(())
            }
            "query" | "q" | "" => {
                let name = after.trim().to_ascii_lowercase();
                self.r_results.clear();
                if !name.is_empty() {
                    let Some((suf, cmd)) = self.printers.get(&name) else {
                        return Err(crate::errors::rc_err(111, format!("printer {name} not found")));
                    };
                    if !quiet {
                        println!("{name}   {suf}   \"{cmd}\"");
                    }
                    self.r_results.insert("suffix".to_string(), Cell::String(suf.clone()));
                    self.r_results.insert("command".to_string(), Cell::String(cmd.clone()));
                } else if !quiet {
                    for (pname, (suf, cmd)) in &self.printers {
                        println!("{pname}   {suf}   \"{cmd}\"");
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("printer", other)),
        }
    }

    fn exec_translate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let parts = split_names(main);
        if parts.len() < 2 {
            return Err("translate requires source and destination filenames".to_string());
        }
        let src_raw = strip_quotes(&parts[0]);
        let dst_raw = strip_quotes(&parts[1]);
        let mut replace = false;
        let mut forced_translator: Option<String> = None;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["translator", "translate"]) {
                forced_translator = Some(inner.trim().to_string());
            }
        }
        let src_ext = if let Some(rest) = src_raw.strip_prefix('@') {
            rest.to_string()
        } else {
            let raw_ext = std::path::Path::new(src_raw)
                .extension()
                .and_then(|s| s.to_str())
                .unwrap_or("");
            self.resolve_transmap_ext(raw_ext)
        };
        let dst_ext = std::path::Path::new(dst_raw)
            .extension()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        let tname = forced_translator.unwrap_or_else(|| format!("{src_ext}2{dst_ext}"));
        let canon_tname = self
            .canonical_translator_name(&tname)
            .ok_or_else(|| crate::errors::rc_err(111, format!("translator {tname} not found")))?;
        let dst = self.resolve_path(dst_raw)?;
        if dst.exists() && !replace {
            return Err(format!("file {} already exists", dst.display()));
        }
        let content = if src_raw.eq_ignore_ascii_case("@results") {
            self.output.borrow().results_text()
        } else if src_raw.starts_with('@') {
            String::new()
        } else {
            let src = self.resolve_path(src_raw)?;
            fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?
        };
        let canon_low = canon_tname.to_ascii_lowercase();
        let is_smcl = canon_low.starts_with("smcl");
        let out_lines: Vec<String> = content
            .lines()
            .map(|line| if is_smcl { render_smcl(line) } else { line.to_string() })
            .collect();
        let settings = self.translator_settings.get(&canon_tname);
        if canon_low.ends_with("2ps") {
            let ps = render_simple_ps(&out_lines, settings);
            fs::write(&dst, ps).map_err(|e| format!("{}: {e}", dst.display()))?;
        } else if canon_low.ends_with("2pdf") {
            let pdf = render_simple_pdf(&out_lines, settings);
            fs::write(&dst, pdf).map_err(|e| format!("{}: {e}", dst.display()))?;
        } else {
            fs::write(&dst, format!("{}\n", out_lines.join("\n")))
                .map_err(|e| format!("{}: {e}", dst.display()))?;
        }
        if !quiet {
            println!("(file {} written)", dst.display());
        }
        Ok(())
    }

    fn exec_print(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (file_part, opts) = split_comma(rest.trim());
        let raw = strip_quotes(file_part.trim());
        if raw.is_empty() {
            return Err("print requires a filename".to_string());
        }
        let mut like_ext: Option<String> = None;
        for tok in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&tok, &["like"]) {
                like_ext = Some(inner.trim().trim_start_matches('.').to_ascii_lowercase());
            }
        }
        let eff_ext = if raw.starts_with('@') {
            None
        } else {
            let ext = if let Some(lk) = like_ext {
                lk
            } else {
                let raw_ext = std::path::Path::new(raw)
                    .extension()
                    .and_then(|s| s.to_str())
                    .unwrap_or("");
                self.resolve_transmap_ext(raw_ext)
            };
            let tname = format!("{ext}2prn");
            if self.canonical_translator_name(&tname).is_none() {
                return Err(crate::errors::rc_err(111, format!("translator {tname} not found")));
            }
            Some(ext)
        };
        let content = if raw.eq_ignore_ascii_case("@results") {
            self.output.borrow().results_text()
        } else if raw.starts_with('@') {
            String::new()
        } else {
            let path = self.resolve_path(raw)?;
            fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?
        };
        if !quiet {
            // Per [R] translate p. 3, like(txt) (and plain .txt/.log files) print raw lines
            // without rendering SMCL directives.
            let as_plain = matches!(eff_ext.as_deref(), Some("txt" | "log"));
            for line in content.lines() {
                if as_plain {
                    println!("{line}");
                } else {
                    println!("{}", render_smcl(line));
                }
            }
        }
        Ok(())
    }

    fn exec_set(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            self.exec_query("", self.options.quiet);
            return Ok(());
        }
        fn validate_permanently_opt(opts: &str) -> Result<(), String> {
            for tok in split_option_tokens(opts) {
                let low = tok.to_ascii_lowercase();
                if !(low.len() >= 4 && "permanently".starts_with(&low)) {
                    return Err(rc_err(198, format!("option {tok} not allowed")));
                }
            }
            Ok(())
        }
        let (setting, value) = split_word(trimmed);
        let setting = setting.to_ascii_lowercase();
        let value = strip_quotes(value.trim());
        match setting.as_str() {
            "matadebug" | "matalnum" | "mataoptimize" | "matafavor" | "matastrict"
            | "mataaccel" | "matacache" | "matalibs" | "matamofirst" => Ok(()),
            "dp" => {
                let (mode, _) = split_comma(value);
                let mode = mode.trim().to_ascii_lowercase();
                if matches!(mode.as_str(), "period" | "comma") {
                    Ok(())
                } else {
                    Err(crate::errors::rc_err(198, format!("invalid set dp value '{value}'")))
                }
            }
            "seed" | "seed_mt64" => {
                let seed: u64 = value
                    .parse::<u64>()
                    .map_err(|_| format!("invalid set seed value '{value}'"))?;
                self.rng_stream_base_seed = seed;
                self.rng_streams.clear();
                if self.rng_kind == "mt64s" {
                    self.rngseed_mt64s = format!("{seed}");
                    let mixed = if self.rngstream <= 1 {
                        seed
                    } else {
                        seed.wrapping_add((self.rngstream as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    };
                    self.rng_state.borrow_mut().reseed(mixed);
                } else {
                    self.rng_state.borrow_mut().reseed(seed);
                }
                Ok(())
            }
            "rngstate" | "rngstate_mt64" | "rngstate_mt64s" => {
                self.rng_state
                    .borrow_mut()
                    .set_from_str(value)
                    .map_err(|e| crate::errors::rc_err(198, e))?;
                Ok(())
            }
            "rng" => {
                let low = value.trim().to_ascii_lowercase();
                if low.is_empty() {
                    return Err(rc_err(198, "set rng requires a generator name"));
                }
                if low == "mt64s" && self.rngseed_mt64s.is_empty() {
                    self.rngseed_mt64s = format!("{}", self.rng_stream_base_seed);
                }
                self.rng_kind = low;
                Ok(())
            }
            "rngstream" => {
                let s: u32 = value
                    .trim()
                    .parse::<u32>()
                    .map_err(|_| rc_err(198, format!("invalid set rngstream value '{value}'")))?;
                if s == 0 {
                    return Err(rc_err(198, "rngstream must be a positive integer"));
                }
                self.rng_streams.insert(self.rngstream, self.rng_state.borrow().clone());
                if self.rng_kind != "mt64s" {
                    self.rng_kind = "mt64s".to_string();
                    if self.rngseed_mt64s.is_empty() {
                        self.rngseed_mt64s = format!("{}", self.rng_stream_base_seed);
                    }
                }
                self.rngstream = s;
                let next_state = if let Some(saved) = self.rng_streams.get(&s) {
                    saved.clone()
                } else {
                    let mixed = if s == 1 {
                        self.rng_stream_base_seed
                    } else {
                        self.rng_stream_base_seed
                            .wrapping_add((s as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    };
                    crate::rng::Mt64::new(mixed)
                };
                *self.rng_state.borrow_mut() = next_state;
                Ok(())
            }
            "more" => {
                match value.trim().to_ascii_lowercase().as_str() {
                    "on" => self.more_on = true,
                    "off" => self.more_on = false,
                    _ => return Err(rc_err(198, format!("invalid set more value '{value}'"))),
                }
                Ok(())
            }
            "pagesize" => {
                let sz: usize = value
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid set pagesize value '{value}'")))?;
                self.pagesize = sz;
                Ok(())
            }
            "linesize" => {
                let sz: usize = value
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid set linesize value '{value}'")))?;
                if !(40..=255).contains(&sz) {
                    return Err(rc_err(198, "linesize must be between 40 and 255"));
                }
                self.linesize = sz;
                Ok(())
            }
            "logtype" => {
                let (val, opts) = split_comma(value);
                validate_permanently_opt(opts)?;
                let low = val.trim().to_ascii_lowercase();
                if !low.is_empty() && "text".starts_with(&low) {
                    self.default_logtype = LogFormat::Text;
                } else if !low.is_empty() && "smcl".starts_with(&low) {
                    self.default_logtype = LogFormat::Smcl;
                } else {
                    return Err(rc_err(198, format!("invalid set logtype value '{value}'")));
                }
                Ok(())
            }
            "logmsg" => {
                let (val, opts) = split_comma(value);
                if !opts.trim().is_empty() {
                    return Err(rc_err(198, format!("option {opts} not allowed")));
                }
                match val.trim().to_ascii_lowercase().as_str() {
                    "on" => self.logmsg = true,
                    "off" => self.logmsg = false,
                    _ => return Err(rc_err(198, format!("invalid set logmsg value '{value}'"))),
                }
                Ok(())
            }
            "httpproxy" => {
                match value.trim().to_ascii_lowercase().as_str() {
                    "on" => self.httpproxy = true,
                    "off" => self.httpproxy = false,
                    _ => return Err(rc_err(198, format!("invalid set httpproxy value '{value}'"))),
                }
                Ok(())
            }
            "httpproxyhost" => {
                self.httpproxyhost = value.trim().to_string();
                Ok(())
            }
            "httpproxyport" => {
                let p: u16 = value
                    .trim()
                    .parse::<u16>()
                    .map_err(|_| rc_err(198, format!("invalid set httpproxyport value '{value}'")))?;
                self.httpproxyport = p;
                Ok(())
            }
            "cformat" => {
                let (val, _) = split_comma(value);
                let v = val.trim();
                if v.is_empty() {
                    coef_table::set_cformat(None);
                } else {
                    coef_table::set_cformat(Some(v.to_string()));
                }
                Ok(())
            }
            "collect_double" | "collect_warn" | "collect_label" | "collect_style"
            | "dtable_style" | "etable_style" | "table_style" | "tabulate_style" => {
                let (val, _) = split_comma(value);
                self.collect_settings.set(&setting, strip_quotes(val.trim()))
            }
            "tabulate" => {
                let (val, _) = split_comma(value);
                let (sub, rest_v) = split_word(val.trim());
                if sub.eq_ignore_ascii_case("comps") {
                    self.collect_settings.set("tabulate_comps", strip_quotes(rest_v.trim()))
                } else {
                    Err(rc_err(198, format!("invalid set tabulate subcommand '{sub}'")))
                }
            }
            "svy" => {
                let (val, _) = split_comma(value);
                let trimmed = val.trim();
                let low = trimmed.to_ascii_lowercase();
                if low.starts_with("tab comps ") {
                    self.collect_settings.set(
                        "svy_tab_comps",
                        strip_quotes(trimmed["tab comps ".len()..].trim()),
                    )
                } else if low.starts_with("tabulate comps ") {
                    self.collect_settings.set(
                        "svy_tab_comps",
                        strip_quotes(trimmed["tabulate comps ".len()..].trim()),
                    )
                } else {
                    Err(rc_err(198, format!("invalid set svy subcommand '{trimmed}'")))
                }
            }
            "emptycells" => {
                let (val, opts) = split_comma(value);
                validate_permanently_opt(opts)?;
                match val.trim().to_ascii_lowercase().as_str() {
                    "keep" => coef_table::set_emptycells_drop(false),
                    "drop" => coef_table::set_emptycells_drop(true),
                    _ => return Err(rc_err(198, format!("invalid set emptycells value '{value}'"))),
                }
                Ok(())
            }
            "showemptycells" => {
                match value.trim().to_ascii_lowercase().as_str() {
                    "on" => coef_table::set_show_emptycells(true),
                    "off" => coef_table::set_show_emptycells(false),
                    "" => coef_table::set_show_emptycells(true),
                    _ => return Err(rc_err(198, format!("invalid set showemptycells value '{value}'"))),
                }
                Ok(())
            }
            "showomitted" => {
                match value.trim().to_ascii_lowercase().as_str() {
                    "on" => coef_table::set_show_omitted(true),
                    "off" => coef_table::set_show_omitted(false),
                    "" => coef_table::set_show_omitted(true),
                    _ => return Err(rc_err(198, format!("invalid set showomitted value '{value}'"))),
                }
                Ok(())
            }
            "showbaselevels" => {
                match value.trim().to_ascii_lowercase().as_str() {
                    "all" => coef_table::set_show_baselevels(2),
                    "on" => coef_table::set_show_baselevels(1),
                    "off" | "" => coef_table::set_show_baselevels(0),
                    _ => return Err(rc_err(198, format!("invalid set showbaselevels value '{value}'"))),
                }
                Ok(())
            }
            "fvlabel" => {
                let (val, opts) = split_comma(value);
                validate_permanently_opt(opts)?;
                match val.trim().to_ascii_lowercase().as_str() {
                    "on" => coef_table::set_fvlabel(true),
                    "off" => coef_table::set_fvlabel(false),
                    _ => return Err(rc_err(198, format!("invalid set fvlabel value '{value}'"))),
                }
                Ok(())
            }
            "fvwrap" => {
                let (val, opts) = split_comma(value);
                validate_permanently_opt(opts)?;
                let n: usize = val
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid set fvwrap value '{value}'")))?;
                if n == 0 {
                    return Err(rc_err(198, "fvwrap must be an integer >= 1"));
                }
                coef_table::set_fvwrap(n);
                Ok(())
            }
            "fvwrapon" => {
                let (val, opts) = split_comma(value);
                validate_permanently_opt(opts)?;
                match val.trim().to_ascii_lowercase().as_str() {
                    "word" => coef_table::set_fvwrapon("word"),
                    "width" => coef_table::set_fvwrapon("width"),
                    _ => return Err(rc_err(198, format!("invalid set fvwrapon value '{value}'"))),
                }
                Ok(())
            }
            "matsize" => {
                let sz: usize = value
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid set matsize value '{value}'")))?;
                if !(10..=11000).contains(&sz) {
                    return Err(crate::errors::rc_err(198, "matsize must be between 10 and 11000"));
                }
                Ok(())
            }
            "maxvar" => {
                let (val, opts) = split_comma(value);
                validate_permanently_opt(opts)?;
                let sz: usize = val
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid set maxvar value '{value}'")))?;
                if !(2048..=120_000).contains(&sz) {
                    return Err(crate::errors::rc_err(198, "maxvar must be between 2048 and 120000"));
                }
                Ok(())
            }
            "level" => {
                let lvl: f64 = value
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("set level requires a number, got '{value}'")))?;
                if !(10.0..=99.99).contains(&lvl) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                self.default_level = lvl;
                Ok(())
            }
            "clevel" => {
                let lvl: f64 = value
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("set clevel requires a number, got '{value}'")))?;
                if !(10.0..=99.99).contains(&lvl) {
                    return Err(crate::errors::rc_err(198, "clevel() must be between 10 and 99.99"));
                }
                self.default_clevel = lvl;
                Ok(())
            }
            "obs" => {
                let target: usize = value
                    .parse()
                    .map_err(|_| format!("set obs requires a non-negative integer, got '{value}'"))?;
                if target > self.options.max_obs {
                    return Err(format!(
                        "set obs {target} exceeds observation limit ({})",
                        self.options.max_obs
                    ));
                }
                let dataset = self.dataset.get_or_insert_with(|| Dataset {
                    release: Release::V118,
                    byte_order: ByteOrder::LittleEndian,
                    dataset_label: String::new(),
                    timestamp: None,
                    variables: Vec::new(),
                    rows: Vec::new(),
                    value_labels: Vec::new(),
                    characteristics: Vec::new(),
                    sort_order: Vec::new(),
                    sort_preserve_tags: Vec::new(),
                });
                if target < dataset.rows.len() {
                    return Err(format!(
                        "set obs cannot reduce observations from {} to {target}",
                        dataset.rows.len()
                    ));
                }
                let blank_row: Vec<Cell> = dataset
                    .variables
                    .iter()
                    .map(|v| match v.storage_type {
                        VariableType::FixedString(_) | VariableType::LongString => {
                            Cell::String(String::new())
                        }
                        _ => Cell::Missing,
                    })
                    .collect();
                let old_n = dataset.rows.len();
                while dataset.rows.len() < target {
                    dataset.rows.push(blank_row.clone());
                }
                if !self.options.quiet && target != old_n {
                    println!("Number of observations (_N) was {old_n}, now {target}.");
                }
                Ok(())
            }
            "trace" | "traceexpand" | "tracesep" | "traceindent" | "tracenumber"
            | "tracehilite" | "mem" | "memory"
            | "rmsg" | "segmentsize" | "sortseed" | "scheme"
            | "processors" | "processor" | "graphics" | "gr" => {
                Ok(())
            }
            "tracedepth" => {
                let depth = value.trim().parse::<usize>().map_err(|_| {
                    rc_err(198, format!("invalid tracedepth '{value}'"))
                })?;
                if depth == 0 || depth > 32000 {
                    return Err(rc_err(198, "tracedepth must be between 1 and 32000".to_string()));
                }
                self.tracedepth = depth;
                Ok(())
            }
            "varabbrev" => {
                match value.to_ascii_lowercase().as_str() {
                    "on" => crate::dataset::set_varabbrev(true),
                    "off" => crate::dataset::set_varabbrev(false),
                    _ => return Err(rc_err(198, format!("invalid set varabbrev value '{value}'"))),
                }
                Ok(())
            }
            "type" => match value.to_ascii_lowercase().as_str() {
                "double" => {
                    self.default_type = VariableType::Double;
                    Ok(())
                }
                "float" => {
                    self.default_type = VariableType::Float;
                    Ok(())
                }
                other => Err(format!("unsupported set type '{other}' (expected float or double)")),
            },
            "maxiter" | "checksum" | "niceness" => Ok(()),
            other => Err(subcommand_err("set", other)),
        }
    }

    fn resolve_path(&self, raw: &str) -> Result<PathBuf, String> {
        let clean_raw = strip_windows_verbatim_str(raw);
        let raw = clean_raw.as_ref();
        let path = Path::new(raw);
        let mut candidate = if path.is_absolute() {
            path.to_path_buf()
        } else {
            self.cwd.join(path)
        };
        // Cross-platform compatibility: if a Windows-style backslash path doesn't exist
        // literally on Unix, fall back to normalizing `\` to `/`.
        if cfg!(unix) && raw.contains('\\') && !candidate.exists() {
            let slash_raw = raw.replace('\\', "/");
            let slash_path = Path::new(&slash_raw);
            let slash_cand = if slash_path.is_absolute() {
                slash_path.to_path_buf()
            } else {
                self.cwd.join(slash_path)
            };
            if slash_cand.exists() || slash_cand.parent().is_some_and(Path::exists) {
                candidate = slash_cand;
            }
        }
        self.confine_to_sandbox(candidate, raw)
    }

    fn confine_to_sandbox(&self, candidate: PathBuf, raw: &str) -> Result<PathBuf, String> {
        if !self.options.sandbox {
            return Ok(candidate);
        }
        let root = strip_windows_verbatim_prefix(
            self.options
                .workdir
                .canonicalize()
                .unwrap_or_else(|_| self.options.workdir.clone()),
        );
        let normalized = strip_windows_verbatim_prefix(normalize_and_canonicalize(&candidate)?);
        if !normalized.starts_with(&root) {
            return Err(format!(
                "sandbox violation: path '{}' escapes workdir '{}'",
                raw,
                root.display()
            ));
        }
        Ok(normalized)
    }

    fn expand_macros(&mut self, text: &str) -> String {
        self.expand_macros_depth(text, 0)
    }

    fn expand_macros_depth(&mut self, text: &str, macro_depth: usize) -> String {
        if macro_depth > 8 {
            return text.to_string();
        }
        let chars: Vec<char> = text.chars().collect();
        let mut output = String::with_capacity(text.len());
        let mut index = 0usize;
        while index < chars.len() {
            let ch = chars[index];
            // Stata `[U] 18.3.10`: `\\` immediately before `` ` `` or `$` emits a literal `\`
            // and allows the following macro to expand; a single `\` suppresses expansion.
            if ch == '\\'
                && chars.get(index + 1) == Some(&'\\')
                && matches!(chars.get(index + 2), Some('`') | Some('$'))
            {
                output.push('\\');
                index += 2;
                continue;
            }
            if ch == '\\' && matches!(chars.get(index + 1), Some('`') | Some('$')) {
                output.push(chars[index + 1]);
                index += 2;
                continue;
            }
            if ch == '$' {
                if chars.get(index + 1) == Some(&'{') {
                    if let Some(close) = chars[index + 2..].iter().position(|c| *c == '}') {
                        let close = index + 2 + close;
                        let name: String = chars[index + 2..close].iter().collect();
                        if is_macro_name(&name) {
                            if let Some(value) = self.globals.get(&name) {
                                output.push_str(value);
                            }
                            index = close + 1;
                            continue;
                        }
                    }
                    output.push(ch);
                    index += 1;
                    continue;
                }
                // In Stata [U] 18.3.2, unbraced global macro names must start with a letter or `_`
                // (never a digit, so regex backreferences like "$1-$2" remain literal).
                let first_ok = chars
                    .get(index + 1)
                    .is_some_and(|c| c.is_ascii_alphabetic() || *c == '_');
                if first_ok {
                    let mut end = index + 1;
                    while end < chars.len() && is_macro_char(chars[end]) {
                        end += 1;
                    }
                    let name: String = chars[index + 1..end].iter().collect();
                    if let Some(value) = self.globals.get(&name) {
                        output.push_str(value);
                    }
                    index = end;
                    continue;
                }
                output.push(ch);
                index += 1;
                continue;
            }
            if ch == '`' {
                // Compound double quote opener `` `" `` is NOT a local macro reference.
                if chars.get(index + 1) == Some(&'"') {
                    output.push(ch);
                    index += 1;
                    continue;
                }
                // Find matching `'` while balancing nested `` `...`' `` pairs.
                let mut depth = 1usize;
                let mut scan = index + 1;
                let mut matched_close = None;
                while scan < chars.len() {
                    if chars[scan] == '`' {
                        depth += 1;
                    } else if chars[scan] == '\'' {
                        depth -= 1;
                        if depth == 0 {
                            matched_close = Some(scan);
                            break;
                        }
                    }
                    scan += 1;
                }
                if let Some(close) = matched_close {
                    let raw_inner: String = chars[index + 1..close].iter().collect();
                    let inner = self.expand_macros_depth(&raw_inner, macro_depth + 1);
                    if let Some(expr) = inner.strip_prefix('=') {
                        let env = self.scalar_env();
                        if let Ok(cell) = evaluate(expr.trim(), &env) {
                            output.push_str(&format_cell_for_display(&cell));
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(ext) = inner.strip_prefix(':') {
                        if let Ok(val) = self.eval_extended_macro_fn(ext.trim()) {
                            output.push_str(&val);
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(mac_inner) = inner
                        .strip_prefix("macval(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let key = mac_inner.trim();
                        if let Some(value) = self.locals.get(key) {
                            output.push_str(value);
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(ret_inner) = inner
                        .strip_prefix("return(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let key = ret_inner.trim();
                        let cell = self
                            .staged_return
                            .as_ref()
                            .and_then(|m| m.get(key))
                            .or_else(|| self.r_results.get(key));
                        if let Some(cell) = cell {
                            output.push_str(&format_cell_for_display(cell));
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(ret_inner) = inner
                        .strip_prefix("ereturn(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let key = ret_inner.trim();
                        let cell = self
                            .staged_ereturn
                            .as_ref()
                            .and_then(|m| m.get(key))
                            .or_else(|| self.e_results.get(key));
                        if let Some(cell) = cell {
                            output.push_str(&format_cell_for_display(cell));
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(ret_inner) = inner
                        .strip_prefix("sreturn(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let key = ret_inner.trim();
                        let cell = self
                            .staged_sreturn
                            .as_ref()
                            .and_then(|m| m.get(key))
                            .or_else(|| self.s_results.get(key));
                        if let Some(cell) = cell {
                            output.push_str(&format_cell_for_display(cell));
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(k) = inner.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
                        let key = k.trim();
                        if let Some(cell) = self.r_results.get(key) {
                            output.push_str(&format_cell_for_display(cell));
                        } else if self.r_matrices.contains_key(key) {
                            output.push_str("matrix");
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(k) = inner.strip_prefix("s(").and_then(|s| s.strip_suffix(')')) {
                        if let Some(cell) = self.s_results.get(k.trim()) {
                            output.push_str(&format_cell_for_display(cell));
                        }
                        index = close + 1;
                        continue;
                    }
                    if (inner.starts_with("c(") || inner.starts_with("e("))
                        && inner.ends_with(')')
                    {
                        let key = inner[2..inner.len() - 1].trim();
                        let is_e = inner.starts_with("e(");
                        if is_e
                            && !self.e_results.contains_key(key)
                            && (self.e_matrices.contains_key(key)
                                || (self.last_regression.is_some()
                                    && matches!(key, "b" | "V")))
                        {
                            output.push_str("matrix");
                            index = close + 1;
                            continue;
                        }
                        let is_defined_e = is_e && self.e_results.contains_key(key);
                        let env = self.scalar_env();
                        if let Ok(cell) = evaluate(&inner, &env) {
                            if !cell.is_missing() || is_defined_e {
                                output.push_str(&format_cell_for_display(&cell));
                            }
                        }
                        index = close + 1;
                        continue;
                    }
                    // Stata [P] char: shorthand `_dta[cname]` and `varname[cname]` inside local macros.
                    if let Some(lb) = inner.find('[') {
                        if inner.ends_with(']') && lb > 0 {
                            let target = inner[..lb].trim();
                            let cname = inner[lb + 1..inner.len() - 1].trim();
                            if !target.is_empty()
                                && is_macro_name(target)
                                && !cname.contains('[')
                                && !cname.contains(']')
                            {
                                if let Ok(val) = self.eval_extended_macro_fn(&format!("char {inner}")) {
                                    output.push_str(&val);
                                    index = close + 1;
                                    continue;
                                }
                            }
                        }
                    }
                    if let Some(target) = inner.strip_prefix("++").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        let next = (cur + 1).to_string();
                        self.locals.insert(target.to_string(), next.clone());
                        output.push_str(&next);
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_prefix("--").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        let next = (cur - 1).to_string();
                        self.locals.insert(target.to_string(), next.clone());
                        output.push_str(&next);
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_suffix("++").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        self.locals.insert(target.to_string(), (cur + 1).to_string());
                        output.push_str(&cur.to_string());
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_suffix("--").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        self.locals.insert(target.to_string(), (cur - 1).to_string());
                        output.push_str(&cur.to_string());
                        index = close + 1;
                        continue;
                    }
                    if let Some(dot_inner) = inner.strip_prefix('.') {
                        let dt = dot_inner.trim();
                        if let Some(arr_name) = dt.strip_suffix(".arrnels") {
                            let n = self
                                .class_arrays
                                .get(arr_name.trim())
                                .map_or(0, Vec::len);
                            output.push_str(&n.to_string());
                            index = close + 1;
                            continue;
                        }
                        if let (Some(lb), Some(rb)) = (dt.find('['), dt.rfind(']')) {
                            if rb > lb {
                                let arr_name = dt[..lb].trim();
                                if let Ok(pos) = dt[lb + 1..rb].trim().parse::<usize>() {
                                    if pos >= 1 {
                                        if let Some(val) = self
                                            .class_arrays
                                            .get(arr_name)
                                            .and_then(|v| v.get(pos - 1))
                                        {
                                            output.push_str(val);
                                        }
                                    }
                                    index = close + 1;
                                    continue;
                                }
                            }
                        }
                    }
                    if inner.is_empty() {
                        index = close + 1;
                        continue;
                    }
                    if inner == "*" {
                        let mut numbered: Vec<(usize, &str)> = self
                            .locals
                            .iter()
                            .filter_map(|(k, v)| {
                                k.parse::<usize>()
                                    .ok()
                                    .filter(|&n| n >= 1)
                                    .map(|n| (n, v.as_str()))
                            })
                            .collect();
                        numbered.sort_by_key(|(n, _)| *n);
                        let joined = numbered
                            .into_iter()
                            .map(|(_, v)| v)
                            .collect::<Vec<_>>()
                            .join(" ");
                        output.push_str(&joined);
                        index = close + 1;
                        continue;
                    }
                    if is_macro_name(&inner) {
                        if let Some(value) = self.locals.get(&inner).cloned() {
                            if value.contains('`') || value.contains('$') {
                                let reexpanded =
                                    self.expand_macros_depth(&value, macro_depth + 1);
                                output.push_str(&reexpanded);
                            } else {
                                output.push_str(&value);
                            }
                        }
                        index = close + 1;
                        continue;
                    }
                }
                output.push(ch);
                index += 1;
                continue;
            }
            output.push(ch);
            index += 1;
        }
        output
    }
}

fn escape_ps_string(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '(' => out.push_str("\\("),
            ')' => out.push_str("\\)"),
            '\t' => out.push(' '),
            c if (' '..='~').contains(&c) => out.push(c),
            _ => out.push('?'),
        }
    }
    out
}

fn page_layout_params(
    settings: Option<&std::collections::BTreeMap<String, String>>,
) -> (f64, f64, f64, f64, f64, f64, usize) {
    let get_f64 = |key: &str, default: f64| -> f64 {
        settings
            .and_then(|m| m.get(key))
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(default)
    };
    let page_w = get_f64("pagewidth", 8.5) * 72.0;
    let page_h = get_f64("pageheight", 11.0) * 72.0;
    let lmargin = get_f64("lmargin", 1.0) * 72.0;
    let tmargin = get_f64("tmargin", 1.0) * 72.0;
    let bmargin = get_f64("bmargin", 1.0) * 72.0;
    let font_size = get_f64("fontsize", 9.0);
    let leading = font_size * 1.2;
    let top_y = (page_h - tmargin - font_size).max(bmargin);
    let usable_h = (top_y - bmargin).max(leading);
    let lines_per_page = ((usable_h / leading).floor() as usize + 1).max(1);
    (page_w, page_h, lmargin, top_y, font_size, leading, lines_per_page)
}

fn render_simple_ps(
    lines: &[String],
    settings: Option<&std::collections::BTreeMap<String, String>>,
) -> String {
    let (page_w, page_h, lmargin, top_y, font_size, leading, lines_per_page) =
        page_layout_params(settings);
    let pages: Vec<&[String]> = if lines.is_empty() {
        vec![&[][..]]
    } else {
        lines.chunks(lines_per_page).collect()
    };

    let mut out = String::new();
    out.push_str("%!PS-Adobe-3.0\n");
    out.push_str(&format!(
        "%%BoundingBox: 0 0 {} {}\n",
        page_w.round() as i64,
        page_h.round() as i64
    ));
    out.push_str(&format!("%%Pages: {}\n", pages.len()));
    out.push_str("%%EndComments\n");
    for (p_idx, page_lines) in pages.iter().enumerate() {
        let p_num = p_idx + 1;
        out.push_str(&format!("%%Page: {p_num} {p_num}\n"));
        out.push_str(&format!(
            "/Courier findfont {font_size:.2} scalefont setfont\n"
        ));
        for (l_idx, line) in page_lines.iter().enumerate() {
            let y = top_y - (l_idx as f64) * leading;
            let esc = escape_ps_string(line);
            out.push_str(&format!("{lmargin:.2} {y:.2} moveto ({esc}) show\n"));
        }
        out.push_str("showpage\n");
    }
    out.push_str("%%EOF\n");
    out
}

fn render_simple_pdf(
    lines: &[String],
    settings: Option<&std::collections::BTreeMap<String, String>>,
) -> Vec<u8> {
    let (page_w, page_h, lmargin, top_y, font_size, leading, lines_per_page) =
        page_layout_params(settings);
    let pages: Vec<&[String]> = if lines.is_empty() {
        vec![&[][..]]
    } else {
        lines.chunks(lines_per_page).collect()
    };

    let n_pages = pages.len();
    let total_objs = 3 + 2 * n_pages;
    let mut out: Vec<u8> = Vec::new();
    let mut offsets: Vec<usize> = vec![0; total_objs + 1];

    out.extend_from_slice(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n");

    offsets[1] = out.len();
    out.extend_from_slice(b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n");

    let kids: String = (0..n_pages)
        .map(|i| format!("{} 0 R", 5 + 2 * i))
        .collect::<Vec<_>>()
        .join(" ");
    offsets[2] = out.len();
    out.extend_from_slice(
        format!("2 0 obj\n<< /Type /Pages /Kids [ {kids} ] /Count {n_pages} >>\nendobj\n")
            .as_bytes(),
    );

    offsets[3] = out.len();
    out.extend_from_slice(
        b"3 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>\nendobj\n",
    );

    for (i, page_lines) in pages.iter().enumerate() {
        let content_id = 4 + 2 * i;
        let page_id = 5 + 2 * i;

        let mut stream = String::new();
        stream.push_str(&format!(
            "BT\n/F1 {font_size:.2} Tf\n{lmargin:.2} {top_y:.2} Td\n{leading:.2} TL\n"
        ));
        for (idx, line) in page_lines.iter().enumerate() {
            let esc = escape_ps_string(line);
            if idx == 0 {
                stream.push_str(&format!("({esc}) Tj\n"));
            } else {
                stream.push_str(&format!("T* ({esc}) Tj\n"));
            }
        }
        stream.push_str("ET\n");
        let stream_bytes = stream.as_bytes();

        offsets[content_id] = out.len();
        out.extend_from_slice(
            format!(
                "{content_id} 0 obj\n<< /Length {} >>\nstream\n",
                stream_bytes.len()
            )
            .as_bytes(),
        );
        out.extend_from_slice(stream_bytes);
        out.extend_from_slice(b"endstream\nendobj\n");

        offsets[page_id] = out.len();
        out.extend_from_slice(
            format!(
                "{page_id} 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {page_w:.2} {page_h:.2}] /Resources << /Font << /F1 3 0 R >> >> /Contents {content_id} 0 R >>\nendobj\n"
            )
            .as_bytes(),
        );
    }

    let xref_offset = out.len();
    out.extend_from_slice(format!("xref\n0 {}\n", total_objs + 1).as_bytes());
    out.extend_from_slice(b"0000000000 65535 f \n");
    for &off in &offsets[1..=total_objs] {
        out.extend_from_slice(format!("{off:010} 00000 n \n").as_bytes());
    }
    out.extend_from_slice(
        format!(
            "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref_offset}\n%%EOF\n",
            total_objs + 1
        )
        .as_bytes(),
    );
    out
}
