//! Stata 19 Survey Data (`[SVY]`) core engine.
//!
//! Modules:
//! - `variance`: multistage Taylor linearization, certainty/singleton strata,
//!   FPC handling, SRS/SRSSUBPOP/MSP reference variances, and `dofsubpop`.
//! - `calibrate`: poststratification, raking-ratio (`rake()`), linear
//!   regression (`regress()`) calibration with optional bounds (`ll`/`ul`),
//!   and direct standardization (`stdize`/`stdweight`).
//! - `tabulate`: one-way and two-way `svy: tabulate` tables, logit CIs,
//!   Rao-Scott and Wald independence tests, and `collect` export support.
//! - `replication`: BRR (including Hadamard and Fay's adjustment), jackknife
//!   (delete-one PSU and `jkrweight` characteristics), bootstrap (and mean
//!   bootstrap `bsn`), and SDR.
//! - `estat`: `estat svyset`, `effects`, `lceffects`, `size`, `sd`, `strata`,
//!   `cv`, and `gof` (Archer-Lemeshow).

pub mod calibrate;
pub mod estat;
pub mod replication;
pub mod tabulate;
pub mod variance;

use std::collections::HashMap;

use crate::dataset::Dataset;
use crate::regression::cell_key_string;

/// A single sampling stage declared via `svyset`.
#[derive(Debug, Clone, Default)]
pub struct SvyStage {
    pub su: String,
    pub strata: Option<String>,
    pub fpc: Option<String>,
    pub weight: Option<String>,
}

/// Calibration specification from `svyset ..., rake(...)` or `regress(...)`.
#[derive(Debug, Clone, Default)]
pub struct SvyCalibrationSpec {
    /// `"rake"` or `"regress"`
    pub method: String,
    /// Raw variable/factor specification inside `rake(varlist, ...)`
    pub varlist: String,
    /// Raw `totals(...)` specification string
    pub totals_raw: String,
    /// `noconstant` flag
    pub noconstant: bool,
    /// Lower limit `ll(#)` for weight ratios
    pub ll: Option<f64>,
    /// Upper limit `ul(#)` for weight ratios
    pub ul: Option<f64>,
    /// Maximum iterations (default 1000)
    pub iterate: Option<usize>,
    /// Convergence tolerance (default 1e-7)
    pub tolerance: Option<f64>,
    /// Allow non-converged calibration
    pub force: bool,
    /// Original raw text inside `rake(...)` / `regress(...)` for `r(rake)` / `r(regress)`
    pub raw_spec: String,
}

/// Per-variable jackknife replicate weight characteristics.
#[derive(Debug, Clone, Default)]
pub struct JkrVarMeta {
    pub stratum: Option<f64>,
    pub fpc: Option<f64>,
    pub multiplier: Option<f64>,
}

/// Complete Stata 19 survey design stored on `Interpreter` and persisted via
/// dataset `_dta[_svy_*]` characteristics.
#[derive(Debug, Clone, Default)]
pub struct SvyDesign {
    pub psu: Option<String>,
    pub strata: Option<String>,
    pub pweight: Option<String>,
    pub wtype: Option<String>,
    pub fpc: Option<String>,
    pub vce: Option<String>,
    pub singleunit: Option<String>,
    pub dof: Option<f64>,
    pub dofsubpop: bool,
    pub mse: bool,
    pub stages: Vec<SvyStage>,
    pub pweight_is_overall: bool,
    // Replication weights & options
    pub brrweight: Vec<String>,
    pub brrweight_raw: Option<String>,
    pub fay: Option<f64>,
    pub bsrweight: Vec<String>,
    pub bsrweight_raw: Option<String>,
    pub bsn: Option<usize>,
    pub jkrweight: Vec<String>,
    pub jkrweight_raw: Option<String>,
    pub jkr_meta: HashMap<String, JkrVarMeta>,
    pub sdrweight: Vec<String>,
    pub sdrweight_raw: Option<String>,
    pub sdrfpc: Option<f64>,
    // Poststratification
    pub poststrata: Option<String>,
    pub postweight: Option<String>,
    // Calibration
    pub calibration: Option<SvyCalibrationSpec>,
}

impl SvyDesign {
    /// Effective VCE method name (defaults to `"linearized"`).
    pub fn effective_vce(&self) -> String {
        self.vce
            .as_deref()
            .map(|s| s.to_ascii_lowercase())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "linearized".to_string())
    }

    /// Effective `singleunit` mode (defaults to `"missing"`).
    pub fn effective_singleunit(&self) -> String {
        self.singleunit
            .as_deref()
            .map(|s| s.to_ascii_lowercase())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "missing".to_string())
    }

    /// Effective number of stages (at least 1 when a design exists).
    pub fn n_stages(&self) -> usize {
        self.stages.len().max(1)
    }

    /// Last stage containing stage-level weights (0 if none).
    pub fn stages_wt(&self) -> usize {
        let mut last = 0usize;
        for (i, st) in self.stages.iter().enumerate() {
            if st.weight.is_some() {
                last = i + 1;
            }
        }
        last
    }

    /// Returns whether stage 1 has an FPC variable declared.
    pub fn has_fpc1(&self) -> bool {
        self.stages
            .first()
            .and_then(|s| s.fpc.as_deref())
            .or(self.fpc.as_deref())
            .map(|s| !s.trim().is_empty())
            .unwrap_or(false)
    }

    /// Returns true if a replication VCE is active by default.
    #[allow(dead_code)]
    pub fn is_replication_vce(&self) -> bool {
        matches!(
            self.effective_vce().as_str(),
            "brr" | "jackknife" | "jknife" | "bootstrap" | "bs" | "sdr"
        )
    }

    /// Format the `svyset` query display lines matching Stata 19.
    pub fn format_query_lines(&self) -> Vec<String> {
        let mut lines = Vec::new();
        let vce = self.effective_vce();
        let su_mode = self.effective_singleunit();
        let wname = self
            .pweight
            .as_deref()
            .filter(|s| !s.is_empty())
            .unwrap_or("<none>");
        lines.push(format!("Sampling weights: {wname}"));
        lines.push(format!("             VCE: {vce}"));
        if matches!(vce.as_str(), "brr" | "jackknife" | "bootstrap" | "sdr") {
            lines.push(format!(
                "             MSE: {}",
                if self.mse { "on" } else { "off" }
            ));
        }
        if vce == "brr" {
            if let Some(fay) = self.fay {
                if fay != 0.0 {
                    lines.push(format!("             Fay: {fay}"));
                }
            }
            if !self.brrweight.is_empty() {
                lines.push(format!(
                    "     BRR weights: {}",
                    format_weight_list_preview(&self.brrweight)
                ));
            }
        } else if vce == "jackknife" && !self.jkrweight.is_empty() {
            lines.push(format!(
                "Jackknife weights: {}",
                format_weight_list_preview(&self.jkrweight)
            ));
        } else if vce == "bootstrap" {
            if !self.bsrweight.is_empty() {
                lines.push(format!(
                    "Bootstrap weights: {}",
                    format_weight_list_preview(&self.bsrweight)
                ));
            }
            if let Some(bsn) = self.bsn {
                if bsn > 1 {
                    lines.push(format!("Bootstrap samples: {bsn}"));
                }
            }
        } else if vce == "sdr" && !self.sdrweight.is_empty() {
            lines.push(format!(
                "     SDR weights: {}",
                format_weight_list_preview(&self.sdrweight)
            ));
        }
        lines.push(format!(
            "      Subpop. df: {}",
            if self.dofsubpop { "on" } else { "off" }
        ));
        if let Some(ref ps) = self.poststrata {
            lines.push(format!("      Poststrata: {ps}"));
        }
        if let Some(ref pw) = self.postweight {
            lines.push(format!("Post. pop. sizes: {pw}"));
        }
        if let Some(ref cal) = self.calibration {
            lines.push(format!("     Calibration: {}", cal.method));
        }
        lines.push(format!("     Single unit: {su_mode}"));
        if self.stages.is_empty() {
            let su1 = self
                .psu
                .as_deref()
                .filter(|s| !s.is_empty() && *s != "_n")
                .unwrap_or("<observations>");
            lines.push(format!(
                "        Strata 1: {}",
                self.strata.as_deref().unwrap_or("<one>")
            ));
            lines.push(format!(" Sampling unit 1: {su1}"));
            lines.push(format!(
                "           FPC 1: {}",
                self.fpc.as_deref().unwrap_or("<zero>")
            ));
        } else {
            for (i, st) in self.stages.iter().enumerate() {
                let idx = i + 1;
                let su_disp = if st.su.is_empty() || st.su == "_n" {
                    "<observations>"
                } else {
                    st.su.as_str()
                };
                lines.push(format!(
                    "        Strata {idx}: {}",
                    st.strata.as_deref().unwrap_or("<one>")
                ));
                lines.push(format!(" Sampling unit {idx}: {su_disp}"));
                lines.push(format!(
                    "           FPC {idx}: {}",
                    st.fpc.as_deref().unwrap_or("<zero>")
                ));
                if self.stages.len() > 1 {
                    if let Some(ref w) = st.weight {
                        if !(i == 0 && self.pweight_is_overall) {
                            lines.push(format!("        Weight {idx}: {w}"));
                        }
                    }
                }
            }
        }
        lines
    }

    /// Reconstruct the `settings` macro reproducing this design.
    pub fn format_settings(&self) -> String {
        let su1 = self
            .stages
            .first()
            .map(|s| s.su.as_str())
            .or(self.psu.as_deref())
            .filter(|s| !s.is_empty())
            .unwrap_or("_n");
        let mut s = su1.to_string();
        if let Some(ref wv) = self.pweight {
            let wt = self.wtype.as_deref().unwrap_or("pweight");
            s.push_str(&format!(" [{wt}={wv}]"));
        }
        let mut opts = Vec::new();
        if let Some(ref st) = self.strata {
            opts.push(format!("strata({st})"));
        }
        if let Some(ref fpc) = self.fpc {
            opts.push(format!("fpc({fpc})"));
        }
        if let Some(ref vce) = self.vce {
            opts.push(format!("vce({vce})"));
        }
        if self.mse {
            opts.push("mse".to_string());
        }
        if let Some(ref su) = self.singleunit {
            opts.push(format!("singleunit({su})"));
        }
        if let Some(dof) = self.dof {
            opts.push(format!("dof({dof})"));
        }
        if self.dofsubpop {
            opts.push("dofsubpop".to_string());
        }
        if let Some(ref ps) = self.poststrata {
            opts.push(format!("poststrata({ps})"));
        }
        if let Some(ref pw) = self.postweight {
            opts.push(format!("postweight({pw})"));
        }
        if let Some(ref cal) = self.calibration {
            opts.push(format!("{}({})", cal.method, cal.raw_spec));
        }
        if let Some(ref b) = self.brrweight_raw {
            opts.push(format!("brrweight({b})"));
        }
        if let Some(fay) = self.fay {
            opts.push(format!("fay({fay})"));
        }
        if let Some(ref b) = self.bsrweight_raw {
            opts.push(format!("bsrweight({b})"));
        }
        if let Some(bsn) = self.bsn {
            opts.push(format!("bsn({bsn})"));
        }
        if let Some(ref j) = self.jkrweight_raw {
            opts.push(format!("jkrweight({j})"));
        }
        if let Some(ref r) = self.sdrweight_raw {
            opts.push(format!("sdrweight({r})"));
        }
        if !opts.is_empty() {
            s.push_str(", ");
            s.push_str(&opts.join(" "));
        }
        for st in self.stages.iter().skip(1) {
            let mut sopts = Vec::new();
            if let Some(ref x) = st.strata {
                sopts.push(format!("strata({x})"));
            }
            if let Some(ref x) = st.fpc {
                sopts.push(format!("fpc({x})"));
            }
            if let Some(ref x) = st.weight {
                sopts.push(format!("weight({x})"));
            }
            if sopts.is_empty() {
                s.push_str(&format!(" || {}", st.su));
            } else {
                s.push_str(&format!(" || {}, {}", st.su, sopts.join(" ")));
            }
        }
        s
    }
}

pub fn format_weight_list_preview(vars: &[String]) -> String {
    match vars.len() {
        0 => String::new(),
        1 => vars[0].clone(),
        _ => format!("{} .. {}", vars[0], vars[vars.len() - 1]),
    }
}

/// Extract a canonical string key for a dataset cell.
#[allow(dead_code)]
pub fn cell_key(ds: &Dataset, row: usize, col: usize) -> String {
    cell_key_string(&ds.rows[row][col])
}

/// Snapshot of survey-specific state saved alongside each estimation command
/// for `estat svyset`, `estat strata`, `estat effects`, `estat sd`,
/// `estat size`, `estat cv`, `estat gof`, and `svy: tabulate` replay.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct SvyEstState {
    pub design: SvyDesign,
    pub sample_mask: Vec<bool>,
    pub subpop_mask: Option<Vec<bool>>,
    pub n_obs: usize,
    pub n_sub: Option<usize>,
    pub n_pop: f64,
    pub n_subpop: Option<f64>,
    pub n_strata: Vec<usize>,
    pub n_strata_single: Vec<usize>,
    pub n_strata_certain: Vec<usize>,
    pub n_strata_omit: usize,
    pub scale_factors: Vec<f64>,
    pub n_psu: usize,
    pub n_subpsu: Option<usize>,
    pub df_r: Option<f64>,
    pub subpop_df_vec: Option<Vec<f64>>,
    pub has_single_missing: bool,
    pub has_census: bool,
    pub is_stdized: bool,
    pub is_poststrat: bool,
    pub is_calibrated: bool,
    pub n_stdstrata: Option<usize>,
    pub n_poststrata: Option<usize>,
    pub over_vars: Vec<String>,
    pub over_n_obs: Option<Vec<usize>>,
    pub over_n_subp: Option<Vec<f64>>,
    pub v_srs: Option<Vec<f64>>,
    pub v_srswr: Option<Vec<f64>>,
    pub v_srssub: Option<Vec<f64>>,
    pub v_srssubwr: Option<Vec<f64>>,
    pub v_msp: Option<Vec<f64>>,
    pub tab_state: Option<tabulate::SvyTabState>,
    /// Binary response model info for `estat gof` (Archer-Lemeshow).
    pub gof_info: Option<SvyGofInfo>,
    /// Effective weights used on estimation rows (length = ds.row_count()).
    pub eff_weights: Option<Vec<f64>>,
    /// Saved `e(b)` param names and values
    pub param_names: Vec<String>,
    pub coefs: Vec<f64>,
    pub vcov: Vec<f64>,
    /// Display options for `svy` replay
    pub eform_label: Option<String>,
    pub cmd_title: String,
    pub depvar: String,
    pub is_over: bool,
    pub over_labels: Vec<String>,
    pub over_headers: Vec<String>,
    pub is_ratio: bool,
    pub ratio_legend: Vec<(String, String, String)>,
    pub is_mean_total_prop: bool,
    pub level: f64,
    pub is_rep_vce: bool,
    pub rep_vce_label: Option<String>,
    pub rep_mse: bool,
    pub n_reps: Option<usize>,
}

#[derive(Debug, Clone)]
pub struct SvyGofInfo {
    pub depvar: String,
    pub model_kind: String, // "logit" | "probit"
    pub y: Vec<f64>,
    pub phat: Vec<f64>,
    pub weights: Vec<f64>,
    pub row_indices: Vec<usize>,
}
