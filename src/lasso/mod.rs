pub mod inference;
pub mod plots;
pub mod selection;
pub mod solver;

use serde::{Deserialize, Serialize};

use crate::dataset::Dataset;
use crate::regression::DesignTerm;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum LassoCmdKind {
    Lasso,
    Elasticnet,
    Sqrtlasso,
    Dsregress,
    Dslogit,
    Dspoisson,
    Poregress,
    Pologit,
    Popoisson,
    Poivregress,
    Xporegress,
    Xpologit,
    Xpopoisson,
    Xpoivregress,
}

impl LassoCmdKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Lasso => "lasso",
            Self::Elasticnet => "elasticnet",
            Self::Sqrtlasso => "sqrtlasso",
            Self::Dsregress => "dsregress",
            Self::Dslogit => "dslogit",
            Self::Dspoisson => "dspoisson",
            Self::Poregress => "poregress",
            Self::Pologit => "pologit",
            Self::Popoisson => "popoisson",
            Self::Poivregress => "poivregress",
            Self::Xporegress => "xporegress",
            Self::Xpologit => "xpologit",
            Self::Xpopoisson => "xpopoisson",
            Self::Xpoivregress => "xpoivregress",
        }
    }

    pub fn is_xpo(&self) -> bool {
        matches!(
            self,
            Self::Xporegress | Self::Xpologit | Self::Xpopoisson | Self::Xpoivregress
        )
    }

    pub fn is_iv(&self) -> bool {
        matches!(self, Self::Poivregress | Self::Xpoivregress)
    }

    pub fn model(&self) -> LassoModel {
        match self {
            Self::Dslogit | Self::Pologit | Self::Xpologit => LassoModel::Logit,
            Self::Dspoisson | Self::Popoisson | Self::Xpopoisson => LassoModel::Poisson,
            _ => LassoModel::Linear,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum LassoModel {
    Linear,
    Logit,
    Probit,
    Poisson,
    Cox,
}

impl LassoModel {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Linear => "linear",
            Self::Logit => "logit",
            Self::Probit => "probit",
            Self::Poisson => "poisson",
            Self::Cox => "cox",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SelectionMethod {
    Cv,
    Adaptive,
    Plugin,
    Bic,
    None,
}

impl SelectionMethod {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Cv => "cv",
            Self::Adaptive => "adaptive",
            Self::Plugin => "plugin",
            Self::Bic => "bic",
            Self::None => "none",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PluginType {
    Heteroskedastic,
    Homoskedastic,
    Logit,
    Poisson,
}

impl PluginType {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Heteroskedastic => "heteroskedastic",
            Self::Homoskedastic => "homoskedastic",
            Self::Logit => "logit",
            Self::Poisson => "poisson",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum NoMinPolicy {
    StopOk,
    Strict,
    GridMinOk,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AdaptiveInit {
    Lasso,
    Unpenalized,
    Ridge,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CrossGridMode {
    Augmented,
    Union,
    Different,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum LassoTermSpec {
    Continuous(String),
    Indicator { var: String, level: f64 },
    Product(Vec<LassoTermSpec>),
}

impl LassoTermSpec {
    pub fn from_design_term(ds: &Dataset, term: &DesignTerm) -> Self {
        match term {
            DesignTerm::Continuous(col) => Self::Continuous(ds.variables[*col].name.clone()),
            DesignTerm::Indicator { col, level } => Self::Indicator {
                var: ds.variables[*col].name.clone(),
                level: *level,
            },
            DesignTerm::Product(parts) => Self::Product(
                parts
                    .iter()
                    .map(|p| Self::from_design_term(ds, p))
                    .collect(),
            ),
        }
    }

    /// Evaluate this term on a row of an arbitrary dataset (resolving columns by name).
    /// Returns `None` if a required column is missing or its cell is missing.
    pub fn eval_on_dataset(&self, ds: &Dataset, row_idx: usize) -> Option<f64> {
        match self {
            Self::Continuous(name) => {
                let col = ds.variable_index(name)?;
                ds.rows[row_idx][col].as_number()
            }
            Self::Indicator { var, level } => {
                let col = ds.variable_index(var)?;
                let v = ds.rows[row_idx][col].as_number()?;
                Some(if (v - *level).abs() == 0.0 { 1.0 } else { 0.0 })
            }
            Self::Product(parts) => {
                let mut prod = 1.0;
                for p in parts {
                    prod *= p.eval_on_dataset(ds, row_idx)?;
                }
                Some(prod)
            }
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LassoFitConfig {
    pub model: LassoModel,
    pub is_sqrtlasso: bool,
    pub is_elasticnet: bool,
    pub selection: SelectionMethod,
    pub plugin_type: PluginType,
    pub folds: usize,
    pub alllambdas: bool,
    pub serule: bool,
    pub no_min_policy: NoMinPolicy,
    pub adapt_steps: usize,
    pub adapt_init: AdaptiveInit,
    pub adapt_power: f64,
    pub bic_postselection: bool,
    pub alphas: Vec<f64>,
    pub crossgrid: CrossGridMode,
    pub n_grid: usize,
    pub ratio: Option<f64>,
    pub min_lambda: Option<f64>,
    pub stop: f64,
    pub cv_tol: f64,
    pub bic_tol: f64,
    pub tol: f64,
    pub dtol: Option<f64>,
    pub noconstant: bool,
    pub rseed: Option<u64>,
    pub offset_var: Option<String>,
    pub exposure_var: Option<String>,
    pub cluster_var: Option<String>,
    pub penalty_wt: Option<Vec<f64>>,
    pub nolog: bool,
}

impl LassoFitConfig {
    pub fn default_for(model: LassoModel, is_sqrtlasso: bool, is_elasticnet: bool) -> Self {
        let plugin_type = match model {
            LassoModel::Logit => PluginType::Logit,
            LassoModel::Poisson => PluginType::Poisson,
            _ => PluginType::Heteroskedastic,
        };
        let alphas = if is_elasticnet {
            vec![1.0, 0.75, 0.5]
        } else {
            vec![1.0]
        };
        Self {
            model,
            is_sqrtlasso,
            is_elasticnet,
            selection: SelectionMethod::Cv,
            plugin_type,
            folds: 10,
            alllambdas: false,
            serule: false,
            no_min_policy: NoMinPolicy::StopOk,
            adapt_steps: 2,
            adapt_init: AdaptiveInit::Lasso,
            adapt_power: 1.0,
            bic_postselection: false,
            alphas,
            crossgrid: CrossGridMode::Augmented,
            n_grid: 100,
            ratio: None,
            min_lambda: None,
            stop: 1e-5,
            cv_tol: 1e-3,
            bic_tol: 1e-2,
            tol: 1e-7,
            dtol: None,
            noconstant: false,
            rseed: None,
            offset_var: None,
            exposure_var: None,
            cluster_var: None,
            penalty_wt: None,
            nolog: false,
        }
    }

    pub fn default_inference_for(model: LassoModel) -> Self {
        let mut cfg = Self::default_for(model, false, false);
        cfg.selection = SelectionMethod::Plugin;
        cfg.nolog = true;
        cfg
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GridEntry {
    pub id: usize,
    pub step: usize,
    pub alpha: f64,
    pub lambda: f64,
    pub display_lambda: f64,
    pub n_nonzero: usize,
    pub r2_in: f64,
    pub r2_os: Option<f64>,
    pub cvm: Option<f64>,
    pub cv_se: Option<f64>,
    pub bic: Option<f64>,
    pub dev: f64,
    pub dev_ratio: f64,
    pub l1_norm: f64,
    pub l1_norm_raw: f64,
    pub l2_norm: f64,
    pub beta_std: Vec<f64>,
    pub beta_raw: Vec<f64>,
    pub intercept_raw: f64,
    pub active_indices: Vec<usize>,
    pub post_beta_raw: Option<Vec<f64>>,
    pub post_intercept: Option<f64>,
    pub post_active_indices: Option<Vec<usize>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SubLasso {
    pub label: String,
    pub depvar: String,
    pub xfold: Option<usize>,
    pub resample: Option<usize>,
    pub model: LassoModel,
    pub is_sqrtlasso: bool,
    pub is_elasticnet: bool,
    pub selection: SelectionMethod,
    pub plugin_type: Option<PluginType>,
    pub n_obs: usize,
    pub n_clust: Option<usize>,
    pub n_alwaysvars: usize,
    pub always_names: Vec<String>,
    pub term_names: Vec<String>,
    pub term_specs: Vec<LassoTermSpec>,
    pub omitted_names: Vec<String>,
    pub noconstant: bool,
    pub offset_var: Option<String>,
    pub exposure_var: Option<String>,
    pub weight_var: Option<String>,
    pub weight_type: Option<String>,
    pub cluster_var: Option<String>,
    pub x_means: Vec<f64>,
    pub x_sds: Vec<f64>,
    pub y_mean: f64,
    pub grid: Vec<GridEntry>,
    pub id_sel: usize,
    pub id_cv: Option<usize>,
    pub id_serule: Option<usize>,
    pub id_bic: Option<usize>,
    pub alpha_sel: f64,
    pub alpha_cv: Option<f64>,
    pub alphas: Vec<f64>,
    pub lambda_gmax: f64,
    pub lambda_gmin: f64,
    pub lambda_last: f64,
    pub n_folds: usize,
    pub n_steps: usize,
    pub selection_criterion: String,
    pub stopped_early: bool,
    pub cox_base_times: Vec<f64>,
    pub cox_base_h0: Vec<f64>,
    pub cox_base_cum_h0: Vec<f64>,
    pub cox_base_s0: Vec<f64>,
    #[serde(default)]
    pub cox_post_h0: Vec<f64>,
    #[serde(default)]
    pub cox_post_cum_h0: Vec<f64>,
    #[serde(default)]
    pub cox_post_s0: Vec<f64>,
    #[serde(default)]
    pub fit_n_rows: usize,
    #[serde(default)]
    pub fit_depvar_checksum: u64,
    #[serde(default)]
    pub stop: f64,
    #[serde(default)]
    pub crossgrid: String,
    pub est_rows: Vec<usize>,
}

/// Deterministic FNV-1a checksum of dataset shape and depvar values on `est_rows`.
pub fn dataset_depvar_checksum(ds: &Dataset, depvar: &str, est_rows: &[usize]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    let mut mix = |bytes: &[u8]| {
        for &b in bytes {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    };
    mix(&(ds.row_count() as u64).to_le_bytes());
    mix(&(est_rows.len() as u64).to_le_bytes());
    mix(depvar.as_bytes());
    let col_opt = ds.variable_index(depvar);
    if let Some(col) = col_opt {
        for &r in est_rows {
            if let Some(row) = ds.rows.get(r) {
                match row[col].as_number() {
                    Some(v) => {
                        mix(&[1]);
                        let norm = if v == 0.0 { 0.0 } else { v };
                        mix(&norm.to_bits().to_le_bytes());
                    }
                    None => mix(&[0]),
                }
            } else {
                mix(&[2]);
            }
        }
    } else {
        mix(&[255]);
    }
    h
}

impl SubLasso {
    pub fn selected_entry(&self) -> Option<&GridEntry> {
        self.grid
            .iter()
            .find(|g| g.id == self.id_sel)
            .or_else(|| self.grid.last())
    }

    pub fn selected_var_names(&self) -> Vec<String> {
        let Some(g) = self.selected_entry() else {
            return Vec::new();
        };
        g.active_indices
            .iter()
            .filter_map(|&idx| self.term_names.get(idx).cloned())
            .collect()
    }

    /// Predict linear index (xb) on a dataset using penalized or postselection coefficients.
    pub fn predict_xb(
        &self,
        ds: &Dataset,
        row_idx: usize,
        postselection: bool,
        nooffset: bool,
    ) -> Option<f64> {
        let g = self.selected_entry()?;
        let mut eta = if !nooffset {
            if let Some(ref ov) = self.offset_var {
                let col = ds.variable_index(ov)?;
                ds.rows[row_idx][col].as_number()?
            } else if let Some(ref ev) = self.exposure_var {
                let col = ds.variable_index(ev)?;
                let v = ds.rows[row_idx][col].as_number()?;
                if v <= 0.0 {
                    return None;
                }
                v.ln()
            } else {
                0.0
            }
        } else {
            0.0
        };
        if postselection {
            let (Some(ref pb), Some(pi), Some(ref act)) = (
                &g.post_beta_raw,
                g.post_intercept,
                &g.post_active_indices,
            ) else {
                return None;
            };
            eta += if self.model == LassoModel::Cox { 0.0 } else { pi };
            for (k, &idx) in act.iter().enumerate() {
                let xv = self.term_specs[idx].eval_on_dataset(ds, row_idx)?;
                eta += pb[k] * xv;
            }
            return Some(eta);
        }
        eta += if self.model == LassoModel::Cox {
            0.0
        } else {
            g.intercept_raw
        };
        for &idx in &g.active_indices {
            let b = g.beta_raw[idx];
            if b != 0.0 {
                let xv = self.term_specs[idx].eval_on_dataset(ds, row_idx)?;
                eta += b * xv;
            }
        }
        Some(eta)
    }

    pub fn format_e_b_names(&self) -> Vec<String> {
        let mut names = self.term_names.clone();
        if !self.noconstant && self.model != LassoModel::Cox {
            names.push("_cons".to_string());
        }
        names
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InferenceMeta {
    pub varsofinterest: Vec<String>,
    pub endog_vars: Vec<String>,
    pub exog_vars: Vec<String>,
    pub controls_names: Vec<String>,
    pub controls_specs: Vec<LassoTermSpec>,
    pub controls_always_count: usize,
    pub inst_names: Vec<String>,
    pub inst_specs: Vec<LassoTermSpec>,
    pub voi_names: Vec<String>,
    pub voi_specs: Vec<LassoTermSpec>,
    /// All VOI display names including omitted base levels (for coef table display).
    pub voi_display_names: Vec<String>,
    /// True if display entry is a base level (`b`).
    pub voi_is_base: Vec<bool>,
    pub controls_sel_names: Vec<String>,
    pub inst_sel_names: Vec<String>,
    pub k_controls: usize,
    pub k_controls_sel: usize,
    pub k_inst: usize,
    pub k_inst_sel: usize,
    pub vce_type: String,
    pub vcetype_label: String,
    pub clustvar: Option<String>,
    pub offset_var: Option<String>,
    pub exposure_var: Option<String>,
    pub semi: bool,
    pub technique: String,
    pub k_folds: usize,
    pub k_resample: usize,
    pub missingok: bool,
    pub n_obs: usize,
    pub n_clust: Option<usize>,
    pub e_b: Vec<f64>,
    pub e_v: Vec<Vec<f64>>,
    pub wald_chi2: f64,
    pub wald_df: usize,
    pub wald_p: f64,
    pub default_eform_label: Option<String>,
    pub est_rows: Vec<usize>,
    #[serde(default)]
    pub lasso_rows: Vec<usize>,
    #[serde(default)]
    pub base_rows: Vec<usize>,
    #[serde(default)]
    pub xpo_folds: Vec<Vec<usize>>,
    #[serde(default)]
    pub fit_n_rows: usize,
    #[serde(default)]
    pub fit_depvar_checksum: u64,
    pub rseed: Option<u64>,
    pub global_cfg: LassoFitConfig,
    pub per_var_cfgs: Vec<(String, LassoFitConfig)>,
    pub controls_raw_tokens: Vec<String>,
    pub inst_raw_tokens: Vec<String>,
    pub voi_raw_tokens: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LassoState {
    pub cmd: LassoCmdKind,
    pub cmdline: String,
    pub depvar: String,
    pub main: Option<SubLasso>,
    pub sub_lassos: Vec<SubLasso>,
    pub inference: Option<InferenceMeta>,
}

impl LassoState {
    pub fn find_sub(
        &self,
        for_var: Option<&str>,
        xfold: Option<usize>,
        resample: Option<usize>,
    ) -> Result<&SubLasso, String> {
        if let Some(ref m) = self.main {
            if for_var.is_none() && xfold.is_none() && resample.is_none() {
                return Ok(m);
            }
            if let Some(fv) = for_var {
                if fv.eq_ignore_ascii_case(&m.depvar) || fv.eq_ignore_ascii_case(&m.label) {
                    return Ok(m);
                }
                return Err(crate::errors::rc_err(
                    198,
                    format!("for({fv}) not found in {} estimation results", self.cmd.as_str()),
                ));
            }
            return Ok(m);
        }
        let fv = for_var.ok_or_else(|| {
            crate::errors::rc_err(
                198,
                format!("option for() required after {}", self.cmd.as_str()),
            )
        })?;
        let target_res = if self.cmd.is_xpo() {
            let inf = self.inference.as_ref();
            if inf.is_some_and(|i| i.k_resample > 1) {
                Some(resample.ok_or_else(|| {
                    crate::errors::rc_err(198, "option resample() required after xpo with resample()")
                })?)
            } else {
                resample.or(Some(1))
            }
        } else {
            None
        };
        let target_xf = if self.cmd.is_xpo() {
            Some(xfold.ok_or_else(|| {
                crate::errors::rc_err(198, "option xfold() required after xpo command")
            })?)
        } else {
            None
        };
        self.sub_lassos
            .iter()
            .find(|s| {
                s.label.eq_ignore_ascii_case(fv)
                    && (target_xf.is_none() || s.xfold == target_xf)
                    && (target_res.is_none() || s.resample == target_res)
            })
            .ok_or_else(|| {
                crate::errors::rc_err(
                    111,
                    format!("lasso for {fv} not found"),
                )
            })
    }

    pub fn find_sub_mut(
        &mut self,
        for_var: Option<&str>,
        xfold: Option<usize>,
        resample: Option<usize>,
    ) -> Result<&mut SubLasso, String> {
        if let Some(m) = self.main.as_mut() {
            if let Some(fv) = for_var {
                if !fv.eq_ignore_ascii_case(&m.depvar) && !fv.eq_ignore_ascii_case(&m.label) {
                    return Err(crate::errors::rc_err(
                        198,
                        format!("for({fv}) not found in {} estimation results", self.cmd.as_str()),
                    ));
                }
            }
            return Ok(m);
        }
        let fv = for_var.ok_or_else(|| {
            crate::errors::rc_err(
                198,
                format!("option for() required after {}", self.cmd.as_str()),
            )
        })?;
        let target_res = if self.cmd.is_xpo() {
            let inf = self.inference.as_ref();
            if inf.is_some_and(|i| i.k_resample > 1) {
                Some(resample.ok_or_else(|| {
                    crate::errors::rc_err(198, "option resample() required after xpo with resample()")
                })?)
            } else {
                resample.or(Some(1))
            }
        } else {
            None
        };
        let target_xf = if self.cmd.is_xpo() {
            Some(xfold.ok_or_else(|| {
                crate::errors::rc_err(198, "option xfold() required after xpo command")
            })?)
        } else {
            None
        };
        let pos = self
            .sub_lassos
            .iter()
            .position(|s| {
                s.label.eq_ignore_ascii_case(fv)
                    && (target_xf.is_none() || s.xfold == target_xf)
                    && (target_res.is_none() || s.resample == target_res)
            })
            .ok_or_else(|| crate::errors::rc_err(111, format!("lasso for {fv} not found")))?;
        Ok(&mut self.sub_lassos[pos])
    }
}

/// Split `[(alwaysvars)] othervars` tokens. Handles `(a b c) d e` and `($macro) d e`
/// where parentheses may be standalone tokens or attached to the first/last word.
pub fn split_always_and_other(tokens: &[String]) -> Result<(Vec<String>, Vec<String>), String> {
    if tokens.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let joined = tokens.join(" ");
    let trimmed = joined.trim();
    if !trimmed.starts_with('(') {
        return Ok((Vec::new(), tokens.to_vec()));
    }
    // Find matching ')' for the leading '('
    let mut depth = 0usize;
    let mut end_idx = None;
    for (idx, ch) in trimmed.char_indices() {
        if ch == '(' {
            depth += 1;
        } else if ch == ')' {
            depth -= 1;
            if depth == 0 {
                end_idx = Some(idx);
                break;
            }
        }
    }
    let Some(close) = end_idx else {
        return Err(crate::errors::rc_err(198, "unmatched '(' in alwaysvars"));
    };
    let always_str = trimmed[1..close].trim();
    let other_str = trimmed[close + 1..].trim();
    let split_preserving_parens = |s: &str| -> Vec<String> {
        let mut out = Vec::new();
        let mut cur = String::new();
        let mut d = 0usize;
        for ch in s.chars() {
            if ch == '(' {
                d += 1;
                cur.push(ch);
            } else if ch == ')' {
                d = d.saturating_sub(1);
                cur.push(ch);
            } else if ch.is_whitespace() && d == 0 {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            } else {
                cur.push(ch);
            }
        }
        if !cur.is_empty() {
            out.push(cur);
        }
        out
    };
    Ok((
        split_preserving_parens(always_str),
        split_preserving_parens(other_str),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_always_basic() {
        let toks: Vec<String> = vec!["(x1", "x2)", "x3", "x4"]
            .into_iter()
            .map(String::from)
            .collect();
        let (a, o) = split_always_and_other(&toks).unwrap();
        assert_eq!(a, vec!["x1", "x2"]);
        assert_eq!(o, vec!["x3", "x4"]);

        let toks2: Vec<String> = vec!["(i.group)", "i.(f1-f3)", "x1"]
            .into_iter()
            .map(String::from)
            .collect();
        let (a2, o2) = split_always_and_other(&toks2).unwrap();
        assert_eq!(a2, vec!["i.group"]);
        assert_eq!(o2, vec!["i.(f1-f3)", "x1"]);
    }

    #[test]
    fn lasso_state_toml_roundtrip() {
        let sub = SubLasso {
            label: "q104".to_string(),
            depvar: "q104".to_string(),
            xfold: None,
            resample: None,
            model: LassoModel::Linear,
            is_sqrtlasso: false,
            is_elasticnet: false,
            selection: SelectionMethod::Plugin,
            plugin_type: Some(PluginType::Heteroskedastic),
            n_obs: 100,
            n_clust: None,
            n_alwaysvars: 1,
            always_names: vec!["x0".to_string()],
            term_names: vec!["x0".to_string(), "x1".to_string()],
            term_specs: vec![
                LassoTermSpec::Continuous("x0".to_string()),
                LassoTermSpec::Indicator {
                    var: "g".to_string(),
                    level: 1.0,
                },
            ],
            omitted_names: vec!["0.g".to_string()],
            noconstant: false,
            offset_var: None,
            exposure_var: None,
            weight_var: None,
            weight_type: None,
            cluster_var: None,
            x_means: vec![0.0, 0.5],
            x_sds: vec![1.0, 0.5],
            y_mean: 2.0,
            grid: vec![GridEntry {
                id: 1,
                step: 1,
                alpha: 1.0,
                lambda: 0.1470747,
                display_lambda: 0.1470747,
                n_nonzero: 2,
                r2_in: 0.25,
                r2_os: None,
                cvm: None,
                cv_se: None,
                bic: Some(500.5),
                dev: 1.5,
                dev_ratio: 0.25,
                l1_norm: 0.8,
                l1_norm_raw: 0.9,
                l2_norm: 0.6,
                beta_std: vec![0.5, -0.3],
                beta_raw: vec![0.5, -0.6],
                intercept_raw: 2.3,
                active_indices: vec![0, 1],
                post_beta_raw: Some(vec![0.55, -0.65]),
                post_intercept: Some(2.25),
                post_active_indices: Some(vec![0, 1]),
            }],
            id_sel: 1,
            id_cv: None,
            id_serule: None,
            id_bic: Some(1),
            alpha_sel: 1.0,
            alpha_cv: None,
            alphas: vec![1.0],
            lambda_gmax: 0.1470747,
            lambda_gmin: 0.1470747,
            lambda_last: 0.1470747,
            n_folds: 0,
            n_steps: 1,
            selection_criterion: "plugin".to_string(),
            stopped_early: false,
            cox_base_times: Vec::new(),
            cox_base_h0: Vec::new(),
            cox_base_cum_h0: Vec::new(),
            cox_base_s0: Vec::new(),
            cox_post_h0: Vec::new(),
            cox_post_cum_h0: Vec::new(),
            cox_post_s0: Vec::new(),
            fit_n_rows: 0,
            fit_depvar_checksum: 0,
            stop: 1e-5,
            crossgrid: "augmented".to_string(),
            est_rows: vec![0, 1, 2],
        };
        let state = LassoState {
            cmd: LassoCmdKind::Lasso,
            cmdline: "lasso linear q104 (x0) i.g, selection(plugin)".to_string(),
            depvar: "q104".to_string(),
            main: Some(sub),
            sub_lassos: Vec::new(),
            inference: None,
        };
        let encoded = toml::to_string(&state).expect("serialize LassoState to TOML");
        let decoded: LassoState = toml::from_str(&encoded).expect("deserialize LassoState from TOML");
        assert_eq!(decoded.cmd, LassoCmdKind::Lasso);
        assert_eq!(decoded.depvar, "q104");
        let dm = decoded.main.unwrap();
        assert_eq!(dm.id_sel, 1);
        assert_eq!(dm.omitted_names, vec!["0.g".to_string()]);
        assert_eq!(dm.grid.len(), 1);
        assert!((dm.grid[0].lambda - 0.1470747).abs() < 1e-12);
        assert_eq!(dm.grid[0].post_active_indices, Some(vec![0, 1]));
    }
}
