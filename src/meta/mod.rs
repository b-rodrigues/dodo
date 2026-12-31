#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, clippy::explicit_into_iter_loop, dead_code)]
//! Stata 19 `[META]` Meta-Analysis engine.
//!
//! All declaration metadata is read directly from and written directly to
//! Stata's `_dta[_meta_*]` dataset characteristics and `_meta_*` system
//! variables so that pre-declared `.dta` files (such as `bcgset.dta`,
//! `pupiliqset.dta`, and `nsaidsset.dta`) work transparently with `preserve`,
//! `restore`, `save`, `use`, and frames.

pub mod bias;
pub mod esize;
pub mod meregress;
pub mod mvregress;
pub mod plots;
pub mod psycorr;
pub mod regress;
pub mod summarize;

use dta::stata::dta::characteristic::CharacteristicTarget;
use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{default_format, Cell, Dataset, VariableMeta};
use crate::errors::rc_err;
use crate::regression::{invert_matrix, normal_inv_cdf};

pub const META_MARKER: &str = "_meta_ds_1";
pub const METAPSYCH_MARKER: &str = "_metapsych_ds_1";

pub fn is_meta_sysvar(name: &str) -> bool {
    name.starts_with("_meta_")
}

pub fn get_char(ds: &Dataset, name: &str) -> Option<String> {
    ds.characteristics
        .iter()
        .find(|c| c.target() == &CharacteristicTarget::Dataset && c.name() == name)
        .map(|c| c.value().to_string())
        .filter(|s| !s.is_empty())
}

pub fn set_char(ds: &mut Dataset, name: &str, value: &str) -> Result<(), String> {
    ds.set_characteristic(CharacteristicTarget::Dataset, name, value)
}

pub fn clear_meta_chars(ds: &mut Dataset) {
    ds.characteristics
        .retain(|c| !(c.target() == &CharacteristicTarget::Dataset && c.name().starts_with("_meta_")));
}

pub fn clear_meta_vars(ds: &mut Dataset) {
    let keep: Vec<usize> = ds
        .variables
        .iter()
        .enumerate()
        .filter(|(_, v)| !is_meta_sysvar(&v.name))
        .map(|(i, _)| i)
        .collect();
    if keep.len() == ds.variables.len() {
        return;
    }
    ds.variables = keep.iter().map(|&i| ds.variables[i].clone()).collect();
    for row in &mut ds.rows {
        let new_row = keep.iter().map(|&i| row[i].clone()).collect();
        *row = new_row;
    }
}

pub fn clear_meta_all(ds: &mut Dataset) {
    clear_meta_chars(ds);
    clear_meta_vars(ds);
}

pub fn set_or_replace_num_var(
    ds: &mut Dataset,
    name: &str,
    vtype: VariableType,
    label: &str,
    values: Vec<f64>,
) -> Result<(), String> {
    let fmt = match vtype {
        VariableType::Byte => "%8.0g",
        VariableType::Int | VariableType::Long => "%9.0g",
        VariableType::Float => "%9.0g",
        VariableType::Double => "%10.0g",
        _ => default_format(vtype),
    };
    let cells: Vec<Cell> = values
        .into_iter()
        .map(|v| if v.is_finite() { Cell::Number(v) } else { Cell::Missing })
        .collect();
    if let Some(idx) = ds.variable_index(name) {
        ds.variables[idx].storage_type = vtype;
        ds.variables[idx].format = fmt.to_string();
        ds.variables[idx].label = label.to_string();
        for (r, c) in ds.rows.iter_mut().zip(cells) {
            r[idx] = c;
        }
    } else {
        ds.variables.push(VariableMeta {
            name: name.to_string(),
            storage_type: vtype,
            format: fmt.to_string(),
            label: label.to_string(),
            value_label: String::new(),
        });
        for (r, c) in ds.rows.iter_mut().zip(cells) {
            r.push(c);
        }
    }
    Ok(())
}

pub fn set_or_replace_str_var(
    ds: &mut Dataset,
    name: &str,
    label: &str,
    values: Vec<String>,
) -> Result<(), String> {
    let max_len = values.iter().map(|s| s.len()).max().unwrap_or(1).clamp(1, 2045);
    let vtype = VariableType::FixedString(max_len as u16);
    let fmt = format!("%{max_len}s");
    let cells: Vec<Cell> = values.into_iter().map(Cell::String).collect();
    if let Some(idx) = ds.variable_index(name) {
        ds.variables[idx].storage_type = vtype;
        ds.variables[idx].format = fmt;
        ds.variables[idx].label = label.to_string();
        for (r, c) in ds.rows.iter_mut().zip(cells) {
            r[idx] = c;
        }
    } else {
        ds.variables.push(VariableMeta {
            name: name.to_string(),
            storage_type: vtype,
            format: fmt,
            label: label.to_string(),
            value_label: String::new(),
        });
        for (r, c) in ds.rows.iter_mut().zip(cells) {
            r.push(c);
        }
    }
    Ok(())
}

pub fn read_num_col(ds: &Dataset, name: &str) -> Result<Vec<f64>, String> {
    let idx = ds
        .column_index(name)
        .map_err(|_| rc_err(111, format!("variable {name} not found")))?;
    if !matches!(
        ds.variables[idx].storage_type,
        VariableType::Byte
            | VariableType::Int
            | VariableType::Long
            | VariableType::Float
            | VariableType::Double
    ) {
        return Err(rc_err(109, format!("type mismatch: {name} must be numeric")));
    }
    Ok(ds
        .rows
        .iter()
        .map(|row| match row[idx] {
            Cell::Number(v) if v.is_finite() => v,
            _ => f64::NAN,
        })
        .collect())
}

pub fn read_str_col(ds: &Dataset, name: &str) -> Result<Vec<String>, String> {
    let idx = ds
        .column_index(name)
        .map_err(|_| rc_err(111, format!("variable {name} not found")))?;
    Ok(ds
        .rows
        .iter()
        .map(|row| match &row[idx] {
            Cell::String(s) => s.clone(),
            Cell::Number(v) if v.is_finite() => format!("{v}"),
            _ => ".".to_string(),
        })
        .collect())
}

/// Format a numeric cell with value label if attached (for subgroup / study labels).
pub fn read_group_labels(ds: &Dataset, varname: &str) -> Result<(Vec<String>, Vec<String>), String> {
    let idx = ds
        .column_index(varname)
        .map_err(|_| rc_err(111, format!("variable {varname} not found")))?;
    let vmeta = &ds.variables[idx];
    let vl_name = &vmeta.value_label;
    let vl_map: Option<std::collections::HashMap<i32, String>> = if !vl_name.is_empty() {
        ds.value_labels
            .iter()
            .find(|s| s.name() == vl_name)
            .map(|s| {
                s.entries()
                    .iter()
                    .map(|e| (e.value(), e.label().to_string()))
                    .collect()
            })
    } else {
        None
    };
    let mut raw_keys = Vec::with_capacity(ds.row_count());
    let mut display_labels = Vec::with_capacity(ds.row_count());
    for row in &ds.rows {
        match &row[idx] {
            Cell::String(s) => {
                raw_keys.push(s.clone());
                display_labels.push(s.clone());
            }
            Cell::Number(v) if v.is_finite() => {
                raw_keys.push(format!("{v:.15}"));
                if let Some(ref map) = vl_map {
                    let iv = v.round() as i32;
                    if (v - iv as f64).abs() < 1e-9 {
                        if let Some(lbl) = map.get(&iv) {
                            display_labels.push(lbl.clone());
                            continue;
                        }
                    }
                }
                if (v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
                    display_labels.push(format!("{}", v.round() as i64));
                } else {
                    display_labels.push(format!("{v}"));
                }
            }
            _ => {
                raw_keys.push(String::new());
                display_labels.push(String::new());
            }
        }
    }
    Ok((raw_keys, display_labels))
}

pub fn stata_abbrev(input: &str, full: &str, min_len: usize) -> bool {
    let il = input.trim().to_ascii_lowercase();
    let fl = full.to_ascii_lowercase();
    il.len() >= min_len && il.len() <= fl.len() && fl.starts_with(&il)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MetaModel {
    Random,
    Fixed,
    Common,
}

impl MetaModel {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Random => "random",
            Self::Fixed => "fixed",
            Self::Common => "common",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Self::Random => "Random effects",
            Self::Fixed => "Fixed effects",
            Self::Common => "Common effect",
        }
    }
    pub fn header_label(self) -> &'static str {
        match self {
            Self::Random => "Random-effects model",
            Self::Fixed => "Fixed-effects model",
            Self::Common => "Common-effect model",
        }
    }
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "random" => Some(Self::Random),
            "fixed" => Some(Self::Fixed),
            "common" => Some(Self::Common),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MetaMethod {
    Reml,
    Mle,
    Ebayes,
    Dlaird,
    Sjonkman,
    Hedges,
    Hschmidt,
    Icma,
    InvVariance,
    Mhaenszel,
    Peto,
}

impl MetaMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Reml => "reml",
            Self::Mle => "mle",
            Self::Ebayes => "ebayes",
            Self::Dlaird => "dlaird",
            Self::Sjonkman => "sjonkman",
            Self::Hedges => "hedges",
            Self::Hschmidt => "hschmidt",
            Self::Icma => "icma",
            Self::InvVariance => "invvariance",
            Self::Mhaenszel => "mhaenszel",
            Self::Peto => "peto",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Self::Reml => "REML",
            Self::Mle => "ML",
            Self::Ebayes => "Empirical Bayes",
            Self::Dlaird => "DerSimonian-Laird",
            Self::Sjonkman => "Sidik-Jonkman",
            Self::Hedges => "Hedges",
            Self::Hschmidt => "Hunter-Schmidt",
            Self::Icma => "Individual-correction MA",
            Self::InvVariance => "Inverse-variance",
            Self::Mhaenszel => "Mantel-Haenszel",
            Self::Peto => "Peto",
        }
    }
    pub fn setting_label(self, is_barebones: bool) -> &'static str {
        match self {
            Self::Icma if is_barebones => "Bare-bones meta-analysis",
            Self::Icma => "Individual-correction meta-analysis",
            _ => self.label(),
        }
    }
    pub fn parse_re(s: &str) -> Option<Self> {
        let t = s.trim().to_ascii_lowercase();
        if t.is_empty() || stata_abbrev(&t, "reml", 3) {
            Some(Self::Reml)
        } else if stata_abbrev(&t, "mle", 2) {
            Some(Self::Mle)
        } else if stata_abbrev(&t, "ebayes", 2) || t == "pm" || stata_abbrev(&t, "paulemandel", 5) {
            Some(Self::Ebayes)
        } else if stata_abbrev(&t, "dlaird", 2) {
            Some(Self::Dlaird)
        } else if stata_abbrev(&t, "sjonkman", 2) {
            Some(Self::Sjonkman)
        } else if stata_abbrev(&t, "hedges", 2) {
            Some(Self::Hedges)
        } else if stata_abbrev(&t, "hschmidt", 2) {
            Some(Self::Hschmidt)
        } else if stata_abbrev(&t, "icma", 4) {
            Some(Self::Icma)
        } else {
            None
        }
    }
    pub fn parse_cefe(s: &str) -> Option<Self> {
        let t = s.trim().to_ascii_lowercase();
        if t.is_empty() || stata_abbrev(&t, "invvariance", 3) || stata_abbrev(&t, "ivariance", 2) || t == "iv" {
            Some(Self::InvVariance)
        } else if stata_abbrev(&t, "mhaenszel", 2) || t == "mh" {
            Some(Self::Mhaenszel)
        } else if stata_abbrev(&t, "peto", 4) {
            Some(Self::Peto)
        } else {
            None
        }
    }
    pub fn parse_any(s: &str) -> Option<Self> {
        Self::parse_re(s).or_else(|| Self::parse_cefe(s))
    }
}

#[derive(Debug, Clone)]
pub struct MetaSettings {
    pub is_psycorr: bool,
    pub is_barebones: bool,
    pub k: usize,
    pub datatype: String,
    pub datavars: String,
    pub estype: String,
    pub eslabel: String,
    pub esvar: String,
    pub sevar: String,
    pub cilvar: Option<String>,
    pub ciuvar: Option<String>,
    pub civarlevel: f64,
    pub studylabel_var: Option<String>,
    pub studysize_var: Option<String>,
    pub model: MetaModel,
    pub method: MetaMethod,
    pub level: f64,
    pub nometashow: bool,
    pub zcadj: Option<String>,
    pub zcvalue: Option<String>,
    pub zcopt: Option<String>,
    pub esopt_exact: bool,
    pub esopt_holkinse: bool,
    pub esopt_unequal: bool,
    pub setcmdline: String,
    // Raw binary/proportion/continuous var names
    pub n11var: Option<String>,
    pub n12var: Option<String>,
    pub n21var: Option<String>,
    pub n22var: Option<String>,
    pub nsvar: Option<String>,
    pub nvar: Option<String>,
    pub rvar: Option<String>,
    pub n1var: Option<String>,
    pub m1var: Option<String>,
    pub sd1var: Option<String>,
    pub n2var: Option<String>,
    pub m2var: Option<String>,
    pub sd2var: Option<String>,
    // Psycorr metadata
    pub psy_rrtype: Option<String>,
    pub psy_xrel: Option<String>,
    pub psy_yrel: Option<String>,
    pub psy_ux: Option<String>,
    pub psy_uy: Option<String>,
    pub psy_nu: Option<String>,
    pub psy_dich: bool,
    pub psy_small: bool,
}

impl MetaSettings {
    pub fn from_dataset(ds: &Dataset) -> Result<Self, String> {
        let marker = get_char(ds, "_meta_marker")
            .ok_or_else(|| rc_err(119, "data not meta set\n    Use meta set, meta esize, or meta psycorr to declare data as meta data."))?;
        let is_psycorr = marker == METAPSYCH_MARKER;
        let k = get_char(ds, "_meta_K")
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or_else(|| ds.row_count());
        let datatype = get_char(ds, "_meta_datatype").unwrap_or_else(|| "Generic".to_string());
        let datavars = get_char(ds, "_meta_datavars").unwrap_or_default();
        let estype = get_char(ds, "_meta_estype").unwrap_or_else(|| "Generic".to_string());
        let eslabel = get_char(ds, "_meta_eslabel").unwrap_or_else(|| "Effect size".to_string());
        let esvar = get_char(ds, "_meta_esvardb")
            .or_else(|| get_char(ds, "_meta_esvar"))
            .unwrap_or_else(|| "_meta_es".to_string());
        let sevar = get_char(ds, "_meta_sevar")
            .filter(|_| get_char(ds, "_meta_cilvar").is_none())
            .unwrap_or_else(|| "_meta_se".to_string());
        let cilvar = get_char(ds, "_meta_cilvar");
        let ciuvar = get_char(ds, "_meta_ciuvar");
        let civarlevel = get_char(ds, "_meta_civarlevel")
            .and_then(|s| s.parse::<f64>().ok())
            .unwrap_or(95.0);
        let studylabel_var = get_char(ds, "_meta_studylabel").filter(|s| s != "Generic");
        let studysize_var = get_char(ds, "_meta_studysize");
        let model = get_char(ds, "_meta_model")
            .and_then(|s| MetaModel::parse(&s))
            .unwrap_or(MetaModel::Random);
        let method_raw = get_char(ds, "_meta_method").unwrap_or_else(|| {
            if is_psycorr {
                "icma".to_string()
            } else if model == MetaModel::Random {
                "reml".to_string()
            } else {
                "invvariance".to_string()
            }
        });
        let method = MetaMethod::parse_any(&method_raw).unwrap_or(if is_psycorr {
            MetaMethod::Icma
        } else {
            MetaMethod::Reml
        });
        let level = get_char(ds, "_meta_level")
            .and_then(|s| s.parse::<f64>().ok())
            .unwrap_or(95.0);
        let nometashow = get_char(ds, "_meta_show")
            .map(|s| s.eq_ignore_ascii_case("nometashow"))
            .unwrap_or(false);
        let zcadj = get_char(ds, "_meta_zcadj");
        let zcvalue = get_char(ds, "_meta_zcvalue");
        let zcopt = get_char(ds, "_meta_zcopt");
        let esopt_exact = get_char(ds, "_meta_esopt_exact").is_some();
        let esopt_holkinse = get_char(ds, "_meta_esopt_holkinse").is_some();
        let esopt_unequal = get_char(ds, "_meta_esopt_unequal").is_some();
        let setcmdline = get_char(ds, "_meta_setcmdline").unwrap_or_default();
        let psy_rrtype = get_char(ds, "_meta_rrtype");
        let psy_xrel = get_char(ds, "_meta_rxxr").or_else(|| get_char(ds, "_meta_rxxu")).or_else(|| get_char(ds, "_meta_rxx"));
        let psy_yrel = get_char(ds, "_meta_ryyr").or_else(|| get_char(ds, "_meta_ryyu")).or_else(|| get_char(ds, "_meta_ryy"));
        let psy_ux = get_char(ds, "_meta_ux").or_else(|| get_char(ds, "_meta_ut"));
        let psy_uy = get_char(ds, "_meta_uy").or_else(|| get_char(ds, "_meta_up"));
        let psy_nu = get_char(ds, "_meta_nu");
        let psy_dich = get_char(ds, "_meta_xdich").is_some() || get_char(ds, "_meta_ydich").is_some();
        let psy_small = get_char(ds, "_meta_small").is_some();
        let is_barebones = is_psycorr && psy_xrel.is_none() && psy_yrel.is_none() && psy_ux.is_none() && psy_uy.is_none() && !psy_dich && !psy_small;

        Ok(Self {
            is_psycorr,
            is_barebones,
            k,
            datatype,
            datavars,
            estype,
            eslabel,
            esvar,
            sevar,
            cilvar,
            ciuvar,
            civarlevel,
            studylabel_var,
            studysize_var,
            model,
            method,
            level,
            nometashow,
            zcadj,
            zcvalue,
            zcopt,
            esopt_exact,
            esopt_holkinse,
            esopt_unequal,
            setcmdline,
            n11var: get_char(ds, "_meta_n11var"),
            n12var: get_char(ds, "_meta_n12var"),
            n21var: get_char(ds, "_meta_n21var"),
            n22var: get_char(ds, "_meta_n22var"),
            nsvar: get_char(ds, "_meta_nsvar"),
            nvar: get_char(ds, "_meta_nvar"),
            rvar: get_char(ds, "_meta_rvar"),
            n1var: get_char(ds, "_meta_n1var"),
            m1var: get_char(ds, "_meta_m1var"),
            sd1var: get_char(ds, "_meta_sd1var"),
            n2var: get_char(ds, "_meta_n2var"),
            m2var: get_char(ds, "_meta_m2var"),
            sd2var: get_char(ds, "_meta_sd2var"),
            psy_rrtype,
            psy_xrel,
            psy_yrel,
            psy_ux,
            psy_uy,
            psy_nu,
            psy_dich,
            psy_small,
        })
    }

    pub fn is_meta_set(ds: &Dataset) -> bool {
        get_char(ds, "_meta_marker").is_some()
    }

    /// Return the short metashow header lines printed before meta commands.
    pub fn metashow_lines(&self) -> Vec<String> {
        let mut out = vec![
            format!("  Effect-size label: {}", self.eslabel),
            format!("        Effect size: {}", self.esvar),
            format!("          Std. err.: {}", self.sevar),
        ];
        if let Some(ref sl) = self.studylabel_var {
            out.push(format!("        Study label: {sl}"));
        }
        if self.is_psycorr && !self.is_barebones {
            let mut corr_lines = Vec::new();
            if self.psy_xrel.is_some() && self.psy_yrel.is_some() {
                corr_lines.push("Measurement errors in X and Y.".to_string());
            } else if self.psy_xrel.is_some() {
                corr_lines.push("Measurement error in X.".to_string());
            } else if self.psy_yrel.is_some() {
                corr_lines.push("Measurement error in Y.".to_string());
            }
            if let Some(ref rt) = self.psy_rrtype {
                let desc = match rt.as_str() {
                    "uvirrx" => "Univariate indirect range restriction in X.",
                    "uvirry" => "Univariate indirect range restriction in Y.",
                    "uvdrrx" => "Univariate direct range restriction in X.",
                    "uvdrry" => "Univariate direct range restriction in Y.",
                    "bvirr" => "Bivariate indirect range restriction.",
                    "bvdrr" => "Bivariate direct range restriction.",
                    _ => "",
                };
                if !desc.is_empty() {
                    corr_lines.push(desc.to_string());
                }
            }
            for (i, line) in corr_lines.iter().enumerate() {
                if i == 0 {
                    out.push(format!("     Correcting for: {line}"));
                } else {
                    out.push(format!("                     {line}"));
                }
            }
        }
        out
    }

    pub fn format_query(&self, short: bool, from_query: bool) -> Vec<String> {
        let mut out = Vec::new();
        if from_query && !self.setcmdline.is_empty() {
            out.push(format!("-> {}", self.setcmdline));
        }
        if short {
            out.push(format!("    Effect-size label: {}", self.eslabel));
            out.push(format!("     Effect-size type: {}", self.estype));
            out.push(format!("          Effect size: {}", self.esvar));
            out.push(format!("            Std. err.: {}", self.sevar));
            out.push(format!("                Model: {}", self.model.label()));
            out.push(format!("               Method: {}", self.method.label()));
            return out;
        }
        let header = if self.is_psycorr {
            if from_query {
                "Psychometric meta-analysis setting information from meta psycorr"
            } else {
                "Psychometric meta-analysis setting information"
            }
        } else if from_query {
            if self.datatype.eq_ignore_ascii_case("generic") {
                "Meta-analysis setting information from meta set"
            } else {
                "Meta-analysis setting information from meta esize"
            }
        } else {
            "Meta-analysis setting information"
        };
        out.push(header.to_string());
        out.push(String::new());
        out.push(" Study information".to_string());
        out.push(format!("    No. of studies: {}", self.k));
        out.push(format!(
            "       Study label: {}",
            self.studylabel_var.as_deref().unwrap_or("Generic")
        ));
        out.push(format!(
            "        Study size: {}",
            self.studysize_var.as_deref().unwrap_or("N/A")
        ));
        if !self.datavars.is_empty() && !self.datatype.eq_ignore_ascii_case("generic") {
            out.push(format!("      Summary data: {}", self.datavars));
        }
        out.push(String::new());
        out.push("       Effect size".to_string());
        let type_disp = if self.estype.eq_ignore_ascii_case("generic") {
            "<generic>".to_string()
        } else {
            self.estype.clone()
        };
        out.push(format!("              Type: {type_disp}"));
        out.push(format!("             Label: {}", self.eslabel));
        out.push(format!("          Variable: {}", self.esvar));
        if matches!(self.estype.as_str(), "hedgesg") {
            out.push(format!(
                "   Bias correction: {}",
                if self.esopt_exact { "Exact" } else { "Approximate" }
            ));
        }
        if let Some(ref zc) = self.zcadj {
            out.push(format!("   Zero-cells adj.: {zc}"));
        }
        out.push(String::new());
        out.push("         Precision".to_string());
        out.push(format!("         Std. err.: {}", self.sevar));
        if matches!(self.datatype.as_str(), "continuous") {
            out.push(format!(
                "    Std. err. adj.: {}",
                if self.esopt_holkinse {
                    "Hedges-Olkin"
                } else if self.esopt_unequal {
                    "Unequal"
                } else {
                    "None"
                }
            ));
        }
        if let Some(ref nu) = self.psy_nu {
            out.push(format!(" Unrestricted size: {nu}"));
        }
        out.push("                CI: [_meta_cil, _meta_ciu]".to_string());
        if let (Some(ref cl), Some(ref cu)) = (&self.cilvar, &self.ciuvar) {
            out.push(format!(
                "          CI level: {}%, controlled by level()",
                fmt_level(self.level)
            ));
            out.push(format!("           User CI: [{cl}, {cu}]"));
            out.push(format!(
                "     User CI level: {}%, controlled by civarlevel()",
                fmt_level(self.civarlevel)
            ));
        } else {
            out.push(format!("          CI level: {}%", fmt_level(self.level)));
        }
        out.push(String::new());
        out.push("  Model and method".to_string());
        out.push(format!("             Model: {}", self.model.label()));
        out.push(format!(
            "            Method: {}",
            self.method.setting_label(self.is_barebones)
        ));
        out
    }
}

pub fn fmt_level(level: f64) -> String {
    if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level}")
    }
}

pub fn z_crit(level: f64) -> f64 {
    let alpha = 1.0 - level / 100.0;
    normal_inv_cdf(1.0 - alpha / 2.0)
}

/// Format a number cleanly like Stata `%9.0g` / `%8.4f`.
pub fn fmt_stata_num(x: f64, width: usize, dec: usize) -> String {
    if !x.is_finite() {
        return format!("{:>width$}", ".");
    }
    format!("{:>width$.dec$}", x)
}

/// Symmetric Cholesky decomposition `A = L L'`. Returns `None` if not SPD.
pub fn cholesky(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if sum <= 0.0 || !sum.is_finite() {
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

/// Solve `L L' x = b` given lower-triangular Cholesky factor `L`.
pub fn cholesky_solve(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i][k] * y[k];
        }
        y[i] = s / l[i][i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in (i + 1)..n {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// Invert SPD matrix given lower-triangular Cholesky factor `L`.
pub fn cholesky_inv(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut inv = vec![vec![0.0; n]; n];
    let mut e = vec![0.0; n];
    for j in 0..n {
        e[j] = 1.0;
        let col = cholesky_solve(l, &e);
        e[j] = 0.0;
        for i in 0..n {
            inv[i][j] = col[i];
        }
    }
    inv
}

/// Log determinant of SPD matrix given Cholesky factor `L`.
pub fn cholesky_logdet(l: &[Vec<f64>]) -> f64 {
    let mut s = 0.0;
    for (i, row) in l.iter().enumerate() {
        s += row[i].ln();
    }
    2.0 * s
}

/// Matrix-vector multiply `A * v`.
pub fn mat_vec(a: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    a.iter()
        .map(|row| row.iter().zip(v.iter()).map(|(x, y)| x * y).sum())
        .collect()
}

/// Matrix-matrix multiply `A * B`.
pub fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    if m == 0 {
        return Vec::new();
    }
    let k = a[0].len();
    let n = b[0].len();
    let mut c = vec![vec![0.0; n]; m];
    for i in 0..m {
        for p in 0..k {
            let aip = a[i][p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i][j] += aip * b[p][j];
            }
        }
    }
    c
}

/// Transpose of matrix `A`.
pub fn mat_t(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    if a.is_empty() {
        return Vec::new();
    }
    let m = a.len();
    let n = a[0].len();
    let mut t = vec![vec![0.0; m]; n];
    for (i, row) in a.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            t[j][i] = val;
        }
    }
    t
}

/// Determinant of a small square matrix via Gaussian elimination with partial pivoting.
pub fn mat_det(a_in: &[Vec<f64>]) -> f64 {
    let n = a_in.len();
    if n == 0 {
        return 1.0;
    }
    if n == 1 {
        return a_in[0][0];
    }
    if n == 2 {
        return a_in[0][0] * a_in[1][1] - a_in[0][1] * a_in[1][0];
    }
    let mut a = a_in.to_vec();
    let mut det = 1.0;
    for i in 0..n {
        let mut pivot = i;
        let mut best = a[i][i].abs();
        for (r, row) in a.iter().enumerate().skip(i + 1) {
            if row[i].abs() > best {
                best = row[i].abs();
                pivot = r;
            }
        }
        if best < 1e-18 {
            return 0.0;
        }
        if pivot != i {
            a.swap(i, pivot);
            det = -det;
        }
        let diag = a[i][i];
        det *= diag;
        for r in (i + 1)..n {
            let factor = a[r][i] / diag;
            for c in (i + 1)..n {
                a[r][c] -= factor * a[i][c];
            }
        }
    }
    det
}

/// Safe matrix inverse falling back to slight ridge if nearly singular.
pub fn safe_invert(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    if let Ok(inv) = invert_matrix(a) {
        if inv.iter().all(|r| r.iter().all(|x| x.is_finite())) {
            return Ok(inv);
        }
    }
    let mut reg = a.to_vec();
    for (i, row) in reg.iter_mut().enumerate() {
        row[i] += 1e-12;
    }
    invert_matrix(&reg).map_err(|_| rc_err(506, "matrix is singular"))
}

/// Solve linear system `A x = b`.
pub fn solve_linear(a: &[Vec<f64>], b: &[f64]) -> Result<Vec<f64>, String> {
    let n = a.len();
    let mut m = a.to_vec();
    let mut rhs = b.to_vec();
    for i in 0..n {
        let mut pivot = i;
        let mut best = m[i][i].abs();
        for (r, row) in m.iter().enumerate().skip(i + 1) {
            if row[i].abs() > best {
                best = row[i].abs();
                pivot = r;
            }
        }
        if best < 1e-15 {
            return Err(rc_err(506, "singular linear system"));
        }
        if pivot != i {
            m.swap(i, pivot);
            rhs.swap(i, pivot);
        }
        let diag = m[i][i];
        for r in (i + 1)..n {
            let f = m[r][i] / diag;
            m[r][i] = 0.0;
            for c in (i + 1)..n {
                m[r][c] -= f * m[i][c];
            }
            rhs[r] -= f * rhs[i];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = rhs[i];
        for c in (i + 1)..n {
            s -= m[i][c] * x[c];
        }
        x[i] = s / m[i][i];
    }
    Ok(x)
}

/// Simple BFGS maximizer with Armijo backtracking line search.
/// Maximizes `f(x)` starting from `x0`.
pub fn bfgs_maximize<F>(
    f: F,
    x0: &[f64],
    max_iter: usize,
    tol: f64,
) -> (Vec<f64>, f64, usize, bool)
where
    F: Fn(&[f64]) -> f64,
{
    let n = x0.len();
    if n == 0 {
        return (Vec::new(), f(x0), 0, true);
    }
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    let mut h_inv = vec![vec![0.0; n]; n];
    for (i, row) in h_inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }

    let grad = |pt: &[f64], f_pt: f64| -> Vec<f64> {
        let mut g = vec![0.0; n];
        for i in 0..n {
            let step = 1e-6 * pt[i].abs().max(1.0);
            let mut xp = pt.to_vec();
            let mut xm = pt.to_vec();
            xp[i] += step;
            xm[i] -= step;
            let fp = f(&xp);
            let fm = f(&xm);
            if fp.is_finite() && fm.is_finite() {
                g[i] = (fp - fm) / (2.0 * step);
            } else if fp.is_finite() {
                g[i] = (fp - f_pt) / step;
            } else if fm.is_finite() {
                g[i] = (f_pt - fm) / step;
            } else {
                g[i] = 0.0;
            }
        }
        g
    };

    let mut g = grad(&x, fx);
    let mut converged = false;
    let mut iter = 0usize;

    for it in 0..max_iter {
        iter = it + 1;
        let gnorm: f64 = g.iter().map(|v| v.abs()).fold(0.0, f64::max);
        if gnorm < tol {
            converged = true;
            break;
        }
        let mut d = mat_vec(&h_inv, &g);
        let gd: f64 = g.iter().zip(d.iter()).map(|(a, b)| a * b).sum();
        if !gd.is_finite() || gd <= 0.0 {
            // Reset inverse Hessian to identity
            for (i, row) in h_inv.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = if i == j { 1.0 } else { 0.0 };
                }
            }
            d = g.clone();
        }
        // Clip huge steps for numerical stability
        let dmax = d.iter().map(|v| v.abs()).fold(0.0, f64::max);
        if dmax > 5.0 {
            let sc = 5.0 / dmax;
            for v in &mut d {
                *v *= sc;
            }
        }
        let slope: f64 = g.iter().zip(d.iter()).map(|(a, b)| a * b).sum();
        if slope <= 0.0 {
            converged = true;
            break;
        }
        let mut alpha = 1.0;
        let mut x_new = x.clone();
        let mut f_new = fx;
        let mut accepted = false;
        for _ in 0..40 {
            for i in 0..n {
                x_new[i] = x[i] + alpha * d[i];
            }
            let cand = f(&x_new);
            if cand.is_finite() && cand >= fx + 1e-4 * alpha * slope {
                f_new = cand;
                accepted = true;
                break;
            }
            if cand.is_finite() && cand > fx {
                f_new = cand;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Try coordinate-wise tiny step fallback before declaring convergence
            if gnorm < 1e-3 {
                converged = true;
            }
            break;
        }
        let g_new = grad(&x_new, f_new);
        let s: Vec<f64> = (0..n).map(|i| x_new[i] - x[i]).collect();
        let y: Vec<f64> = (0..n).map(|i| g_new[i] - g[i]).collect();
        // BFGS for maximization: negate y (since minimizing -f)
        let ym: Vec<f64> = y.iter().map(|v| -v).collect();
        let sy: f64 = s.iter().zip(ym.iter()).map(|(a, b)| a * b).sum();
        let df = (f_new - fx).abs();
        let dx = s.iter().map(|v| v.abs()).fold(0.0, f64::max);
        x = x_new;
        fx = f_new;
        g = g_new;
        if df < tol * fx.abs().max(1.0) && dx < 1e-6 {
            converged = true;
            break;
        }
        if sy > 1e-12 && sy.is_finite() {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0; n];
            for i in 0..n {
                hy[i] = h_inv[i].iter().zip(ym.iter()).map(|(a, b)| a * b).sum();
            }
            let yhy: f64 = ym.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let c1 = (sy + yhy) * rho * rho;
            for i in 0..n {
                for j in 0..n {
                    h_inv[i][j] += c1 * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
    }
    (x, fx, iter, converged)
}

/// Central-difference Hessian of `f` at `x`.
pub fn numeric_hessian<F>(f: F, x: &[f64]) -> Vec<Vec<f64>>
where
    F: Fn(&[f64]) -> f64,
{
    let n = x.len();
    let f0 = f(x);
    let mut h = vec![vec![0.0; n]; n];
    let eps: Vec<f64> = x.iter().map(|&v| 1e-4 * v.abs().max(1.0)).collect();
    for i in 0..n {
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        xp[i] += eps[i];
        xm[i] -= eps[i];
        let fp = f(&xp);
        let fm = f(&xm);
        h[i][i] = (fp - 2.0 * f0 + fm) / (eps[i] * eps[i]);
        for j in (i + 1)..n {
            let mut xpp = x.to_vec();
            let mut xpm = x.to_vec();
            let mut xmp = x.to_vec();
            let mut xmm = x.to_vec();
            xpp[i] += eps[i];
            xpp[j] += eps[j];
            xpm[i] += eps[i];
            xpm[j] -= eps[j];
            xmp[i] -= eps[i];
            xmp[j] += eps[j];
            xmm[i] -= eps[i];
            xmm[j] -= eps[j];
            let val = (f(&xpp) - f(&xpm) - f(&xmp) + f(&xmm)) / (4.0 * eps[i] * eps[j]);
            h[i][j] = val;
            h[j][i] = val;
        }
    }
    h
}
