//! Core Stata 19 `[ST]` Survival Analysis module.
//!
//! Organized into clean submodules:
//! - `data_mgmt`: `stset`, `streset`, `stdescribe`, `stsum`, `stvary`, `stfill`,
//!   `stgen`, `stsplit`, `stjoin`, `stbase`, `sttocc`, `sttoct`, `ctset`, `cttost`,
//!   `snapspan`, `st_is`, `st_show`, `st_ct`.
//! - `nonparam`: `sts` (`list`, `generate`, `test`, `graph`), `stci`, `ltable`,
//!   `stir`, `stmc`, `stmh`, `stptime`, `strate`, `stphplot`, `stcoxkm`,
//!   `stintphplot`, `stintcoxnp`.
//! - `cox`: `stcox` and postestimation (`predict`, `estat phtest`,
//!   `estat concordance`, `estat gofplot`).
//! - `streg`: `streg` (all 6 distributions, PH/AFT, ancillary/strata/frailty/shared)
//!   and `stcurve` support.
//! - `crreg`: `stcrreg` (Fine–Gray competing-risks regression) and postestimation.
//! - `interval`: `stintreg`, `stintcox`, `stmgintcox` and postestimation.

pub mod cox;
pub mod crreg;
pub mod data_mgmt;
pub mod interval;
pub mod nonparam;
pub mod streg;

use crate::dataset::{make_characteristic, Cell, Dataset};
use dta::stata::dta::characteristic::CharacteristicTarget;

// ---------------------------------------------------------------------------
// Dataset characteristic helpers (`_dta[name]`)
// ---------------------------------------------------------------------------

pub fn get_ds_char(ds: &Dataset, name: &str) -> Option<String> {
    ds.characteristics
        .iter()
        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name)
        .map(|c| c.value().to_string())
        .filter(|s| !s.is_empty())
}

pub fn clear_ds_char(ds: &mut Dataset, name: &str) {
    ds.characteristics
        .retain(|c| !(matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name));
}

pub fn set_ds_char(ds: &mut Dataset, name: &str, value: Option<&str>) {
    clear_ds_char(ds, name);
    if let Some(v) = value {
        if !v.is_empty() {
            if let Ok(ch) = make_characteristic(CharacteristicTarget::Dataset, name, v) {
                ds.characteristics.push(ch);
            }
        }
    }
}

pub fn clear_all_st_chars(ds: &mut Dataset) {
    ds.characteristics.retain(|c| {
        !(matches!(c.target(), CharacteristicTarget::Dataset)
            && (c.name().starts_with("st_") || c.name() == "_dta_st"))
    });
}

pub fn clear_all_ct_chars(ds: &mut Dataset) {
    ds.characteristics.retain(|c| {
        !(matches!(c.target(), CharacteristicTarget::Dataset) && c.name().starts_with("ct_"))
    });
}

// ---------------------------------------------------------------------------
// Count-time metadata (`ctset`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Default)]
pub struct CtSettings {
    pub t: String,
    pub nfail: String,
    pub ncens: Option<String>,
    pub nent: Option<String>,
    pub by: Vec<String>,
}

impl CtSettings {
    pub fn read(ds: &Dataset) -> Option<Self> {
        let t = get_ds_char(ds, "ct_t")?;
        let nfail = get_ds_char(ds, "ct_d").or_else(|| get_ds_char(ds, "ct_nfail"))?;
        let ncens = get_ds_char(ds, "ct_c").or_else(|| get_ds_char(ds, "ct_ncens"));
        let nent = get_ds_char(ds, "ct_e").or_else(|| get_ds_char(ds, "ct_nent"));
        let by = get_ds_char(ds, "ct_by")
            .map(|s| s.split_whitespace().map(str::to_string).collect())
            .unwrap_or_default();
        Some(Self {
            t,
            nfail,
            ncens,
            nent,
            by,
        })
    }

    pub fn write(&self, ds: &mut Dataset) {
        clear_all_ct_chars(ds);
        set_ds_char(ds, "ct_ver", Some("1"));
        set_ds_char(ds, "ct_t", Some(&self.t));
        set_ds_char(ds, "ct_d", Some(&self.nfail));
        set_ds_char(ds, "ct_c", self.ncens.as_deref());
        set_ds_char(ds, "ct_e", self.nent.as_deref());
        if !self.by.is_empty() {
            let joined = self.by.join(" ");
            set_ds_char(ds, "ct_by", Some(&joined));
        }
    }
}

// ---------------------------------------------------------------------------
// Survival-time metadata (`stset`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Default)]
pub struct StSettings {
    pub timevar: String,
    pub fail_spec: Option<String>,
    pub fail_var: Option<String>,
    pub id_var: Option<String>,
    pub weight_type: Option<String>,
    pub weight_var: Option<String>,
    pub origin_spec: Option<String>,
    pub enter_spec: Option<String>,
    pub exit_spec: Option<String>,
    pub time0_var: Option<String>,
    pub scale: f64,
    pub if_exp: Option<String>,
    pub ever_exp: Option<String>,
    pub never_exp: Option<String>,
    pub after_exp: Option<String>,
    pub before_exp: Option<String>,
    pub show: bool,
    pub full: bool,
    pub single_record: bool,
    pub single_failure: bool,
    /// Original `stset ...` command string for `-> stset ...` replay header.
    pub cmd_desc: Option<String>,
    /// Failure description for `Failure event:` line.
    pub fail_desc: Option<String>,
    /// Exit description for `Exit on or before:` line.
    pub exit_desc: Option<String>,
    /// Origin description for `Analysis time when record ends:` etc.
    pub origin_desc: Option<String>,
    /// Enter description.
    pub enter_desc: Option<String>,
}

impl StSettings {
    pub fn read(ds: &Dataset) -> Option<Self> {
        let timevar = get_ds_char(ds, "st_bt")?;
        let fail_var = get_ds_char(ds, "st_bd");
        let scale = get_ds_char(ds, "st_bs")
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|&v| v > 0.0 && v.is_finite())
            .unwrap_or(1.0);
        let id_var = get_ds_char(ds, "st_id");
        let show = get_ds_char(ds, "st_show").map(|s| s != "noshow").unwrap_or(true);
        let full = get_ds_char(ds, "st_full").map(|s| s == "1").unwrap_or(true);
        let wt_raw = get_ds_char(ds, "st_wt");
        let wv_raw = get_ds_char(ds, "st_wv");
        let single_record = get_ds_char(ds, "st_single_rec")
            .map(|s| s == "1")
            .unwrap_or(id_var.is_none());
        let single_failure = get_ds_char(ds, "st_single_fail")
            .map(|s| s == "1")
            .unwrap_or(true);
        let time0_var = get_ds_char(ds, "st_bt0");
        let exit_spec = get_ds_char(ds, "st_exit");
        let exit_desc = get_ds_char(ds, "st_exit_desc").or_else(|| exit_spec.clone());
        let origin_spec = get_ds_char(ds, "st_o").filter(|s| s != "0");
        let origin_desc = get_ds_char(ds, "st_origin_desc").or_else(|| origin_spec.clone());
        let enter_spec = get_ds_char(ds, "st_enter");
        let enter_desc = get_ds_char(ds, "st_enter_desc").or_else(|| enter_spec.clone());
        let fail_spec = get_ds_char(ds, "st_fail_spec");
        let fail_desc = get_ds_char(ds, "st_fail_desc");
        let cmd_desc = get_ds_char(ds, "st_cmd").or_else(|| {
            let mut opts = Vec::new();
            if let Some(ref idv) = id_var {
                opts.push(format!("id({idv})"));
            }
            if let Some(ref fs) = fail_spec {
                opts.push(format!("failure({fs})"));
            } else if let Some(ref fv) = fail_var {
                opts.push(format!("failure({fv})"));
            }
            if let Some(ref t0) = time0_var {
                opts.push(format!("time0({t0})"));
            }
            if let Some(ref o) = origin_spec {
                opts.push(format!("origin({o})"));
            }
            if let Some(ref en) = enter_spec {
                opts.push(format!("enter({en})"));
            }
            if let Some(ref ex) = exit_spec {
                opts.push(format!("exit({ex})"));
            }
            if (scale - 1.0).abs() > 0.0 {
                opts.push(format!("scale({scale})"));
            }
            if !show {
                opts.push("noshow".to_string());
            }
            let w_part = match (&wt_raw, &wv_raw) {
                (Some(wt), Some(wv)) => format!(" [{wt}={wv}]"),
                _ => String::new(),
            };
            if opts.is_empty() {
                Some(format!("stset {timevar}{w_part}"))
            } else {
                Some(format!("stset {timevar}{w_part}, {}", opts.join(" ")))
            }
        });
        Some(Self {
            timevar,
            fail_spec,
            fail_var,
            id_var,
            weight_type: wt_raw,
            weight_var: wv_raw,
            origin_spec,
            enter_spec,
            exit_spec,
            time0_var,
            scale,
            if_exp: get_ds_char(ds, "st_if"),
            ever_exp: get_ds_char(ds, "st_ev"),
            never_exp: get_ds_char(ds, "st_nev"),
            after_exp: get_ds_char(ds, "st_aft"),
            before_exp: get_ds_char(ds, "st_bef"),
            show,
            full,
            single_record,
            single_failure,
            cmd_desc: Some(cmd_desc?),
            fail_desc,
            exit_desc,
            origin_desc,
            enter_desc,
        })
    }

    pub fn write(&self, ds: &mut Dataset) {
        clear_all_st_chars(ds);
        set_ds_char(ds, "st_ver", Some("2"));
        set_ds_char(ds, "st_t", Some("_t"));
        set_ds_char(ds, "st_d", Some("_d"));
        set_ds_char(ds, "st_bt", Some(&self.timevar));
        set_ds_char(ds, "st_bd", self.fail_var.as_deref());
        set_ds_char(ds, "st_fail_spec", self.fail_spec.as_deref());
        set_ds_char(ds, "st_id", self.id_var.as_deref());
        set_ds_char(ds, "st_bt0", self.time0_var.as_deref());
        set_ds_char(ds, "st_t0", self.time0_var.as_deref().or(Some("_t0")));
        set_ds_char(ds, "st_o", self.origin_spec.as_deref());
        set_ds_char(ds, "st_enter", self.enter_spec.as_deref());
        set_ds_char(ds, "st_exit", self.exit_spec.as_deref());
        if (self.scale - 1.0).abs() > 0.0 {
            let s = format!("{}", self.scale);
            set_ds_char(ds, "st_bs", Some(&s));
        }
        set_ds_char(ds, "st_wt", self.weight_type.as_deref());
        set_ds_char(ds, "st_wv", self.weight_var.as_deref());
        if let (Some(wt), Some(wv)) = (&self.weight_type, &self.weight_var) {
            let w_full = format!("[{wt}={wv}]");
            set_ds_char(ds, "st_w", Some(&w_full));
        }
        set_ds_char(ds, "st_if", self.if_exp.as_deref());
        set_ds_char(ds, "st_ev", self.ever_exp.as_deref());
        set_ds_char(ds, "st_nev", self.never_exp.as_deref());
        set_ds_char(ds, "st_aft", self.after_exp.as_deref());
        set_ds_char(ds, "st_bef", self.before_exp.as_deref());
        set_ds_char(
            ds,
            "st_show",
            if self.show { None } else { Some("noshow") },
        );
        set_ds_char(ds, "st_full", if self.full { Some("1") } else { Some("0") });
        set_ds_char(
            ds,
            "st_single_rec",
            if self.single_record { Some("1") } else { Some("0") },
        );
        set_ds_char(
            ds,
            "st_single_fail",
            if self.single_failure { Some("1") } else { Some("0") },
        );
        set_ds_char(ds, "st_cmd", self.cmd_desc.as_deref());
        set_ds_char(ds, "st_fail_desc", self.fail_desc.as_deref());
        set_ds_char(ds, "st_exit_desc", self.exit_desc.as_deref());
        set_ds_char(ds, "st_origin_desc", self.origin_desc.as_deref());
        set_ds_char(ds, "st_enter_desc", self.enter_desc.as_deref());
    }
}

/// Canonical string key for a dataset cell (exact numeric grouping or string).
pub fn cell_key(cell: &Cell) -> String {
    match cell {
        Cell::Number(v) => {
            if *v == 0.0 {
                "0".to_string()
            } else if v.fract() == 0.0 && v.abs() < 1e15 {
                format!("{:.0}", v)
            } else {
                format!("{:.15e}", v)
            }
        }
        Cell::String(s) => format!("S:{s}"),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(c) => format!(".{c}"),
    }
}

/// Numeric formatting helper matching Stata general numeric display.
pub fn fmt_num(v: f64, width: usize) -> String {
    if !v.is_finite() {
        return format!("{:>width$}", ".");
    }
    if v == 0.0 {
        return format!("{:>width$}", "0");
    }
    let av = v.abs();
    if av >= 1e7 || (av < 1e-4 && av > 0.0) {
        return format!("{:>width$.4e}", v);
    }
    if v.fract().abs() < 1e-12 && av < 1e9 {
        return format!("{:>width$.0}", v);
    }
    let s = format!("{:.7}", v);
    let trimmed = s.trim_end_matches('0').trim_end_matches('.');
    format!("{:>width$}", trimmed)
}

/// Format a cell for compact tabular output, honoring value labels if present.
pub fn fmt_cell_labeled(ds: &Dataset, col: usize, cell: &Cell) -> String {
    match cell {
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(c) => format!(".{c}"),
        Cell::String(s) => s.clone(),
        Cell::Number(v) => {
            if let Some(lbl_name) = ds.variables.get(col).map(|var| var.value_label.as_str()).filter(|s| !s.is_empty()) {
                if v.is_finite() && v.fract() == 0.0 {
                    let code = *v as i32;
                    if let Some(vl) = ds.value_labels.iter().find(|l| l.name() == lbl_name) {
                        if let Some(mapped) = vl.entries().iter().find(|e| e.value() == code) {
                            return mapped.label().to_string();
                        }
                    }
                }
            }
            if *v == 0.0 {
                "0".to_string()
            } else if v.fract().abs() < 1e-12 && v.abs() < 1e15 {
                format!("{:.0}", v)
            } else {
                format!("{}", v)
            }
        }
    }
}

/// Ensure a dataset is `stset` (has `_st`, `_d`, `_t`, `_t0`). Returns column indices.
pub fn require_st_cols(ds: &Dataset) -> Result<(usize, usize, usize, usize), String> {
    let st = ds
        .variable_index("_st")
        .ok_or_else(|| "data not st (r(119))".to_string())?;
    let d = ds
        .variable_index("_d")
        .ok_or_else(|| "data not st (r(119))".to_string())?;
    let t = ds
        .variable_index("_t")
        .ok_or_else(|| "data not st (r(119))".to_string())?;
    let t0 = ds
        .variable_index("_t0")
        .ok_or_else(|| "data not st (r(119))".to_string())?;
    Ok((st, d, t, t0))
}

/// Check if dataset is `stset` (returns `(has_st_vars, has_st_chars)`).
pub fn is_st_dataset(ds: &Dataset) -> (bool, bool) {
    let has_vars = ds.variable_index("_st").is_some()
        && ds.variable_index("_d").is_some()
        && ds.variable_index("_t").is_some()
        && ds.variable_index("_t0").is_some();
    let has_chars = get_ds_char(ds, "st_ver").is_some() || get_ds_char(ds, "st_bt").is_some();
    (has_vars, has_chars)
}

/// Resolve the active weight column from `stset` metadata (`_w` or `st_wv`).
pub fn st_weight_col(ds: &Dataset) -> Option<(String, usize)> {
    let wt = get_ds_char(ds, "st_wt")?;
    if let Some(wv) = get_ds_char(ds, "st_wv") {
        if let Some(col) = ds.variable_index(&wv) {
            return Some((wt, col));
        }
    }
    ds.variable_index("_w").map(|c| (wt, c))
}

/// Resolve the `id()` column from `stset` metadata.
pub fn st_id_col(ds: &Dataset) -> Option<usize> {
    get_ds_char(ds, "st_id").and_then(|v| ds.variable_index(&v))
}

/// Lightweight extracted survival observation record.
#[derive(Debug, Clone)]
pub struct SurvObs {
    pub row_idx: usize,
    pub id_key: String,
    pub t0: f64,
    pub t: f64,
    pub d: bool,
    pub w: f64,
}

/// Extract active (`_st == 1`) survival records respecting `mask`.
pub fn extract_surv_obs(ds: &Dataset, mask: &[bool]) -> Result<Vec<SurvObs>, String> {
    let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
    let id_col = st_id_col(ds);
    let w_col = st_weight_col(ds).map(|(_, c)| c);
    let mut out = Vec::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if !mask[r] || row[st_col].as_number() != Some(1.0) {
            continue;
        }
        let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
            continue;
        };
        if !t.is_finite() || !t0.is_finite() || t <= t0 {
            continue;
        }
        let d = row[d_col].as_number().unwrap_or(0.0) != 0.0;
        let w = match w_col {
            Some(wc) => match row[wc].as_number() {
                Some(wv) if wv > 0.0 && wv.is_finite() => wv,
                _ => continue,
            },
            None => 1.0,
        };
        let id_key = match id_col {
            Some(ic) => cell_key(&row[ic]),
            None => r.to_string(),
        };
        out.push(SurvObs {
            row_idx: r,
            id_key,
            t0,
            t,
            d,
            w,
        });
    }
    Ok(out)
}

/// Print the standard Stata `st_show` preamble when `noshow` is not set and `st_show` is enabled.
pub fn format_st_show_lines(ds: &Dataset) -> Vec<String> {
    let mut lines = Vec::new();
    let Some(settings) = StSettings::read(ds) else {
        return lines;
    };
    if !settings.show {
        return lines;
    }
    let fail_desc = settings
        .fail_desc
        .clone()
        .or_else(|| settings.fail_var.as_ref().map(|v| format!("{v}!=0 & {v}<.")))
        .unwrap_or_else(|| format!("(assumed to fail at time={})", settings.timevar));
    let mut time_desc = settings.timevar.clone();
    if settings.origin_desc.is_some() {
        time_desc = if (settings.scale - 1.0).abs() > 0.0 {
            format!("({time_desc}-origin)/{}", settings.scale)
        } else {
            format!("({time_desc}-origin)")
        };
    } else if (settings.scale - 1.0).abs() > 0.0 {
        time_desc = format!("{time_desc}/{}", settings.scale);
    }
    lines.push(format!("        Failure _d: {}", fail_desc));
    lines.push(format!("  Analysis time _t: {}", time_desc));
    if let Some(ref enter) = settings.enter_desc {
        lines.push(format!("  Enter on or after: {}", enter));
    }
    if let Some(ref exit) = settings.exit_desc {
        lines.push(format!("  Exit on or before: {}", exit));
    }
    if let Some(ref o) = settings.origin_desc {
        lines.push(format!("            Origin: {}", o));
    }
    if let Some(ref idv) = settings.id_var {
        lines.push(format!("       ID variable: {}", idv));
    }
    if let (Some(wt), Some(wv)) = (&settings.weight_type, &settings.weight_var) {
        let wfull = match wt.as_str() {
            "fw" => "fweight",
            "iw" => "iweight",
            "pw" => "pweight",
            "aw" => "aweight",
            other => other,
        };
        lines.push(format!("            Weight: [{wfull}={wv}]"));
    }
    lines
}

// ---------------------------------------------------------------------------
// Kaplan–Meier and Nelson–Aalen curves (supporting delayed entry & weights)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct KmStep {
    pub t: f64,
    pub n_risk: f64,
    pub d: f64,
    pub lost: f64,
    pub enter: f64,
    pub surv: f64,
    pub se_s: f64,
    pub lb_s: f64,
    pub ub_s: f64,
    pub na: f64,
    pub se_na: f64,
    pub lb_na: f64,
    pub ub_na: f64,
}

/// Compute weighted Kaplan–Meier & Nelson–Aalen step table with exact Greenwood
/// and log–log confidence intervals (`level` in percent, e.g. 95.0).
pub fn compute_km_table(obs: &[SurvObs], level: f64) -> Vec<KmStep> {
    if obs.is_empty() {
        return Vec::new();
    }
    let z = crate::regression::normal_inv_cdf(0.5 + level / 200.0);
    let mut times: Vec<f64> = Vec::with_capacity(obs.len() * 2);
    for o in obs {
        times.push(o.t);
        if o.t0 > 0.0 {
            times.push(o.t0);
        }
    }
    times.sort_by(|a, b| a.total_cmp(b));
    times.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    let mut surv = 1.0_f64;
    let mut greenwood = 0.0_f64;
    let mut na = 0.0_f64;
    let mut na_var = 0.0_f64;
    let mut steps = Vec::with_capacity(times.len());

    for &ti in &times {
        let mut n_risk = 0.0_f64;
        let mut d = 0.0_f64;
        let mut lost = 0.0_f64;
        let mut enter = 0.0_f64;
        for o in obs {
            if o.t0 < ti - 1e-12 && o.t >= ti - 1e-12 {
                n_risk += o.w;
            }
            if (o.t0 - ti).abs() <= 1e-12 && o.t0 > 0.0 {
                enter += o.w;
            }
            if (o.t - ti).abs() <= 1e-12 {
                if o.d {
                    d += o.w;
                } else {
                    lost += o.w;
                }
            }
        }
        if n_risk <= 0.0 && enter <= 0.0 {
            continue;
        }
        if d > 0.0 && n_risk > 0.0 {
            surv *= (1.0 - d / n_risk).max(0.0);
            if n_risk > d {
                greenwood += d / (n_risk * (n_risk - d));
            }
            na += d / n_risk;
            na_var += d / (n_risk * n_risk);
        }
        let se_s = if surv > 0.0 && greenwood > 0.0 {
            surv * greenwood.sqrt()
        } else {
            0.0
        };
        let (lb_s, ub_s) = if surv > 0.0 && surv < 1.0 && greenwood > 0.0 {
            let ln_s = surv.ln();
            let s_ln = greenwood.sqrt() / ln_s.abs();
            let lb = (surv).powf((z * s_ln).exp());
            let ub = (surv).powf((-z * s_ln).exp());
            (lb.clamp(0.0, 1.0), ub.clamp(0.0, 1.0))
        } else {
            (f64::NAN, f64::NAN)
        };
        let se_na = na_var.sqrt();
        let (lb_na, ub_na) = if na > 0.0 && se_na > 0.0 {
            let s_ln = se_na / na;
            (na * (-z * s_ln).exp(), na * (z * s_ln).exp())
        } else {
            (f64::NAN, f64::NAN)
        };
        steps.push(KmStep {
            t: ti,
            n_risk,
            d,
            lost,
            enter,
            surv,
            se_s,
            lb_s,
            ub_s,
            na,
            se_na,
            lb_na,
            ub_na,
        });
    }
    steps
}

// ---------------------------------------------------------------------------
// Parametric survival distributions (shared across `streg` and `stintreg`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum StDist {
    Exponential,
    Weibull,
    Gompertz,
    Lognormal,
    Loglogistic,
    Ggamma,
}

#[allow(dead_code)]
impl StDist {
    pub fn parse(raw: &str) -> Option<Self> {
        let s = raw.trim().to_ascii_lowercase();
        match s.as_str() {
            "e" | "ex" | "exp" | "expo" | "expon" | "expone" | "exponen" | "exponent"
            | "exponenti" | "exponentia" | "exponential" => Some(Self::Exponential),
            "w" | "we" | "wei" | "weib" | "weibu" | "weibul" | "weibull" => Some(Self::Weibull),
            "go" | "gom" | "gomp" | "gompe" | "gomper" | "gompert" | "gompertz" => {
                Some(Self::Gompertz)
            }
            "ln" | "lno" | "lnor" | "lnorm" | "lnorma" | "lnormal" | "logn" | "logno"
            | "lognor" | "lognorm" | "lognorma" | "lognormal" => Some(Self::Lognormal),
            "ll" | "llo" | "llog" | "llogi" | "llogis" | "llogist" | "llogisti" | "llogistic"
            | "logl" | "loglo" | "loglog" | "loglogi" | "loglogis" | "loglogist"
            | "loglogisti" | "loglogistic" => Some(Self::Loglogistic),
            "gg" | "gga" | "ggam" | "ggamm" | "ggamma" | "ga" | "gam" | "gamm" | "gamma" => {
                Some(Self::Ggamma)
            }
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Exponential => "exponential",
            Self::Weibull => "weibull",
            Self::Gompertz => "gompertz",
            Self::Lognormal => "lognormal",
            Self::Loglogistic => "loglogistic",
            Self::Ggamma => "ggamma",
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            Self::Exponential => "Exponential",
            Self::Weibull => "Weibull",
            Self::Gompertz => "Gompertz",
            Self::Lognormal => "Lognormal",
            Self::Loglogistic => "Loglogistic",
            Self::Ggamma => "Generalized gamma",
        }
    }

    pub fn supports_ph(self) -> bool {
        matches!(self, Self::Exponential | Self::Weibull | Self::Gompertz)
    }

    pub fn supports_aft(self) -> bool {
        !matches!(self, Self::Gompertz)
    }

    pub fn anc_count(self) -> usize {
        match self {
            Self::Exponential => 0,
            Self::Weibull | Self::Gompertz | Self::Lognormal | Self::Loglogistic => 1,
            Self::Ggamma => 2,
        }
    }

    pub fn anc1_name(self) -> Option<&'static str> {
        match self {
            Self::Exponential => None,
            Self::Weibull => Some("ln_p"),
            Self::Gompertz => Some("gamma"),
            Self::Lognormal => Some("lnsigma"),
            Self::Loglogistic => Some("lngamma"),
            Self::Ggamma => Some("lnsigma"),
        }
    }

    pub fn anc2_name(self) -> Option<&'static str> {
        match self {
            Self::Ggamma => Some("kappa"),
            _ => None,
        }
    }
}

/// Evaluate `log h(t)`, `H(t)` (cumulative hazard), and `log f(t)` for a parametric
/// survival distribution at time `t > 0`.
///
/// Parameterizations match Stata 19 `[ST] streg` Methods and Formulas verbatim:
/// - `Exponential` PH (`aft=false`): `h(t) = exp(eta)`, `H(t) = t * exp(eta)`.
/// - `Exponential` AFT (`aft=true`): `h(t) = exp(-eta)`, `H(t) = t * exp(-eta)`.
/// - `Weibull` PH (`aft=false`): `p = exp(anc1)`, `H(t) = exp(eta) * t^p`, `h(t) = p * exp(eta) * t^(p-1)`.
/// - `Weibull` AFT (`aft=true`): `p = exp(anc1)`, `H(t) = (t * exp(-eta))^p`, `h(t) = p * t^(p-1) * exp(-p*eta)`.
/// - `Gompertz` PH (`aft=false`): `gamma = anc1`, `h(t) = exp(eta + gamma*t)`,
///   `H(t) = exp(eta) * (exp(gamma*t) - 1) / gamma` (limit `t*exp(eta)` when `|gamma| < 1e-8`).
/// - `Lognormal` AFT: `sigma = exp(anc1)`, `z = (ln(t) - eta) / sigma`, `S(t) = 1 - Phi(z)`.
/// - `Loglogistic` AFT: `gamma = exp(anc1)`, `S(t) = 1 / (1 + (t * exp(-eta))^(1/gamma))`.
/// - `Ggamma` AFT (Prentice 1974): `sigma = exp(anc1)`, `kappa = anc2`, `z = (ln(t) - eta) / sigma`.
pub fn eval_dist(
    dist: StDist,
    aft: bool,
    t: f64,
    eta: f64,
    anc1: f64,
    anc2: f64,
) -> (f64, f64, f64) {
    if t <= 0.0 || !t.is_finite() {
        return (f64::NEG_INFINITY, 0.0, f64::NEG_INFINITY);
    }
    let ln_t = t.ln();
    match dist {
        StDist::Exponential => {
            let lh = if aft { -eta } else { eta };
            let lh_c = lh.clamp(-500.0, 500.0);
            let big_h = (lh_c + ln_t).clamp(-700.0, 700.0).exp();
            let lf = lh_c - big_h;
            (lh_c, big_h, lf)
        }
        StDist::Weibull => {
            let ln_p = anc1.clamp(-10.0, 10.0);
            let p = ln_p.exp();
            let log_h = if aft {
                ln_p + (p - 1.0) * ln_t - p * eta
            } else {
                ln_p + eta + (p - 1.0) * ln_t
            };
            let log_big_h = if aft {
                p * (ln_t - eta)
            } else {
                eta + p * ln_t
            };
            let big_h = log_big_h.clamp(-700.0, 700.0).exp();
            let lf = log_h - big_h;
            (log_h, big_h, lf)
        }
        StDist::Gompertz => {
            let g = anc1.clamp(-5.0, 5.0);
            let gt = (g * t).clamp(-500.0, 500.0);
            let lh = (eta + gt).clamp(-500.0, 500.0);
            let big_h = if g.abs() < 1e-7 {
                // Taylor: (exp(gt)-1)/g = t * (1 + gt/2 + gt^2/6)
                let fac = t * (1.0 + 0.5 * gt + gt * gt / 6.0);
                (eta.clamp(-500.0, 500.0).exp() * fac).max(0.0)
            } else {
                let ratio = (gt.exp_m1()) / g;
                (eta.clamp(-500.0, 500.0).exp() * ratio).max(0.0)
            };
            let lf = lh - big_h;
            (lh, big_h, lf)
        }
        StDist::Lognormal => {
            let ln_s = anc1.clamp(-10.0, 10.0);
            let sigma = ln_s.exp();
            let z = (ln_t - eta) / sigma;
            let log_s = crate::regression::ln_normal_cdf(-z);
            let log_f = -0.5 * (2.0 * std::f64::consts::PI).ln() - ln_s - ln_t - 0.5 * z * z;
            let big_h = (-log_s).max(0.0);
            let log_h = log_f - log_s;
            (log_h, big_h, log_f)
        }
        StDist::Loglogistic => {
            let ln_g = anc1.clamp(-10.0, 10.0);
            let g = ln_g.exp();
            let u = ((ln_t - eta) / g).clamp(-500.0, 500.0);
            // log(1 + exp(u)) stably
            let log1p_eu = if u > 35.0 { u } else { (1.0 + u.exp()).ln() };
            let log_s = -log1p_eu;
            let log_f = u - ln_g - ln_t - 2.0 * log1p_eu;
            let big_h = log1p_eu;
            let log_h = log_f - log_s;
            (log_h, big_h, log_f)
        }
        StDist::Ggamma => {
            let ln_s = anc1.clamp(-10.0, 10.0);
            let sigma = ln_s.exp();
            let k = anc2.clamp(-10.0, 10.0);
            let z = (ln_t - eta) / sigma;
            if k.abs() < 1e-4 {
                // Limit as kappa -> 0 is lognormal
                let log_s = crate::regression::ln_normal_cdf(-z);
                let log_f = -0.5 * (2.0 * std::f64::consts::PI).ln() - ln_s - ln_t - 0.5 * z * z;
                return (log_f - log_s, (-log_s).max(0.0), log_f);
            }
            let q = 1.0 / (k * k);
            let log_x = (k * z).clamp(-500.0, 500.0) - 2.0 * k.abs().ln();
            let x = log_x.exp();
            let ln_gq = crate::regression::ln_gamma(q);
            // log f(t) = q*ln(q) - ln(t) - ln(sigma) - ln(Gamma(q)) + ln|k| + (q - 1)*k*z? No, Prentice formula:
            // f(t) = |k| * (q^q / Gamma(q)) * (1 / (sigma*t)) * exp(q * (k*z - exp(k*z)))
            let kz = (k * z).clamp(-500.0, 500.0);
            let log_f = k.abs().ln() - ln_s - ln_t + q * q.ln() - ln_gq + q * (kz - kz.exp());
            let p_lower = crate::expression::reg_lower_gamma(q, x).clamp(1e-300, 1.0 - 1e-16);
            let s = if k > 0.0 {
                (1.0 - p_lower).max(1e-300)
            } else {
                p_lower.max(1e-300)
            };
            let log_s = s.ln();
            let big_h = (-log_s).max(0.0);
            let log_h = log_f - log_s;
            (log_h, big_h, log_f)
        }
    }
}

/// Survivor probability `S(t)` for a parametric survival distribution.
pub fn eval_surv(dist: StDist, aft: bool, t: f64, eta: f64, anc1: f64, anc2: f64) -> f64 {
    if t <= 0.0 {
        return 1.0;
    }
    let (_, big_h, _) = eval_dist(dist, aft, t, eta, anc1, anc2);
    (-big_h).exp().clamp(0.0, 1.0)
}

/// Mean survival time `E[T]` for a parametric survival distribution (returns `NaN` if undefined/infinite).
pub fn eval_mean_time(dist: StDist, aft: bool, eta: f64, anc1: f64, anc2: f64) -> f64 {
    match dist {
        StDist::Exponential => {
            if aft {
                eta.exp()
            } else {
                (-eta).exp()
            }
        }
        StDist::Weibull => {
            let p = anc1.clamp(-10.0, 10.0).exp();
            let lg = crate::regression::ln_gamma(1.0 + 1.0 / p);
            if aft {
                (eta + lg).exp()
            } else {
                (-eta / p + lg).exp()
            }
        }
        StDist::Lognormal => {
            let s = anc1.clamp(-10.0, 10.0).exp();
            (eta + 0.5 * s * s).exp()
        }
        StDist::Loglogistic => {
            let g = anc1.clamp(-10.0, 10.0).exp();
            if g >= 1.0 {
                f64::NAN
            } else {
                let pi_g = std::f64::consts::PI * g;
                (eta + (pi_g / pi_g.sin()).ln()).exp()
            }
        }
        StDist::Ggamma => {
            let s = anc1.clamp(-10.0, 10.0).exp();
            let k = anc2.clamp(-10.0, 10.0);
            if k.abs() < 1e-4 {
                return (eta + 0.5 * s * s).exp();
            }
            let q = 1.0 / (k * k);
            let a = s / k;
            if q + a <= 0.0 {
                return f64::NAN;
            }
            let log_e = eta
                + a * (k * k).ln()
                + crate::regression::ln_gamma(q + a)
                - crate::regression::ln_gamma(q);
            log_e.exp()
        }
        StDist::Gompertz => {
            // Numerical integration of S(t) over [0, inf) via u = t / (1 + t) or adaptive
            let g = anc1.clamp(-5.0, 5.0);
            if g < 0.0 {
                return f64::NAN; // improper (cure fraction)
            }
            if g.abs() < 1e-7 {
                return (-eta).exp();
            }
            // E[T] = (1/g) * exp(lam/g) * E1(lam/g) where lam = exp(eta)
            // Compute cleanly via 64-point Gauss-Legendre in transformed S-space
            let mut sum = 0.0_f64;
            let n_pts = 100usize;
            for i in 0..n_pts {
                let s = (i as f64 + 0.5) / (n_pts as f64);
                let h_val = -s.ln();
                // H(t) = (lam/g)(exp(g*t)-1) = h_val => t = ln(1 + g*h_val/lam)/g
                let t = (1.0 + g * h_val * (-eta).exp()).ln() / g;
                if t.is_finite() {
                    sum += t;
                }
            }
            sum / (n_pts as f64)
        }
    }
}

/// Median survival time (or quantile `q`, where `q=0.5` is median) for a parametric distribution.
pub fn eval_quantile_time(dist: StDist, aft: bool, q: f64, eta: f64, anc1: f64, anc2: f64) -> f64 {
    let target_s = 1.0 - q;
    let target_h = -target_s.ln();
    match dist {
        StDist::Exponential => {
            if aft {
                target_h * eta.exp()
            } else {
                target_h * (-eta).exp()
            }
        }
        StDist::Weibull => {
            let p = anc1.clamp(-10.0, 10.0).exp();
            if aft {
                (eta + target_h.ln() / p).exp()
            } else {
                ((target_h.ln() - eta) / p).exp()
            }
        }
        StDist::Gompertz => {
            let g = anc1.clamp(-5.0, 5.0);
            if g.abs() < 1e-7 {
                return target_h * (-eta).exp();
            }
            let arg = 1.0 + g * target_h * (-eta).exp();
            if arg <= 0.0 {
                f64::NAN
            } else {
                arg.ln() / g
            }
        }
        StDist::Lognormal => {
            let s = anc1.clamp(-10.0, 10.0).exp();
            let z = crate::regression::normal_inv_cdf(q);
            (eta + s * z).exp()
        }
        StDist::Loglogistic => {
            let g = anc1.clamp(-10.0, 10.0).exp();
            (eta + g * (q / (1.0 - q)).ln()).exp()
        }
        StDist::Ggamma => {
            // Bisect on ln(t) since S(t) is strictly decreasing.
            let mut lo = eta - 20.0;
            let mut hi = eta + 20.0;
            while eval_surv(dist, aft, lo.exp(), eta, anc1, anc2) < target_s && lo > -200.0 {
                lo -= 10.0;
            }
            while eval_surv(dist, aft, hi.exp(), eta, anc1, anc2) > target_s && hi < 200.0 {
                hi += 10.0;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if eval_surv(dist, aft, mid.exp(), eta, anc1, anc2) > target_s {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            (0.5 * (lo + hi)).exp()
        }
    }
}

/// Active `[ST]` estimation model state stored on `Interpreter`.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum StModelState {
    Stcox(cox::StcoxMeta),
    Streg(streg::StregMeta),
    Stcrreg(crreg::StcrregMeta),
    Stintreg(interval::StintregMeta),
    Stintcox(interval::StintcoxMeta),
    Stmgintcox(interval::StmgintcoxMeta),
}

// ---------------------------------------------------------------------------
// Generic SVG plot helper for `[ST]` graph commands
// ---------------------------------------------------------------------------

pub fn render_st_svg(
    series: &[crate::graphics::Series],
    opts: &crate::graphics::GraphOptions,
) -> Result<String, String> {
    let x_label = opts.xtitle.as_deref().unwrap_or("Analysis time");
    crate::graphics::render_twoway_svg(series, x_label, opts)
}
