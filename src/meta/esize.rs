#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! `meta set` and `meta esize` effect-size computation and declaration.

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::regression::ln_gamma;

use super::{
    clear_meta_all, fmt_level, read_num_col, read_str_col, set_char, set_or_replace_num_var,
    set_or_replace_str_var, z_crit, MetaMethod, MetaModel, MetaSettings, META_MARKER,
};

#[derive(Debug, Clone)]
pub struct MetaSetOptions {
    pub civarlevel: f64,
    pub civartolerance: f64,
    pub model: MetaModel,
    pub method: MetaMethod,
    pub studylabel: Option<String>,
    pub studysize: Option<String>,
    pub eslabel: Option<String>,
    pub level: f64,
    pub nometashow: bool,
    pub cmdline: String,
}

pub fn run_meta_set(
    ds: &mut Dataset,
    esvar: &str,
    pvar1: &str,
    pvar2: Option<&str>,
    opts: &MetaSetOptions,
    mask: &[bool],
) -> Result<(MetaSettings, usize), String> {
    let n = ds.row_count();
    let es_raw = read_num_col(ds, esvar)?;
    let mut es = vec![f64::NAN; n];
    for i in 0..n {
        if mask[i] {
            es[i] = es_raw[i];
        }
    }
    let (se, cil_opt, ciu_opt) = if let Some(ciuvar) = pvar2 {
        let cil = read_num_col(ds, pvar1)?;
        let ciu = read_num_col(ds, ciuvar)?;
        let zc = z_crit(opts.civarlevel);
        let mut se_vec = vec![f64::NAN; n];
        for i in 0..n {
            if !mask[i] {
                continue;
            }
            if es[i].is_finite() && cil[i].is_finite() && ciu[i].is_finite() {
                if cil[i] > ciu[i] {
                    return Err(rc_err(498, format!("CI lower bound exceeds upper bound in observation {}", i + 1)));
                }
                let dl = es[i] - cil[i];
                let du = ciu[i] - es[i];
                let tol = opts.civartolerance * es[i].abs().max(du.abs()).max(dl.abs()).max(1.0);
                if (dl - du).abs() > tol && (dl - du).abs() > opts.civartolerance {
                    return Err(rc_err(
                        498,
                        format!(
                            "confidence intervals are not symmetric within tolerance {} in observation {}",
                            opts.civartolerance,
                            i + 1
                        ),
                    ));
                }
                se_vec[i] = (ciu[i] - cil[i]) / (2.0 * zc);
            }
        }
        (se_vec, Some(pvar1.to_string()), Some(ciuvar.to_string()))
    } else {
        let se_raw = read_num_col(ds, pvar1)?;
        let mut se_vec = vec![f64::NAN; n];
        for i in 0..n {
            if !mask[i] {
                continue;
            }
            let v = se_raw[i];
            if v.is_finite() && v <= 0.0 {
                return Err(rc_err(498, format!("standard error must be positive (observation {})", i + 1)));
            }
            se_vec[i] = v;
        }
        (se_vec, None, None)
    };

    let slabels: Vec<String> = if let Some(ref sv) = opts.studylabel {
        read_str_col(ds, sv)?
    } else {
        (1..=n).map(|i| format!("Study {i}")).collect()
    };
    let z = z_crit(opts.level);
    let mut cil_out = vec![f64::NAN; n];
    let mut ciu_out = vec![f64::NAN; n];
    let mut ids = vec![f64::NAN; n];
    let mut n_miss = 0usize;
    let mut valid_k = 0usize;
    for i in 0..n {
        if !mask[i] {
            continue;
        }
        ids[i] = (i + 1) as f64;
        if es[i].is_finite() && se[i].is_finite() && se[i] > 0.0 {
            cil_out[i] = es[i] - z * se[i];
            ciu_out[i] = es[i] + z * se[i];
            valid_k += 1;
        } else {
            n_miss += 1;
        }
    }
    if valid_k == 0 {
        return Err(rc_err(2000, "no observations"));
    }

    if let Some(ref ss) = opts.studysize {
        let _ = read_num_col(ds, ss)?;
    }
    let prev_studysize = opts.studysize.clone();
    clear_meta_all(ds);

    set_or_replace_num_var(ds, "_meta_id", VariableType::Long, "Study ID", ids)?;
    set_or_replace_str_var(ds, "_meta_studylabel", "Study label", slabels)?;
    set_or_replace_num_var(ds, "_meta_es", VariableType::Double, "Generic ES", es)?;
    set_or_replace_num_var(ds, "_meta_se", VariableType::Double, "Std. err. for ES", se)?;
    set_or_replace_num_var(
        ds,
        "_meta_cil",
        VariableType::Double,
        &format!("{}% lower CI limit for ES", fmt_level(opts.level)),
        cil_out,
    )?;
    set_or_replace_num_var(
        ds,
        "_meta_ciu",
        VariableType::Double,
        &format!("{}% upper CI limit for ES", fmt_level(opts.level)),
        ciu_out,
    )?;

    let eslabel = opts.eslabel.clone().unwrap_or_else(|| "Effect size".to_string());
    set_char(ds, "_meta_marker", META_MARKER)?;
    set_char(ds, "_meta_K", &valid_k.to_string())?;
    set_char(ds, "_meta_datatype", "Generic")?;
    set_char(ds, "_meta_estype", "Generic")?;
    set_char(ds, "_meta_eslabel", &eslabel)?;
    set_char(ds, "_meta_eslabeldb", &eslabel)?;
    if opts.eslabel.is_some() {
        set_char(ds, "_meta_eslabelopt", &format!("eslabel({eslabel})"))?;
    }
    set_char(ds, "_meta_esvar", esvar)?;
    set_char(ds, "_meta_esvardb", esvar)?;
    if let (Some(ref cl), Some(ref cu)) = (&cil_opt, &ciu_opt) {
        set_char(ds, "_meta_cilvar", cl)?;
        set_char(ds, "_meta_ciuvar", cu)?;
        set_char(ds, "_meta_civarlevel", &fmt_level(opts.civarlevel))?;
        set_char(ds, "_meta_civartol", &format!("{}", opts.civartolerance))?;
        set_char(ds, "_meta_datavars", &format!("{esvar} {cl} {cu}"))?;
    } else {
        set_char(ds, "_meta_sevar", pvar1)?;
        set_char(ds, "_meta_datavars", &format!("{esvar} {pvar1}"))?;
    }
    set_char(
        ds,
        "_meta_studylabel",
        opts.studylabel.as_deref().unwrap_or("Generic"),
    )?;
    if let Some(ref ss) = prev_studysize {
        set_char(ds, "_meta_studysize", ss)?;
    }
    set_char(ds, "_meta_model", opts.model.as_str())?;
    set_char(ds, "_meta_modellabel", opts.model.label())?;
    set_char(ds, "_meta_method", opts.method.as_str())?;
    set_char(ds, "_meta_methodlabel", opts.method.label())?;
    set_char(ds, "_meta_level", &fmt_level(opts.level))?;
    if opts.nometashow {
        set_char(ds, "_meta_show", "nometashow")?;
    }
    set_char(ds, "_meta_setcmdline", &opts.cmdline)?;

    let settings = MetaSettings::from_dataset(ds)?;
    Ok((settings, n_miss))
}

#[derive(Debug, Clone)]
pub enum ZeroCellsMode {
    Default,
    None,
    Tacc,
    Constant { val: f64, scope: ZeroCellsScope },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZeroCellsScope {
    Only0,
    AllIf0,
    All,
}

#[derive(Debug, Clone)]
pub struct MetaEsizeOptions {
    pub esize: Option<String>,
    pub exact: bool,
    pub holkinse: bool,
    pub unequal: bool,
    pub fisherz: bool,
    pub correlation: bool,
    pub zerocells: ZeroCellsMode,
    pub model: MetaModel,
    pub method: MetaMethod,
    pub studylabel: Option<String>,
    pub eslabel: Option<String>,
    pub level: f64,
    pub nometashow: bool,
    pub cmdline: String,
}

pub fn run_meta_esize(
    ds: &mut Dataset,
    vars: &[String],
    opts: &MetaEsizeOptions,
    mask: &[bool],
) -> Result<(MetaSettings, usize), String> {
    let n = ds.row_count();
    let (datatype, estype, default_label, es, se, ssize, zc_desc) = match vars.len() {
        6 => {
            // Two-group continuous: n1 m1 sd1 n2 m2 sd2
            let n1 = read_num_col(ds, &vars[0])?;
            let m1 = read_num_col(ds, &vars[1])?;
            let sd1 = read_num_col(ds, &vars[2])?;
            let n2 = read_num_col(ds, &vars[3])?;
            let m2 = read_num_col(ds, &vars[4])?;
            let sd2 = read_num_col(ds, &vars[5])?;
            let et = match opts.esize.as_deref().unwrap_or("hedgesg").to_ascii_lowercase().as_str() {
                "glassdelta" | "glassd" => "glassdelta2".to_string(),
                other => other.to_string(),
            };
            let mut es_v = vec![f64::NAN; n];
            let mut se_v = vec![f64::NAN; n];
            let mut ss_v = vec![f64::NAN; n];
            let lbl = match et.as_str() {
                "hedgesg" => "Hedges's g",
                "cohend" => "Cohen's d",
                "glassdelta2" => "Glass's delta2",
                "glassdelta1" => "Glass's delta1",
                "mdiff" => "Mean diff.",
                other => return Err(rc_err(198, format!("invalid esize({other}) for continuous data"))),
            };
            for i in 0..n {
                if !mask[i] {
                    continue;
                }
                if !(n1[i].is_finite()
                    && m1[i].is_finite()
                    && sd1[i].is_finite()
                    && n2[i].is_finite()
                    && m2[i].is_finite()
                    && sd2[i].is_finite()
                    && n1[i] > 0.0
                    && n2[i] > 0.0
                    && sd1[i] >= 0.0
                    && sd2[i] >= 0.0)
                {
                    continue;
                }
                let nt = n1[i] + n2[i];
                let m = nt - 2.0;
                if m <= 0.0 {
                    continue;
                }
                ss_v[i] = nt;
                let s_pool = (((n1[i] - 1.0) * sd1[i] * sd1[i]
                    + (n2[i] - 1.0) * sd2[i] * sd2[i])
                    / m)
                    .sqrt();
                match et.as_str() {
                    "mdiff" => {
                        es_v[i] = m1[i] - m2[i];
                        let var = if opts.unequal {
                            sd1[i] * sd1[i] / n1[i] + sd2[i] * sd2[i] / n2[i]
                        } else {
                            (1.0 / n1[i] + 1.0 / n2[i]) * s_pool * s_pool
                        };
                        se_v[i] = var.sqrt();
                    }
                    "cohend" => {
                        if s_pool <= 0.0 {
                            continue;
                        }
                        let d = (m1[i] - m2[i]) / s_pool;
                        es_v[i] = d;
                        let var = if opts.holkinse {
                            nt / (n1[i] * n2[i]) + d * d / (2.0 * m)
                        } else {
                            nt / (n1[i] * n2[i]) + d * d / (2.0 * nt)
                        };
                        se_v[i] = var.sqrt();
                    }
                    "hedgesg" => {
                        if s_pool <= 0.0 {
                            continue;
                        }
                        let d = (m1[i] - m2[i]) / s_pool;
                        let c = if opts.exact {
                            (ln_gamma(0.5 * m) - ln_gamma(0.5 * (m - 1.0))).exp()
                                / (0.5 * m).sqrt()
                        } else {
                            1.0 - 3.0 / (4.0 * m - 1.0)
                        };
                        let g = c * d;
                        es_v[i] = g;
                        let var = if opts.holkinse {
                            nt / (n1[i] * n2[i]) + g * g / (2.0 * (m - 1.94))
                        } else {
                            c * c * (nt / (n1[i] * n2[i]) + d * d / (2.0 * nt))
                        };
                        se_v[i] = var.sqrt();
                    }
                    "glassdelta2" => {
                        if sd2[i] <= 0.0 || n2[i] <= 1.0 {
                            continue;
                        }
                        let delta = (m1[i] - m2[i]) / sd2[i];
                        es_v[i] = delta;
                        let var = nt / (n1[i] * n2[i]) + delta * delta / (2.0 * (n2[i] - 1.0));
                        se_v[i] = var.sqrt();
                    }
                    "glassdelta1" => {
                        if sd1[i] <= 0.0 || n1[i] <= 1.0 {
                            continue;
                        }
                        let delta = (m1[i] - m2[i]) / sd1[i];
                        es_v[i] = delta;
                        let var = nt / (n1[i] * n2[i]) + delta * delta / (2.0 * (n1[i] - 1.0));
                        se_v[i] = var.sqrt();
                    }
                    _ => unreachable!(),
                }
            }
            ("continuous", et, lbl, es_v, se_v, ss_v, None)
        }
        4 => {
            // Two-group binary: a b c d (n11 n12 n21 n22)
            let a_raw = read_num_col(ds, &vars[0])?;
            let b_raw = read_num_col(ds, &vars[1])?;
            let c_raw = read_num_col(ds, &vars[2])?;
            let d_raw = read_num_col(ds, &vars[3])?;
            let et = match opts.esize.as_deref().unwrap_or("lnoratio").to_ascii_lowercase().as_str() {
                "lnpetoor" | "petoor" => "lnorpeto".to_string(),
                other => other.to_string(),
            };
            let lbl = match et.as_str() {
                "lnoratio" => "Log odds-ratio",
                "lnrratio" => "Log risk-ratio",
                "rdiff" => "Risk diff.",
                "lnorpeto" => "Peto's log OR",
                other => return Err(rc_err(198, format!("invalid esize({other}) for binary data"))),
            };
            let has_zero = (0..n).any(|i| {
                mask[i]
                    && a_raw[i].is_finite()
                    && b_raw[i].is_finite()
                    && c_raw[i].is_finite()
                    && d_raw[i].is_finite()
                    && (a_raw[i] == 0.0 || b_raw[i] == 0.0 || c_raw[i] == 0.0 || d_raw[i] == 0.0)
            });
            let (zc_val, zc_scope, is_tacc, is_none) = match opts.zerocells {
                ZeroCellsMode::None => (0.0, ZeroCellsScope::Only0, false, true),
                ZeroCellsMode::Tacc => {
                    if et != "lnoratio" {
                        return Err(rc_err(198, "zerocells(tacc) is allowed only with esize(lnoratio)"));
                    }
                    (0.0, ZeroCellsScope::Only0, true, false)
                }
                ZeroCellsMode::Constant { val, scope } => (val, scope, false, false),
                ZeroCellsMode::Default => {
                    if et == "lnorpeto" || et == "rdiff" {
                        (0.0, ZeroCellsScope::Only0, false, true)
                    } else {
                        (0.5, ZeroCellsScope::Only0, false, false)
                    }
                }
            };
            let zc_desc = if et == "lnorpeto" || et == "rdiff" {
                None
            } else if !has_zero {
                Some("None; no zero cells".to_string())
            } else if is_none {
                Some("None".to_string())
            } else if is_tacc {
                Some("tacc".to_string())
            } else {
                let sc = match zc_scope {
                    ZeroCellsScope::Only0 => "only0",
                    ZeroCellsScope::AllIf0 => "allif0",
                    ZeroCellsScope::All => "all",
                };
                let vs = if (zc_val - 0.5).abs() < 1e-12 {
                    "0.5".to_string()
                } else {
                    let s = format!("{zc_val}");
                    if s.starts_with("0.") { s[1..].to_string() } else { s }
                };
                Some(format!("{vs}, {sc}"))
            };

            let mut es_v = vec![f64::NAN; n];
            let mut se_v = vec![f64::NAN; n];
            let mut ss_v = vec![f64::NAN; n];
            for i in 0..n {
                if !mask[i] {
                    continue;
                }
                if !(a_raw[i].is_finite()
                    && b_raw[i].is_finite()
                    && c_raw[i].is_finite()
                    && d_raw[i].is_finite())
                {
                    continue;
                }
                let mut a = a_raw[i];
                let mut b = b_raw[i];
                let mut c = c_raw[i];
                let mut d = d_raw[i];
                let n1 = a + b;
                let n2 = c + d;
                let nt = n1 + n2;
                ss_v[i] = nt;
                let row_zero = a == 0.0 || b == 0.0 || c == 0.0 || d == 0.0;
                if is_tacc && row_zero {
                    // Sweeting, Sutton, and Lambert (2004) treatment-arm continuity correction
                    let kt = n2 / nt;
                    let kc = n1 / nt;
                    a += kt;
                    b += kt;
                    c += kc;
                    d += kc;
                } else if !is_none && !is_tacc {
                    let apply = match zc_scope {
                        ZeroCellsScope::Only0 => row_zero,
                        ZeroCellsScope::AllIf0 => has_zero,
                        ZeroCellsScope::All => true,
                    };
                    if apply {
                        a += zc_val;
                        b += zc_val;
                        c += zc_val;
                        d += zc_val;
                    }
                }
                let n1a = a + b;
                let n2a = c + d;
                let nta = n1a + n2a;
                match et.as_str() {
                    "lnoratio" => {
                        if a > 0.0 && b > 0.0 && c > 0.0 && d > 0.0 {
                            es_v[i] = ((a * d) / (b * c)).ln();
                            se_v[i] = (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d).sqrt();
                        }
                    }
                    "lnrratio" => {
                        if a > 0.0 && c > 0.0 && n1a > 0.0 && n2a > 0.0 {
                            es_v[i] = ((a / n1a) / (c / n2a)).ln();
                            se_v[i] = (1.0 / a + 1.0 / c - 1.0 / n1a - 1.0 / n2a).max(0.0).sqrt();
                        }
                    }
                    "rdiff" => {
                        if n1 > 0.0 && n2 > 0.0 {
                            es_v[i] = a_raw[i] / n1 - c_raw[i] / n2;
                            se_v[i] = ((a_raw[i] * b_raw[i]) / (n1 * n1 * n1)
                                + (c_raw[i] * d_raw[i]) / (n2 * n2 * n2))
                                .max(0.0)
                                .sqrt();
                        }
                    }
                    "lnorpeto" => {
                        if nta > 1.0 {
                            let ea = (a_raw[i] + c_raw[i]) * n1 / nta;
                            let va = n1 * n2 * (a_raw[i] + c_raw[i]) * (b_raw[i] + d_raw[i])
                                / (nta * nta * (nta - 1.0));
                            if va > 0.0 {
                                es_v[i] = (a_raw[i] - ea) / va;
                                se_v[i] = (1.0 / va).sqrt();
                            }
                        }
                    }
                    _ => unreachable!(),
                }
            }
            ("binary", et, lbl, es_v, se_v, ss_v, zc_desc)
        }
        2 if opts.fisherz || opts.correlation => {
            // Correlation: r n
            let r = read_num_col(ds, &vars[0])?;
            let nn = read_num_col(ds, &vars[1])?;
            let mut es_v = vec![f64::NAN; n];
            let mut se_v = vec![f64::NAN; n];
            let mut ss_v = vec![f64::NAN; n];
            let (et, lbl) = if opts.fisherz {
                ("fisherz", "Fisher's z")
            } else {
                ("correlation", "Correlation")
            };
            for i in 0..n {
                if !mask[i] {
                    continue;
                }
                if !(r[i].is_finite() && nn[i].is_finite()) {
                    continue;
                }
                ss_v[i] = nn[i];
                if opts.fisherz {
                    if nn[i] > 3.0 && r[i].abs() < 1.0 {
                        es_v[i] = r[i].atanh();
                        se_v[i] = (1.0 / (nn[i] - 3.0)).sqrt();
                    }
                } else if nn[i] > 1.0 && r[i].abs() <= 1.0 {
                    es_v[i] = r[i];
                    let om = 1.0 - r[i] * r[i];
                    se_v[i] = ((om * om) / (nn[i] - 1.0)).max(0.0).sqrt();
                }
            }
            ("correlation", et.to_string(), lbl, es_v, se_v, ss_v, None)
        }
        2 => {
            // Single proportion: ns n
            let ns_raw = read_num_col(ds, &vars[0])?;
            let nn_raw = read_num_col(ds, &vars[1])?;
            let et = opts.esize.as_deref().unwrap_or("ftukeyprop").to_ascii_lowercase();
            let lbl = match et.as_str() {
                "ftukeyprop" => "Freeman-Tukey's p",
                "proportion" => "Proportion",
                "logitprop" => "Logit proportion",
                other => return Err(rc_err(198, format!("invalid esize({other}) for proportion data"))),
            };
            let has_zero = (0..n).any(|i| {
                mask[i]
                    && ns_raw[i].is_finite()
                    && nn_raw[i].is_finite()
                    && (ns_raw[i] == 0.0 || ns_raw[i] == nn_raw[i])
            });
            let (zc_val, zc_scope, is_none) = match opts.zerocells {
                ZeroCellsMode::None => (0.0, ZeroCellsScope::Only0, true),
                ZeroCellsMode::Constant { val, scope } => (val, scope, false),
                ZeroCellsMode::Tacc => return Err(rc_err(198, "zerocells(tacc) not allowed for proportions")),
                ZeroCellsMode::Default => (0.5, ZeroCellsScope::Only0, false),
            };
            let zc_desc = if et == "ftukeyprop" {
                None
            } else if !has_zero {
                Some("None; no zero cells".to_string())
            } else if is_none {
                Some("None".to_string())
            } else {
                let sc = match zc_scope {
                    ZeroCellsScope::Only0 => "only0",
                    ZeroCellsScope::AllIf0 => "allif0",
                    ZeroCellsScope::All => "all",
                };
                Some(format!("{zc_val}, {sc}"))
            };
            let mut es_v = vec![f64::NAN; n];
            let mut se_v = vec![f64::NAN; n];
            let mut ss_v = vec![f64::NAN; n];
            for i in 0..n {
                if !mask[i] {
                    continue;
                }
                if !(ns_raw[i].is_finite() && nn_raw[i].is_finite() && nn_raw[i] > 0.0) {
                    continue;
                }
                let e = ns_raw[i];
                let nn = nn_raw[i];
                ss_v[i] = nn;
                let row_zero = e == 0.0 || e == nn;
                let (ea, na) = if et != "ftukeyprop" && !is_none {
                    let apply = match zc_scope {
                        ZeroCellsScope::Only0 => row_zero,
                        ZeroCellsScope::AllIf0 => has_zero,
                        ZeroCellsScope::All => true,
                    };
                    if apply {
                        (e + zc_val, nn + 2.0 * zc_val)
                    } else {
                        (e, nn)
                    }
                } else {
                    (e, nn)
                };
                match et.as_str() {
                    "ftukeyprop" => {
                        es_v[i] = (e / (nn + 1.0)).sqrt().asin() + ((e + 1.0) / (nn + 1.0)).sqrt().asin();
                        se_v[i] = (1.0 / (nn + 0.5)).sqrt();
                    }
                    "proportion" => {
                        let p = ea / na;
                        es_v[i] = p;
                        se_v[i] = (p * (1.0 - p) / na).max(0.0).sqrt();
                    }
                    "logitprop" => {
                        if ea > 0.0 && ea < na {
                            let p = ea / na;
                            es_v[i] = (p / (1.0 - p)).ln();
                            se_v[i] = (1.0 / ea + 1.0 / (na - ea)).sqrt();
                        }
                    }
                    _ => unreachable!(),
                }
            }
            ("proportion", et, lbl, es_v, se_v, ss_v, zc_desc)
        }
        other => {
            return Err(rc_err(
                102,
                format!("meta esize expects 2, 4, or 6 variables, got {other}"),
            ))
        }
    };

    let slabels: Vec<String> = if let Some(ref sv) = opts.studylabel {
        read_str_col(ds, sv)?
    } else {
        (1..=n).map(|i| format!("Study {i}")).collect()
    };
    let z = z_crit(opts.level);
    let mut cil_out = vec![f64::NAN; n];
    let mut ciu_out = vec![f64::NAN; n];
    let mut ids = vec![f64::NAN; n];
    let mut n_miss = 0usize;
    let mut valid_k = 0usize;
    for i in 0..n {
        if !mask[i] {
            continue;
        }
        ids[i] = (i + 1) as f64;
        if es[i].is_finite() && se[i].is_finite() && se[i] > 0.0 {
            cil_out[i] = es[i] - z * se[i];
            ciu_out[i] = es[i] + z * se[i];
            valid_k += 1;
        } else {
            n_miss += 1;
        }
    }
    if valid_k == 0 {
        return Err(rc_err(2000, "no observations"));
    }

    clear_meta_all(ds);
    set_or_replace_num_var(ds, "_meta_id", VariableType::Long, "Study ID", ids)?;
    set_or_replace_str_var(ds, "_meta_studylabel", "Study label", slabels)?;
    set_or_replace_num_var(ds, "_meta_es", VariableType::Double, default_label, es)?;
    set_or_replace_num_var(ds, "_meta_se", VariableType::Double, "Std. err. for ES", se)?;
    set_or_replace_num_var(
        ds,
        "_meta_cil",
        VariableType::Double,
        &format!("{}% lower CI limit for ES", fmt_level(opts.level)),
        cil_out,
    )?;
    set_or_replace_num_var(
        ds,
        "_meta_ciu",
        VariableType::Double,
        &format!("{}% upper CI limit for ES", fmt_level(opts.level)),
        ciu_out,
    )?;
    set_or_replace_num_var(
        ds,
        "_meta_studysize",
        VariableType::Double,
        "Study size",
        ssize,
    )?;

    let eslabel = opts.eslabel.clone().unwrap_or_else(|| default_label.to_string());
    set_char(ds, "_meta_marker", META_MARKER)?;
    set_char(ds, "_meta_K", &valid_k.to_string())?;
    set_char(ds, "_meta_datatype", datatype)?;
    set_char(ds, "_meta_datavars", &vars.join(" "))?;
    set_char(ds, "_meta_estype", &estype)?;
    set_char(ds, "_meta_eslabel", &eslabel)?;
    set_char(ds, "_meta_eslabeldb", &eslabel)?;
    set_char(ds, "_meta_esvardb", "_meta_es")?;
    if opts.eslabel.is_some() {
        set_char(ds, "_meta_eslabelopt", &format!("eslabel({eslabel})"))?;
    }
    if let Some(ref eopt) = opts.esize {
        set_char(ds, "_meta_esizeopt", &format!("esize({eopt})"))?;
    }
    if opts.exact && estype == "hedgesg" {
        set_char(ds, "_meta_esopt_exact", "exact")?;
    }
    if opts.holkinse && matches!(estype.as_str(), "hedgesg" | "cohend") {
        set_char(ds, "_meta_esopt_holkinse", "holkinse")?;
    }
    if opts.unequal && estype == "mdiff" {
        set_char(ds, "_meta_esopt_unequal", "unequal")?;
    }
    if let Some(ref zc) = zc_desc {
        set_char(ds, "_meta_zcadj", zc)?;
    }
    match opts.zerocells {
        ZeroCellsMode::None => {
            set_char(ds, "_meta_zcopt", "none")?;
        }
        ZeroCellsMode::Tacc => {
            set_char(ds, "_meta_zcopt", "tacc")?;
        }
        ZeroCellsMode::Constant { val, scope } => {
            let sc = match scope {
                ZeroCellsScope::Only0 => "only0",
                ZeroCellsScope::AllIf0 => "allif0",
                ZeroCellsScope::All => "all",
            };
            set_char(ds, "_meta_zcvalue", &format!("{val}"))?;
            set_char(ds, "_meta_zcopt", sc)?;
        }
        ZeroCellsMode::Default => {}
    }
    set_char(
        ds,
        "_meta_studylabel",
        opts.studylabel.as_deref().unwrap_or("Generic"),
    )?;
    set_char(ds, "_meta_studysize", "_meta_studysize")?;
    set_char(ds, "_meta_model", opts.model.as_str())?;
    set_char(ds, "_meta_modellabel", opts.model.label())?;
    set_char(ds, "_meta_method", opts.method.as_str())?;
    set_char(ds, "_meta_methodlabel", opts.method.label())?;
    set_char(ds, "_meta_level", &fmt_level(opts.level))?;
    if opts.nometashow {
        set_char(ds, "_meta_show", "nometashow")?;
    }
    set_char(ds, "_meta_setcmdline", &opts.cmdline)?;

    match vars.len() {
        6 => {
            set_char(ds, "_meta_n1var", &vars[0])?;
            set_char(ds, "_meta_m1var", &vars[1])?;
            set_char(ds, "_meta_sd1var", &vars[2])?;
            set_char(ds, "_meta_n2var", &vars[3])?;
            set_char(ds, "_meta_m2var", &vars[4])?;
            set_char(ds, "_meta_sd2var", &vars[5])?;
        }
        4 => {
            set_char(ds, "_meta_n11var", &vars[0])?;
            set_char(ds, "_meta_n12var", &vars[1])?;
            set_char(ds, "_meta_n21var", &vars[2])?;
            set_char(ds, "_meta_n22var", &vars[3])?;
        }
        2 if opts.fisherz || opts.correlation => {
            set_char(ds, "_meta_rvar", &vars[0])?;
            set_char(ds, "_meta_nvar", &vars[1])?;
        }
        2 => {
            set_char(ds, "_meta_nsvar", &vars[0])?;
            set_char(ds, "_meta_nvar", &vars[1])?;
        }
        _ => {}
    }

    let settings = MetaSettings::from_dataset(ds)?;
    Ok((settings, n_miss))
}
