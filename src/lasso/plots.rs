use std::path::Path;

use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::release::Release;
use dta::stata::dta::variable_type::VariableType;
use crate::dataset::{Cell, Dataset, VariableMeta};
use crate::errors::rc_err;

use super::{SelectionMethod, SubLasso};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XUnits {
    L1Norm,
    L1NormRaw,
    LnLambda,
    RLnLambda,
}

impl XUnits {
    pub fn parse(s: &str, default: Self) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "" => Ok(default),
            "l1norm" | "l1" => Ok(Self::L1Norm),
            "l1normraw" | "l1raw" => Ok(Self::L1NormRaw),
            "lnlambda" | "lnlam" => Ok(Self::LnLambda),
            "rlnlambda" | "rlnlam" => Ok(Self::RLnLambda),
            other => Err(rc_err(198, format!("invalid xunits({other})"))),
        }
    }

    fn label(&self) -> &'static str {
        match self {
            Self::L1Norm => "L1-norm of standardized coefficient vector",
            Self::L1NormRaw => "L1-norm of unstandardized coefficient vector",
            Self::LnLambda => "ln(lambda)",
            Self::RLnLambda => "lambda (reverse log scale)",
        }
    }

    fn x_value(&self, l1: f64, l1_raw: f64, lam: f64) -> f64 {
        match self {
            Self::L1Norm => l1,
            Self::L1NormRaw => l1_raw,
            Self::LnLambda => lam.max(1e-12).ln(),
            Self::RLnLambda => -lam.max(1e-12).ln(),
        }
    }
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

const PALETTE: &[&str] = &[
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
    "#bcbd22", "#17becf", "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173",
];

fn select_alpha_entries(sub: &SubLasso, alpha_opt: Option<f64>) -> Result<Vec<&super::GridEntry>, String> {
    let target = alpha_opt.unwrap_or(sub.alpha_sel);
    let mut best_alpha = sub.alpha_sel;
    let mut best_diff = f64::INFINITY;
    for &a in &sub.alphas {
        let d = (a - target).abs();
        if d < best_diff {
            best_diff = d;
            best_alpha = a;
        }
    }
    if alpha_opt.is_some() && best_diff > 1e-4 {
        return Err(rc_err(
            198,
            format!("alpha({target}) not found in estimation grid"),
        ));
    }
    let rows: Vec<_> = sub
        .grid
        .iter()
        .filter(|g| {
            (g.alpha - best_alpha).abs() <= 1e-6
                && (sub.selection != SelectionMethod::Adaptive || g.step == sub.n_steps)
        })
        .collect();
    if rows.is_empty() {
        Ok(sub.grid.iter().collect())
    } else {
        Ok(rows)
    }
}

fn sanitize_stata_varnames(names: &[String], reserved: &[&str]) -> Vec<String> {
    let mut used: std::collections::HashSet<String> = reserved
        .iter()
        .map(|s| s.to_ascii_lowercase())
        .collect();
    let mut out = Vec::with_capacity(names.len());
    for raw in names {
        let mut s: String = raw
            .chars()
            .map(|ch| {
                if ch.is_ascii_alphanumeric() || ch == '_' {
                    ch
                } else {
                    '_'
                }
            })
            .collect();
        if s.is_empty() || s.chars().next().is_some_and(|c| c.is_ascii_digit()) {
            s.insert_str(0, "c_");
        }
        s.truncate(28);
        let mut cand = s.clone();
        let mut idx = 2usize;
        while used.contains(&cand.to_ascii_lowercase()) {
            let suffix = format!("_{idx}");
            let base_len = 32usize.saturating_sub(suffix.len());
            cand = format!("{}{}", &s[..s.len().min(base_len)], suffix);
            idx += 1;
        }
        used.insert(cand.to_ascii_lowercase());
        out.push(cand);
    }
    out
}

fn save_plot_data_dta(
    path: &Path,
    replace: bool,
    cols: Vec<(String, String, Vec<f64>)>,
) -> Result<(), String> {
    if path.exists() && !replace {
        return Err(rc_err(602, format!("file {} already exists", path.display())));
    }
    let n = cols.first().map(|(_, _, v)| v.len()).unwrap_or(0);
    let variables: Vec<VariableMeta> = cols
        .iter()
        .map(|(name, label, _)| VariableMeta {
            name: name.clone(),
            storage_type: VariableType::Double,
            format: "%9.0g".to_string(),
            label: label.clone(),
            value_label: String::new(),
        })
        .collect();
    let rows: Vec<Vec<Cell>> = (0..n)
        .map(|i| {
            cols.iter()
                .map(|(_, _, v)| {
                    if v[i].is_finite() {
                        Cell::Number(v[i])
                    } else {
                        Cell::Missing
                    }
                })
                .collect()
        })
        .collect();
    let ds = Dataset {
        release: Release::V118,
        byte_order: ByteOrder::LittleEndian,
        dataset_label: String::new(),
        timestamp: None,
        variables,
        rows,
        value_labels: Vec::new(),
        characteristics: Vec::new(),
        sort_order: Vec::new(),
        sort_preserve_tags: Vec::new(),
    };
    ds.to_dta(path)
}

#[allow(clippy::too_many_arguments)]
pub fn render_coefpath_svg(
    sub: &SubLasso,
    xunits: XUnits,
    alpha_opt: Option<f64>,
    rawcoefs: bool,
    legend_on: bool,
    mono: bool,
    norefline: bool,
    xline_lambda: Option<f64>,
    minmax: bool,
    data_out: Option<(&Path, bool)>,
) -> Result<String, String> {
    let entries = select_alpha_entries(sub, alpha_opt)?;
    if entries.is_empty() {
        return Err(rc_err(498, "no grid entries available for coefpath"));
    }
    let p = sub.term_names.len();
    let use_mono = mono || p >= 100;

    let xs: Vec<f64> = entries
        .iter()
        .map(|g| xunits.x_value(g.l1_norm, g.l1_norm_raw, g.lambda))
        .collect();
    let mut y_min = 0.0_f64;
    let mut y_max = 0.0_f64;
    for g in &entries {
        let bv = if rawcoefs { &g.beta_raw } else { &g.beta_std };
        for &v in bv {
            if v < y_min {
                y_min = v;
            }
            if v > y_max {
                y_max = v;
            }
        }
    }
    if (y_max - y_min).abs() < 1e-12 {
        y_min -= 1.0;
        y_max += 1.0;
    }
    let x_min = xs.iter().copied().fold(f64::INFINITY, f64::min);
    let x_max = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let x_span = (x_max - x_min).max(1e-12);
    let y_span = (y_max - y_min).max(1e-12);

    if let Some((path, replace)) = data_out {
        let reserved = ["id", "lambda", "l1norm", "l1normraw", "xvar"];
        let coef_vnames = sanitize_stata_varnames(&sub.term_names, &reserved);
        let mut cols: Vec<(String, String, Vec<f64>)> = vec![
            ("id".to_string(), "Grid ID".to_string(), entries.iter().map(|g| g.id as f64).collect()),
            ("lambda".to_string(), "Lambda".to_string(), entries.iter().map(|g| g.lambda).collect()),
            ("l1norm".to_string(), "L1-norm (standardized)".to_string(), entries.iter().map(|g| g.l1_norm).collect()),
            ("l1normraw".to_string(), "L1-norm (unstandardized)".to_string(), entries.iter().map(|g| g.l1_norm_raw).collect()),
            ("xvar".to_string(), xunits.label().to_string(), xs.clone()),
        ];
        for (j, vname) in coef_vnames.into_iter().enumerate() {
            let vals: Vec<f64> = entries
                .iter()
                .map(|g| if rawcoefs { g.beta_raw[j] } else { g.beta_std[j] })
                .collect();
            cols.push((vname, sub.term_names[j].clone(), vals));
        }
        save_plot_data_dta(path, replace, cols)?;
    }

    let w = if legend_on { 900.0 } else { 760.0 };
    let h = 480.0;
    let pad_l = 75.0;
    let pad_r = if legend_on { 190.0 } else { 40.0 };
    let pad_t = 48.0;
    let pad_b = 64.0;
    let pw = w - pad_l - pad_r;
    let ph = h - pad_t - pad_b;
    let map_x = |x: f64| pad_l + (x - x_min) / x_span * pw;
    let map_y = |y: f64| pad_t + ph - (y - y_min) / y_span * ph;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
    svg.push_str(&format!(
        "<text x=\"{}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\">Coefficient paths</text>\n",
        pad_l + pw / 2.0
    ));
    svg.push_str(&format!(
        "<rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{pw}\" height=\"{ph}\" fill=\"none\" stroke=\"#333\"/>\n"
    ));

    // Zero baseline
    if y_min <= 0.0 && y_max >= 0.0 {
        let y0 = map_y(0.0);
        svg.push_str(&format!(
            "<line x1=\"{pad_l}\" y1=\"{y0:.2}\" x2=\"{}\" y2=\"{y0:.2}\" stroke=\"#ccc\" stroke-dasharray=\"3,3\"/>\n",
            pad_l + pw
        ));
    }

    // Coefficient paths
    for j in 0..p {
        let mut d = String::new();
        for (i, g) in entries.iter().enumerate() {
            let bv = if rawcoefs { &g.beta_raw } else { &g.beta_std };
            let px = map_x(xs[i]);
            let py = map_y(bv[j]);
            if i == 0 {
                d.push_str(&format!("M {px:.2} {py:.2}"));
            } else {
                d.push_str(&format!(" L {px:.2} {py:.2}"));
            }
        }
        let color = if use_mono {
            "#1f77b4"
        } else {
            PALETTE[j % PALETTE.len()]
        };
        svg.push_str(&format!(
            "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1.5\"/>\n"
        ));
    }

    // Default selected-lambda reference line
    if !norefline {
        let ref_x = entries
            .iter()
            .find(|g| g.id == sub.id_sel)
            .map(|g| xunits.x_value(g.l1_norm, g.l1_norm_raw, g.lambda));
        if let Some(rx) = ref_x {
            if rx >= x_min - 1e-9 && rx <= x_max + 1e-9 {
                let px = map_x(rx);
                svg.push_str(&format!(
                    "<line x1=\"{px:.2}\" y1=\"{pad_t}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#d62728\" stroke-dasharray=\"5,4\" stroke-width=\"1.3\"/>\n",
                    pad_t + ph
                ));
            }
        }
    }
    // Explicit xline() reference line (independent of norefline)
    if let Some(xl) = xline_lambda {
        let rx = match xunits {
            XUnits::L1Norm | XUnits::L1NormRaw | XUnits::LnLambda => xl,
            XUnits::RLnLambda => {
                if xl > 0.0 {
                    -xl.ln()
                } else {
                    xl
                }
            }
        };
        if rx >= x_min - 1e-9 && rx <= x_max + 1e-9 {
            let px = map_x(rx);
            svg.push_str(&format!(
                "<line x1=\"{px:.2}\" y1=\"{pad_t}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#d62728\" stroke-dasharray=\"5,4\" stroke-width=\"1.3\"/>\n",
                pad_t + ph
            ));
        }
    }

    // Axis ticks & labels
    let y_lbl = if rawcoefs {
        "Unstandardized coefficients"
    } else {
        "Standardized coefficients"
    };
    svg.push_str(&format!(
        "<text x=\"20\" y=\"{}\" text-anchor=\"middle\" transform=\"rotate(-90 20 {})\" font-family=\"sans-serif\" font-size=\"12\">{y_lbl}</text>\n",
        pad_t + ph / 2.0,
        pad_t + ph / 2.0
    ));
    svg.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\">{}</text>\n",
        pad_l + pw / 2.0,
        h - 18.0,
        xml_escape(xunits.label())
    ));
    if minmax {
        svg.push_str(&format!(
            "<text x=\"{pad_l}\" y=\"{}\" font-family=\"sans-serif\" font-size=\"10\">{:.3}</text>\n",
            pad_t + ph + 16.0,
            x_min
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"10\">{:.3}</text>\n",
            pad_l + pw,
            pad_t + ph + 16.0,
            x_max
        ));
    }

    if legend_on && p <= 40 {
        for (j, name) in sub.term_names.iter().enumerate() {
            let lx = pad_l + pw + 16.0;
            let ly = pad_t + 14.0 + j as f64 * 16.0;
            let color = if use_mono {
                "#1f77b4"
            } else {
                PALETTE[j % PALETTE.len()]
            };
            svg.push_str(&format!(
                "<line x1=\"{lx}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{color}\" stroke-width=\"2\"/>\n",
                ly - 4.0,
                lx + 16.0,
                ly - 4.0
            ));
            svg.push_str(&format!(
                "<text x=\"{}\" y=\"{ly}\" font-family=\"sans-serif\" font-size=\"10\">{}</text>\n",
                lx + 22.0,
                xml_escape(name)
            ));
        }
    }

    svg.push_str("</svg>\n");
    Ok(svg)
}

#[allow(clippy::too_many_arguments)]
pub fn render_cv_or_bic_svg(
    sub: &SubLasso,
    is_bic: bool,
    xunits: XUnits,
    alpha_opt: Option<f64>,
    show_se: bool,
    no_min_line: bool,
    no_ls_line: bool,
    show_seline: bool,
    hrefline: bool,
    minmax: bool,
    data_out: Option<(&Path, bool)>,
) -> Result<String, String> {
    let entries = select_alpha_entries(sub, alpha_opt)?;
    let pts: Vec<_> = entries
        .iter()
        .filter_map(|g| {
            let yv = if is_bic { g.bic } else { g.cvm }?;
            let x = xunits.x_value(g.l1_norm, g.l1_norm_raw, g.lambda);
            Some((*g, x, yv, g.cv_se.unwrap_or(0.0)))
        })
        .collect();
    if pts.is_empty() {
        let what = if is_bic { "BIC" } else { "CV" };
        return Err(rc_err(498, format!("no {what} data available to plot")));
    }

    if let Some((path, replace)) = data_out {
        let col_name = if is_bic { "bic" } else { "cvm" };
        let cols = vec![
            ("id".to_string(), "Grid ID".to_string(), pts.iter().map(|(g, _, _, _)| g.id as f64).collect()),
            ("lambda".to_string(), "Lambda".to_string(), pts.iter().map(|(g, _, _, _)| g.lambda).collect()),
            ("l1norm".to_string(), "L1-norm (standardized)".to_string(), pts.iter().map(|(g, _, _, _)| g.l1_norm).collect()),
            ("l1normraw".to_string(), "L1-norm (unstandardized)".to_string(), pts.iter().map(|(g, _, _, _)| g.l1_norm_raw).collect()),
            (col_name.to_string(), String::new(), pts.iter().map(|(_, _, y, _)| *y).collect()),
        ];
        save_plot_data_dta(path, replace, cols)?;
    }

    let x_min = pts.iter().map(|(_, x, _, _)| *x).fold(f64::INFINITY, f64::min);
    let x_max = pts.iter().map(|(_, x, _, _)| *x).fold(f64::NEG_INFINITY, f64::max);
    let mut y_min = f64::INFINITY;
    let mut y_max = f64::NEG_INFINITY;
    for (_, _, y, se) in &pts {
        let lo = if show_se && !is_bic { y - se } else { *y };
        let hi = if show_se && !is_bic { y + se } else { *y };
        y_min = y_min.min(lo);
        y_max = y_max.max(hi);
    }
    if (y_max - y_min).abs() < 1e-12 {
        y_min -= 1.0;
        y_max += 1.0;
    }
    let x_span = (x_max - x_min).max(1e-12);
    let y_span = (y_max - y_min).max(1e-12);

    let w = 760.0;
    let h = 480.0;
    let pad_l = 80.0;
    let pad_r = 40.0;
    let pad_t = 48.0;
    let pad_b = 64.0;
    let pw = w - pad_l - pad_r;
    let ph = h - pad_t - pad_b;
    let map_x = |x: f64| pad_l + (x - x_min) / x_span * pw;
    let map_y = |y: f64| pad_t + ph - (y - y_min) / y_span * ph;

    let title = if is_bic {
        "BIC plot"
    } else {
        "Cross-validation plot"
    };
    let y_lbl = if is_bic {
        "BIC function"
    } else {
        "Cross-validation function"
    };

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
    svg.push_str(&format!(
        "<text x=\"{}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\">{title}</text>\n",
        pad_l + pw / 2.0
    ));
    svg.push_str(&format!(
        "<rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{pw}\" height=\"{ph}\" fill=\"none\" stroke=\"#333\"/>\n"
    ));

    if show_se && !is_bic {
        for (_, x, y, se) in &pts {
            let px = map_x(*x);
            let py_lo = map_y(y - se);
            let py_hi = map_y(y + se);
            svg.push_str(&format!(
                "<line x1=\"{px:.2}\" y1=\"{py_lo:.2}\" x2=\"{px:.2}\" y2=\"{py_hi:.2}\" stroke=\"#9ecae1\" stroke-width=\"1.2\"/>\n"
            ));
        }
    }

    let mut d = String::new();
    for (i, (_, x, y, _)) in pts.iter().enumerate() {
        let px = map_x(*x);
        let py = map_y(*y);
        if i == 0 {
            d.push_str(&format!("M {px:.2} {py:.2}"));
        } else {
            d.push_str(&format!(" L {px:.2} {py:.2}"));
        }
    }
    svg.push_str(&format!(
        "<path d=\"{d}\" fill=\"none\" stroke=\"#1f77b4\" stroke-width=\"2\"/>\n"
    ));

    let min_id = if is_bic { sub.id_bic } else { sub.id_cv };
    if !no_min_line {
        if let Some(mid) = min_id {
            if let Some((_, rx, ry, _)) = pts.iter().find(|(g, _, _, _)| g.id == mid) {
                let px = map_x(*rx);
                let py = map_y(*ry);
                svg.push_str(&format!(
                    "<line x1=\"{px:.2}\" y1=\"{pad_t}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#d62728\" stroke-dasharray=\"5,4\" stroke-width=\"1.3\"/>\n",
                    pad_t + ph
                ));
                if hrefline {
                    svg.push_str(&format!(
                        "<line x1=\"{pad_l}\" y1=\"{py:.2}\" x2=\"{}\" y2=\"{py:.2}\" stroke=\"#d62728\" stroke-dasharray=\"3,3\" stroke-width=\"1\"/>\n",
                        pad_l + pw
                    ));
                }
            }
        }
    }
    if show_seline && !is_bic {
        if let Some(sid) = sub.id_serule {
            if let Some((_, rx, _, _)) = pts.iter().find(|(g, _, _, _)| g.id == sid) {
                let px = map_x(*rx);
                svg.push_str(&format!(
                    "<line x1=\"{px:.2}\" y1=\"{pad_t}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#2ca02c\" stroke-dasharray=\"4,4\" stroke-width=\"1.3\"/>\n",
                    pad_t + ph
                ));
            }
        }
    }
    if !no_ls_line && min_id != Some(sub.id_sel) {
        if let Some((_, rx, _, _)) = pts.iter().find(|(g, _, _, _)| g.id == sub.id_sel) {
            let px = map_x(*rx);
            svg.push_str(&format!(
                "<line x1=\"{px:.2}\" y1=\"{pad_t}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#ff7f0e\" stroke-dasharray=\"2,3\" stroke-width=\"1.3\"/>\n",
                pad_t + ph
            ));
        }
    }

    svg.push_str(&format!(
        "<text x=\"22\" y=\"{}\" text-anchor=\"middle\" transform=\"rotate(-90 22 {})\" font-family=\"sans-serif\" font-size=\"12\">{y_lbl}</text>\n",
        pad_t + ph / 2.0,
        pad_t + ph / 2.0
    ));
    svg.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\">{}</text>\n",
        pad_l + pw / 2.0,
        h - 18.0,
        xml_escape(xunits.label())
    ));
    if minmax {
        svg.push_str(&format!(
            "<text x=\"{pad_l}\" y=\"{}\" font-family=\"sans-serif\" font-size=\"10\">{:.3}</text>\n",
            pad_t + ph + 16.0,
            x_min
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"10\">{:.3}</text>\n",
            pad_l + pw,
            pad_t + ph + 16.0,
            x_max
        ));
    }
    svg.push_str("</svg>\n");
    Ok(svg)
}
