#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! SVG rendering helpers for Stata 19 `[META]` graphics commands:
//! - `meta forestplot`
//! - `meta funnelplot`
//! - `meta galbraithplot`
//! - `meta labbeplot`
//! - `estat bubbleplot`

use crate::meta::summarize::PoolResult;
use crate::meta::MetaModel;

fn esc_xml(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn nice_ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    if !lo.is_finite() || !hi.is_finite() || hi <= lo {
        return vec![0.0];
    }
    let span = hi - lo;
    let raw = span / (n.max(2) as f64);
    let mag = 10_f64.powf(raw.log10().floor());
    let norm = raw / mag;
    let step = if norm <= 1.5 {
        1.0 * mag
    } else if norm <= 3.0 {
        2.0 * mag
    } else if norm <= 7.0 {
        5.0 * mag
    } else {
        10.0 * mag
    };
    let start = (lo / step).ceil() * step;
    let mut ticks = Vec::new();
    let mut v = start;
    while v <= hi + 1e-9 * step && ticks.len() < 16 {
        let rounded = if v.abs() < 1e-12 * step { 0.0 } else { v };
        ticks.push(rounded);
        v += step;
    }
    if ticks.is_empty() {
        ticks.push(lo);
        ticks.push(hi);
    }
    ticks
}

#[derive(Debug, Clone)]
pub struct ForestRow {
    pub label: String,
    pub es: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
    pub weight_pct: f64,
    pub is_header: bool,
    pub is_summary: bool,
    pub is_overall: bool,
    pub is_spacer: bool,
    pub p_text: String,
    pub extra_cols: Vec<String>,
    pub rob_colors: Vec<String>,
    pub group_es_line: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct ForestPlotSpec {
    pub title: String,
    pub subtitle: String,
    pub es_label: String,
    pub ci_label: String,
    pub col_headers: Vec<String>,
    pub rows: Vec<ForestRow>,
    pub null_line: Option<f64>,
    pub es_line: Option<f64>,
    pub log_scale: bool,
    pub crop_lo: Option<f64>,
    pub crop_hi: Option<f64>,
    pub pred_lo: Option<f64>,
    pub pred_hi: Option<f64>,
    pub cred_lo: Option<f64>,
    pub cred_hi: Option<f64>,
    pub note: String,
    pub has_rob: bool,
    pub rob_labels: Vec<String>,
}

fn forest_panel_width(spec: &ForestPlotSpec) -> f64 {
    let extra_w = (spec.col_headers.len() as f64) * 56.0;
    let rob_w = if spec.has_rob {
        (spec.rob_labels.len() as f64) * 20.0 + 16.0
    } else {
        0.0
    };
    (185.0 + extra_w + 240.0 + rob_w + 195.0 + 40.0).max(720.0)
}

pub fn render_forest_svg(spec: &ForestPlotSpec) -> String {
    let row_h = 22.0_f64;
    let header_h = if spec.subtitle.is_empty() { 64.0 } else { 82.0 };
    let footer_h = if spec.note.is_empty() { 48.0 } else { 66.0 };
    let height = (header_h + (spec.rows.len().max(1) as f64) * row_h + footer_h).max(260.0);

    let extra_w = (spec.col_headers.len() as f64) * 56.0;
    let rob_w = if spec.has_rob {
        (spec.rob_labels.len() as f64) * 20.0 + 16.0
    } else {
        0.0
    };
    let label_w = 185.0_f64;
    let plot_w = 240.0_f64;
    let width = forest_panel_width(spec);

    let plot_x0 = 20.0 + label_w + extra_w;
    let plot_x1 = plot_x0 + plot_w;
    let rob_x0 = plot_x1 + 12.0;
    let stat_x0 = rob_x0 + rob_w;

    let tx = |v: f64| -> f64 {
        if spec.log_scale {
            if v > 0.0 {
                v.ln()
            } else {
                f64::NAN
            }
        } else {
            v
        }
    };

    let mut dlo = f64::INFINITY;
    let mut dhi = f64::NEG_INFINITY;
    for r in &spec.rows {
        if r.is_header || r.is_spacer {
            continue;
        }
        for &v in &[r.es, r.ci_lo, r.ci_hi] {
            let t = tx(v);
            if t.is_finite() {
                dlo = dlo.min(t);
                dhi = dhi.max(t);
            }
        }
    }
    if let Some(v) = spec.null_line {
        let t = tx(v);
        if t.is_finite() {
            dlo = dlo.min(t);
            dhi = dhi.max(t);
        }
    }
    if let Some(v) = spec.es_line {
        let t = tx(v);
        if t.is_finite() {
            dlo = dlo.min(t);
            dhi = dhi.max(t);
        }
    }
    if let (Some(plo), Some(phi)) = (spec.pred_lo, spec.pred_hi) {
        let tl = tx(plo);
        let th = tx(phi);
        if tl.is_finite() && th.is_finite() {
            dlo = dlo.min(tl);
            dhi = dhi.max(th);
        }
    }
    if let (Some(clo), Some(chi)) = (spec.cred_lo, spec.cred_hi) {
        let tl = tx(clo);
        let th = tx(chi);
        if tl.is_finite() && th.is_finite() {
            dlo = dlo.min(tl);
            dhi = dhi.max(th);
        }
    }
    if !dlo.is_finite() || !dhi.is_finite() {
        dlo = -1.0;
        dhi = 1.0;
    }
    if let Some(c) = spec.crop_lo {
        let t = tx(c);
        if t.is_finite() {
            dlo = t;
        }
    }
    if let Some(c) = spec.crop_hi {
        let t = tx(c);
        if t.is_finite() {
            dhi = t;
        }
    }
    if (dhi - dlo).abs() < 1e-9 {
        dlo -= 1.0;
        dhi += 1.0;
    }
    let pad = 0.06 * (dhi - dlo);
    let xmin = if spec.crop_lo.is_some() { dlo } else { dlo - pad };
    let xmax = if spec.crop_hi.is_some() { dhi } else { dhi + pad };
    let xmap = |v: f64| -> f64 {
        let t = tx(v).clamp(xmin, xmax);
        plot_x0 + (t - xmin) / (xmax - xmin) * plot_w
    };

    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n"
    ));
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{width:.0}\" height=\"{height:.0}\" fill=\"#ffffff\"/>\n"
    ));
    out.push_str("<style>text{font-family:Helvetica,Arial,sans-serif;fill:#1a1a1a;font-size:11px;}</style>\n");

    if !spec.title.is_empty() {
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"22\" text-anchor=\"middle\" font-size=\"14\" font-weight=\"bold\">{}</text>\n",
            width / 2.0,
            esc_xml(&spec.title)
        ));
    }
    if !spec.subtitle.is_empty() {
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"40\" text-anchor=\"middle\" font-size=\"12\" fill=\"#444444\">{}</text>\n",
            width / 2.0,
            esc_xml(&spec.subtitle)
        ));
    }

    let hdr_y = header_h - 10.0;
    out.push_str(&format!(
        "<text x=\"20\" y=\"{hdr_y:.1}\" font-weight=\"bold\">Study</text>\n"
    ));
    for (ci, ch) in spec.col_headers.iter().enumerate() {
        let cx = 20.0 + label_w + (ci as f64) * 56.0 + 28.0;
        out.push_str(&format!(
            "<text x=\"{cx:.1}\" y=\"{hdr_y:.1}\" text-anchor=\"middle\" font-weight=\"bold\">{}</text>\n",
            esc_xml(ch)
        ));
    }
    if spec.has_rob {
        for (ri, rl) in spec.rob_labels.iter().enumerate() {
            let rx = rob_x0 + (ri as f64) * 20.0 + 8.0;
            out.push_str(&format!(
                "<text x=\"{rx:.1}\" y=\"{hdr_y:.1}\" text-anchor=\"middle\" font-size=\"10\" font-weight=\"bold\">{}</text>\n",
                esc_xml(rl)
            ));
        }
    }
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{hdr_y:.1}\" text-anchor=\"end\" font-weight=\"bold\">{}</text>\n",
        stat_x0 + 130.0,
        esc_xml(&format!("{} {}", spec.es_label, spec.ci_label))
    ));
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{hdr_y:.1}\" text-anchor=\"end\" font-weight=\"bold\">Weight (%)</text>\n",
        stat_x0 + 190.0
    ));

    let rule_y = header_h - 4.0;
    out.push_str(&format!(
        "<line x1=\"16\" y1=\"{rule_y:.1}\" x2=\"{:.1}\" y2=\"{rule_y:.1}\" stroke=\"#222222\" stroke-width=\"1\"/>\n",
        width - 16.0
    ));

    let body_y1 = header_h + (spec.rows.len() as f64) * row_h;
    if let Some(nv) = spec.null_line {
        let t = tx(nv);
        if t.is_finite() && t >= xmin && t <= xmax {
            let x = xmap(nv);
            out.push_str(&format!(
                "<line x1=\"{x:.1}\" y1=\"{rule_y:.1}\" x2=\"{x:.1}\" y2=\"{body_y1:.1}\" stroke=\"#666666\" stroke-width=\"1\"/>\n"
            ));
        }
    }
    if let Some(ev) = spec.es_line {
        let t = tx(ev);
        if t.is_finite() && t >= xmin && t <= xmax {
            let x = xmap(ev);
            out.push_str(&format!(
                "<line x1=\"{x:.1}\" y1=\"{rule_y:.1}\" x2=\"{x:.1}\" y2=\"{body_y1:.1}\" stroke=\"#b22222\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n"
            ));
        }
    }

    let max_w = spec
        .rows
        .iter()
        .filter(|r| !r.is_summary && !r.is_header && !r.is_spacer && r.weight_pct.is_finite())
        .map(|r| r.weight_pct)
        .fold(0.0_f64, f64::max)
        .max(1.0);

    for (idx, r) in spec.rows.iter().enumerate() {
        let cy = header_h + (idx as f64 + 0.5) * row_h;
        if r.is_spacer {
            continue;
        }
        if r.is_header {
            out.push_str(&format!(
                "<text x=\"20\" y=\"{:.1}\" font-weight=\"bold\">{}</text>\n",
                cy + 4.0,
                esc_xml(&r.label)
            ));
            continue;
        }
        let weight_attr = if r.is_summary || r.is_overall {
            " font-weight=\"bold\""
        } else {
            ""
        };
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\"{weight_attr}>{}</text>\n",
            if r.is_summary { 28.0 } else { 24.0 },
            cy + 4.0,
            esc_xml(&r.label)
        ));
        for (ci, cv) in r.extra_cols.iter().enumerate() {
            let cx = 20.0 + label_w + (ci as f64) * 56.0 + 28.0;
            out.push_str(&format!(
                "<text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>\n",
                cy + 4.0,
                esc_xml(cv)
            ));
        }
        if r.es.is_finite() && r.ci_lo.is_finite() && r.ci_hi.is_finite() {
            let xlo = xmap(r.ci_lo);
            let xhi = xmap(r.ci_hi);
            let xes = xmap(r.es);
            if r.is_summary || r.is_overall {
                let fill = if r.is_overall { "#2b8a3e" } else { "#1f6fb2" };
                let dy = 6.0;
                out.push_str(&format!(
                    "<polygon points=\"{xlo:.1},{cy:.1} {xes:.1},{:.1} {xhi:.1},{cy:.1} {xes:.1},{:.1}\" fill=\"{fill}\" stroke=\"{fill}\" stroke-width=\"1\"/>\n",
                    cy - dy,
                    cy + dy
                ));
                if r.is_overall {
                    if let (Some(plo), Some(phi)) = (spec.pred_lo, spec.pred_hi) {
                        if plo.is_finite() && phi.is_finite() {
                            let pxl = xmap(plo);
                            let pxh = xmap(phi);
                            out.push_str(&format!(
                                "<line class=\"forest-pred-interval\" x1=\"{pxl:.1}\" y1=\"{:.1}\" x2=\"{pxh:.1}\" y2=\"{:.1}\" stroke=\"#2b8a3e\" stroke-width=\"2\"/>\n",
                                cy + 9.0,
                                cy + 9.0
                            ));
                        }
                    }
                    if let (Some(clo), Some(chi)) = (spec.cred_lo, spec.cred_hi) {
                        if clo.is_finite() && chi.is_finite() {
                            let cxl = xmap(clo);
                            let cxh = xmap(chi);
                            out.push_str(&format!(
                                "<line class=\"forest-cred-interval\" x1=\"{cxl:.1}\" y1=\"{:.1}\" x2=\"{cxh:.1}\" y2=\"{:.1}\" stroke=\"#1f6fb2\" stroke-width=\"1.6\" stroke-dasharray=\"3,2\"/>\n",
                                cy + 12.0,
                                cy + 12.0
                            ));
                        }
                    }
                }
            } else {
                out.push_str(&format!(
                    "<line x1=\"{xlo:.1}\" y1=\"{cy:.1}\" x2=\"{xhi:.1}\" y2=\"{cy:.1}\" stroke=\"#1a476f\" stroke-width=\"1.2\"/>\n"
                ));
                let sz = (3.5 + 6.5 * (r.weight_pct.max(0.0) / max_w).sqrt()).clamp(3.5, 10.5);
                out.push_str(&format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{sz:.1}\" height=\"{sz:.1}\" fill=\"#55752f\" stroke=\"#1a476f\" stroke-width=\"0.6\"/>\n",
                    xes - sz / 2.0,
                    cy - sz / 2.0
                ));
            }
            let es_str = if !r.p_text.is_empty() {
                r.p_text.clone()
            } else {
                format!("{:.2} [{:.2}, {:.2}]", r.es, r.ci_lo, r.ci_hi)
            };
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\"{weight_attr}>{}</text>\n",
                stat_x0 + 130.0,
                cy + 4.0,
                esc_xml(&es_str)
            ));
        }
        if r.weight_pct.is_finite() && !r.is_overall {
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\"{weight_attr}>{:.2}</text>\n",
                stat_x0 + 190.0,
                cy + 4.0,
                r.weight_pct
            ));
        } else if r.is_overall {
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\"{weight_attr}>100.00</text>\n",
                stat_x0 + 190.0,
                cy + 4.0
            ));
        }
        if spec.has_rob && !r.rob_colors.is_empty() {
            for (ri, col) in r.rob_colors.iter().enumerate() {
                let rx = rob_x0 + (ri as f64) * 20.0 + 8.0;
                out.push_str(&format!(
                    "<circle cx=\"{rx:.1}\" cy=\"{cy:.1}\" r=\"5.5\" fill=\"{col}\" stroke=\"#333333\" stroke-width=\"0.6\"/>\n"
                ));
            }
        }
    }

    let axis_y = body_y1 + 6.0;
    out.push_str(&format!(
        "<line x1=\"{plot_x0:.1}\" y1=\"{axis_y:.1}\" x2=\"{plot_x1:.1}\" y2=\"{axis_y:.1}\" stroke=\"#222222\" stroke-width=\"1\"/>\n"
    ));
    let ticks = nice_ticks(xmin, xmax, 5);
    for t in ticks {
        let px = plot_x0 + (t - xmin) / (xmax - xmin) * plot_w;
        if px >= plot_x0 - 1.0 && px <= plot_x1 + 1.0 {
            let lbl = if spec.log_scale {
                format!("{:.2}", t.exp())
            } else {
                format!("{t:.2}")
            };
            out.push_str(&format!(
                "<line x1=\"{px:.1}\" y1=\"{axis_y:.1}\" x2=\"{px:.1}\" y2=\"{:.1}\" stroke=\"#222222\" stroke-width=\"1\"/>\n",
                axis_y + 4.0
            ));
            out.push_str(&format!(
                "<text x=\"{px:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\">{lbl}</text>\n",
                axis_y + 16.0
            ));
        }
    }
    if !spec.note.is_empty() {
        out.push_str(&format!(
            "<text x=\"20\" y=\"{:.1}\" font-size=\"10\" fill=\"#444444\">{}</text>\n",
            height - 12.0,
            esc_xml(&spec.note)
        ));
    }
    out.push_str("</svg>\n");
    out
}

pub struct FunnelPlotSpec {
    pub title: String,
    pub x_label: String,
    pub y_label: String,
    pub xs: Vec<f64>,
    pub ys: Vec<f64>,
    pub theta: f64,
    pub metric: String, // "se" | "invse" | "var" | "invvar" | "n" | "invn"
    pub levels: Vec<f64>,
    pub contours: Vec<f64>,
    pub contour_side: String,
    pub imputed_xs: Vec<f64>,
    pub imputed_ys: Vec<f64>,
}

fn render_funnel_panel(spec: &FunnelPlotSpec, ml: f64, mt: f64, pw: f64, ph: f64, panel_title: Option<&str>) -> String {
    let mut xlo = spec.theta;
    let mut xhi = spec.theta;
    for &x in spec.xs.iter().chain(spec.imputed_xs.iter()) {
        if x.is_finite() {
            xlo = xlo.min(x);
            xhi = xhi.max(x);
        }
    }
    if !spec.contours.is_empty() {
        xlo = xlo.min(0.0);
        xhi = xhi.max(0.0);
    }
    let mut ylo = 0.0_f64;
    let mut yhi = 1.0_f64;
    let mut y_min_pos = f64::INFINITY;
    for &y in spec.ys.iter().chain(spec.imputed_ys.iter()) {
        if y.is_finite() {
            if y < ylo {
                ylo = y;
            }
            if y > yhi {
                yhi = y;
            }
            if y > 0.0 && y < y_min_pos {
                y_min_pos = y;
            }
        }
    }
    let invert_y = matches!(spec.metric.as_str(), "se" | "var" | "invn");
    if (xhi - xlo).abs() < 1e-9 {
        xlo -= 1.0;
        xhi += 1.0;
    }
    let xpad = 0.12 * (xhi - xlo);
    xlo -= xpad;
    xhi += xpad;
    let ypad = 0.08 * (yhi - ylo).max(1e-6);
    yhi += ypad;

    let xmap = |x: f64| ml + (x - xlo) / (xhi - xlo) * pw;
    let ymap = |y: f64| {
        if invert_y {
            mt + (y - ylo) / (yhi - ylo) * ph
        } else {
            mt + ph - (y - ylo) / (yhi - ylo) * ph
        }
    };
    let se_from_y = |y: f64| -> Option<f64> {
        match spec.metric.as_str() {
            "se" => (y >= 0.0).then_some(y),
            "invse" => (y > 0.0).then_some(1.0 / y),
            "var" => (y >= 0.0).then_some(y.sqrt()),
            "invvar" => (y > 0.0).then_some(1.0 / y.sqrt()),
            _ => None,
        }
    };

    let mut out = String::new();
    if let Some(pt) = panel_title {
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" font-weight=\"bold\">{}</text>\n",
            ml + pw / 2.0,
            mt - 10.0,
            esc_xml(pt)
        ));
    }
    out.push_str(&format!(
        "<rect x=\"{ml:.1}\" y=\"{mt:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#fafafa\" stroke=\"#333333\" stroke-width=\"1\"/>\n"
    ));

    // Contour polygons for SE metric (two-sided, upper, or lower)
    if spec.metric == "se" && !spec.contours.is_empty() {
        let mut sorted = spec.contours.clone();
        sorted.sort_by(|a, b| b.total_cmp(a));
        let colors = ["#e5e5e5", "#c8c8c8", "#a8a8a8"];
        let side = spec.contour_side.as_str();
        for (i, &pct) in sorted.iter().enumerate() {
            let z = if side == "upper" || side == "lower" {
                crate::regression::normal_inv_cdf(1.0 - pct / 100.0)
            } else {
                crate::regression::normal_inv_cdf(1.0 - pct / 200.0)
            };
            let xl = if side == "upper" {
                ml
            } else {
                xmap(-z * yhi).clamp(ml, ml + pw)
            };
            let xr = if side == "lower" {
                ml + pw
            } else {
                xmap(z * yhi).clamp(ml, ml + pw)
            };
            let x0 = xmap(0.0).clamp(ml, ml + pw);
            let y0 = ymap(0.0);
            let y1 = ymap(yhi);
            let col = colors[i % colors.len()];
            let pts = match side {
                // One-sided upper test: non-significant region is x < z_alpha * se (full left trapezoid)
                "upper" => format!("{ml:.1},{y0:.1} {x0:.1},{y0:.1} {xr:.1},{y1:.1} {ml:.1},{y1:.1}"),
                // One-sided lower test: non-significant region is x > -z_alpha * se (full right trapezoid)
                "lower" => {
                    let x_right = ml + pw;
                    format!("{x0:.1},{y0:.1} {x_right:.1},{y0:.1} {x_right:.1},{y1:.1} {xl:.1},{y1:.1}")
                }
                _ => format!("{x0:.1},{y0:.1} {xl:.1},{y1:.1} {xr:.1},{y1:.1}"),
            };
            out.push_str(&format!(
                "<polygon class=\"funnel-contour\" points=\"{pts}\" fill=\"{col}\" opacity=\"0.55\"/>\n"
            ));
        }
    }

    // Pseudo CI funnel lines/curves for se, invse, var, invvar metrics
    for &lvl in &spec.levels {
        let z = crate::meta::z_crit(lvl);
        if spec.metric == "se" {
            let x0 = xmap(spec.theta);
            let y0 = ymap(0.0);
            let xl = xmap(spec.theta - z * yhi).clamp(ml, ml + pw);
            let xr = xmap(spec.theta + z * yhi).clamp(ml, ml + pw);
            let y1 = ymap(yhi);
            out.push_str(&format!(
                "<line class=\"funnel-ci-line\" x1=\"{x0:.1}\" y1=\"{y0:.1}\" x2=\"{xl:.1}\" y2=\"{y1:.1}\" stroke=\"#1a476f\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n"
            ));
            out.push_str(&format!(
                "<line class=\"funnel-ci-line\" x1=\"{x0:.1}\" y1=\"{y0:.1}\" x2=\"{xr:.1}\" y2=\"{y1:.1}\" stroke=\"#1a476f\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n"
            ));
        } else if matches!(spec.metric.as_str(), "invse" | "var" | "invvar") {
            let y_start = if matches!(spec.metric.as_str(), "invse" | "invvar") {
                y_min_pos.min(yhi).max(ylo + 1e-6 * (yhi - ylo).max(1.0))
            } else {
                ylo.max(0.0)
            };
            let mut left_pts = String::new();
            let mut right_pts = String::new();
            for s in 0..=50 {
                let y = y_start + (yhi - y_start) * (s as f64) / 50.0;
                if let Some(se_v) = se_from_y(y) {
                    let px_l = xmap(spec.theta - z * se_v).clamp(ml, ml + pw);
                    let px_r = xmap(spec.theta + z * se_v).clamp(ml, ml + pw);
                    let py = ymap(y).clamp(mt, mt + ph);
                    left_pts.push_str(&format!("{px_l:.1},{py:.1} "));
                    right_pts.push_str(&format!("{px_r:.1},{py:.1} "));
                }
            }
            if !left_pts.is_empty() {
                out.push_str(&format!(
                    "<polyline class=\"funnel-ci-line\" points=\"{left_pts}\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n"
                ));
                out.push_str(&format!(
                    "<polyline class=\"funnel-ci-line\" points=\"{right_pts}\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n"
                ));
            }
        }
    }

    // Theta line
    let tx = xmap(spec.theta).clamp(ml, ml + pw);
    out.push_str(&format!(
        "<line x1=\"{tx:.1}\" y1=\"{mt:.1}\" x2=\"{tx:.1}\" y2=\"{:.1}\" stroke=\"#b22222\" stroke-width=\"1\"/>\n",
        mt + ph
    ));

    // Observed points
    for (&x, &y) in spec.xs.iter().zip(spec.ys.iter()) {
        if x.is_finite() && y.is_finite() {
            out.push_str(&format!(
                "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.5\" fill=\"#1a476f\" opacity=\"0.85\"/>\n",
                xmap(x),
                ymap(y)
            ));
        }
    }
    // Imputed points
    for (&x, &y) in spec.imputed_xs.iter().zip(spec.imputed_ys.iter()) {
        if x.is_finite() && y.is_finite() {
            out.push_str(&format!(
                "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.5\" fill=\"#e67700\" stroke=\"#8a4500\" stroke-width=\"0.8\"/>\n",
                xmap(x),
                ymap(y)
            ));
        }
    }

    // Axis ticks
    for t in nice_ticks(xlo, xhi, 5) {
        let px = xmap(t);
        out.push_str(&format!(
            "<text x=\"{px:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\">{t:.2}</text>\n",
            mt + ph + 16.0
        ));
    }
    for t in nice_ticks(ylo, yhi, 5) {
        let py = ymap(t);
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"10\">{t:.2}</text>\n",
            ml - 8.0,
            py + 4.0
        ));
    }
    out
}

pub fn render_funnel_svg(spec: &FunnelPlotSpec) -> String {
    let width = 640.0_f64;
    let height = 440.0_f64;
    let ml = 68.0_f64;
    let mr = 30.0_f64;
    let mt = 48.0_f64;
    let mb = 60.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n"
    ));
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{width:.0}\" height=\"{height:.0}\" fill=\"#ffffff\"/>\n"
    ));
    out.push_str("<style>text{font-family:Helvetica,Arial,sans-serif;fill:#1a1a1a;font-size:11px;}</style>\n");
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"26\" text-anchor=\"middle\" font-size=\"14\" font-weight=\"bold\">{}</text>\n",
        width / 2.0,
        esc_xml(&spec.title)
    ));
    out.push_str(&render_funnel_panel(spec, ml, mt, pw, ph, None));
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-weight=\"bold\">{}</text>\n",
        ml + pw / 2.0,
        height - 14.0,
        esc_xml(&spec.x_label)
    ));
    out.push_str(&format!(
        "<text x=\"18\" y=\"{:.1}\" text-anchor=\"middle\" font-weight=\"bold\" transform=\"rotate(-90 18 {:.1})\">{}</text>\n",
        mt + ph / 2.0,
        mt + ph / 2.0,
        esc_xml(&spec.y_label)
    ));
    out.push_str("</svg>\n");
    out
}

pub fn render_funnel_faceted_svg(title: &str, x_label: &str, y_label: &str, panels: &[(String, FunnelPlotSpec)]) -> String {
    let n = panels.len().max(1);
    let cols = if n == 1 { 1 } else { 2 };
    let rows = n.div_ceil(cols);
    let cell_w = 420.0_f64;
    let cell_h = 340.0_f64;
    let width = (cols as f64) * cell_w;
    let height = 56.0 + (rows as f64) * cell_h + 24.0;
    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n"
    ));
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{width:.0}\" height=\"{height:.0}\" fill=\"#ffffff\"/>\n"
    ));
    out.push_str("<style>text{font-family:Helvetica,Arial,sans-serif;fill:#1a1a1a;font-size:11px;}</style>\n");
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"28\" text-anchor=\"middle\" font-size=\"14\" font-weight=\"bold\">{}</text>\n",
        width / 2.0,
        esc_xml(title)
    ));
    for (idx, (lbl, spec)) in panels.iter().enumerate() {
        let r = idx / cols;
        let c = idx % cols;
        let ox = (c as f64) * cell_w;
        let oy = 48.0 + (r as f64) * cell_h;
        let ml = ox + 58.0;
        let mt = oy + 28.0;
        let pw = cell_w - 82.0;
        let ph = cell_h - 72.0;
        out.push_str("<g class=\"funnel-facet\">\n");
        out.push_str(&render_funnel_panel(spec, ml, mt, pw, ph, Some(lbl)));
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\" font-weight=\"bold\">{}</text>\n",
            ml + pw / 2.0,
            mt + ph + 34.0,
            esc_xml(x_label)
        ));
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\" font-weight=\"bold\" transform=\"rotate(-90 {:.1} {:.1})\">{}</text>\n",
            ox + 16.0,
            mt + ph / 2.0,
            ox + 16.0,
            mt + ph / 2.0,
            esc_xml(y_label)
        ));
        out.push_str("</g>\n");
    }
    out.push_str("</svg>\n");
    out
}

pub fn render_labbe_svg(
    title: &str,
    x_label: &str,
    y_label: &str,
    xs: &[f64],
    ys: &[f64],
    sizes: &[f64],
    curve: &[(f64, f64)],
) -> String {
    render_scatter_line_svg_with_curves(
        title,
        x_label,
        y_label,
        xs,
        ys,
        Some(sizes),
        &[],
        None,
        true,
        &[(curve, "labbe-pooled-curve", "#b22222")],
    )
}

pub fn render_bivariate_forest_svg(panels: &[(String, ForestPlotSpec)]) -> String {
    if panels.len() <= 1 {
        return panels.first().map(|(_, s)| render_forest_svg(s)).unwrap_or_default();
    }
    let mut out = String::new();
    let panel_ws: Vec<f64> = panels.iter().map(|(_, s)| forest_panel_width(s)).collect();
    let max_h = panels
        .iter()
        .map(|(_, s)| {
            let header_h = if s.subtitle.is_empty() { 64.0 } else { 82.0 };
            let footer_h = if s.note.is_empty() { 48.0 } else { 66.0 };
            (header_h + (s.rows.len().max(1) as f64) * 22.0 + footer_h).max(260.0)
        })
        .fold(400.0_f64, f64::max);
    let total_w: f64 = panel_ws.iter().sum();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{total_w:.0}\" height=\"{max_h:.0}\" viewBox=\"0 0 {total_w:.0} {max_h:.0}\">\n"
    ));
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{total_w:.0}\" height=\"{max_h:.0}\" fill=\"#ffffff\"/>\n"
    ));
    let mut x_off = 0.0_f64;
    for (i, (label, spec)) in panels.iter().enumerate() {
        let inner = render_forest_svg(spec);
        let stripped = inner
            .find('\n')
            .map(|p| &inner[p + 1..])
            .unwrap_or(&inner)
            .replace("</svg>\n", "")
            .replace("</svg>", "");
        out.push_str(&format!(
            "<g class=\"forest-panel\" data-panel=\"{}\" transform=\"translate({:.1}, 0)\">\n{stripped}\n</g>\n",
            esc_xml(label),
            x_off
        ));
        x_off += panel_ws[i];
    }
    out.push_str("</svg>\n");
    out
}

pub fn render_scatter_line_svg(
    title: &str,
    x_label: &str,
    y_label: &str,
    xs: &[f64],
    ys: &[f64],
    sizes: Option<&[f64]>,
    lines: &[(f64, f64, &str, &str)], // (intercept, slope, color, dasharray)
    ci_band: Option<&[(f64, f64, f64)]>, // (x, lo, hi)
    diag_line: bool,
) -> String {
    render_scatter_line_svg_with_curves(title, x_label, y_label, xs, ys, sizes, lines, ci_band, diag_line, &[])
}

pub fn render_scatter_line_svg_with_curves(
    title: &str,
    x_label: &str,
    y_label: &str,
    xs: &[f64],
    ys: &[f64],
    sizes: Option<&[f64]>,
    lines: &[(f64, f64, &str, &str)], // (intercept, slope, color, dasharray)
    ci_band: Option<&[(f64, f64, f64)]>, // (x, lo, hi)
    diag_line: bool,
    curves: &[(&[(f64, f64)], &str, &str)], // (points, css_class, color)
) -> String {
    let width = 640.0_f64;
    let height = 440.0_f64;
    let ml = 68.0_f64;
    let mr = 30.0_f64;
    let mt = 48.0_f64;
    let mb = 60.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let mut xlo = f64::INFINITY;
    let mut xhi = f64::NEG_INFINITY;
    let mut ylo = f64::INFINITY;
    let mut yhi = f64::NEG_INFINITY;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        if x.is_finite() && y.is_finite() {
            xlo = xlo.min(x);
            xhi = xhi.max(x);
            ylo = ylo.min(y);
            yhi = yhi.max(y);
        }
    }
    if let Some(band) = ci_band {
        for &(x, lo, hi) in band {
            if x.is_finite() {
                xlo = xlo.min(x);
                xhi = xhi.max(x);
            }
            if lo.is_finite() {
                ylo = ylo.min(lo);
            }
            if hi.is_finite() {
                yhi = yhi.max(hi);
            }
        }
    }
    if diag_line {
        let lo = xlo.min(ylo);
        let hi = xhi.max(yhi);
        xlo = lo;
        ylo = lo;
        xhi = hi;
        yhi = hi;
    }
    if !xlo.is_finite() || !xhi.is_finite() {
        xlo = 0.0;
        xhi = 1.0;
    }
    if !ylo.is_finite() || !yhi.is_finite() {
        ylo = -1.0;
        yhi = 1.0;
    }
    if (xhi - xlo).abs() < 1e-9 {
        xlo -= 1.0;
        xhi += 1.0;
    }
    if (yhi - ylo).abs() < 1e-9 {
        ylo -= 1.0;
        yhi += 1.0;
    }
    let xp = 0.08 * (xhi - xlo);
    let yp = 0.08 * (yhi - ylo);
    xlo -= xp;
    xhi += xp;
    ylo -= yp;
    yhi += yp;

    let xmap = |x: f64| ml + (x - xlo) / (xhi - xlo) * pw;
    let ymap = |y: f64| mt + ph - (y - ylo) / (yhi - ylo) * ph;

    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n"
    ));
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{width:.0}\" height=\"{height:.0}\" fill=\"#ffffff\"/>\n"
    ));
    out.push_str("<style>text{font-family:Helvetica,Arial,sans-serif;fill:#1a1a1a;font-size:11px;}</style>\n");
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"26\" text-anchor=\"middle\" font-size=\"14\" font-weight=\"bold\">{}</text>\n",
        width / 2.0,
        esc_xml(title)
    ));
    out.push_str(&format!(
        "<rect x=\"{ml:.1}\" y=\"{mt:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#fafafa\" stroke=\"#333333\" stroke-width=\"1\"/>\n"
    ));

    if let Some(band) = ci_band {
        if band.len() >= 2 {
            let mut pts = String::new();
            for &(x, _, hi) in band {
                pts.push_str(&format!("{:.1},{:.1} ", xmap(x), ymap(hi).clamp(mt, mt + ph)));
            }
            for &(x, lo, _) in band.iter().rev() {
                pts.push_str(&format!("{:.1},{:.1} ", xmap(x), ymap(lo).clamp(mt, mt + ph)));
            }
            out.push_str(&format!(
                "<polygon points=\"{pts}\" fill=\"#a6c8e0\" opacity=\"0.45\"/>\n"
            ));
        }
    }

    if diag_line {
        let lo = xlo.max(ylo);
        let hi = xhi.min(yhi);
        out.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#888888\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n",
            xmap(lo),
            ymap(lo),
            xmap(hi),
            ymap(hi)
        ));
    }

    for &(b0, b1, col, dash) in lines {
        let y0 = b0 + b1 * xlo;
        let y1 = b0 + b1 * xhi;
        let dash_attr = if dash.is_empty() {
            String::new()
        } else {
            format!(" stroke-dasharray=\"{dash}\"")
        };
        out.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{col}\" stroke-width=\"1.4\"{dash_attr}/>\n",
            xmap(xlo),
            ymap(y0).clamp(mt, mt + ph),
            xmap(xhi),
            ymap(y1).clamp(mt, mt + ph)
        ));
    }

    for &(curve, cls, col) in curves {
        if curve.len() >= 2 {
            let mut pts = String::new();
            for &(cx, cy) in curve {
                if cx.is_finite() && cy.is_finite() {
                    let px = xmap(cx);
                    let py = ymap(cy);
                    if px >= ml && px <= ml + pw && py >= mt && py <= mt + ph {
                        pts.push_str(&format!("{px:.1},{py:.1} "));
                    }
                }
            }
            if !pts.is_empty() {
                out.push_str(&format!(
                    "<polyline class=\"{cls}\" points=\"{pts}\" fill=\"none\" stroke=\"{col}\" stroke-width=\"1.6\"/>\n"
                ));
            }
        }
    }

    let max_s = sizes
        .map(|sv| sv.iter().copied().fold(0.0_f64, f64::max))
        .unwrap_or(1.0)
        .max(1e-12);
    for (i, (&x, &y)) in xs.iter().zip(ys.iter()).enumerate() {
        if !x.is_finite() || !y.is_finite() {
            continue;
        }
        let r = sizes
            .and_then(|sv| sv.get(i).copied())
            .filter(|s| s.is_finite() && *s > 0.0)
            .map(|s| 3.0 + 9.0 * (s / max_s).sqrt())
            .unwrap_or(3.5);
        out.push_str(&format!(
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{r:.1}\" fill=\"#1a476f\" fill-opacity=\"0.65\" stroke=\"#1a476f\" stroke-width=\"0.7\"/>\n",
            xmap(x),
            ymap(y)
        ));
    }

    for t in nice_ticks(xlo, xhi, 5) {
        let px = xmap(t);
        out.push_str(&format!(
            "<text x=\"{px:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\">{t:.2}</text>\n",
            mt + ph + 16.0
        ));
    }
    for t in nice_ticks(ylo, yhi, 5) {
        let py = ymap(t);
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"10\">{t:.2}</text>\n",
            ml - 8.0,
            py + 4.0
        ));
    }
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-weight=\"bold\">{}</text>\n",
        ml + pw / 2.0,
        height - 14.0,
        esc_xml(x_label)
    ));
    out.push_str(&format!(
        "<text x=\"18\" y=\"{:.1}\" text-anchor=\"middle\" font-weight=\"bold\" transform=\"rotate(-90 18 {:.1})\">{}</text>\n",
        mt + ph / 2.0,
        mt + ph / 2.0,
        esc_xml(y_label)
    ));
    out.push_str("</svg>\n");
    out
}

pub fn model_subtitle(model: MetaModel, method_label: &str) -> String {
    format!("{}: {method_label}", model.label())
}

pub fn pool_note(pool: &PoolResult, model: MetaModel) -> String {
    if model == MetaModel::Random {
        format!(
            "Heterogeneity: tau2 = {:.4}, I2 = {:.2}%, H2 = {:.2}  |  Q = {:.2} (df = {}, p = {:.4})",
            pool.tau2, pool.i2, pool.h2, pool.q, pool.df_q, pool.p_q
        )
    } else {
        format!(
            "Heterogeneity: Q = {:.2} (df = {}, p = {:.4})",
            pool.q, pool.df_q, pool.p_q
        )
    }
}
