use crate::dataset::Dataset;

const PALETTE: [&str; 6] = [
    "#1a476f", // Stata navy
    "#90353b", // Stata maroon
    "#55752f", // Stata forest green
    "#e37e00", // Stata dark orange
    "#6e8e84", // Stata teal
    "#c10534", // Stata cranberry
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlotKind {
    Scatter,
    Line,
    Connected,
    Bar,
    RArea,
    RCap,
}

#[derive(Debug, Clone)]
pub struct Series {
    pub label: String,
    pub kind: PlotKind,
    pub xs: Vec<f64>,
    pub ys: Vec<f64>,
}

#[derive(Debug, Clone, Default)]
pub struct SeriesStyle {
    pub color: Option<String>,
    pub fill_opacity: Option<f64>,
    pub dasharray: Option<String>,
    pub stroke_width: Option<f64>,
    pub rarea_hi: Option<Vec<f64>>,
}

/// Parse a Stata color spec optionally carrying an opacity suffix (`%50`, `navy%50`, `navy`).
pub fn parse_stata_color_with_opacity(raw: &str) -> (Option<String>, Option<f64>) {
    let t = raw.trim();
    if let Some((c_part, op_part)) = t.split_once('%') {
        let color = if c_part.trim().is_empty() {
            None
        } else {
            parse_stata_color(c_part.trim())
        };
        let opacity = op_part
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .map(|pct| (pct / 100.0).clamp(0.0, 1.0));
        (color, opacity)
    } else {
        (parse_stata_color(t), None)
    }
}

pub fn parse_stata_color(raw: &str) -> Option<String> {
    let t = raw.trim().to_ascii_lowercase();
    let t = t.split_once('%').map(|(c, _)| c.trim()).unwrap_or(&t);
    if t.starts_with('#') && (t.len() == 4 || t.len() == 7) {
        return Some(t.to_string());
    }
    let hex = match t {
        "navy" => "#1a476f",
        "maroon" => "#90353b",
        "forest_green" | "forestgreen" => "#55752f",
        "dkorange" | "darkorange" => "#e37e00",
        "teal" => "#6e8e84",
        "cranberry" => "#c10534",
        "red" | "stred" => "#d62728",
        "blue" => "#1f77b4",
        "stblue" => "#1a85ff",
        "stgreen" => "#00bf7f",
        "styellow" => "#ffd700",
        "green" => "#2ca02c",
        "black" => "#000000",
        "white" => "#ffffff",
        "gray" | "grey" | "gs8" => "#808080",
        "dkgray" | "dkgrey" | "gs4" => "#404040",
        "ltgray" | "ltgrey" | "gs12" => "#c0c0c0",
        "orange" => "#ff7f0e",
        "purple" => "#9467bd",
        "gold" => "#ffd200",
        "olive" | "olive_teal" => "#6e8e84",
        "emerald" => "#008000",
        "brown" | "sienna" => "#a0522d",
        "magenta" => "#ff00ff",
        "cyan" | "ltblue" => "#add8e6",
        "midblue" => "#4169e1",
        "dknavy" => "#0f2c4c",
        "sand" => "#b8a060",
        "none" => "none",
        _ => return None,
    };
    Some(hex.to_string())
}

pub fn parse_stata_lpattern(raw: &str) -> Option<Option<String>> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "solid" | "l" => Some(None),
        "dash" | "-" => Some(Some("8,4".to_string())),
        "dot" | "." => Some(Some("2,3".to_string())),
        "dash_dot" | "-." => Some(Some("8,3,2,3".to_string())),
        "shortdash" | "--" => Some(Some("4,3".to_string())),
        "shortdash_dot" => Some(Some("4,3,2,3".to_string())),
        "longdash" => Some(Some("12,4".to_string())),
        "longdash_dot" => Some(Some("12,3,2,3".to_string())),
        "blank" => Some(Some("0,10000".to_string())),
        _ => None,
    }
}

pub fn parse_stata_lwidth(raw: &str) -> Option<f64> {
    let t = raw.trim().to_ascii_lowercase();
    if let Ok(v) = t.parse::<f64>() {
        if v.is_finite() && v > 0.0 {
            return Some(v * 2.0);
        }
    }
    let w = match t.as_str() {
        "none" => 0.0,
        "vvthin" => 0.5,
        "vthin" => 0.8,
        "thin" => 1.0,
        "medthin" => 1.5,
        "medium" => 2.0,
        "medthick" => 2.6,
        "thick" => 3.2,
        "vthick" => 4.2,
        "vvthick" => 5.5,
        _ => return None,
    };
    Some(w)
}

#[derive(Debug, Clone, Default)]
pub struct GraphOptions {
    pub title: Option<String>,
    pub subtitle: Option<String>,
    pub note: Option<String>,
    pub xtitle: Option<String>,
    pub ytitle: Option<String>,
    pub ylabel_map: Vec<(f64, String)>,
    pub ylines: Vec<f64>,
    pub yline_labels: Vec<(f64, String)>,
    pub xlines: Vec<f64>,
    pub point_labels: Vec<(f64, f64, String)>,
    pub hide_markers: bool,
    pub xticks: Option<Vec<f64>>,
    pub xmticks: Option<Vec<f64>>,
    pub yticks: Option<Vec<f64>>,
    pub base: Option<f64>,
    pub bins: Option<usize>,
    pub discrete: bool,
    pub hist_mode: HistMode,
    pub show_normal: bool,
    pub addplot_series: Vec<Series>,
    pub series_styles: Vec<SeriesStyle>,
}

#[derive(Debug, Clone)]
pub struct HistogramMeta {
    pub bins: usize,
    pub start: f64,
    pub width: f64,
    pub discrete: bool,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum HistMode {
    #[default]
    Density,
    Frequency,
    Fraction,
    Percent,
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}

fn nice_ticks(min_v: f64, max_v: f64, target_ticks: usize) -> (f64, f64, Vec<f64>) {
    if !min_v.is_finite() || !max_v.is_finite() {
        return (0.0, 1.0, vec![0.0, 0.5, 1.0]);
    }
    let (lo, hi) = if (max_v - min_v).abs() < 1e-12 {
        (min_v - 1.0, max_v + 1.0)
    } else {
        (min_v, max_v)
    };
    let range = hi - lo;
    let rough_step = range / (target_ticks.max(2) as f64);
    let mag = 10.0_f64.powf(rough_step.log10().floor());
    let norm = rough_step / mag;
    let nice_norm = if norm <= 1.5 {
        1.0
    } else if norm < 2.8 {
        2.0
    } else if norm <= 7.0 {
        5.0
    } else {
        10.0
    };
    let step = nice_norm * mag;
    let nice_min = (lo / step).floor() * step;
    let nice_max = (hi / step).ceil() * step;
    let mut ticks = Vec::new();
    let mut cur = nice_min;
    let mut guard = 0;
    while cur <= nice_max + 0.5 * step && guard < 30 {
        let cleaned = if cur.abs() < 1e-12 * step { 0.0 } else { cur };
        ticks.push(cleaned);
        cur += step;
        guard += 1;
    }
    (nice_min, nice_max, ticks)
}

fn format_tick(v: f64) -> String {
    if v.abs() >= 1e6 || (v != 0.0 && v.abs() < 1e-3) {
        format!("{v:.2e}")
    } else if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{v:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

pub fn render_histogram_svg(
    dataset: &Dataset,
    var: &str,
    mask: &[bool],
    opts: &GraphOptions,
) -> Result<(String, HistogramMeta), String> {
    let col = dataset.column_index(var)?;
    let vname = &dataset.variables[col].name;
    let mut vals: Vec<f64> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        if let Some(v) = dataset.rows[r][col].as_number() {
            if v.is_finite() {
                vals.push(v);
            }
        }
    }
    if vals.is_empty() {
        return Err("histogram: no non-missing observations".to_string());
    }
    let n = vals.len();
    let min_v = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max_v = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let (n_bins, width) = if opts.discrete {
        let mut sorted = vals.clone();
        sorted.sort_by(|a, b| a.total_cmp(b));
        sorted.dedup();
        let mut min_gap = f64::INFINITY;
        for w in sorted.windows(2) {
            let g = w[1] - w[0];
            if g > 1e-12 && g < min_gap {
                min_gap = g;
            }
        }
        let w = if min_gap.is_finite() { min_gap } else { 1.0 };
        let b = (((max_v - min_v) / w).round() as usize).saturating_add(1).max(1);
        (b, w)
    } else {
        let b = opts
            .bins
            .unwrap_or_else(|| {
                ((n as f64).sqrt().min(10.0 * (n as f64).log10()))
                    .floor()
                    .clamp(1.0, 1000.0) as usize
            })
            .max(1);
        let span = if (max_v - min_v).abs() < 1e-12 {
            1.0
        } else {
            max_v - min_v
        };
        (b, span / (b as f64))
    };
    let span = (n_bins as f64) * width;
    let mut counts = vec![0usize; n_bins];
    for &v in &vals {
        let mut idx = ((v - min_v) / width).floor() as usize;
        if idx >= n_bins {
            idx = n_bins - 1;
        }
        counts[idx] += 1;
    }

    let nf = n as f64;
    let heights: Vec<f64> = counts
        .iter()
        .map(|&c| match opts.hist_mode {
            HistMode::Frequency => c as f64,
            HistMode::Fraction => (c as f64) / nf,
            HistMode::Percent => 100.0 * (c as f64) / nf,
            HistMode::Density => (c as f64) / (nf * width),
        })
        .collect();
    let mut max_h = heights.iter().copied().fold(0.0_f64, f64::max).max(1e-9);
    let mut x_min_all = min_v;
    let mut x_max_all = min_v + span;
    let scale_factor = match opts.hist_mode {
        HistMode::Density => 1.0,
        HistMode::Fraction => width,
        HistMode::Percent => 100.0 * width,
        HistMode::Frequency => nf * width,
    };
    let normal_params = if opts.show_normal && n >= 2 {
        let mean = vals.iter().sum::<f64>() / nf;
        let var = vals
            .iter()
            .map(|&x| {
                let d = x - mean;
                d * d
            })
            .sum::<f64>()
            / (nf - 1.0);
        let sd = var.sqrt();
        if sd.is_finite() && sd > 0.0 {
            let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
            max_h = max_h.max(scale_factor * inv_sqrt_2pi / sd);
            Some((mean, sd))
        } else {
            None
        }
    } else {
        None
    };
    for ser in &opts.addplot_series {
        for (&xv, &yv) in ser.xs.iter().zip(ser.ys.iter()) {
            if xv.is_finite() {
                x_min_all = x_min_all.min(xv);
                x_max_all = x_max_all.max(xv);
            }
            if yv.is_finite() {
                max_h = max_h.max(yv);
            }
        }
    }

    let mut x_lo_raw = x_min_all;
    let mut x_hi_raw = x_max_all;
    for &xl in &opts.xlines {
        if xl.is_finite() {
            x_lo_raw = x_lo_raw.min(xl);
            x_hi_raw = x_hi_raw.max(xl);
        }
    }
    let (mut x_lo, mut x_hi, mut x_ticks) = nice_ticks(x_lo_raw, x_hi_raw, 6);
    if let Some(ref xt) = opts.xticks {
        if !xt.is_empty() {
            x_ticks = xt.clone();
            let tmin = xt.iter().copied().fold(f64::INFINITY, f64::min);
            let tmax = xt.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            x_lo = x_lo.min(tmin);
            x_hi = x_hi.max(tmax);
        }
    }
    let (y_lo, y_hi, y_ticks) = nice_ticks(0.0, max_h * 1.05, 5);

    let w = 720.0;
    let h = 500.0;
    let ml = 75.0;
    let mr = 30.0;
    let mt = if opts.title.is_some() { 55.0 } else { 30.0 };
    let mb = 65.0;
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let sx = |x: f64| ml + (x - x_lo) / (x_hi - x_lo) * pw;
    let sy = |y: f64| mt + ph - (y - y_lo) / (y_hi - y_lo) * ph;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n");
    svg.push_str(&format!(
        "<rect x=\"{ml}\" y=\"{mt}\" width=\"{pw}\" height=\"{ph}\" fill=\"#ffffff\" stroke=\"#cccccc\" stroke-width=\"1\"/>\n"
    ));

    // Horizontal gridlines and y ticks
    for &yt in &y_ticks {
        let py = sy(yt);
        svg.push_str(&format!(
            "<line x1=\"{ml}\" y1=\"{py:.2}\" x2=\"{}\" y2=\"{py:.2}\" stroke=\"#e6ecec\" stroke-width=\"1\"/>\n",
            ml + pw
        ));
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{}</text>\n",
            ml - 8.0,
            py + 4.0,
            xml_escape(&format_tick(yt))
        ));
    }

    // X ticks
    for &xt in &x_ticks {
        let px = sx(xt);
        svg.push_str(&format!(
            "<line x1=\"{px:.2}\" y1=\"{}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#444444\" stroke-width=\"1\"/>\n",
            mt + ph,
            mt + ph + 5.0
        ));
        svg.push_str(&format!(
            "<text x=\"{px:.2}\" y=\"{}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{}</text>\n",
            mt + ph + 20.0,
            xml_escape(&format_tick(xt))
        ));
    }

    // Histogram bars
    let bar_fill = opts
        .series_styles
        .first()
        .and_then(|s| s.color.as_deref())
        .unwrap_or("#cac27e");
    let bar_op = opts
        .series_styles
        .first()
        .and_then(|s| s.fill_opacity)
        .unwrap_or(1.0);
    for (b, &bh) in heights.iter().enumerate() {
        let bx0 = sx(min_v + (b as f64) * width);
        let bx1 = sx(min_v + ((b + 1) as f64) * width);
        let by = sy(bh);
        let base_y = sy(0.0);
        let rect_h = (base_y - by).max(0.0);
        let rect_w = (bx1 - bx0).max(1.0);
        svg.push_str(&format!(
            "<rect x=\"{bx0:.2}\" y=\"{by:.2}\" width=\"{rect_w:.2}\" height=\"{rect_h:.2}\" fill=\"{bar_fill}\" fill-opacity=\"{bar_op:.2}\" stroke=\"#888888\" stroke-width=\"0.7\"/>\n"
        ));
    }

    // Reference xlines
    for &xl in &opts.xlines {
        if xl.is_finite() {
            let px = sx(xl);
            svg.push_str(&format!(
                "<line data-xline=\"{}\" x1=\"{px:.2}\" y1=\"{mt}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#c10534\" stroke-width=\"1.2\" stroke-dasharray=\"5,3\"/>\n",
                format_tick(xl),
                mt + ph
            ));
        }
    }

    // Optional overlaid fitted normal density curve
    if let Some((mean, sd)) = normal_params {
        let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
        let steps = 120usize;
        let mut d = String::new();
        for i in 0..=steps {
            let frac = (i as f64) / (steps as f64);
            let x = x_lo + frac * (x_hi - x_lo);
            let z = (x - mean) / sd;
            let y = scale_factor * (inv_sqrt_2pi / sd) * (-0.5 * z * z).exp();
            let gx = sx(x);
            let gy = sy(y);
            if i == 0 {
                d.push_str(&format!("M {gx:.2} {gy:.2}"));
            } else {
                d.push_str(&format!(" L {gx:.2} {gy:.2}"));
            }
        }
        svg.push_str(&format!(
            "<path d=\"{d}\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1.6\"/>\n"
        ));
    }

    // Optional addplot() overlay series
    for (si, ser) in opts.addplot_series.iter().enumerate() {
        let color = PALETTE[si % PALETTE.len()];
        match ser.kind {
            PlotKind::Line | PlotKind::Connected => {
                let mut pts: Vec<(f64, f64)> = ser
                    .xs
                    .iter()
                    .zip(ser.ys.iter())
                    .filter(|(x, y)| x.is_finite() && y.is_finite())
                    .map(|(&x, &y)| (x, y))
                    .collect();
                pts.sort_by(|a, b| a.0.total_cmp(&b.0));
                if !pts.is_empty() {
                    let mut d = String::new();
                    for (i, &(x, y)) in pts.iter().enumerate() {
                        if i == 0 {
                            d.push_str(&format!("M {:.2} {:.2}", sx(x), sy(y)));
                        } else {
                            d.push_str(&format!(" L {:.2} {:.2}", sx(x), sy(y)));
                        }
                    }
                    svg.push_str(&format!(
                        "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1.8\"/>\n"
                    ));
                }
                if ser.kind == PlotKind::Connected {
                    for &(x, y) in &pts {
                        svg.push_str(&format!(
                            "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"2.5\" fill=\"{color}\"/>\n",
                            sx(x),
                            sy(y)
                        ));
                    }
                }
            }
            PlotKind::Scatter | PlotKind::Bar => {
                for (&x, &y) in ser.xs.iter().zip(ser.ys.iter()) {
                    if x.is_finite() && y.is_finite() {
                        svg.push_str(&format!(
                            "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"2.5\" fill=\"{color}\"/>\n",
                            sx(x),
                            sy(y)
                        ));
                    }
                }
            }
            PlotKind::RArea | PlotKind::RCap => {}
        }
    }

    // Optional marker text labels
    for (lx, ly, text) in &opts.point_labels {
        if lx.is_finite() && ly.is_finite() {
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222222\">{}</text>\n",
                sx(*lx),
                sy(*ly) - (if opts.hide_markers { 0.0 } else { 5.0 }),
                xml_escape(text)
            ));
        }
    }

    // Axes lines
    svg.push_str(&format!(
        "<line x1=\"{ml}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"#222222\" stroke-width=\"1.2\"/>\n",
        mt + ph,
        ml + pw,
        mt + ph
    ));
    svg.push_str(&format!(
        "<line x1=\"{ml}\" y1=\"{mt}\" x2=\"{ml}\" y2=\"{}\" stroke=\"#222222\" stroke-width=\"1.2\"/>\n",
        mt + ph
    ));

    // Titles
    if let Some(ref title) = opts.title {
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\" fill=\"#1e2d53\">{}</text>\n",
            w / 2.0,
            xml_escape(title)
        ));
    }
    if let Some(ref sub) = opts.subtitle {
        let sy_sub = if opts.title.is_some() { 44.0 } else { 24.0 };
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{sy_sub:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333333\">{}</text>\n",
            w / 2.0,
            xml_escape(sub)
        ));
    }
    if let Some(ref note) = opts.note {
        svg.push_str(&format!(
            "<text x=\"{ml:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#555555\">{}</text>\n",
            h - 6.0,
            xml_escape(note)
        ));
    }
    let xt = opts.xtitle.as_deref().unwrap_or(vname);
    svg.push_str(&format!(
        "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\">{}</text>\n",
        ml + pw / 2.0,
        h - 16.0,
        xml_escape(xt)
    ));
    let default_yt = match opts.hist_mode {
        HistMode::Density => "Density",
        HistMode::Frequency => "Frequency",
        HistMode::Fraction => "Fraction",
        HistMode::Percent => "Percent",
    };
    let yt = opts.ytitle.as_deref().unwrap_or(default_yt);
    svg.push_str(&format!(
        "<text x=\"20\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\" transform=\"rotate(-90 20 {:.2})\">{}</text>\n",
        mt + ph / 2.0,
        mt + ph / 2.0,
        xml_escape(yt)
    ));

    svg.push_str("</svg>\n");
    Ok((
        svg,
        HistogramMeta {
            bins: n_bins,
            start: min_v,
            width,
            discrete: opts.discrete,
        },
    ))
}

#[derive(Debug, Clone)]
pub struct GladderOptions {
    pub title: Option<String>,
    pub xtitle: String,
    pub ytitle: String,
    pub caption: String,
    pub hist_mode: HistMode,
    pub bins: Option<usize>,
    pub show_normal: bool,
    pub hide_xlabels: bool,
    pub hide_ylabels: bool,
}

pub fn render_gladder_svg(vals: &[f64], opts: &GladderOptions) -> Result<String, String> {
    if vals.is_empty() {
        return Err("gladder: no non-missing observations".to_string());
    }

    type TransFn = fn(f64) -> Option<f64>;
    let transforms: [(&str, TransFn); 9] = [
        ("Cubic", |x| {
            let v = x * x * x;
            v.is_finite().then_some(v)
        }),
        ("Square", |x| {
            let v = x * x;
            v.is_finite().then_some(v)
        }),
        ("Identity", |x| x.is_finite().then_some(x)),
        ("Square root", |x| {
            (x >= 0.0).then(|| x.sqrt()).filter(|v| v.is_finite())
        }),
        ("Log", |x| {
            (x > 0.0).then(|| x.ln()).filter(|v| v.is_finite())
        }),
        ("1/Square root", |x| {
            (x > 0.0).then(|| -1.0 / x.sqrt()).filter(|v| v.is_finite())
        }),
        ("Inverse", |x| {
            (x != 0.0).then(|| -1.0 / x).filter(|v| v.is_finite())
        }),
        ("1/Square", |x| {
            (x != 0.0).then(|| -1.0 / (x * x)).filter(|v| v.is_finite())
        }),
        ("1/Cubic", |x| {
            (x != 0.0)
                .then(|| -1.0 / (x * x * x))
                .filter(|v| v.is_finite())
        }),
    ];

    let w = 900.0;
    let h = 720.0;
    let ml = if opts.ytitle.is_empty() { 26.0 } else { 44.0 };
    let mr = 22.0;
    let mt = if opts.title.is_some() { 50.0 } else { 22.0 };
    let mb = 56.0;
    let col_gap = 16.0;
    let row_gap = 18.0;
    let cell_w = (w - ml - mr - 2.0 * col_gap) / 3.0;
    let cell_h = (h - mt - mb - 2.0 * row_gap) / 3.0;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n");

    if let Some(ref title) = opts.title {
        if !title.is_empty() {
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"28\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\" fill=\"#1e2d53\">{}</text>\n",
                w / 2.0,
                xml_escape(title)
            ));
        }
    }

    let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();

    for (idx, (label, tf)) in transforms.iter().enumerate() {
        let row = idx / 3;
        let col = idx % 3;
        let cx = ml + (col as f64) * (cell_w + col_gap);
        let cy = mt + (row as f64) * (cell_h + row_gap);

        let pml = if opts.hide_ylabels { 10.0 } else { 42.0 };
        let pmr = 10.0;
        let pmt = 24.0;
        let pmb = if opts.hide_xlabels { 10.0 } else { 22.0 };
        let px = cx + pml;
        let py = cy + pmt;
        let pw = (cell_w - pml - pmr).max(20.0);
        let ph = (cell_h - pmt - pmb).max(20.0);

        // Panel title
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#1e2d53\">{}</text>\n",
            px + pw / 2.0,
            cy + 16.0,
            xml_escape(label)
        ));

        // Panel plot box
        svg.push_str(&format!(
            "<rect x=\"{px:.2}\" y=\"{py:.2}\" width=\"{pw:.2}\" height=\"{ph:.2}\" fill=\"#ffffff\" stroke=\"#cccccc\" stroke-width=\"1\"/>\n"
        ));

        // Transform values; leave panel blank if undefined for any observation
        let tvals: Vec<f64> = vals.iter().filter_map(|&x| tf(x)).collect();
        if tvals.len() != vals.len() || tvals.is_empty() {
            continue;
        }

        let n = tvals.len();
        let nf = n as f64;
        let min_v = tvals.iter().copied().fold(f64::INFINITY, f64::min);
        let max_v = tvals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let n_bins = opts
            .bins
            .unwrap_or_else(|| {
                let mut uniq = tvals.clone();
                uniq.sort_by(|a, b| a.total_cmp(b));
                uniq.dedup_by(|a, b| (*a - *b).abs() == 0.0);
                let nu = uniq.len().max(1) as f64;
                if nu <= 1.0 {
                    1
                } else {
                    nu.sqrt()
                        .min(10.0 * nu.log10())
                        .round()
                        .clamp(1.0, 1000.0) as usize
                }
            })
            .max(1);
        let span = if (max_v - min_v).abs() < 1e-12 {
            1.0
        } else {
            max_v - min_v
        };
        let width = span / (n_bins as f64);

        let mut counts = vec![0usize; n_bins];
        for &v in &tvals {
            let mut b = ((v - min_v) / width).floor() as usize;
            if b >= n_bins {
                b = n_bins - 1;
            }
            counts[b] += 1;
        }

        let heights: Vec<f64> = counts
            .iter()
            .map(|&c| match opts.hist_mode {
                HistMode::Frequency => c as f64,
                HistMode::Fraction => (c as f64) / nf,
                HistMode::Percent => 100.0 * (c as f64) / nf,
                HistMode::Density => (c as f64) / (nf * width),
            })
            .collect();

        let scale_factor = match opts.hist_mode {
            HistMode::Density => 1.0,
            HistMode::Fraction => width,
            HistMode::Percent => 100.0 * width,
            HistMode::Frequency => nf * width,
        };

        let normal_params = if opts.show_normal && n >= 2 {
            let mean = tvals.iter().sum::<f64>() / nf;
            let var = tvals
                .iter()
                .map(|&x| {
                    let d = x - mean;
                    d * d
                })
                .sum::<f64>()
                / (nf - 1.0);
            let sd = var.sqrt();
            if sd.is_finite() && sd > 0.0 {
                Some((mean, sd))
            } else {
                None
            }
        } else {
            None
        };

        let max_bar = heights.iter().copied().fold(0.0_f64, f64::max);
        let max_norm = normal_params
            .map(|(_, sd)| scale_factor * inv_sqrt_2pi / sd)
            .unwrap_or(0.0);
        let max_y = max_bar.max(max_norm).max(1e-9);

        let (x_lo, x_hi, x_ticks) = nice_ticks(min_v, min_v + span, 4);
        let (y_lo, y_hi, y_ticks) = nice_ticks(0.0, max_y * 1.05, 4);

        let sx = |x: f64| px + (x - x_lo) / (x_hi - x_lo) * pw;
        let sy = |y: f64| py + ph - (y - y_lo) / (y_hi - y_lo) * ph;

        // Horizontal gridlines and y ticks
        for &yt in &y_ticks {
            let gy = sy(yt);
            svg.push_str(&format!(
                "<line x1=\"{px:.2}\" y1=\"{gy:.2}\" x2=\"{:.2}\" y2=\"{gy:.2}\" stroke=\"#e6ecec\" stroke-width=\"0.8\"/>\n",
                px + pw
            ));
            if !opts.hide_ylabels {
                svg.push_str(&format!(
                    "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222222\">{}</text>\n",
                    px - 5.0,
                    gy + 3.0,
                    xml_escape(&format_tick(yt))
                ));
            }
        }

        // X ticks
        if !opts.hide_xlabels {
            for &xt in &x_ticks {
                let gx = sx(xt);
                svg.push_str(&format!(
                    "<line x1=\"{gx:.2}\" y1=\"{:.2}\" x2=\"{gx:.2}\" y2=\"{:.2}\" stroke=\"#444444\" stroke-width=\"0.8\"/>\n",
                    py + ph,
                    py + ph + 3.5
                ));
                svg.push_str(&format!(
                    "<text x=\"{gx:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222222\">{}</text>\n",
                    py + ph + 13.0,
                    xml_escape(&format_tick(xt))
                ));
            }
        }

        // Histogram bars
        let base_y = sy(0.0);
        for (b, &bh) in heights.iter().enumerate() {
            let bx0 = sx(min_v + (b as f64) * width);
            let bx1 = sx(min_v + ((b + 1) as f64) * width);
            let by = sy(bh);
            let rect_h = (base_y - by).max(0.0);
            let rect_w = (bx1 - bx0).max(1.0);
            svg.push_str(&format!(
                "<rect x=\"{bx0:.2}\" y=\"{by:.2}\" width=\"{rect_w:.2}\" height=\"{rect_h:.2}\" fill=\"#cac27e\" stroke=\"#d7d29e\" stroke-width=\"0.8\"/>\n"
            ));
        }

        // Overlaid fitted normal density curve
        if let Some((mean, sd)) = normal_params {
            let steps = 80usize;
            let mut d = String::new();
            for i in 0..=steps {
                let frac = (i as f64) / (steps as f64);
                let x = x_lo + frac * (x_hi - x_lo);
                let z = (x - mean) / sd;
                let y = scale_factor * (inv_sqrt_2pi / sd) * (-0.5 * z * z).exp();
                let gx = sx(x);
                let gy = sy(y);
                if i == 0 {
                    d.push_str(&format!("M {gx:.2} {gy:.2}"));
                } else {
                    d.push_str(&format!(" L {gx:.2} {gy:.2}"));
                }
            }
            svg.push_str(&format!(
                "<path d=\"{d}\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1.5\"/>\n"
            ));
        }

        // Panel axes
        svg.push_str(&format!(
            "<line x1=\"{px:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#222222\" stroke-width=\"1\"/>\n",
            py + ph,
            px + pw,
            py + ph
        ));
        svg.push_str(&format!(
            "<line x1=\"{px:.2}\" y1=\"{py:.2}\" x2=\"{px:.2}\" y2=\"{:.2}\" stroke=\"#222222\" stroke-width=\"1\"/>\n",
            py + ph
        ));
    }

    // Overall y-axis label
    if !opts.ytitle.is_empty() {
        let mid_y = mt + (h - mt - mb) / 2.0;
        svg.push_str(&format!(
            "<text x=\"18\" y=\"{mid_y:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\" transform=\"rotate(-90 18 {mid_y:.2})\">{}</text>\n",
            xml_escape(&opts.ytitle)
        ));
    }

    // Overall x-axis title
    if !opts.xtitle.is_empty() {
        let mid_x = ml + (w - ml - mr) / 2.0;
        svg.push_str(&format!(
            "<text x=\"{mid_x:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\">{}</text>\n",
            h - 30.0,
            xml_escape(&opts.xtitle)
        ));
    }

    // Caption
    if !opts.caption.is_empty() {
        svg.push_str(&format!(
            "<text x=\"{ml:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#333333\">{}</text>\n",
            h - 10.0,
            xml_escape(&opts.caption)
        ));
    }

    svg.push_str("</svg>\n");
    Ok(svg)
}

pub fn render_twoway_svg(
    series_list: &[Series],
    x_label: &str,
    opts: &GraphOptions,
) -> Result<String, String> {
    if series_list.is_empty() || series_list.iter().all(|s| s.xs.is_empty()) {
        return Err("twoway: no non-missing observations to plot".to_string());
    }
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_min = f64::INFINITY;
    let mut y_max = f64::NEG_INFINITY;
    for (idx, s) in series_list.iter().enumerate() {
        for (&x, &y) in s.xs.iter().zip(s.ys.iter()) {
            if x.is_finite() && y.is_finite() {
                x_min = x_min.min(x);
                x_max = x_max.max(x);
                y_min = y_min.min(y);
                y_max = y_max.max(y);
            }
        }
        if let Some(hi_vals) = opts.series_styles.get(idx).and_then(|st| st.rarea_hi.as_deref()) {
            for &y2 in hi_vals {
                if y2.is_finite() {
                    y_min = y_min.min(y2);
                    y_max = y_max.max(y2);
                }
            }
        }
        if s.kind == PlotKind::Bar {
            y_min = y_min.min(opts.base.unwrap_or(0.0));
        }
    }
    for &yl in &opts.ylines {
        if yl.is_finite() {
            y_min = y_min.min(yl);
            y_max = y_max.max(yl);
        }
    }
    for &xl in &opts.xlines {
        if xl.is_finite() {
            x_min = x_min.min(xl);
            x_max = x_max.max(xl);
        }
    }
    let (mut x_lo, mut x_hi, mut x_ticks) = nice_ticks(x_min, x_max, 6);
    if let Some(ref xt) = opts.xticks {
        if !xt.is_empty() {
            x_ticks = xt.clone();
            let tmin = xt.iter().copied().fold(f64::INFINITY, f64::min);
            let tmax = xt.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            x_lo = x_lo.min(tmin);
            x_hi = x_hi.max(tmax);
            if (x_hi - x_lo).abs() < 1e-12 {
                x_lo -= 1.0;
                x_hi += 1.0;
            }
        }
    }
    if let Some(ref xmt) = opts.xmticks {
        for &xm in xmt {
            if xm.is_finite() {
                x_lo = x_lo.min(xm);
                x_hi = x_hi.max(xm);
            }
        }
    }
    let (mut y_lo, mut y_hi, mut y_ticks) = nice_ticks(y_min, y_max, 5);
    if let Some(ref yt) = opts.yticks {
        if !yt.is_empty() {
            y_ticks = yt.clone();
            let tmin = yt.iter().copied().fold(f64::INFINITY, f64::min);
            let tmax = yt.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            y_lo = y_lo.min(tmin);
            y_hi = y_hi.max(tmax);
            if (y_hi - y_lo).abs() < 1e-12 {
                y_lo -= 1.0;
                y_hi += 1.0;
            }
        }
    }

    let show_legend = series_list.len() > 1;
    let has_yline_labels = !opts.yline_labels.is_empty();
    let w = 720.0;
    let extra_top = (if opts.title.is_some() { 25.0 } else { 0.0 })
        + (if opts.subtitle.is_some() { 18.0 } else { 0.0 });
    let extra_bot = (if show_legend { 30.0 } else { 0.0 })
        + (if opts.note.is_some() { 18.0 } else { 0.0 });
    let h = 500.0 + extra_bot + if opts.subtitle.is_some() { 18.0 } else { 0.0 };
    let ml = 75.0;
    let mr = if has_yline_labels { 82.0 } else { 30.0 };
    let mt = 30.0 + extra_top;
    let mb = 65.0 + extra_bot;
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let sx = |x: f64| ml + (x - x_lo) / (x_hi - x_lo) * pw;
    let sy = |y: f64| mt + ph - (y - y_lo) / (y_hi - y_lo) * ph;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n");
    svg.push_str(&format!(
        "<rect x=\"{ml}\" y=\"{mt}\" width=\"{pw}\" height=\"{ph}\" fill=\"#ffffff\" stroke=\"#cccccc\" stroke-width=\"1\"/>\n"
    ));

    // Gridlines and y ticks
    for &yt in &y_ticks {
        let py = sy(yt);
        let y_lbl = opts
            .ylabel_map
            .iter()
            .find(|(v, _)| (*v - yt).abs() < 1e-6)
            .map(|(_, s)| s.clone())
            .unwrap_or_else(|| format_tick(yt));
        svg.push_str(&format!(
            "<line x1=\"{ml}\" y1=\"{py:.2}\" x2=\"{}\" y2=\"{py:.2}\" stroke=\"#e6ecec\" stroke-width=\"1\"/>\n",
            ml + pw
        ));
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{}</text>\n",
            ml - 8.0,
            py + 4.0,
            xml_escape(&y_lbl)
        ));
    }

    // X ticks
    for &xt in &x_ticks {
        let px = sx(xt);
        svg.push_str(&format!(
            "<line x1=\"{px:.2}\" y1=\"{}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#444444\" stroke-width=\"1\"/>\n",
            mt + ph,
            mt + ph + 5.0
        ));
        svg.push_str(&format!(
            "<text x=\"{px:.2}\" y=\"{}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{}</text>\n",
            mt + ph + 20.0,
            xml_escape(&format_tick(xt))
        ));
    }

    // X minor ticks
    if let Some(ref xmt) = opts.xmticks {
        for &xm in xmt {
            if xm.is_finite() {
                let px = sx(xm);
                svg.push_str(&format!(
                    "<line x1=\"{px:.2}\" y1=\"{}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#666666\" stroke-width=\"0.8\"/>\n",
                    mt + ph,
                    mt + ph + 3.0
                ));
            }
        }
    }

    // Reference ylines
    for &yl in &opts.ylines {
        if yl.is_finite() {
            let py = sy(yl);
            svg.push_str(&format!(
                "<line data-yline=\"{}\" x1=\"{ml}\" y1=\"{py:.2}\" x2=\"{}\" y2=\"{py:.2}\" stroke=\"#c10534\" stroke-width=\"1.2\" stroke-dasharray=\"5,3\"/>\n",
                format_tick(yl),
                ml + pw
            ));
        }
    }
    for (yl, lbl) in &opts.yline_labels {
        if yl.is_finite() {
            let py = sy(*yl);
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#222222\">{}</text>\n",
                ml + pw + 6.0,
                py + 3.5,
                xml_escape(lbl)
            ));
        }
    }

    // Reference xlines
    for &xl in &opts.xlines {
        if xl.is_finite() {
            let px = sx(xl);
            svg.push_str(&format!(
                "<line data-xline=\"{}\" x1=\"{px:.2}\" y1=\"{mt}\" x2=\"{px:.2}\" y2=\"{}\" stroke=\"#c10534\" stroke-width=\"1.2\" stroke-dasharray=\"5,3\"/>\n",
                format_tick(xl),
                mt + ph
            ));
        }
    }

    // Series
    for (idx, s) in series_list.iter().enumerate() {
        let st = opts.series_styles.get(idx);
        let color = st
            .and_then(|x| x.color.as_deref())
            .unwrap_or(PALETTE[idx % PALETTE.len()]);
        let sw = st.and_then(|x| x.stroke_width).unwrap_or(2.0);
        let dash_attr = match st.and_then(|x| x.dasharray.as_deref()) {
            Some(da) if !da.is_empty() => format!(" stroke-dasharray=\"{da}\""),
            _ => String::new(),
        };
        match s.kind {
            PlotKind::Scatter => {
                let fo = st.and_then(|x| x.fill_opacity).unwrap_or(0.85);
                if !opts.hide_markers {
                    for (&x, &y) in s.xs.iter().zip(s.ys.iter()) {
                        svg.push_str(&format!(
                            "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"3.2\" fill=\"{color}\" fill-opacity=\"{fo:.2}\"/>\n",
                            sx(x),
                            sy(y)
                        ));
                    }
                }
            }
            PlotKind::Line | PlotKind::Connected => {
                let mut pts: Vec<(f64, f64)> = s.xs.iter().copied().zip(s.ys.iter().copied()).collect();
                pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
                if !pts.is_empty() {
                    let mut d = String::new();
                    for (i, &(x, y)) in pts.iter().enumerate() {
                        if i == 0 {
                            d.push_str(&format!("M {:.2} {:.2}", sx(x), sy(y)));
                        } else {
                            d.push_str(&format!(" L {:.2} {:.2}", sx(x), sy(y)));
                        }
                    }
                    svg.push_str(&format!(
                        "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{sw:.2}\"{dash_attr}/>\n"
                    ));
                    if s.kind == PlotKind::Connected {
                        for &(x, y) in &pts {
                            svg.push_str(&format!(
                                "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"3\" fill=\"{color}\"/>\n",
                                sx(x),
                                sy(y)
                            ));
                        }
                    }
                }
            }
            PlotKind::Bar => {
                let fo = st.and_then(|x| x.fill_opacity).unwrap_or(0.85);
                let n_bars = s.xs.len().max(1);
                let bw = (pw / (n_bars as f64) * 0.65).clamp(2.0, 40.0);
                let base_y = sy(opts.base.unwrap_or(0.0));
                for (&x, &y) in s.xs.iter().zip(s.ys.iter()) {
                    let px = sx(x) - bw / 2.0;
                    let py = sy(y);
                    let top = py.min(base_y);
                    let rh = (base_y - py).abs();
                    svg.push_str(&format!(
                        "<rect x=\"{px:.2}\" y=\"{top:.2}\" width=\"{bw:.2}\" height=\"{rh:.2}\" fill=\"{color}\" fill-opacity=\"{fo:.2}\"/>\n"
                    ));
                }
            }
            PlotKind::RArea => {
                if let Some(hi_vals) = st.and_then(|x| x.rarea_hi.as_deref()) {
                    let mut pts: Vec<(f64, f64, f64)> = s
                        .xs
                        .iter()
                        .copied()
                        .zip(s.ys.iter().copied())
                        .zip(hi_vals.iter().copied())
                        .map(|((x, y1), y2)| (x, y1, y2))
                        .filter(|&(x, y1, y2)| x.is_finite() && y1.is_finite() && y2.is_finite())
                        .collect();
                    pts.sort_by(|a, b| a.0.total_cmp(&b.0));
                    if !pts.is_empty() {
                        let mut poly = String::new();
                        for &(x, _, y2) in &pts {
                            poly.push_str(&format!("{:.2},{:.2} ", sx(x), sy(y2)));
                        }
                        for &(x, y1, _) in pts.iter().rev() {
                            poly.push_str(&format!("{:.2},{:.2} ", sx(x), sy(y1)));
                        }
                        let op = st.and_then(|x| x.fill_opacity).unwrap_or(0.25);
                        svg.push_str(&format!(
                            "<polygon points=\"{}\" fill=\"{color}\" fill-opacity=\"{op:.2}\" stroke=\"none\"/>\n",
                            poly.trim()
                        ));
                    }
                }
            }
            PlotKind::RCap => {
                if let Some(hi_vals) = st.and_then(|x| x.rarea_hi.as_deref()) {
                    let lw = st.and_then(|x| x.stroke_width).unwrap_or(1.5);
                    for ((&x, &y1), &y2) in s.xs.iter().zip(s.ys.iter()).zip(hi_vals.iter()) {
                        if x.is_finite() && y1.is_finite() && y2.is_finite() {
                            let px = sx(x);
                            let py1 = sy(y1);
                            let py2 = sy(y2);
                            svg.push_str(&format!(
                                "<line x1=\"{px:.2}\" y1=\"{py1:.2}\" x2=\"{px:.2}\" y2=\"{py2:.2}\" stroke=\"{color}\" stroke-width=\"{lw:.2}\"/>\n"
                            ));
                            svg.push_str(&format!(
                                "<line x1=\"{:.2}\" y1=\"{py1:.2}\" x2=\"{:.2}\" y2=\"{py1:.2}\" stroke=\"{color}\" stroke-width=\"{lw:.2}\"/>\n",
                                px - 4.0,
                                px + 4.0
                            ));
                            svg.push_str(&format!(
                                "<line x1=\"{:.2}\" y1=\"{py2:.2}\" x2=\"{:.2}\" y2=\"{py2:.2}\" stroke=\"{color}\" stroke-width=\"{lw:.2}\"/>\n",
                                px - 4.0,
                                px + 4.0
                            ));
                        }
                    }
                }
            }
        }
    }

    // Optional marker text labels
    for (lx, ly, text) in &opts.point_labels {
        if lx.is_finite() && ly.is_finite() {
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222222\">{}</text>\n",
                sx(*lx),
                sy(*ly) - (if opts.hide_markers { 0.0 } else { 5.0 }),
                xml_escape(text)
            ));
        }
    }

    // Axes
    svg.push_str(&format!(
        "<line x1=\"{ml}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"#222222\" stroke-width=\"1.2\"/>\n",
        mt + ph,
        ml + pw,
        mt + ph
    ));
    svg.push_str(&format!(
        "<line x1=\"{ml}\" y1=\"{mt}\" x2=\"{ml}\" y2=\"{}\" stroke=\"#222222\" stroke-width=\"1.2\"/>\n",
        mt + ph
    ));

    // Titles
    if let Some(ref title) = opts.title {
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\" fill=\"#1e2d53\">{}</text>\n",
            w / 2.0,
            xml_escape(title)
        ));
    }
    if let Some(ref sub) = opts.subtitle {
        let sy_sub = if opts.title.is_some() { 44.0 } else { 24.0 };
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{sy_sub:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333333\">{}</text>\n",
            w / 2.0,
            xml_escape(sub)
        ));
    }
    if let Some(ref note) = opts.note {
        svg.push_str(&format!(
            "<text x=\"{ml:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#555555\">{}</text>\n",
            h - 6.0,
            xml_escape(note)
        ));
    }
    let xt = opts.xtitle.as_deref().unwrap_or(x_label);
    svg.push_str(&format!(
        "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\">{}</text>\n",
        ml + pw / 2.0,
        mt + ph + 42.0,
        xml_escape(xt)
    ));
    let default_yt = if series_list.len() == 1 {
        series_list[0].label.as_str()
    } else {
        ""
    };
    let yt = opts.ytitle.as_deref().unwrap_or(default_yt);
    if !yt.is_empty() {
        svg.push_str(&format!(
            "<text x=\"20\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\" transform=\"rotate(-90 20 {:.2})\">{}</text>\n",
            mt + ph / 2.0,
            mt + ph / 2.0,
            xml_escape(yt)
        ));
    }

    // Legend
    if show_legend {
        let ly = h - 18.0;
        let step_x = (pw / (series_list.len() as f64)).min(150.0);
        for (idx, s) in series_list.iter().enumerate() {
            let st = opts.series_styles.get(idx);
            let color = st
                .and_then(|x| x.color.as_deref())
                .unwrap_or(PALETTE[idx % PALETTE.len()]);
            let lx = ml + (idx as f64) * step_x;
            if let Some(da) = st.and_then(|x| x.dasharray.as_deref()).filter(|d| !d.is_empty()) {
                let sw = st.and_then(|x| x.stroke_width).unwrap_or(2.0);
                svg.push_str(&format!(
                    "<line x1=\"{lx:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"{color}\" stroke-width=\"{sw:.2}\" stroke-dasharray=\"{da}\"/>\n",
                    ly - 4.0,
                    lx + 12.0,
                    ly - 4.0
                ));
            } else {
                let op = st.and_then(|x| x.fill_opacity).unwrap_or(1.0);
                svg.push_str(&format!(
                    "<rect x=\"{lx:.2}\" y=\"{:.2}\" width=\"12\" height=\"10\" fill=\"{color}\" fill-opacity=\"{op:.2}\"/>\n",
                    ly - 9.0
                ));
            }
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{ly:.2}\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{}</text>\n",
                lx + 16.0,
                xml_escape(&s.label)
            ));
        }
    }

    svg.push_str("</svg>\n");
    Ok(svg)
}
