use super::*;
use crate::output::println;

pub(super) type KdensityResult = Result<(f64, f64, f64, Vec<Option<f64>>, Vec<Option<f64>>), String>;
type ChartResult = Result<(String, usize, f64, f64, f64, usize, usize, usize), String>;
type MarginBounds = (Vec<String>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);
type PanelSeries = Vec<(usize, Vec<(f64, f64, f64, f64, bool)>)>;
type RocAtTag<'a> = Option<(usize, &'a [(String, f64)], &'a [f64])>;

// Fan & Gijbels (1996) rule-of-thumb bandwidth per [R] lpoly eq. (3):
// fit global polynomial of degree p_eff + 3 (using p_eff = p+1 when p is even)
// with trimming indicator w0 on [min + 0.05*range, max - 0.05*range].
fn lpoly_rot_bandwidth(
    xs: &[f64],
    ys: &[f64],
    degree: usize,
    kernel: &str,
    xmin: f64,
    xmax: f64,
    rng: f64,
) -> f64 {
    let n = xs.len();
    let p_eff = if degree.is_multiple_of(2) { degree + 1 } else { degree };
    let q = (p_eff + 3).min(n.saturating_sub(2)).max(p_eff + 1);
    let cols = q + 1;
    let mut xtx = vec![vec![0.0_f64; cols]; cols];
    let mut xty = vec![0.0_f64; cols];
    let xmean = xs.iter().sum::<f64>() / (n as f64);
    let xvar = xs.iter().map(|x| (x - xmean) * (x - xmean)).sum::<f64>()
        / (n.saturating_sub(1).max(1) as f64);
    let xsd = xvar.sqrt().max(1e-12);
    for i in 0..n {
        let z = (xs[i] - xmean) / xsd;
        let mut pw = vec![1.0_f64; cols];
        for j in 1..cols {
            pw[j] = pw[j - 1] * z;
        }
        for a in 0..cols {
            xty[a] += pw[a] * ys[i];
            for b in 0..cols {
                xtx[a][b] += pw[a] * pw[b];
            }
        }
    }
    let beta = crate::regression::invert_matrix(&xtx).map(|inv| {
        let mut b = vec![0.0_f64; cols];
        for a in 0..cols {
            for c in 0..cols {
                b[a] += inv[a][c] * xty[c];
            }
        }
        b
    }).unwrap_or_else(|_| vec![0.0; cols]);
    let w0_lo = xmin + 0.05 * rng;
    let w0_hi = xmax - 0.05 * rng;
    let mut rss = 0.0;
    let deriv_order = (p_eff + 1).min(q);
    let sd_pow = xsd.powi(deriv_order as i32);
    for i in 0..n {
        let z = (xs[i] - xmean) / xsd;
        let mut pred = 0.0;
        let mut zp = 1.0;
        for &bj in beta.iter().take(cols) {
            pred += bj * zp;
            zp *= z;
        }
        rss += (ys[i] - pred).powi(2);
    }
    // Integrate {m^(p+1)(x)}^2 uniformly over the trimmed interval [w0_lo, w0_hi]
    // using the midpoint rule so the ROT selector matches Stata 19's lpoly eq. (3).
    let n_quad = 200usize;
    let dx = (w0_hi - w0_lo) / (n_quad as f64);
    let mut sum_d2 = 0.0;
    for m in 0..n_quad {
        let xq = w0_lo + (m as f64 + 0.5) * dx;
        let z = (xq - xmean) / xsd;
        let mut d = 0.0;
        let beta_end = cols.min(beta.len());
        if deriv_order < beta_end {
            for (offset, &bj) in beta[deriv_order..beta_end].iter().enumerate() {
                let j = deriv_order + offset;
                let mut fac = 1.0;
                for k in 0..deriv_order {
                    fac *= (j - k) as f64;
                }
                d += bj * fac * z.powi((j - deriv_order) as i32);
            }
        }
        let d_orig = d / sd_pow;
        sum_d2 += d_orig * d_orig;
    }
    let mean_d2 = sum_d2 / (n_quad as f64);
    let sigma2 = (rss / (n.max(1) as f64)).max(1e-12);
    let c_kp = match (kernel, p_eff) {
        ("epanechnikov" | "epan", 1) => 0.76866,
        ("epanechnikov" | "epan", 3) => 1.45037,
        ("epan2", 1) => 1.71877,
        ("epan2", 3) => 3.24313,
        ("gaussian" | "normal", 1) => 0.77639,
        ("gaussian" | "normal", 3) => 1.16018,
        _ => 1.0,
    };
    if mean_d2 > 1e-18 {
        c_kp * (sigma2 / ((n as f64) * mean_d2)).powf(1.0 / ((2 * p_eff + 3) as f64))
    } else {
        0.2 * rng
    }
}

fn normalize_kdensity_kernel(raw: &str) -> String {
    let kl = raw.trim().to_ascii_lowercase();
    match kl.as_str() {
        "ep" | "epa" | "epan" | "epanechnikov" => "epanechnikov".to_string(),
        "epan2" => "epan2".to_string(),
        "bi" | "biw" | "biweight" => "biweight".to_string(),
        "co" | "cos" | "cosine" => "cosine".to_string(),
        "ga" | "gau" | "gaussian" => "gaussian".to_string(),
        "pa" | "par" | "parzen" => "parzen".to_string(),
        "re" | "rec" | "rectangle" => "rectangle".to_string(),
        "tr" | "tri" | "triangle" => "triangle".to_string(),
        other => other.to_string(),
    }
}

fn eval_kdensity_kernel(kernel: &str, z: f64) -> f64 {
    match kernel {
        "epanechnikov" => {
            let s5 = 5.0_f64.sqrt();
            if z.abs() < s5 { 0.75 * (1.0 - z * z / 5.0) / s5 } else { 0.0 }
        }
        "epan2" => {
            if z.abs() < 1.0 { 0.75 * (1.0 - z * z) } else { 0.0 }
        }
        "biweight" => {
            if z.abs() < 1.0 { (15.0 / 16.0) * (1.0 - z * z).powi(2) } else { 0.0 }
        }
        "cosine" => {
            if z.abs() < 0.5 { 1.0 + (2.0 * std::f64::consts::PI * z).cos() } else { 0.0 }
        }
        "gaussian" => {
            (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt()
        }
        "parzen" => {
            let az = z.abs();
            if az <= 0.5 {
                (4.0 / 3.0) - 8.0 * az * az + 8.0 * az * az * az
            } else if az <= 1.0 {
                (8.0 / 3.0) * (1.0 - az).powi(3)
            } else {
                0.0
            }
        }
        "rectangle" => {
            if z.abs() < 1.0 { 0.5 } else { 0.0 }
        }
        "triangle" => {
            if z.abs() < 1.0 { 1.0 - z.abs() } else { 0.0 }
        }
        _ => {
            let s5 = 5.0_f64.sqrt();
            if z.abs() < s5 { 0.75 * (1.0 - z * z / 5.0) / s5 } else { 0.0 }
        }
    }
}

/// Compute kernel density estimate over `vals`.
/// Returns `(bw, mean, sd, xs, densities)`.
fn compute_kdensity(
    vals: &[f64],
    bw_opt: Option<f64>,
    kernel: &str,
    n_grid: usize,
    range_opt: Option<(f64, f64)>,
    at_vals: Option<&[Option<f64>]>,
) -> KdensityResult {
    if vals.len() < 2 {
        return Err("kdensity: insufficient observations".to_string());
    }
    let n = vals.len();
    let nf = n as f64;
    let mean = vals.iter().sum::<f64>() / nf;
    let var = vals.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (nf - 1.0);
    let sd = var.max(0.0).sqrt();
    let mut sorted = vals.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    // Stata type-2 quartiles (average at exact integer boundary)
    let stata_q = |p: f64| -> f64 {
        let h = nf * p;
        if (h - h.floor()).abs() < 1e-12 {
            let i = (h.floor() as usize).clamp(1, n);
            if i < n {
                0.5 * (sorted[i - 1] + sorted[i])
            } else {
                sorted[n - 1]
            }
        } else {
            let i = (h.ceil() as usize).clamp(1, n);
            sorted[i - 1]
        }
    };
    let iqr = stata_q(0.75) - stata_q(0.25);
    let m = if iqr > 0.0 { sd.min(iqr / 1.349) } else { sd };
    let bw = bw_opt.unwrap_or_else(|| 0.9 * m / nf.powf(0.2));
    if !(bw > 0.0 && bw.is_finite()) {
        return Err("kdensity: invalid bandwidth".to_string());
    }
    let (xs, ds_vals): (Vec<Option<f64>>, Vec<Option<f64>>) = if let Some(av) = at_vals {
        let xs = av.to_vec();
        let dv = av
            .iter()
            .map(|ox| {
                ox.map(|x| {
                    vals.iter().map(|&v| eval_kdensity_kernel(kernel, (x - v) / bw)).sum::<f64>() / (nf * bw)
                })
            })
            .collect();
        (xs, dv)
    } else {
        let (lo, hi) = range_opt.unwrap_or((sorted[0], sorted[n - 1]));
        let step = if n_grid > 1 { (hi - lo) / ((n_grid - 1) as f64) } else { 0.0 };
        let xs: Vec<Option<f64>> = (0..n_grid).map(|i| Some(lo + (i as f64) * step)).collect();
        let dv = xs
            .iter()
            .map(|ox| {
                ox.map(|x| {
                    vals.iter().map(|&v| eval_kdensity_kernel(kernel, (x - v) / bw)).sum::<f64>() / (nf * bw)
                })
            })
            .collect();
        (xs, dv)
    };
    Ok((bw, mean, sd, xs, ds_vals))
}

pub(super) fn compute_kdensity_pub(
    vals: &[f64],
    n_grid: usize,
) -> KdensityResult {
    compute_kdensity(vals, None, "epanechnikov", n_grid, None, None)
}

fn parse_tline_date_literal(tok: &str) -> Option<f64> {
    let t = tok.trim();
    let low = t.to_ascii_lowercase();
    if let Some(qpos) = low.find('q') {
        let (ys, qs) = (&low[..qpos], &low[qpos + 1..]);
        if let (Ok(y), Ok(q)) = (ys.parse::<i32>(), qs.parse::<i32>()) {
            if (1..=4).contains(&q) {
                return Some(((y - 1960) * 4 + (q - 1)) as f64);
            }
        }
    }
    if let Some(mpos) = low.find('m') {
        let (ys, ms) = (&low[..mpos], &low[mpos + 1..]);
        if let (Ok(y), Ok(m)) = (ys.parse::<i32>(), ms.parse::<i32>()) {
            if (1..=12).contains(&m) {
                return Some(((y - 1960) * 12 + (m - 1)) as f64);
            }
        }
    }
    None
}

fn find_svg_id_attr(s: &str) -> Option<usize> {
    let mut offset = 0usize;
    while let Some(rel) = s[offset..].find("id=\"") {
        let pos = offset + rel;
        if pos == 0 || s.as_bytes()[pos - 1].is_ascii_whitespace() {
            return Some(pos);
        }
        offset = pos + 4;
    }
    None
}

pub(super) fn scope_svg_ids(inner: &str, prefix: &str) -> String {
    // Rewrite id="X", url(#X), and href="#X" to avoid duplicate XML IDs in graph combine.
    let mut out = String::with_capacity(inner.len() + 64);
    let mut rest = inner;
    while !rest.is_empty() {
        let id_pos = find_svg_id_attr(rest);
        let url_pos = rest.find("url(#");
        let href_pos = rest.find("href=\"#");
        let next = [
            id_pos.map(|p| (p, 0usize)),
            url_pos.map(|p| (p, 1usize)),
            href_pos.map(|p| (p, 2usize)),
        ]
        .into_iter()
        .flatten()
        .min_by_key(|&(p, _)| p);
        let Some((pos, kind)) = next else {
            out.push_str(rest);
            break;
        };
        out.push_str(&rest[..pos]);
        match kind {
            0 => {
                out.push_str("id=\"");
                out.push_str(prefix);
                rest = &rest[pos + 4..];
            }
            1 => {
                out.push_str("url(#");
                out.push_str(prefix);
                rest = &rest[pos + 5..];
            }
            _ => {
                out.push_str("href=\"#");
                out.push_str(prefix);
                rest = &rest[pos + 7..];
            }
        }
    }
    out
}

#[allow(dead_code)]
fn extract_svg_body(svg: &str) -> (f64, f64, String) {
    let Some(open_end) = svg.find('>') else {
        return (600.0, 400.0, svg.to_string());
    };
    let header = &svg[..open_end];
    let parse_attr = |name: &str| -> Option<f64> {
        let pat = format!("{name}=\"");
        let pos = header.find(&pat)?;
        let rest = &header[pos + pat.len()..];
        let end = rest.find('"')?;
        rest[..end].parse::<f64>().ok()
    };
    let w = parse_attr("width").unwrap_or(600.0);
    let h = parse_attr("height").unwrap_or(400.0);
    let body = &svg[open_end + 1..];
    let inner = match body.rfind("</svg>") {
        Some(end) => &body[..end],
        None => body,
    };
    (w, h, inner.to_string())
}

impl Interpreter {
    pub(super) fn eval_scalar_expr_with_x(&self, expr: &str, x_val: f64) -> Result<f64, String> {
        let ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vec![VariableMeta {
                name: "x".to_string(),
                storage_type: VariableType::Double,
                format: "%9.0g".to_string(),
                label: String::new(),
                value_label: String::new(),
            }],
            rows: vec![vec![Cell::Number(x_val)]],
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        let mut env = self.scalar_env();
        env.dataset = Some(&ds);
        env.row = Some(0);
        evaluate(expr, &env)?
            .as_number()
            .ok_or_else(|| format!("expression '{expr}' did not evaluate to a number"))
    }

    pub(super) fn parse_graph_options(&self, opts_str: &str) -> (crate::graphics::GraphOptions, Option<(String, bool)>) {
        let mut gopts = crate::graphics::GraphOptions::default();
        let mut saving: Option<(String, bool)> = None;
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "frequency" || low == "freq" {
                gopts.hist_mode = crate::graphics::HistMode::Frequency;
            } else if low == "density" || low == "den" {
                gopts.hist_mode = crate::graphics::HistMode::Density;
            } else if low == "fraction" || low == "frac" {
                gopts.hist_mode = crate::graphics::HistMode::Fraction;
            } else if low == "percent" {
                gopts.hist_mode = crate::graphics::HistMode::Percent;
            } else if low == "discrete" || low == "disc" {
                gopts.discrete = true;
            } else if low == "normal" || low == "norm" {
                gopts.show_normal = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["bin", "bins"]) {
                if let Ok(b) = inner.trim().parse::<usize>() {
                    gopts.bins = Some(b);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["title", "ti"]) {
                gopts.title = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["subtitle", "subti"]) {
                gopts.subtitle = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["note"]) {
                gopts.note = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["xtitle", "xti"]) {
                gopts.xtitle = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ytitle", "yti"]) {
                gopts.ytitle = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["yline", "ylin"]) {
                let (vals_part, _) = split_comma(&inner);
                for tok in vals_part.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        gopts.ylines.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["xline", "xlin", "tline", "tlin"]) {
                let (vals_part, _) = split_comma(&inner);
                for tok in vals_part.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        gopts.xlines.push(v);
                    } else if let Some(v) = parse_tline_date_literal(tok) {
                        gopts.xlines.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["legend", "leg"]) {
                let _ = inner;
            } else if let Some(inner) = parse_paren_option(&opt, &["m", "msymbol", "msym"]) {
                let m = inner.trim().to_ascii_lowercase();
                if m == "none" || m == "i" {
                    gopts.hide_markers = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["xlabel", "xlab", "xla"]) {
                let (vals_part, _) = split_comma(&inner);
                let parsed = Self::parse_graph_numlist(vals_part);
                if !parsed.is_empty() {
                    gopts.xticks = Some(parsed);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["xmtick", "xmti"]) {
                let (vals_part, _) = split_comma(&inner);
                let parsed = Self::parse_graph_numlist(vals_part);
                if !parsed.is_empty() {
                    gopts.xmticks = Some(parsed);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["ylabel", "ylab", "yla"]) {
                let (vals_part, _) = split_comma(&inner);
                let parsed = Self::parse_graph_numlist(vals_part);
                if !parsed.is_empty() {
                    gopts.yticks = Some(parsed);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["base"]) {
                if let Ok(v) = inner.trim().parse::<f64>() {
                    gopts.base = Some(v);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["color", "fcolor", "fc"]) {
                let (c, op) = crate::graphics::parse_stata_color_with_opacity(&inner);
                if gopts.series_styles.is_empty() {
                    gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                }
                gopts.series_styles[0].color = c;
                gopts.series_styles[0].fill_opacity = op;
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (fname, sopts) = split_comma(&inner);
                let replace = sopts.to_ascii_lowercase().contains("replace");
                saving = Some((strip_quotes(fname.trim()).to_string(), replace));
            }
        }
        (gopts, saving)
    }

    fn parse_legend_labels(opts_str: &str) -> Vec<(usize, String)> {
        let mut labels = Vec::new();
        for opt in split_option_tokens(opts_str) {
            if let Some(leg_inner) = parse_paren_option(&opt, &["legend", "leg"]) {
                for lopt in split_option_tokens(&leg_inner) {
                    if let Some(lbl_inner) = parse_paren_option(&lopt, &["label", "lab"]) {
                        let (idx_tok, text_rest) = split_word(lbl_inner.trim());
                        if let Ok(idx) = idx_tok.parse::<usize>() {
                            let text = strip_quotes(text_rest.trim()).to_string();
                            if idx >= 1 && !text.is_empty() {
                                labels.push((idx, text));
                            }
                        }
                    }
                }
            }
        }
        labels
    }

    fn apply_legend_labels(series: &mut [crate::graphics::Series], opts_str: &str) {
        for (idx, text) in Self::parse_legend_labels(opts_str) {
            if let Some(s) = series.get_mut(idx - 1) {
                s.label = text;
            }
        }
    }

    pub(super) fn maybe_save_svg(&self, svg: &str, saving: Option<(String, bool)>) -> Result<(), String> {
        if let Some((fname, replace)) = saving {
            if fname.to_ascii_lowercase().ends_with(".svg") {
                let path = self.resolve_path(&fname)?;
                if path.exists() && !replace {
                    return Err(format!("file {} already exists; specify replace", path.display()));
                }
                if let Some(parent) = path.parent() {
                    if !parent.as_os_str().is_empty() {
                        let _ = fs::create_dir_all(parent);
                    }
                }
                fs::write(&path, svg)
                    .map_err(|e| format!("could not write {}: {e}", path.display()))?;
            }
        }
        Ok(())
    }

    fn parse_graph_name_opt(opts_str: &str) -> (Option<String>, bool) {
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["name"]) {
                let (nm, nopts) = split_comma(&inner);
                let gname = strip_quotes(nm.trim()).to_string();
                let replace = split_option_tokens(nopts)
                    .iter()
                    .any(|x| x.eq_ignore_ascii_case("replace"));
                if !gname.is_empty() {
                    return (Some(gname), replace);
                }
            }
        }
        (None, false)
    }

    fn store_rendered_graph(&mut self, svg: String, opts_str: &str) -> Result<(), String> {
        let (name_opt, replace) = Self::parse_graph_name_opt(opts_str);
        if let Some(gn) = name_opt {
            if self.named_graphs.contains_key(&gn) && !replace {
                return Err(format!("graph {gn} already exists"));
            }
            self.named_graphs.insert(gn, svg.clone());
        }
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    pub(super) fn exec_histogram(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&var_str);
        let Some(var) = tokens.first() else {
            return Err("histogram requires a variable name".to_string());
        };
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        let mut addplot_specs: Vec<String> = Vec::new();
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["addplot"]) {
                addplot_specs.push(inner);
            }
        }
        let (svg, meta) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            for ap in &addplot_specs {
                let (ap_main, _ap_opts) = split_comma(ap);
                let (ap_type, ap_rest) = split_word(ap_main.trim());
                let ap_kind = match ap_type.to_ascii_lowercase().as_str() {
                    "line" => Some(crate::graphics::PlotKind::Line),
                    "scatter" | "sc" => Some(crate::graphics::PlotKind::Scatter),
                    "connected" | "con" | "conn" => Some(crate::graphics::PlotKind::Connected),
                    _ => None,
                };
                if let Some(kind) = ap_kind {
                    let (ap_vars, ap_quals) = split_qualifiers(ap_rest)?;
                    if let Ok(cols) = expand_varlist_columns(ds, &ap_vars) {
                        if cols.len() >= 2 {
                            let x_col = *cols.last().unwrap();
                            let mask = self.selected_mask(ds, &ap_quals)?;
                            for &y_col in &cols[..cols.len() - 1] {
                                let mut axs = Vec::new();
                                let mut ays = Vec::new();
                                for (r, &sel) in mask.iter().enumerate() {
                                    if sel {
                                        if let (Some(xv), Some(yv)) = (
                                            ds.rows[r][x_col].as_number(),
                                            ds.rows[r][y_col].as_number(),
                                        ) {
                                            axs.push(xv);
                                            ays.push(yv);
                                        }
                                    }
                                }
                                let lbl = if ds.variables[y_col].label.is_empty() {
                                    ds.variables[y_col].name.clone()
                                } else {
                                    ds.variables[y_col].label.clone()
                                };
                                gopts.addplot_series.push(crate::graphics::Series {
                                    label: lbl,
                                    kind,
                                    xs: axs,
                                    ys: ays,
                                });
                            }
                        }
                    }
                }
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::graphics::render_histogram_svg(ds, var, &mask, &gopts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.store_rendered_graph(svg, opts_str)?;
        if !quiet {
            if meta.discrete {
                println!(
                    "(start={}, width={})",
                    coef_table::fmt_g(meta.start, 10),
                    coef_table::fmt_g(meta.width, 10)
                );
            } else {
                println!(
                    "(bin={}, start={}, width={})",
                    meta.bins,
                    coef_table::fmt_g(meta.start, 10),
                    coef_table::fmt_g(meta.width, 10)
                );
            }
        }
        Ok(())
    }

    pub(super) fn exec_tsline(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let tvar = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set; use tsset".to_string())?;
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (gopts, saving) = self.parse_graph_options(opts_str);
        let svg = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            let x_col = ds.column_index(&tvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut series = Vec::new();
            for c in cols {
                let mut xs = Vec::new();
                let mut ys = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if let (Some(xv), Some(yv)) =
                        (ds.rows[r][x_col].as_number(), ds.rows[r][c].as_number())
                    {
                        xs.push(xv);
                        ys.push(yv);
                    }
                }
                series.push(crate::graphics::Series {
                    label: ds.variables[c].name.clone(),
                    kind: crate::graphics::PlotKind::Line,
                    xs,
                    ys,
                });
            }
            crate::graphics::render_twoway_svg(&series, &tvar, &gopts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.store_rendered_graph(svg, opts_str)?;
        if !quiet {
            println!("(tsline rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_twoway(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Split top-level parenthesized layers if present, else treat as a single layer
        let mut layers: Vec<String> = Vec::new();
        let mut trailing_opts = String::new();
        if trimmed.starts_with('(') {
            let mut depth = 0usize;
            let mut start = None;
            let mut last_end = 0usize;
            for (idx, ch) in trimmed.char_indices() {
                match ch {
                    '(' => {
                        if depth == 0 {
                            start = Some(idx + 1);
                        }
                        depth += 1;
                    }
                    ')' => {
                        depth = depth.saturating_sub(1);
                        if depth == 0 {
                            if let Some(s) = start.take() {
                                layers.push(trimmed[s..idx].trim().to_string());
                                last_end = idx + 1;
                            }
                        }
                    }
                    ',' if depth == 0 => {
                        trailing_opts = trimmed[idx + 1..].trim().to_string();
                        last_end = trimmed.len();
                        break;
                    }
                    _ => {}
                }
            }
            if last_end < trimmed.len() {
                let rem = trimmed[last_end..].trim();
                if let Some((_, o)) = rem.split_once(',') {
                    trailing_opts = o.trim().to_string();
                }
            }
        } else if trimmed.contains("||") {
            let parts: Vec<&str> = trimmed.split("||").collect();
            for p in &parts {
                let pt = p.trim();
                if !pt.is_empty() {
                    layers.push(pt.to_string());
                }
            }
            if let Some(last) = layers.last() {
                let (_, opts) = split_comma(last);
                trailing_opts = opts.trim().to_string();
            }
        } else {
            let (main, opts) = split_comma(trimmed);
            layers.push(main.trim().to_string());
            trailing_opts = opts.trim().to_string();
        }

        let (mut gopts, saving) = self.parse_graph_options(&trailing_opts);
        let mut all_series = Vec::new();
        let mut x_label = String::new();
        let mut has_kdensity = false;
        let mut has_non_kdensity = false;

        for layer in &layers {
            let (l_main, l_opts) = split_comma(layer);
            let (ptype, l_rest) = split_word(l_main.trim());
            let ptype_low = ptype.to_ascii_lowercase();
            if ptype_low.is_empty() {
                continue;
            }
            if ptype_low == "function" || ptype_low == "func" || ptype_low == "fn" {
                has_non_kdensity = true;
                let (flbl, fexpr) = if let Some((l, e)) = l_rest.split_once('=') {
                    (l.trim().to_string(), e.trim().to_string())
                } else {
                    ("y".to_string(), l_rest.trim().to_string())
                };
                let mut lo = 0.0_f64;
                let mut hi = 1.0_f64;
                let mut n_pts = 300usize;
                let mut horizontal = false;
                let mut style = crate::graphics::SeriesStyle::default();
                for opt in split_option_tokens(l_opts) {
                    let olow = opt.to_ascii_lowercase();
                    if olow == "horizontal" || olow == "horiz" {
                        horizontal = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["range"]) {
                        let toks: Vec<&str> = inner.split_whitespace().collect();
                        let nums: Vec<f64> = toks
                            .iter()
                            .filter_map(|s| s.parse::<f64>().ok())
                            .collect();
                        if nums.len() >= 2 && nums[0].is_finite() && nums[1].is_finite() && nums[0] < nums[1] {
                            lo = nums[0];
                            hi = nums[1];
                        } else if toks.len() == 1 {
                            if let Some(ds) = self.dataset.as_ref() {
                                if let Some(idx) = ds.variable_index(toks[0]) {
                                    let mut vmin = f64::INFINITY;
                                    let mut vmax = f64::NEG_INFINITY;
                                    for row in &ds.rows {
                                        if let Some(v) = row[idx].as_number() {
                                            if v.is_finite() {
                                                vmin = vmin.min(v);
                                                vmax = vmax.max(v);
                                            }
                                        }
                                    }
                                    if vmin.is_finite() && vmax.is_finite() && vmin < vmax {
                                        lo = vmin;
                                        hi = vmax;
                                    }
                                }
                            }
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                        n_pts = inner.trim().parse::<usize>().unwrap_or(300).max(2);
                    } else if let Some(inner) = parse_paren_option(&opt, &["lcolor", "lc", "color"]) {
                        style.color = crate::graphics::parse_stata_color(&inner);
                    } else if let Some(inner) = parse_paren_option(&opt, &["lpattern", "lp"]) {
                        if let Some(da) = crate::graphics::parse_stata_lpattern(&inner) {
                            style.dasharray = da;
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["lwidth", "lw"]) {
                        style.stroke_width = crate::graphics::parse_stata_lwidth(&inner);
                    }
                }
                let mut xs = Vec::with_capacity(n_pts);
                let mut ys = Vec::with_capacity(n_pts);
                let step = (hi - lo) / ((n_pts - 1) as f64);
                for i in 0..n_pts {
                    let xv = lo + (i as f64) * step;
                    if let Ok(yv) = self.eval_scalar_expr_with_x(&fexpr, xv) {
                        if yv.is_finite() {
                            if horizontal {
                                xs.push(yv);
                                ys.push(xv);
                            } else {
                                xs.push(xv);
                                ys.push(yv);
                            }
                        }
                    }
                }
                if x_label.is_empty() {
                    x_label = "x".to_string();
                }
                while gopts.series_styles.len() < all_series.len() {
                    gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                }
                all_series.push(crate::graphics::Series {
                    label: flbl,
                    kind: crate::graphics::PlotKind::Line,
                    xs,
                    ys,
                });
                gopts.series_styles.push(style);
                continue;
            }
            if ptype_low == "kdensity" || ptype_low == "kd" || ptype_low == "kden" {
                let (var_str, qualifiers) = split_qualifiers(l_rest)?;
                let lnames = split_names(&var_str);
                let Some(vname) = lnames.first() else {
                    return Err("twoway kdensity requires a variable name".to_string());
                };
                let mut bw_opt: Option<f64> = None;
                let mut kernel = "epanechnikov".to_string();
                let mut n_grid: usize = 50;
                let mut range_opt: Option<(f64, f64)> = None;
                let mut style = crate::graphics::SeriesStyle::default();
                for opt in split_option_tokens(l_opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["bwidth", "width", "bw"]) {
                        bw_opt = Some(
                            inner
                                .trim()
                                .parse::<f64>()
                                .map_err(|_| format!("invalid bwidth({inner})"))?,
                        );
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "k"]) {
                        kernel = normalize_kdensity_kernel(&inner);
                    } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                        n_grid = inner.trim().parse::<usize>().unwrap_or(50).max(1);
                    } else if let Some(inner) = parse_paren_option(&opt, &["range"]) {
                        let nums: Vec<f64> = inner
                            .split_whitespace()
                            .filter_map(|s| s.parse::<f64>().ok())
                            .collect();
                        if nums.len() >= 2 && nums[0].is_finite() && nums[1].is_finite() {
                            if nums[0] >= nums[1] {
                                return Err(format!("invalid range({inner}): min must be less than max"));
                            }
                            range_opt = Some((nums[0], nums[1]));
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["lcolor", "lc", "color"]) {
                        style.color = crate::graphics::parse_stata_color(&inner);
                    } else if let Some(inner) = parse_paren_option(&opt, &["lpattern", "lp"]) {
                        if let Some(da) = crate::graphics::parse_stata_lpattern(&inner) {
                            style.dasharray = da;
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["lwidth", "lw"]) {
                        style.stroke_width = crate::graphics::parse_stata_lwidth(&inner);
                    }
                }
                let (vals, vlbl) = {
                    let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                    let vc = ds.column_index(vname)?;
                    let mask = self.selected_mask(ds, &qualifiers)?;
                    let mut v = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let Some(x) = ds.rows[r][vc].as_number() {
                                v.push(x);
                            }
                        }
                    }
                    let vm = &ds.variables[vc];
                    let lbl = if !vm.label.is_empty() { vm.label.clone() } else { vm.name.clone() };
                    (v, lbl)
                };
                if vals.len() < 2 {
                    return Err("kdensity: insufficient observations".to_string());
                }
                if x_label.is_empty() {
                    x_label = vlbl;
                }
                let (_bw, _mean, _sd, xs, ds_vals) =
                    compute_kdensity(&vals, bw_opt, &kernel, n_grid, range_opt, None)?;
                let pxs: Vec<f64> = xs.iter().zip(&ds_vals).filter_map(|(a, b)| a.zip(*b).map(|(x, _)| x)).collect();
                let pys: Vec<f64> = xs.iter().zip(&ds_vals).filter_map(|(a, b)| a.zip(*b).map(|(_, y)| y)).collect();
                if !pxs.is_empty() {
                    while gopts.series_styles.len() < all_series.len() {
                        gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                    }
                    all_series.push(crate::graphics::Series {
                        label: format!("kdensity {vname}"),
                        kind: crate::graphics::PlotKind::Line,
                        xs: pxs,
                        ys: pys,
                    });
                    gopts.series_styles.push(style);
                }
                has_kdensity = true;
                continue;
            }
            if ptype_low == "histogram" || ptype_low == "hist" {
                has_non_kdensity = true;
                let (var_str, qualifiers) = split_qualifiers(l_rest)?;
                let lnames = split_names(&var_str);
                let Some(vname) = lnames.first() else {
                    return Err("twoway histogram requires a variable name".to_string());
                };
                let mut width_opt: Option<f64> = None;
                let mut bins_opt: Option<usize> = None;
                let mut hist_mode = crate::graphics::HistMode::Density;
                let mut discrete = false;
                let mut style = crate::graphics::SeriesStyle::default();
                for opt in split_option_tokens(l_opts) {
                    let low = opt.trim().to_ascii_lowercase();
                    if matches!(low.as_str(), "frequency" | "freq") {
                        hist_mode = crate::graphics::HistMode::Frequency;
                    } else if matches!(low.as_str(), "fraction" | "frac") {
                        hist_mode = crate::graphics::HistMode::Fraction;
                    } else if matches!(low.as_str(), "percent" | "perc") {
                        hist_mode = crate::graphics::HistMode::Percent;
                    } else if matches!(low.as_str(), "density" | "dens") {
                        hist_mode = crate::graphics::HistMode::Density;
                    } else if matches!(low.as_str(), "discrete" | "disc") {
                        discrete = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["width", "w"]) {
                        width_opt = inner.trim().parse::<f64>().ok();
                    } else if let Some(inner) = parse_paren_option(&opt, &["bin", "bins"]) {
                        bins_opt = inner.trim().parse::<usize>().ok();
                    } else if let Some(inner) = parse_paren_option(&opt, &["color", "fcolor", "fc", "lcolor", "lc"]) {
                        let (c, op) = crate::graphics::parse_stata_color_with_opacity(&inner);
                        if c.is_some() {
                            style.color = c;
                        }
                        if op.is_some() {
                            style.fill_opacity = op;
                        }
                    }
                }
                let vals = {
                    let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                    let vc = ds.column_index(vname)?;
                    let mask = self.selected_mask(ds, &qualifiers)?;
                    let mut v = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let Some(x) = ds.rows[r][vc].as_number() {
                                v.push(x);
                            }
                        }
                    }
                    v
                };
                if !vals.is_empty() {
                    let xmin = vals.iter().cloned().fold(f64::INFINITY, f64::min);
                    let xmax = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    let span = (xmax - xmin).max(1e-9);
                    let (nb, w) = if discrete {
                        let mut sorted = vals.clone();
                        sorted.sort_by(|a, b| a.total_cmp(b));
                        sorted.dedup();
                        let mut min_gap = f64::INFINITY;
                        for win in sorted.windows(2) {
                            let g = win[1] - win[0];
                            if g > 1e-12 && g < min_gap {
                                min_gap = g;
                            }
                        }
                        let dw = if min_gap.is_finite() { min_gap } else { 1.0 };
                        let dnb = (((xmax - xmin) / dw).round() as usize).saturating_add(1).clamp(1, 200);
                        (dnb, dw)
                    } else if let Some(wo) = width_opt.filter(|&w| w > 0.0) {
                        (((span / wo).ceil() as usize).clamp(1, 200), wo)
                    } else {
                        let nb = bins_opt.unwrap_or_else(|| ((vals.len() as f64).sqrt().round() as usize).clamp(5, 50));
                        (nb, span / nb as f64)
                    };
                    let mut counts = vec![0.0_f64; nb];
                    for &x in &vals {
                        let idx = (((x - xmin) / w).floor() as isize).clamp(0, nb as isize - 1) as usize;
                        counts[idx] += 1.0;
                    }
                    let n_f = vals.len() as f64;
                    let xs: Vec<f64> = (0..nb).map(|b| xmin + (b as f64 + 0.5) * w).collect();
                    let ys: Vec<f64> = counts
                        .into_iter()
                        .map(|c| match hist_mode {
                            crate::graphics::HistMode::Frequency => c,
                            crate::graphics::HistMode::Fraction => c / n_f,
                            crate::graphics::HistMode::Percent => 100.0 * c / n_f,
                            crate::graphics::HistMode::Density => c / (n_f * w),
                        })
                        .collect();
                    if x_label.is_empty() {
                        x_label = vname.clone();
                    }
                    while gopts.series_styles.len() < all_series.len() {
                        gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                    }
                    all_series.push(crate::graphics::Series {
                        label: vname.clone(),
                        kind: crate::graphics::PlotKind::Bar,
                        xs,
                        ys,
                    });
                    gopts.series_styles.push(style);
                }
                continue;
            }
            if ptype_low == "lpoly" {
                has_non_kdensity = true;
                let (var_str, qualifiers) = split_qualifiers(l_rest)?;
                let lnames = split_names(&var_str);
                if lnames.len() < 2 {
                    return Err("twoway lpoly requires yvar and xvar".to_string());
                }
                let mut deg: usize = 0;
                let mut bw_opt: Option<f64> = None;
                let mut kern = "epanechnikov".to_string();
                let mut style = crate::graphics::SeriesStyle::default();
                for opt in split_option_tokens(l_opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["degree", "deg"]) {
                        deg = inner.trim().parse::<usize>().unwrap_or(0);
                    } else if let Some(inner) = parse_paren_option(&opt, &["bwidth", "bw"]) {
                        bw_opt = inner.trim().parse::<f64>().ok();
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "k"]) {
                        kern = inner.trim().to_ascii_lowercase();
                    } else if let Some(inner) = parse_paren_option(&opt, &["lcolor", "lc", "color"]) {
                        style.color = crate::graphics::parse_stata_color(&inner);
                    } else if let Some(inner) = parse_paren_option(&opt, &["lpattern", "lp"]) {
                        if let Some(da) = crate::graphics::parse_stata_lpattern(&inner) {
                            style.dasharray = da;
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["lwidth", "lw"]) {
                        style.stroke_width = crate::graphics::parse_stata_lwidth(&inner);
                    }
                }
                let (xs, ys, xn) = {
                    let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                    let yc = ds.column_index(&lnames[0])?;
                    let xc = ds.column_index(&lnames[1])?;
                    let mask = self.selected_mask(ds, &qualifiers)?;
                    let (mut xs, mut ys) = (Vec::new(), Vec::new());
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let (Some(xv), Some(yv)) = (ds.rows[r][xc].as_number(), ds.rows[r][yc].as_number()) {
                                xs.push(xv);
                                ys.push(yv);
                            }
                        }
                    }
                    (xs, ys, ds.variables[xc].name.clone())
                };
                if x_label.is_empty() {
                    x_label = xn;
                }
                if xs.len() >= deg + 2 {
                    let xmin = xs.iter().cloned().fold(f64::INFINITY, f64::min);
                    let xmax = xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    let rng = (xmax - xmin).max(1e-12);
                    let bw = bw_opt.unwrap_or_else(|| {
                        lpoly_rot_bandwidth(&xs, &ys, deg, &kern, xmin, xmax, rng)
                    });
                    let ng = xs.len().clamp(2, 50);
                    let step = rng / ((ng - 1) as f64);
                    let gxs: Vec<f64> = (0..ng).map(|i| xmin + i as f64 * step).collect();
                    let p1 = deg + 1;
                    let gys: Vec<f64> = gxs.iter().map(|&x0| {
                        let mut xtx = vec![vec![0.0_f64; p1]; p1];
                        let mut xty = vec![0.0_f64; p1];
                        for i in 0..xs.len() {
                            let u = (xs[i] - x0) / bw;
                            let w = match kern.as_str() {
                                "epan2" => if u.abs() < 1.0 { 0.75 * (1.0 - u * u) } else { 0.0 },
                                "gaussian" | "normal" => (-0.5 * u * u).exp() / (2.0 * std::f64::consts::PI).sqrt(),
                                _ => if u.abs() < 5.0_f64.sqrt() { 0.75 * (1.0 - u * u / 5.0) / 5.0_f64.sqrt() } else { 0.0 },
                            };
                            if w <= 0.0 { continue; }
                            let mut pw = vec![1.0_f64; p1];
                            for j in 1..p1 { pw[j] = pw[j - 1] * (xs[i] - x0); }
                            for a in 0..p1 {
                                xty[a] += w * pw[a] * ys[i];
                                for b in 0..p1 { xtx[a][b] += w * pw[a] * pw[b]; }
                            }
                        }
                        crate::regression::invert_matrix(&xtx)
                            .map(|inv| (0..p1).map(|c| inv[0][c] * xty[c]).sum::<f64>())
                            .unwrap_or(0.0)
                    }).collect();
                    while gopts.series_styles.len() < all_series.len() {
                        gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                    }
                    all_series.push(crate::graphics::Series {
                        label: "lpoly smooth".to_string(),
                        kind: crate::graphics::PlotKind::Line,
                        xs: gxs,
                        ys: gys,
                    });
                    gopts.series_styles.push(style);
                }
                continue;
            }
            has_non_kdensity = true;
            let mut kind = match ptype_low.as_str() {
                "scatter" | "sc" => crate::graphics::PlotKind::Scatter,
                "line" => crate::graphics::PlotKind::Line,
                "connected" | "con" | "conn" => crate::graphics::PlotKind::Connected,
                "bar" => crate::graphics::PlotKind::Bar,
                "rarea" => crate::graphics::PlotKind::RArea,
                _ => {
                    if self.options.allow_gui_noop {
                        if !quiet {
                            println!("[dodo] skipping unsupported twoway plot type: {ptype}");
                        }
                        return Ok(());
                    }
                    return Err(format!(
                        "twoway plot type '{ptype}' is not supported (supported: scatter, line, connected, bar, rarea; pass --allow-gui-noop to skip)"
                    ));
                }
            };
            if kind == crate::graphics::PlotKind::Scatter {
                for opt in split_option_tokens(l_opts).into_iter().chain(split_option_tokens(&trailing_opts)) {
                    if let Some(inner) = parse_paren_option(&opt, &["connect", "c"]) {
                        let c = inner.trim().to_ascii_lowercase();
                        if !c.is_empty() && c != "i" && c != "none" {
                            kind = crate::graphics::PlotKind::Connected;
                            break;
                        }
                    }
                }
            }
            let (var_str, qualifiers) = split_qualifiers(l_rest)?;
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if kind == crate::graphics::PlotKind::RArea {
                if cols.len() < 3 {
                    return Err("twoway rarea requires y1var y2var xvar".to_string());
                }
                let y1_col = cols[0];
                let y2_col = cols[1];
                let x_col = cols[2];
                if x_label.is_empty() {
                    let xv = &ds.variables[x_col];
                    x_label = if !xv.label.is_empty() { xv.label.clone() } else { xv.name.clone() };
                }
                let mask = self.selected_mask(ds, &qualifiers)?;
                let mut layer_style = crate::graphics::SeriesStyle::default();
                for opt in split_option_tokens(l_opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["lcolor", "lc", "color", "fcolor", "fc"]) {
                        let (c, op) = crate::graphics::parse_stata_color_with_opacity(&inner);
                        layer_style.color = c;
                        layer_style.fill_opacity = op;
                    } else if let Some(inner) = parse_paren_option(&opt, &["fintensity", "fi"]) {
                        if let Ok(v) = inner.trim().parse::<f64>() {
                            layer_style.fill_opacity = Some((v / 100.0).clamp(0.0, 1.0));
                        }
                    }
                }
                let mut xs = Vec::new();
                let mut y1s = Vec::new();
                let mut y2s = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if let (Some(xv), Some(v1), Some(v2)) = (
                        ds.rows[r][x_col].as_number(),
                        ds.rows[r][y1_col].as_number(),
                        ds.rows[r][y2_col].as_number(),
                    ) {
                        xs.push(xv);
                        y1s.push(v1);
                        y2s.push(v2);
                    }
                }
                layer_style.rarea_hi = Some(y2s);
                while gopts.series_styles.len() < all_series.len() {
                    gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                }
                all_series.push(crate::graphics::Series {
                    label: format!("{} / {}", ds.variables[y1_col].name, ds.variables[y2_col].name),
                    kind: crate::graphics::PlotKind::RArea,
                    xs,
                    ys: y1s,
                });
                gopts.series_styles.push(layer_style);
                continue;
            }
            if cols.len() < 2 {
                return Err(format!("twoway {ptype} requires at least yvar and xvar"));
            }
            let x_col = *cols.last().unwrap();
            if x_label.is_empty() {
                let xv = &ds.variables[x_col];
                x_label = if !xv.label.is_empty() { xv.label.clone() } else { xv.name.clone() };
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut layer_style = crate::graphics::SeriesStyle::default();
            for opt in split_option_tokens(l_opts) {
                if let Some(inner) = parse_paren_option(&opt, &["lcolor", "lc", "color", "mcolor", "mc"]) {
                    let (c, op) = crate::graphics::parse_stata_color_with_opacity(&inner);
                    layer_style.color = c;
                    layer_style.fill_opacity = op;
                } else if let Some(inner) = parse_paren_option(&opt, &["lpattern", "lp"]) {
                    if let Some(da) = crate::graphics::parse_stata_lpattern(&inner) {
                        layer_style.dasharray = da;
                    }
                } else if let Some(inner) = parse_paren_option(&opt, &["lwidth", "lw"]) {
                    layer_style.stroke_width = crate::graphics::parse_stata_lwidth(&inner);
                }
            }
            for &y_col in &cols[..cols.len() - 1] {
                let mut xs = Vec::new();
                let mut ys = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if let (Some(xv), Some(yv)) =
                        (ds.rows[r][x_col].as_number(), ds.rows[r][y_col].as_number())
                    {
                        xs.push(xv);
                        ys.push(yv);
                    }
                }
                let yv = &ds.variables[y_col];
                let ylbl = if !yv.label.is_empty() { yv.label.clone() } else { yv.name.clone() };
                while gopts.series_styles.len() < all_series.len() {
                    gopts.series_styles.push(crate::graphics::SeriesStyle::default());
                }
                all_series.push(crate::graphics::Series {
                    label: ylbl,
                    kind,
                    xs,
                    ys,
                });
                gopts.series_styles.push(layer_style.clone());
            }
        }

        if has_kdensity && !has_non_kdensity && gopts.ytitle.is_none() {
            gopts.ytitle = Some("Density".to_string());
        }
        Self::apply_legend_labels(&mut all_series, &trailing_opts);
        let svg = crate::graphics::render_twoway_svg(&all_series, &x_label, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.store_rendered_graph(svg, &trailing_opts)?;
        if !quiet {
            println!("(twoway graph rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_graph(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, subrest) = split_word(rest);
        let low = subcmd.to_ascii_lowercase();
        if low == "export" {
            let (fname_raw, opts_str) = split_comma(subrest);
            let fname = strip_quotes(fname_raw.trim());
            let mut replace = false;
            for opt in split_option_tokens(opts_str) {
                if opt.eq_ignore_ascii_case("replace") {
                    replace = true;
                }
            }
            if fname.to_ascii_lowercase().ends_with(".svg") {
                let Some(ref svg) = self.last_graph_svg else {
                    if self.options.allow_gui_noop {
                        return Ok(());
                    }
                    return Err("graph export: no graph in memory".to_string());
                };
                let path = self.resolve_path(fname)?;
                if path.exists() && !replace {
                    return Err(format!(
                        "file {} already exists; specify replace",
                        path.display()
                    ));
                }
                if let Some(parent) = path.parent() {
                    if !parent.as_os_str().is_empty() {
                        let _ = fs::create_dir_all(parent);
                    }
                }
                fs::write(&path, svg)
                    .map_err(|e| format!("could not write {}: {e}", path.display()))?;
                if !quiet {
                    println!("(file {} written in SVG format)", path.display());
                }
                return Ok(());
            }
        } else if low == "twoway" || low == "tw" {
            return self.exec_twoway(subrest, quiet);
        } else if low == "combine" || low == "comb" {
            return self.exec_graph_combine(subrest, quiet);
        }

        if self.options.allow_gui_noop {
            if !quiet {
                println!("[dodo] skipping GUI/graph command: graph {subcmd}");
            }
            Ok(())
        } else {
            Err(format!(
                "GUI/graph command 'graph {subcmd}' is not supported in headless mode (SVG export via `graph export file.svg` is supported; pass --allow-gui-noop to skip)"
            ))
        }
    }

    pub(super) fn exec_kdensity(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        let Some(vname) = names.first() else {
            return Err("kdensity requires a variable name".to_string());
        };
        let mut bw_opt: Option<f64> = None;
        let mut kernel = "epanechnikov".to_string();
        let mut n_grid: usize = 50;
        let mut gen_vars: Vec<String> = Vec::new();
        let mut at_var: Option<String> = None;
        let mut nograph = false;
        let mut add_normal = false;
        let mut student_df: Option<f64> = None;
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "nograph" || low == "nogr" {
                nograph = true;
            } else if low == "normal" || low == "norm" {
                add_normal = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["student", "stu"]) {
                student_df = inner.trim().parse::<f64>().ok().filter(|&d| d > 0.0);
            } else if let Some(inner) = parse_paren_option(&opt, &["bwidth", "width", "bw"]) {
                bw_opt = Some(inner.trim().parse::<f64>().map_err(|_| format!("invalid bwidth({inner})"))?);
            } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "k"]) {
                kernel = normalize_kdensity_kernel(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_grid = inner.trim().parse::<usize>().unwrap_or(50).max(1);
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_var = Some(inner.trim().to_string());
            }
        }
        let (vals, at_vals) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut v = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(x) = ds.rows[r][vc].as_number() {
                        v.push(x);
                    }
                }
            }
            let av = if let Some(ref atn) = at_var {
                let ac = ds.column_index(atn)?;
                Some(ds.rows.iter().map(|row| row[ac].as_number()).collect::<Vec<_>>())
            } else {
                None
            };
            (v, av)
        };
        if vals.len() < 2 {
            return Err("kdensity: insufficient observations".to_string());
        }
        let (bw, mean, sd, xs, ds_vals) =
            compute_kdensity(&vals, bw_opt, &kernel, n_grid, None, at_vals.as_deref())?;
        if !gen_vars.is_empty() {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            let add_col = |ds: &mut Dataset, name: &str, data: &[Option<f64>]| {
                if let Some(idx) = ds.variables.iter().position(|v| v.name == name) {
                    for r in 0..nrows {
                        ds.rows[r][idx] = data.get(r).and_then(|x| *x).map_or(Cell::Missing, Cell::Number);
                    }
                } else {
                    ds.variables.push(VariableMeta {
                        name: name.to_string(),
                        storage_type: VariableType::Float,
                        format: "%9.0g".to_string(),
                        value_label: String::new(),
                        label: String::new(),
                    });
                    for r in 0..nrows {
                        ds.rows[r].push(data.get(r).and_then(|x| *x).map_or(Cell::Missing, Cell::Number));
                    }
                }
            };
            if gen_vars.len() >= 2 {
                add_col(ds, &gen_vars[0], &xs);
                add_col(ds, &gen_vars[1], &ds_vals);
            } else {
                add_col(ds, &gen_vars[0], &ds_vals);
            }
        }
        let n_eval = xs.iter().zip(&ds_vals).filter(|(a, b)| a.is_some() && b.is_some()).count();
        self.r_results.clear();
        self.r_results.insert("bwidth".to_string(), Cell::Number(bw));
        self.r_results.insert("n".to_string(), Cell::Number(n_eval as f64));
        self.r_results.insert("scale".to_string(), Cell::Number(1.0));
        self.r_results.insert("kernel".to_string(), Cell::String(kernel.clone()));
        if !nograph {
            let pxs: Vec<f64> = xs.iter().zip(&ds_vals).filter_map(|(a, b)| a.zip(*b).map(|(x, _)| x)).collect();
            let pys: Vec<f64> = xs.iter().zip(&ds_vals).filter_map(|(a, b)| a.zip(*b).map(|(_, y)| y)).collect();
            if !pxs.is_empty() {
                if gopts.title.is_none() {
                    gopts.title = Some("Kernel density estimate".to_string());
                }
                if gopts.ytitle.is_none() {
                    gopts.ytitle = Some("Density".to_string());
                }
                if gopts.note.is_none() {
                    gopts.note = Some(format!("kernel = {kernel}, bandwidth = {bw:.4}"));
                }
                let mut series = vec![crate::graphics::Series {
                    label: "Density".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: pxs.clone(),
                    ys: pys,
                }];
                if add_normal && sd > 0.0 {
                    let nys: Vec<f64> = pxs
                        .iter()
                        .map(|&x| {
                            let z = (x - mean) / sd;
                            (-0.5 * z * z).exp() / (sd * (2.0 * std::f64::consts::PI).sqrt())
                        })
                        .collect();
                    series.push(crate::graphics::Series {
                        label: "Normal density".to_string(),
                        kind: crate::graphics::PlotKind::Line,
                        xs: pxs.clone(),
                        ys: nys,
                    });
                }
                if let Some(df) = student_df {
                    if sd > 0.0 {
                        let scale = if df > 2.0 { sd * ((df - 2.0) / df).sqrt() } else { sd };
                        let log_c = crate::regression::ln_gamma(0.5 * (df + 1.0))
                            - crate::regression::ln_gamma(0.5 * df)
                            - 0.5 * (df * std::f64::consts::PI).ln();
                        let tys: Vec<f64> = pxs
                            .iter()
                            .map(|&x| {
                                let t = (x - mean) / scale;
                                (log_c - 0.5 * (df + 1.0) * (1.0 + t * t / df).ln()).exp() / scale
                            })
                            .collect();
                        series.push(crate::graphics::Series {
                            label: format!("Student's t density (df={df})"),
                            kind: crate::graphics::PlotKind::Line,
                            xs: pxs,
                            ys: tys,
                        });
                    }
                }
                if let Ok(svg) = crate::graphics::render_twoway_svg(&series, vname, &gopts) {
                    self.maybe_save_svg(&svg, saving)?;
                    self.store_rendered_graph(svg, opts_str)?;
                }
            }
        }
        if !quiet {
            println!("kernel = {kernel}, bandwidth = {bw:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_lowess(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() < 2 {
            return Err("lowess requires yvar and xvar".to_string());
        }
        let mut bw = 0.8_f64;
        let mut gen_var: Option<String> = None;
        let mut nograph = false;
        let mut adjust = false;
        let mut logit_opt = false;
        let mut mean_opt = false;
        let mut noweight = false;
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "nograph" || low == "nogr" {
                nograph = true;
            } else if low == "adjust" || low == "adj" {
                adjust = true;
            } else if low == "logit" {
                logit_opt = true;
            } else if low == "mean" {
                mean_opt = true;
            } else if low == "noweight" || low == "now" {
                noweight = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["bwidth", "bw"]) {
                bw = inner.trim().parse::<f64>().unwrap_or(0.8).clamp(0.01, 1.0);
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ylabel", "ylab"]) {
                // Parse pairs like: 0 "Domestic" 1 "Foreign"
                let mut rest_yl = inner.trim();
                while !rest_yl.is_empty() {
                    let (tok, after) = split_word(rest_yl);
                    if let Ok(v) = tok.parse::<f64>() {
                        let at = after.trim();
                        if let Some(qch) = at.chars().next().filter(|c| *c == '"' || *c == '\'') {
                            if let Some(end_q) = at[1..].find(qch) {
                                let lbl = at[1..1 + end_q].to_string();
                                gopts.ylabel_map.push((v, lbl));
                                rest_yl = at[2 + end_q..].trim();
                                continue;
                            }
                        }
                        rest_yl = at;
                    } else {
                        break;
                    }
                }
            }
        }
        let (rows, xs, ys, xname, yname, xlabel, ylabel) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let yc = ds.column_index(&names[0])?;
            let xc = ds.column_index(&names[1])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut rows, mut xs, mut ys) = (Vec::new(), Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let (Some(x), Some(y)) = (ds.rows[r][xc].as_number(), ds.rows[r][yc].as_number()) {
                        rows.push(r);
                        xs.push(x);
                        ys.push(y);
                    }
                }
            }
            let xl = ds.variables[xc].label.clone();
            let yl = ds.variables[yc].label.clone();
            (rows, xs, ys, names[1].clone(), names[0].clone(), xl, yl)
        };
        let n = xs.len();
        if n < 3 {
            return Err("lowess: insufficient observations".to_string());
        }
        let k = ((bw * n as f64).floor() as usize).clamp(3, n);
        let mut yhat = vec![0.0_f64; n];
        for i in 0..n {
            let x0 = xs[i];
            let mut dists: Vec<(f64, usize)> = (0..n).map(|j| ((xs[j] - x0).abs(), j)).collect();
            dists.sort_by(|a, b| a.0.total_cmp(&b.0));
            let dmax = dists[k - 1].0.max(1e-12);
            let mut sw = 0.0;
            let mut swx = 0.0;
            let mut swxx = 0.0;
            let mut swy = 0.0;
            let mut swxy = 0.0;
            for &(d, j) in &dists[..k] {
                let w = if noweight {
                    1.0
                } else {
                    let u = (d / dmax).min(1.0);
                    (1.0 - u * u * u).powi(3)
                };
                let dx = xs[j] - x0;
                sw += w;
                swx += w * dx;
                swxx += w * dx * dx;
                swy += w * ys[j];
                swxy += w * dx * ys[j];
            }
            if mean_opt {
                yhat[i] = if sw > 0.0 { swy / sw } else { ys[i] };
            } else {
                let det = sw * swxx - swx * swx;
                yhat[i] = if det.abs() > 1e-15 {
                    (swxx * swy - swx * swxy) / det
                } else if sw > 0.0 {
                    swy / sw
                } else {
                    ys[i]
                };
            }
        }
        if adjust {
            let mean_y = ys.iter().sum::<f64>() / (n as f64);
            let mean_yh = yhat.iter().sum::<f64>() / (n as f64);
            if mean_yh.abs() > 1e-15 {
                let factor = mean_y / mean_yh;
                for v in &mut yhat {
                    *v *= factor;
                }
            }
        }
        if logit_opt {
            let eps = 1.0 / (2.0 * (n as f64));
            for v in &mut yhat {
                let p = v.clamp(eps, 1.0 - eps);
                *v = (p / (1.0 - p)).ln();
            }
        }
        if let Some(ref gn) = gen_var {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            let mut col = vec![Cell::Missing; nrows];
            for (&r, &v) in rows.iter().zip(&yhat) {
                col[r] = Cell::Number(v);
            }
            ds.variables.push(VariableMeta {
                name: gn.clone(),
                storage_type: VariableType::Float,
                format: "%9.0g".to_string(),
                value_label: String::new(),
                label: String::new(),
            });
            for (r, c) in col.into_iter().enumerate() {
                ds.rows[r].push(c);
            }
        }
        self.r_results.clear();
        self.r_results.insert("bwidth".to_string(), Cell::Number(bw));
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        if !nograph {
            if gopts.title.is_none() {
                gopts.title = Some("Lowess smoother".to_string());
            }
            if gopts.subtitle.is_none() {
                if logit_opt {
                    gopts.subtitle = Some("Logit transformed smooth".to_string());
                } else if adjust {
                    gopts.subtitle = Some("Mean adjusted smooth".to_string());
                }
            }
            if gopts.note.is_none() {
                gopts.note = Some(format!("bandwidth = {}", coef_table::fmt_g(bw, 8)));
            }
            if gopts.xtitle.is_none() && !xlabel.is_empty() {
                gopts.xtitle = Some(xlabel);
            }
            if gopts.ytitle.is_none() && !ylabel.is_empty() {
                gopts.ytitle = Some(ylabel);
            }
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&a, &b| xs[a].total_cmp(&xs[b]));
            let sxs: Vec<f64> = order.iter().map(|&i| xs[i]).collect();
            let sys: Vec<f64> = order.iter().map(|&i| yhat[i]).collect();
            let series = if logit_opt {
                vec![crate::graphics::Series { label: "lowess".to_string(), kind: crate::graphics::PlotKind::Line, xs: sxs, ys: sys }]
            } else {
                vec![
                    crate::graphics::Series { label: yname, kind: crate::graphics::PlotKind::Scatter, xs, ys },
                    crate::graphics::Series { label: "lowess".to_string(), kind: crate::graphics::PlotKind::Line, xs: sxs, ys: sys },
                ]
            };
            let svg = crate::graphics::render_twoway_svg(&series, &xname, &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.store_rendered_graph(svg, opts_str)?;
        }
        if !quiet {
            println!("bandwidth = {}", coef_table::fmt_g(bw, 8));
        }
        Ok(())
    }

    pub(super) fn exec_lpoly(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() < 2 {
            return Err("lpoly requires yvar and xvar".to_string());
        }
        let mut degree: usize = 0;
        let mut bw_opt: Option<f64> = None;
        let mut pw_opt: Option<f64> = None;
        let mut kernel = "epanechnikov".to_string();
        let mut n_grid: Option<usize> = None;
        let mut at_var: Option<String> = None;
        let mut gen_vars: Vec<String> = Vec::new();
        let mut addplot_spec: Option<String> = None;
        let mut ci_opt = false;
        let mut nograph = false;
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "nograph" || low == "nogr" {
                nograph = true;
            } else if low == "ci" {
                ci_opt = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["degree", "deg"]) {
                degree = inner.trim().parse::<usize>().unwrap_or(0);
            } else if let Some(inner) = parse_paren_option(&opt, &["bwidth", "bw"]) {
                bw_opt = Some(inner.trim().parse::<f64>().map_err(|_| format!("invalid bwidth({inner})"))?);
            } else if let Some(inner) = parse_paren_option(&opt, &["pwidth", "pw"]) {
                pw_opt = Some(inner.trim().parse::<f64>().map_err(|_| format!("invalid pwidth({inner})"))?);
            } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "k"]) {
                kernel = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_grid = inner.trim().parse::<usize>().ok();
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["addplot"]) {
                addplot_spec = Some(inner);
            }
        }
        let (xs, ys, xname, yname, xlabel, ylabel, at_vals) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let yc = ds.column_index(&names[0])?;
            let xc = ds.column_index(&names[1])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut xs, mut ys) = (Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let (Some(x), Some(y)) = (ds.rows[r][xc].as_number(), ds.rows[r][yc].as_number()) {
                        xs.push(x);
                        ys.push(y);
                    }
                }
            }
            let av: Option<Vec<f64>> = if let Some(ref an) = at_var {
                let ac = ds.column_index(an)?;
                let mut v = Vec::new();
                for r in 0..ds.row_count() {
                    if let Some(x) = ds.rows[r][ac].as_number() {
                        v.push(x);
                    }
                }
                Some(v)
            } else {
                None
            };
            (xs, ys, names[1].clone(), names[0].clone(), ds.variables[xc].label.clone(), ds.variables[yc].label.clone(), av)
        };
        let n = xs.len();
        if n < degree + 2 {
            return Err("lpoly: insufficient observations".to_string());
        }
        let xmin = xs.iter().cloned().fold(f64::INFINITY, f64::min);
        let xmax = xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let rng = (xmax - xmin).max(1e-12);
        let bw = bw_opt.unwrap_or_else(|| {
            lpoly_rot_bandwidth(&xs, &ys, degree, &kernel, xmin, xmax, rng)
        });
        let gxs: Vec<f64> = if let Some(av) = at_vals {
            av
        } else {
            let ng0 = n_grid.unwrap_or_else(|| n.min(50)).max(2);
            let step = rng / ((ng0 - 1) as f64);
            (0..ng0).map(|i| xmin + i as f64 * step).collect()
        };
        let ng = gxs.len();
        let p1 = degree + 1;
        let gys: Vec<f64> = gxs
            .iter()
            .map(|&x0| {
                let mut xtx = vec![vec![0.0_f64; p1]; p1];
                let mut xty = vec![0.0_f64; p1];
                for i in 0..n {
                    let u = (xs[i] - x0) / bw;
                    let w = match kernel.as_str() {
                        "epan2" => {
                            if u.abs() < 1.0 { 0.75 * (1.0 - u * u) } else { 0.0 }
                        }
                        "gaussian" | "normal" => (-0.5 * u * u).exp() / (2.0 * std::f64::consts::PI).sqrt(),
                        _ => {
                            if u.abs() < 5.0_f64.sqrt() {
                                0.75 * (1.0 - u * u / 5.0) / 5.0_f64.sqrt()
                            } else {
                                0.0
                            }
                        }
                    };
                    if w <= 0.0 {
                        continue;
                    }
                    let mut pw = vec![1.0_f64; p1];
                    for j in 1..p1 {
                        pw[j] = pw[j - 1] * (xs[i] - x0);
                    }
                    for a in 0..p1 {
                        xty[a] += w * pw[a] * ys[i];
                        for b in 0..p1 {
                            xtx[a][b] += w * pw[a] * pw[b];
                        }
                    }
                }
                crate::regression::invert_matrix(&xtx)
                    .map(|inv| (0..p1).map(|c| inv[0][c] * xty[c]).sum::<f64>())
                    .unwrap_or(0.0)
            })
            .collect();
        if gen_vars.len() == 1 && at_var.is_some() {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            ds.variables.push(VariableMeta {
                name: gen_vars[0].clone(),
                storage_type: VariableType::Float,
                format: "%9.0g".to_string(),
                value_label: String::new(),
                label: String::new(),
            });
            for r in 0..nrows {
                ds.rows[r].push(gys.get(r).map_or(Cell::Missing, |&v| Cell::Number(v)));
            }
        } else if gen_vars.len() >= 2 {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            for (nm, vals) in [(gen_vars[0].as_str(), &gxs), (gen_vars[1].as_str(), &gys)] {
                ds.variables.push(VariableMeta {
                    name: nm.to_string(),
                    storage_type: VariableType::Float,
                    format: "%9.0g".to_string(),
                    value_label: String::new(),
                    label: String::new(),
                });
                for r in 0..nrows {
                    ds.rows[r].push(vals.get(r).map_or(Cell::Missing, |&v| Cell::Number(v)));
                }
            }
        }
        let pw = if ci_opt { pw_opt.unwrap_or(1.5 * bw) } else { pw_opt.unwrap_or(f64::NAN) };
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("bwidth".to_string(), Cell::Number(bw));
        self.r_results.insert("degree".to_string(), Cell::Number(degree as f64));
        self.r_results.insert("ngrid".to_string(), Cell::Number(ng as f64));
        self.r_results.insert("kernel".to_string(), Cell::String(kernel.clone()));
        if pw.is_finite() {
            self.r_results.insert("pwidth".to_string(), Cell::Number(pw));
        }
        if !nograph {
            if gopts.title.is_none() {
                gopts.title = Some("Local polynomial smooth".to_string());
            }
            if gopts.note.is_none() {
                let note = if ci_opt && pw.is_finite() {
                    format!("kernel = {kernel}, degree = {degree}, bandwidth = {bw:.2}, pwidth = {pw:.2}")
                } else {
                    format!("kernel = {kernel}, degree = {degree}, bandwidth = {bw:.2}")
                };
                gopts.note = Some(note);
            }
            if gopts.xtitle.is_none() && !xlabel.is_empty() {
                gopts.xtitle = Some(xlabel);
            }
            if gopts.ytitle.is_none() && !ylabel.is_empty() {
                gopts.ytitle = Some(ylabel);
            }
            let mut series = vec![
                crate::graphics::Series { label: "lpoly smooth".to_string(), kind: crate::graphics::PlotKind::Line, xs: gxs.clone(), ys: gys.clone() },
            ];
            if ci_opt {
                // Approximate pointwise 95% CI band around local polynomial smooth
                let mut rss = 0.0;
                for i in 0..n {
                    let mut best = 0usize;
                    let mut bd = f64::INFINITY;
                    for (j, &gx) in gxs.iter().enumerate() {
                        let d = (gx - xs[i]).abs();
                        if d < bd { bd = d; best = j; }
                    }
                    rss += (ys[i] - gys[best]).powi(2);
                }
                let sd = (rss / (n.saturating_sub(degree + 1).max(1) as f64)).sqrt();
                let se_band = 1.96 * sd * (bw / rng).max(0.05).sqrt() * 0.5;
                series.push(crate::graphics::Series { label: "95% CI".to_string(), kind: crate::graphics::PlotKind::Line, xs: gxs.clone(), ys: gys.iter().map(|v| v - se_band).collect() });
                series.push(crate::graphics::Series { label: "95% CI".to_string(), kind: crate::graphics::PlotKind::Line, xs: gxs, ys: gys.iter().map(|v| v + se_band).collect() });
            } else {
                series.insert(0, crate::graphics::Series { label: yname, kind: crate::graphics::PlotKind::Scatter, xs, ys });
            }
            if let Some(ref ap) = addplot_spec {
                let (ap_main, _ap_opts) = split_comma(ap);
                let (ap_type, ap_rest) = split_word(ap_main.trim());
                let ap_kind = match ap_type.to_ascii_lowercase().as_str() {
                    "line" => Some(crate::graphics::PlotKind::Line),
                    "scatter" | "sc" => Some(crate::graphics::PlotKind::Scatter),
                    "connected" | "con" | "conn" => Some(crate::graphics::PlotKind::Connected),
                    _ => None,
                };
                if let Some(kind) = ap_kind {
                    if let Some(ds) = self.dataset.as_ref() {
                        let (ap_vars, ap_quals) = split_qualifiers(ap_rest)?;
                        if let Ok(cols) = expand_varlist_columns(ds, &ap_vars) {
                            if cols.len() >= 2 {
                                let x_col = *cols.last().unwrap();
                                let mask = self.selected_mask(ds, &ap_quals)?;
                                for &y_col in &cols[..cols.len() - 1] {
                                    let mut axs = Vec::new();
                                    let mut ays = Vec::new();
                                    for (r, &sel) in mask.iter().enumerate() {
                                        if sel {
                                            if let (Some(xv), Some(yv)) = (
                                                ds.rows[r][x_col].as_number(),
                                                ds.rows[r][y_col].as_number(),
                                            ) {
                                                axs.push(xv);
                                                ays.push(yv);
                                            }
                                        }
                                    }
                                    let lbl = if ds.variables[y_col].label.is_empty() {
                                        ds.variables[y_col].name.clone()
                                    } else {
                                        ds.variables[y_col].label.clone()
                                    };
                                    series.push(crate::graphics::Series {
                                        label: lbl,
                                        kind,
                                        xs: axs,
                                        ys: ays,
                                    });
                                }
                            }
                        }
                    }
                }
            }
            Self::apply_legend_labels(&mut series, opts_str);
            let svg = crate::graphics::render_twoway_svg(&series, &xname, &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.store_rendered_graph(svg, opts_str)?;
        }
        if !quiet {
            if ci_opt && pw.is_finite() {
                println!("kernel = {kernel}, degree = {degree}, bandwidth = {bw:.2}, pwidth = {pw:.2}");
            } else {
                println!("kernel = {kernel}, degree = {degree}, bandwidth = {bw:.2}");
            }
        }
        Ok(())
    }

    pub(super) fn exec_rvfplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_str) = split_comma(rest);
        let (gopts, saving) = self.parse_graph_options(opts_str);
        let (xs, ys): (Vec<f64>, Vec<f64>) = {
            let Some(ref fitted) = self.last_regression else {
                return Err(crate::errors::rc_err(301, "last estimates not found"));
            };
            let Some(ds) = self.dataset.as_ref() else {
                return Err("no data in memory".to_string());
            };
            (0..ds.row_count())
                .filter_map(|r| {
                    if !fitted.sample_mask.get(r).copied().unwrap_or(false) {
                        return None;
                    }
                    fitted.predict_xb(ds, r).zip(fitted.predict_residual(ds, r))
                })
                .unzip()
        };
        if xs.is_empty() {
            return Err("rvfplot: no fitted values available".to_string());
        }
        let series = vec![crate::graphics::Series {
            label: "Residuals".to_string(),
            kind: crate::graphics::PlotKind::Scatter,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, "Fitted values", &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(rvfplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    fn diag_collect_design(
        ds: &Dataset,
        fitted: &FittedRegression,
    ) -> (Vec<usize>, Vec<Vec<f64>>, Vec<f64>, Vec<f64>) {
        let mut rows = Vec::new();
        let mut x_mat = Vec::new();
        let mut y_vec = Vec::new();
        let mut res_vec = Vec::new();
        for r in 0..ds.row_count() {
            if !fitted.sample_mask.get(r).copied().unwrap_or(false) {
                continue;
            }
            let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() else { continue };
            let Some(rv) = fitted.predict_residual(ds, r) else { continue };
            let mut xr = Vec::with_capacity(fitted.terms.len() + 1);
            let mut ok = true;
            for t in &fitted.terms {
                match t.eval(&ds.rows[r]) {
                    Some(v) => xr.push(v),
                    None => { ok = false; break; }
                }
            }
            if !ok { continue; }
            if !fitted.noconstant {
                xr.push(1.0);
            }
            rows.push(r);
            x_mat.push(xr);
            y_vec.push(yv);
            res_vec.push(rv);
        }
        (rows, x_mat, y_vec, res_vec)
    }

    fn diag_mspline(xs: &[f64], ys: &[f64], bands: usize) -> Option<(Vec<f64>, Vec<f64>)> {
        if xs.len() < 4 {
            return None;
        }
        let mut pts: Vec<(f64, f64)> = xs.iter().copied().zip(ys.iter().copied()).collect();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let nb = bands.max(2).min(pts.len());
        let mut mx = Vec::with_capacity(nb);
        let mut my = Vec::with_capacity(nb);
        let median = |v: &mut Vec<f64>| -> f64 {
            v.sort_by(|a, b| a.total_cmp(b));
            let m = v.len();
            if m % 2 == 1 { v[m / 2] } else { 0.5 * (v[m / 2 - 1] + v[m / 2]) }
        };
        for b in 0..nb {
            let lo = b * pts.len() / nb;
            let hi = ((b + 1) * pts.len() / nb).max(lo + 1).min(pts.len());
            let mut bx: Vec<f64> = pts[lo..hi].iter().map(|p| p.0).collect();
            let mut by: Vec<f64> = pts[lo..hi].iter().map(|p| p.1).collect();
            mx.push(median(&mut bx));
            my.push(median(&mut by));
        }
        Some((mx, my))
    }

    fn diag_parse_mlabel_var(opts_str: &str) -> Option<String> {
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["mlabel", "mlab"]) {
                let s = inner.trim();
                if !s.is_empty() {
                    return Some(s.to_string());
                }
            }
        }
        None
    }

    fn diag_parse_mspline_bands(opts_str: &str) -> Option<usize> {
        let mut has_mspline = false;
        let mut bands = 10usize;
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "mspline" || low == "ms" {
                has_mspline = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["msopts"]) {
                has_mspline = true;
                for sub in split_option_tokens(&inner) {
                    if let Some(b_str) = parse_paren_option(&sub, &["bands", "band"]) {
                        if let Ok(b) = b_str.trim().parse::<usize>() {
                            bands = b.max(2);
                        }
                    }
                }
            }
        }
        if has_mspline { Some(bands) } else { None }
    }

    fn diag_avplot_svg(
        &self,
        ds: &Dataset,
        fitted: &FittedRegression,
        j: usize,
        opts_str: &str,
    ) -> Result<String, String> {
        let pnames = fitted.param_names();
        let p = pnames.len();
        let (rows, x_mat, _y_vec, res_vec) = Self::diag_collect_design(ds, fitted);
        let n = rows.len();
        if n == 0 {
            return Err("avplot: no observations".to_string());
        }
        // Regress X_j on X_{-j} to obtain e(x_j | X_{-j})
        let other_cols: Vec<usize> = (0..p).filter(|&c| c != j).collect();
        let q = other_cols.len();
        let mut e_x = vec![0.0_f64; n];
        if q == 0 {
            for i in 0..n { e_x[i] = x_mat[i][j]; }
        } else {
            let mut xtx = vec![vec![0.0_f64; q]; q];
            let mut xty = vec![0.0_f64; q];
            for row in x_mat.iter().take(n) {
                let yj = row[j];
                for a in 0..q {
                    let xa = row[other_cols[a]];
                    xty[a] += xa * yj;
                    for b in 0..q {
                        xtx[a][b] += xa * row[other_cols[b]];
                    }
                }
            }
            if let Ok(beta) = crate::regression::solve_linear_system(&xtx, &xty) {
                for i in 0..n {
                    let mut hat = 0.0;
                    for a in 0..q { hat += x_mat[i][other_cols[a]] * beta[a]; }
                    e_x[i] = x_mat[i][j] - hat;
                }
            } else {
                for i in 0..n { e_x[i] = x_mat[i][j]; }
            }
        }
        let bj = fitted.coefs[j];
        let sej = fitted.ses[j];
        let tj = if sej > 0.0 { bj / sej } else { f64::NAN };
        let e_y: Vec<f64> = (0..n).map(|i| res_vec[i] + bj * e_x[i]).collect();

        let (mut gopts, _) = self.parse_graph_options(opts_str);
        if let Some(mlab_var) = Self::diag_parse_mlabel_var(opts_str) {
            if let Ok(mc) = ds.column_index(&mlab_var) {
                for (i, &r) in rows.iter().enumerate() {
                    let lbl = match &ds.rows[r][mc] {
                        Cell::String(s) => s.clone(),
                        Cell::Number(v) => coef_table::fmt_g(*v, 9),
                        _ => String::new(),
                    };
                    if !lbl.is_empty() {
                        gopts.point_labels.push((e_x[i], e_y[i], lbl));
                    }
                }
            }
        }
        let xmin = e_x.iter().copied().fold(f64::INFINITY, f64::min);
        let xmax = e_x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let xtitle = format!("e( {} | X )", pnames[j]);
        let ytitle = format!("e( {} | X )", fitted.depvar_name);
        if gopts.xtitle.is_none() { gopts.xtitle = Some(xtitle.clone()); }
        if gopts.ytitle.is_none() { gopts.ytitle = Some(ytitle); }
        if gopts.note.is_none() {
            gopts.note = Some(format!(
                "coef = {}, se = {}, t = {:.2}",
                coef_table::fmt_g(bj, 10),
                coef_table::fmt_g(sej, 10),
                tj
            ));
        }
        let series = vec![
            crate::graphics::Series {
                label: pnames[j].clone(),
                kind: crate::graphics::PlotKind::Scatter,
                xs: e_x,
                ys: e_y,
            },
            crate::graphics::Series {
                label: "fit".to_string(),
                kind: crate::graphics::PlotKind::Line,
                xs: vec![xmin, xmax],
                ys: vec![bj * xmin, bj * xmax],
            },
        ];
        crate::graphics::render_twoway_svg(&series, &xtitle, &gopts)
    }

    pub(super) fn exec_avplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let vname = main.trim();
        let Some(fitted) = self.last_regression.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let Some(ds) = self.dataset.as_ref() else {
            return Err(rc_err(3, "no data in memory"));
        };
        let pnames = fitted.param_names();
        let j = pnames
            .iter()
            .position(|pn| pn.eq_ignore_ascii_case(vname))
            .ok_or_else(|| rc_err(111, format!("{vname} not found in model")))?;
        let (_, saving) = self.parse_graph_options(opts_str);
        let svg = self.diag_avplot_svg(ds, &fitted, j, opts_str)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(avplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_avplots(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_str) = split_comma(rest);
        let Some(fitted) = self.last_regression.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let Some(ds) = self.dataset.as_ref() else {
            return Err(rc_err(3, "no data in memory"));
        };
        let (_, saving) = self.parse_graph_options(opts_str);
        let pnames = fitted.param_names();
        let indices: Vec<usize> = pnames
            .iter()
            .enumerate()
            .filter_map(|(j, pn)| if pn == "_cons" { None } else { Some(j) })
            .collect();
        if indices.is_empty() {
            return Err(rc_err(198, "avplots: no non-constant regressors"));
        }
        let strip_svg = |s: &str| -> String {
            let body = s.split_once('>').map(|(_, r)| r).unwrap_or(s);
            body.strip_suffix("</svg>\n").or_else(|| body.strip_suffix("</svg>")).unwrap_or(body).to_string()
        };
        let cols = 2usize;
        let n_rows = indices.len().div_ceil(cols);
        let total_w = (cols as f64) * 720.0;
        let total_h = (n_rows as f64) * 550.0;
        let mut combined = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{total_w}\" height=\"{total_h}\" viewBox=\"0 0 {total_w} {total_h}\">\n"
        );
        for (idx, &j) in indices.iter().enumerate() {
            let panel = self.diag_avplot_svg(ds, &fitted, j, opts_str)?;
            let tx = ((idx % cols) as f64) * 720.0;
            let ty = ((idx / cols) as f64) * 550.0;
            combined.push_str(&format!(
                "<g transform=\"translate({tx},{ty})\">\n{}\n</g>\n",
                strip_svg(&panel)
            ));
        }
        combined.push_str("</svg>\n");
        self.maybe_save_svg(&combined, saving)?;
        self.last_graph_svg = Some(combined);
        if !quiet {
            println!("(avplots rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_cprplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let vname = main.trim();
        let Some(fitted) = self.last_regression.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let Some(ds) = self.dataset.as_ref() else {
            return Err(rc_err(3, "no data in memory"));
        };
        let pnames = fitted.param_names();
        let j = pnames
            .iter()
            .position(|pn| pn.eq_ignore_ascii_case(vname))
            .ok_or_else(|| rc_err(111, format!("{vname} not found in model")))?;
        let (_, x_mat, _y_vec, res_vec) = Self::diag_collect_design(ds, &fitted);
        let bj = fitted.coefs[j];
        let xs: Vec<f64> = x_mat.iter().map(|r| r[j]).collect();
        let ys: Vec<f64> = (0..xs.len()).map(|i| bj * xs[i] + res_vec[i]).collect();
        let x_lbl = ds.column_index(vname)
            .ok()
            .map(|c| if !ds.variables[c].label.is_empty() { ds.variables[c].label.clone() } else { ds.variables[c].name.clone() })
            .unwrap_or_else(|| pnames[j].clone());
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        if gopts.ytitle.is_none() { gopts.ytitle = Some("Component plus residual".to_string()); }
        if gopts.xtitle.is_none() { gopts.xtitle = Some(x_lbl.clone()); }
        let xmin = xs.iter().copied().fold(f64::INFINITY, f64::min);
        let xmax = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mut series = vec![
            crate::graphics::Series {
                label: "Component plus residual".to_string(),
                kind: crate::graphics::PlotKind::Scatter,
                xs: xs.clone(),
                ys: ys.clone(),
            },
            crate::graphics::Series {
                label: "fit".to_string(),
                kind: crate::graphics::PlotKind::Line,
                xs: vec![xmin, xmax],
                ys: vec![bj * xmin, bj * xmax],
            },
        ];
        if let Some(bands) = Self::diag_parse_mspline_bands(opts_str) {
            if let Some((mx, my)) = Self::diag_mspline(&xs, &ys, bands) {
                series.push(crate::graphics::Series {
                    label: "median spline".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: mx,
                    ys: my,
                });
            }
        }
        let svg = crate::graphics::render_twoway_svg(&series, &x_lbl, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(cprplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_acprplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let vname = main.trim();
        let Some(fitted) = self.last_regression.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let Some(ds) = self.dataset.as_ref() else {
            return Err(rc_err(3, "no data in memory"));
        };
        let pnames = fitted.param_names();
        let j = pnames
            .iter()
            .position(|pn| pn.eq_ignore_ascii_case(vname))
            .ok_or_else(|| rc_err(111, format!("{vname} not found in model")))?;
        let (_, x_mat, y_vec, res_vec) = Self::diag_collect_design(ds, &fitted);
        let n = x_mat.len();
        let p = pnames.len();
        let q = p + 1;
        let xs: Vec<f64> = x_mat.iter().map(|r| r[j]).collect();
        // Augment X with x_j^2
        let mut xtx = vec![vec![0.0_f64; q]; q];
        let mut xty = vec![0.0_f64; q];
        for i in 0..n {
            let x2 = xs[i] * xs[i];
            let get = |c: usize| if c < p { x_mat[i][c] } else { x2 };
            for a in 0..q {
                let xa = get(a);
                xty[a] += xa * y_vec[i];
                for (b, cell) in xtx[a].iter_mut().enumerate().take(q) { *cell += xa * get(b); }
            }
        }
        let ys: Vec<f64> = if let Ok(beta) = crate::regression::solve_linear_system(&xtx, &xty) {
            (0..n).map(|i| {
                let x2 = xs[i] * xs[i];
                let mut hat = 0.0;
                for c in 0..p { hat += x_mat[i][c] * beta[c]; }
                hat += x2 * beta[p];
                beta[j] * xs[i] + beta[p] * x2 + (y_vec[i] - hat)
            }).collect()
        } else {
            let bj = fitted.coefs[j];
            (0..n).map(|i| bj * xs[i] + res_vec[i]).collect()
        };
        let x_lbl = ds.column_index(vname)
            .ok()
            .map(|c| if !ds.variables[c].label.is_empty() { ds.variables[c].label.clone() } else { ds.variables[c].name.clone() })
            .unwrap_or_else(|| pnames[j].clone());
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        if gopts.ytitle.is_none() { gopts.ytitle = Some("Augmented component plus residual".to_string()); }
        if gopts.xtitle.is_none() { gopts.xtitle = Some(x_lbl.clone()); }
        let mut series = vec![crate::graphics::Series {
            label: "Augmented component plus residual".to_string(),
            kind: crate::graphics::PlotKind::Scatter,
            xs: xs.clone(),
            ys: ys.clone(),
        }];
        if let Some(bands) = Self::diag_parse_mspline_bands(opts_str) {
            if let Some((mx, my)) = Self::diag_mspline(&xs, &ys, bands) {
                series.push(crate::graphics::Series {
                    label: "median spline".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: mx,
                    ys: my,
                });
            }
        }
        let svg = crate::graphics::render_twoway_svg(&series, &x_lbl, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(acprplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_rvpplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let vname = main.trim();
        let Some(fitted) = self.last_regression.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let Some(ds) = self.dataset.as_ref() else {
            return Err(rc_err(3, "no data in memory"));
        };
        let xc = ds.column_index(vname)?;
        let x_lbl = if !ds.variables[xc].label.is_empty() {
            ds.variables[xc].label.clone()
        } else {
            ds.variables[xc].name.clone()
        };
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        if gopts.ytitle.is_none() { gopts.ytitle = Some("Residuals".to_string()); }
        if gopts.xtitle.is_none() { gopts.xtitle = Some(x_lbl.clone()); }
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for r in 0..ds.row_count() {
            if !fitted.sample_mask.get(r).copied().unwrap_or(false) { continue; }
            if let (Some(xv), Some(rv)) = (ds.rows[r][xc].as_number(), fitted.predict_residual(ds, r)) {
                xs.push(xv);
                ys.push(rv);
            }
        }
        let series = vec![crate::graphics::Series {
            label: "Residuals".to_string(),
            kind: crate::graphics::PlotKind::Scatter,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, &x_lbl, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(rvpplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_lvr2plot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_str) = split_comma(rest);
        let Some(fitted) = self.last_regression.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let Some(ds) = self.dataset.as_ref() else {
            return Err(rc_err(3, "no data in memory"));
        };
        let (rows, x_mat, _y_vec, res_vec) = Self::diag_collect_design(ds, &fitted);
        let n = rows.len();
        let p = fitted.param_names().len();
        if n == 0 || p == 0 {
            return Err(rc_err(198, "lvr2plot: no observations"));
        }
        let mut xtx = vec![vec![0.0_f64; p]; p];
        for xr in &x_mat {
            for a in 0..p {
                for b in 0..p {
                    xtx[a][b] += xr[a] * xr[b];
                }
            }
        }
        let xtx_inv = crate::regression::invert_matrix(&xtx)?;
        let rss: f64 = res_vec.iter().map(|r| r * r).sum();
        if rss <= 0.0 {
            return Err(rc_err(198, "lvr2plot: zero residual sum of squares"));
        }
        let mut xs = Vec::with_capacity(n);
        let mut ys = Vec::with_capacity(n);
        for i in 0..n {
            let mut h = 0.0;
            for a in 0..p {
                let mut s = 0.0;
                for b in 0..p { s += xtx_inv[a][b] * x_mat[i][b]; }
                h += x_mat[i][a] * s;
            }
            xs.push(res_vec[i] * res_vec[i] / rss);
            ys.push(h);
        }
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        if let Some(mlab_var) = Self::diag_parse_mlabel_var(opts_str) {
            if let Ok(mc) = ds.column_index(&mlab_var) {
                for (i, &r) in rows.iter().enumerate() {
                    let lbl = match &ds.rows[r][mc] {
                        Cell::String(s) => s.clone(),
                        Cell::Number(v) => coef_table::fmt_g(*v, 9),
                        _ => String::new(),
                    };
                    if !lbl.is_empty() {
                        gopts.point_labels.push((xs[i], ys[i], lbl));
                    }
                }
            }
        }
        if gopts.ytitle.is_none() { gopts.ytitle = Some("Leverage".to_string()); }
        if gopts.xtitle.is_none() { gopts.xtitle = Some("Normalized residual squared".to_string()); }
        if gopts.ylines.is_empty() { gopts.ylines.push((p as f64) / (n as f64)); }
        if gopts.xlines.is_empty() { gopts.xlines.push(1.0 / (n as f64)); }
        let series = vec![crate::graphics::Series {
            label: "Leverage".to_string(),
            kind: crate::graphics::PlotKind::Scatter,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, "Normalized residual squared", &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(lvr2plot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    fn parse_graph_numlist(s: &str) -> Vec<f64> {
        let mut out = Vec::new();
        for tok in s.split_whitespace() {
            if let (Some(lp), Some(rp)) = (tok.find('('), tok.find(')')) {
                if lp < rp {
                    if let (Ok(start), Ok(step), Ok(end)) = (
                        tok[..lp].parse::<f64>(),
                        tok[lp + 1..rp].parse::<f64>(),
                        tok[rp + 1..].parse::<f64>(),
                    ) {
                        if step > 0.0 && start <= end + 1e-12 {
                            let mut cur = start;
                            let mut guard = 0;
                            while cur <= end + 1e-9 * step.abs().max(1.0) && guard < 1000 {
                                let cleaned = if cur.abs() < 1e-12 * step { 0.0 } else { cur };
                                out.push(cleaned);
                                cur += step;
                                guard += 1;
                            }
                            continue;
                        }
                    }
                }
            }
            if let Ok(v) = tok.parse::<f64>() {
                out.push(v);
            }
        }
        out
    }

    fn fmt_qc_num(v: f64, sig_or_dec: usize) -> String {
        if !v.is_finite() {
            return ".".to_string();
        }
        let s = if v.abs() >= 1.0 {
            // Match Stata %9.0g: up to `sig_or_dec` significant digits
            let int_digits = v.abs().log10().floor().max(0.0) as usize + 1;
            let dec = sig_or_dec.saturating_sub(int_digits);
            let raw = format!("{v:.dec$}");
            if raw.contains('.') {
                raw.trim_end_matches('0').trim_end_matches('.').to_string()
            } else {
                raw
            }
        } else if v == 0.0 {
            "0".to_string()
        } else {
            let raw = format!("{v:.sig_or_dec$}");
            raw.trim_end_matches('0').trim_end_matches('.').to_string()
        };
        if let Some(rest) = s.strip_prefix("0.") {
            format!(".{rest}")
        } else if let Some(rest) = s.strip_prefix("-0.") {
            format!("-.{rest}")
        } else {
            s
        }
    }

    fn qc_out_note(out_cnt: usize) -> String {
        if out_cnt == 1 {
            "1 unit is out of control.".to_string()
        } else {
            format!("{out_cnt} units are out of control.")
        }
    }

    /// Beyer (1976) control-chart constants: (d2, d3, D1, D2, D4, A2) for subgroup size n.
    fn qc_constants(n: usize) -> (f64, f64, f64, f64, f64, f64) {
        let (d2, d3, d4, a2) = match n {
            2 => (1.128, 0.853, 3.267, 1.880),
            3 => (1.693, 0.888, 2.574, 1.023),
            4 => (2.059, 0.880, 2.282, 0.729),
            5 => (2.326, 0.864, 2.115, 0.577),
            6 => (2.534, 0.848, 2.004, 0.483),
            7 => (2.704, 0.833, 1.924, 0.419),
            8 => (2.847, 0.820, 1.864, 0.373),
            9 => (2.970, 0.808, 1.816, 0.337),
            10 => (3.078, 0.797, 1.777, 0.308),
            11 => (3.173, 0.787, 1.744, 0.285),
            12 => (3.258, 0.778, 1.717, 0.266),
            13 => (3.336, 0.770, 1.693, 0.249),
            14 => (3.407, 0.763, 1.672, 0.235),
            15 => (3.472, 0.756, 1.653, 0.223),
            16 => (3.532, 0.750, 1.637, 0.212),
            17 => (3.588, 0.744, 1.622, 0.203),
            18 => (3.640, 0.739, 1.608, 0.194),
            19 => (3.689, 0.734, 1.597, 0.187),
            20 => (3.735, 0.729, 1.585, 0.180),
            _ => {
                let nf = n.max(2) as f64;
                let d2 = 2.0 * (nf.ln().sqrt()) + 0.5;
                let d3 = 0.70;
                (d2, d3, (d2 + 3.0 * d3) / d2, 3.0 / (d2 * nf.sqrt()))
            }
        };
        let d1 = (d2 - 3.0 * d3).max(0.0);
        let d2_lim = d2 + 3.0 * d3;
        (d2, d3, d1, d2_lim, d4, a2)
    }

    pub(super) fn exec_cchart(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() < 2 {
            return Err("cchart requires defect_var and unit_var".to_string());
        }
        let mut nograph = false;
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "nograph" || low == "nogr" {
                nograph = true;
            }
        }
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        let (xs, ys, y_label, x_label) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let yc = ds.column_index(&names[0])?;
            let xc = ds.column_index(&names[1])?;
            let y_lbl = if !ds.variables[yc].label.is_empty() {
                ds.variables[yc].label.clone()
            } else {
                ds.variables[yc].name.clone()
            };
            let x_lbl = if !ds.variables[xc].label.is_empty() {
                ds.variables[xc].label.clone()
            } else {
                ds.variables[xc].name.clone()
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut xs, mut ys) = (Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let (Some(x), Some(y)) = (ds.rows[r][xc].as_number(), ds.rows[r][yc].as_number()) {
                        xs.push(x);
                        ys.push(y);
                    }
                }
            }
            (xs, ys, y_lbl, x_lbl)
        };
        if ys.is_empty() {
            return Err("cchart: no observations".to_string());
        }
        let cbar = ys.iter().sum::<f64>() / (ys.len() as f64);
        let s = cbar.max(0.0).sqrt();
        let ucl = cbar + 3.0 * s;
        let lcl = (cbar - 3.0 * s).max(0.0);
        let below_cnt = ys.iter().filter(|&&y| y < lcl).count();
        let above_cnt = ys.iter().filter(|&&y| y > ucl).count();
        let out_cnt = below_cnt + above_cnt;
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(ys.len() as f64));
        self.r_results.insert("cbar".to_string(), Cell::Number(cbar));
        self.r_results.insert("ucl_c".to_string(), Cell::Number(ucl));
        self.r_results.insert("lcl_c".to_string(), Cell::Number(lcl));
        self.r_results.insert("out_c".to_string(), Cell::Number(out_cnt as f64));
        self.r_results.insert("below_c".to_string(), Cell::Number(below_cnt as f64));
        self.r_results.insert("above_c".to_string(), Cell::Number(above_cnt as f64));
        self.r_results.insert("ucl".to_string(), Cell::Number(ucl));
        self.r_results.insert("lcl".to_string(), Cell::Number(lcl));
        self.r_results.insert("out".to_string(), Cell::Number(out_cnt as f64));
        let note = Self::qc_out_note(out_cnt);
        if !nograph {
            if gopts.ytitle.is_none() {
                gopts.ytitle = Some(y_label);
            }
            if gopts.xtitle.is_none() {
                gopts.xtitle = Some(x_label.clone());
            }
            if gopts.note.is_none() {
                gopts.note = Some(note.clone());
            }
            gopts.ylines = vec![lcl, cbar, ucl];
            gopts.yline_labels = vec![
                (ucl, Self::fmt_qc_num(ucl, 7)),
                (cbar, Self::fmt_qc_num(cbar, 7)),
                (lcl, Self::fmt_qc_num(lcl, 7)),
            ];
            let series = vec![crate::graphics::Series {
                label: names[0].clone(),
                kind: crate::graphics::PlotKind::Connected,
                xs,
                ys,
            }];
            let svg = crate::graphics::render_twoway_svg(&series, &x_label, &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }
        if !quiet {
            println!("UCL = {}", Self::fmt_qc_num(ucl, 7));
            println!("CL  = {}", Self::fmt_qc_num(cbar, 7));
            println!("LCL = {}", Self::fmt_qc_num(lcl, 7));
            println!("{note}");
        }
        Ok(())
    }

    pub(super) fn exec_pchart(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() < 3 {
            return Err("pchart requires reject_var, unit_var, and ssize_var".to_string());
        }
        let mut stabilize = false;
        let mut nograph = false;
        let mut gen_vars: Option<Vec<String>> = None;
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "stabilize" || low == "stabilized" || low == "stab" {
                stabilize = true;
            } else if low == "nograph" || low == "nogr" {
                nograph = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_vars = Some(split_names(&inner));
            }
        }
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        let (rows, xs, ps, ns, x_label) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let rc = ds.column_index(&names[0])?;
            let xc = ds.column_index(&names[1])?;
            let sc = ds.column_index(&names[2])?;
            let x_lbl = if !ds.variables[xc].label.is_empty() {
                ds.variables[xc].label.clone()
            } else {
                ds.variables[xc].name.clone()
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut rows, mut xs, mut ps, mut ns) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let (Some(d), Some(x), Some(n)) = (
                        ds.rows[r][rc].as_number(),
                        ds.rows[r][xc].as_number(),
                        ds.rows[r][sc].as_number(),
                    ) {
                        if n > 0.0 {
                            rows.push(r);
                            xs.push(x);
                            ps.push(d / n);
                            ns.push(n);
                        }
                    }
                }
            }
            (rows, xs, ps, ns, x_lbl)
        };
        if ps.is_empty() {
            return Err("pchart: no observations".to_string());
        }
        let k = ps.len();
        let pbar = ps.iter().sum::<f64>() / (k as f64);
        let lcls: Vec<f64> = ns.iter().map(|&n| pbar - 3.0 * (pbar * (1.0 - pbar) / n).max(0.0).sqrt()).collect();
        let ucls: Vec<f64> = ns.iter().map(|&n| pbar + 3.0 * (pbar * (1.0 - pbar) / n).max(0.0).sqrt()).collect();
        let below_cnt = (0..k).filter(|&i| ps[i] < lcls[i]).count();
        let above_cnt = (0..k).filter(|&i| ps[i] > ucls[i]).count();
        let out_cnt = below_cnt + above_cnt;
        let same_n = ns.iter().all(|&n| (n - ns[0]).abs() < 1e-12);
        let lcl_store = if same_n { lcls[0] } else { f64::NAN };
        let ucl_store = if same_n { ucls[0] } else { f64::NAN };
        if let Some(gv) = gen_vars {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            let specs = [(0usize, &ps), (1usize, &lcls), (2usize, &ucls)];
            for (gi, vals) in specs {
                if let Some(vname) = gv.get(gi) {
                    let mut col = vec![Cell::Missing; nrows];
                    for (&r, &v) in rows.iter().zip(vals.iter()) {
                        col[r] = Cell::Number(v);
                    }
                    if let Some(existing) = ds.variables.iter().position(|v| v.name.eq_ignore_ascii_case(vname)) {
                        for (r, c) in col.into_iter().enumerate() {
                            ds.rows[r][existing] = c;
                        }
                    } else {
                        ds.variables.push(VariableMeta {
                            name: vname.clone(),
                            storage_type: VariableType::Float,
                            format: "%9.0g".to_string(),
                            value_label: String::new(),
                            label: String::new(),
                        });
                        for (r, c) in col.into_iter().enumerate() {
                            ds.rows[r].push(c);
                        }
                    }
                }
            }
        }
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(k as f64));
        self.r_results.insert("pbar".to_string(), Cell::Number(pbar));
        self.r_results.insert("lcl_p".to_string(), if lcl_store.is_finite() { Cell::Number(lcl_store) } else { Cell::Missing });
        self.r_results.insert("ucl_p".to_string(), if ucl_store.is_finite() { Cell::Number(ucl_store) } else { Cell::Missing });
        self.r_results.insert("out_p".to_string(), Cell::Number(out_cnt as f64));
        self.r_results.insert("below_p".to_string(), Cell::Number(below_cnt as f64));
        self.r_results.insert("above_p".to_string(), Cell::Number(above_cnt as f64));
        let out_note = Self::qc_out_note(out_cnt);
        if !nograph {
            if gopts.xtitle.is_none() {
                gopts.xtitle = Some(x_label.clone());
            }
            let ys_plot = if stabilize {
                let zs: Vec<f64> = (0..k)
                    .map(|i| {
                        let se = (pbar * (1.0 - pbar) / ns[i]).max(1e-30).sqrt();
                        (ps[i] - pbar) / se
                    })
                    .collect();
                if gopts.ytitle.is_none() {
                    gopts.ytitle = Some("Fraction defective — Standard Deviation units".to_string());
                }
                gopts.ylines = vec![-3.0, 0.0, 3.0];
                gopts.yline_labels = vec![(3.0, "3".to_string()), (0.0, "0".to_string()), (-3.0, "-3".to_string())];
                if gopts.note.is_none() {
                    gopts.note = Some(format!(
                        "Stabilized p Chart, average number of defects = {}.  {out_note}",
                        Self::fmt_qc_num(pbar, 4)
                    ));
                }
                zs
            } else {
                if gopts.ytitle.is_none() {
                    gopts.ytitle = Some("Fraction defective".to_string());
                }
                if gopts.note.is_none() {
                    gopts.note = Some(out_note.clone());
                }
                if same_n {
                    gopts.ylines = vec![lcls[0], pbar, ucls[0]];
                    gopts.yline_labels = vec![
                        (ucls[0], Self::fmt_qc_num(ucls[0], 7)),
                        (pbar, Self::fmt_qc_num(pbar, 7)),
                        (lcls[0], Self::fmt_qc_num(lcls[0], 7)),
                    ];
                } else {
                    gopts.ylines = vec![pbar];
                    gopts.yline_labels = vec![(pbar, Self::fmt_qc_num(pbar, 7))];
                }
                ps.clone()
            };
            let mut series = vec![crate::graphics::Series {
                label: names[0].clone(),
                kind: crate::graphics::PlotKind::Connected,
                xs: xs.clone(),
                ys: ys_plot,
            }];
            if !stabilize && !same_n {
                series.push(crate::graphics::Series {
                    label: "UCL".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: xs.clone(),
                    ys: ucls.clone(),
                });
                series.push(crate::graphics::Series {
                    label: "LCL".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs,
                    ys: lcls.clone(),
                });
            }
            let svg = crate::graphics::render_twoway_svg(&series, &x_label, &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }
        if !quiet {
            if stabilize {
                println!(
                    "Stabilized p Chart, average number of defects = {}.",
                    Self::fmt_qc_num(pbar, 4)
                );
            } else {
                if same_n {
                    println!("UCL = {}", Self::fmt_qc_num(ucls[0], 7));
                }
                println!("CL  = {}", Self::fmt_qc_num(pbar, 7));
                if same_n {
                    println!("LCL = {}", Self::fmt_qc_num(lcls[0], 7));
                }
            }
            println!("{out_note}");
        }
        Ok(())
    }

    fn compute_rchart_svg_and_stats(
        &self,
        var_str: &str,
        qualifiers: &Qualifiers,
        opts_str: &str,
    ) -> ChartResult {
        let mut std_opt: Option<f64> = None;
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["std", "stddev"]) {
                std_opt = inner.trim().parse::<f64>().ok();
            }
        }
        let (mut gopts, _) = self.parse_graph_options(opts_str);
        let (xs, ranges, n_sub) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, var_str)?;
            if cols.len() < 2 {
                return Err("rchart requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, qualifiers)?;
            let mut xs = Vec::new();
            let mut ranges = Vec::new();
            let mut idx = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let vals: Vec<f64> = cols.iter().filter_map(|&c| ds.rows[r][c].as_number()).collect();
                if vals.len() < 2 { continue; }
                idx += 1;
                let mn = vals.iter().copied().fold(f64::INFINITY, f64::min);
                let mx = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                xs.push(idx as f64);
                ranges.push(mx - mn);
            }
            (xs, ranges, cols.len())
        };
        if ranges.is_empty() {
            return Err("rchart: no observations".to_string());
        }
        let (d2, _d3, d1, d2_lim, d4, _a2) = Self::qc_constants(n_sub);
        let rbar = ranges.iter().sum::<f64>() / (ranges.len() as f64);
        let (cl, lcl, ucl) = if let Some(sig) = std_opt {
            (d2 * sig, d1 * sig, d2_lim * sig)
        } else {
            (rbar, 0.0, d4 * rbar)
        };
        let below_cnt = ranges.iter().filter(|&&y| y < lcl).count();
        let above_cnt = ranges.iter().filter(|&&y| y > ucl).count();
        let out_cnt = below_cnt + above_cnt;
        let note = Self::qc_out_note(out_cnt);
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some("Range".to_string());
        }
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some("Sample".to_string());
        }
        if gopts.note.is_none() {
            gopts.note = Some(note);
        }
        gopts.ylines = vec![lcl, cl, ucl];
        gopts.yline_labels = vec![
            (ucl, Self::fmt_qc_num(ucl, 7)),
            (cl, Self::fmt_qc_num(cl, 7)),
            (lcl, Self::fmt_qc_num(lcl, 7)),
        ];
        let series = vec![crate::graphics::Series {
            label: "Range".to_string(),
            kind: crate::graphics::PlotKind::Connected,
            xs,
            ys: ranges.clone(),
        }];
        let svg = crate::graphics::render_twoway_svg(&series, "Sample", &gopts)?;
        Ok((svg, ranges.len(), cl, lcl, ucl, out_cnt, below_cnt, above_cnt))
    }

    fn compute_xchart_svg_and_stats(
        &self,
        var_str: &str,
        qualifiers: &Qualifiers,
        opts_str: &str,
    ) -> ChartResult {
        let mut mean_opt: Option<f64> = None;
        let mut std_opt: Option<f64> = None;
        let mut lower_opt: Option<f64> = None;
        let mut upper_opt: Option<f64> = None;
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["mean"]) {
                mean_opt = inner.trim().parse::<f64>().ok();
            } else if let Some(inner) = parse_paren_option(&opt, &["std", "stddev"]) {
                std_opt = inner.trim().parse::<f64>().ok();
            } else if let Some(inner) = parse_paren_option(&opt, &["lower"]) {
                lower_opt = inner.trim().parse::<f64>().ok();
            } else if let Some(inner) = parse_paren_option(&opt, &["upper"]) {
                upper_opt = inner.trim().parse::<f64>().ok();
            }
        }
        let (mut gopts, _) = self.parse_graph_options(opts_str);
        let (xs, means, ranges, n_sub) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, var_str)?;
            if cols.len() < 2 {
                return Err("xchart requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, qualifiers)?;
            let mut xs = Vec::new();
            let mut means = Vec::new();
            let mut ranges = Vec::new();
            let mut idx = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let vals: Vec<f64> = cols.iter().filter_map(|&c| ds.rows[r][c].as_number()).collect();
                if vals.is_empty() { continue; }
                idx += 1;
                let m = vals.iter().sum::<f64>() / (vals.len() as f64);
                let mn = vals.iter().copied().fold(f64::INFINITY, f64::min);
                let mx = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                xs.push(idx as f64);
                means.push(m);
                ranges.push(mx - mn);
            }
            (xs, means, ranges, cols.len())
        };
        if means.is_empty() {
            return Err("xchart: no observations".to_string());
        }
        let (_d2, _d3, _d1, _d2_lim, _d4, a2) = Self::qc_constants(n_sub);
        let xbar = mean_opt.unwrap_or_else(|| means.iter().sum::<f64>() / (means.len() as f64));
        let rbar = ranges.iter().sum::<f64>() / (ranges.len() as f64);
        let (def_lcl, def_ucl) = if let Some(sig) = std_opt {
            let half = 3.0 * sig / (n_sub as f64).sqrt();
            (xbar - half, xbar + half)
        } else {
            (xbar - a2 * rbar, xbar + a2 * rbar)
        };
        let lcl = lower_opt.unwrap_or(def_lcl);
        let ucl = upper_opt.unwrap_or(def_ucl);
        let below_cnt = means.iter().filter(|&&y| y < lcl).count();
        let above_cnt = means.iter().filter(|&&y| y > ucl).count();
        let out_cnt = below_cnt + above_cnt;
        let note = Self::qc_out_note(out_cnt);
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some("Average".to_string());
        }
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some("Sample".to_string());
        }
        if gopts.note.is_none() {
            gopts.note = Some(note);
        }
        gopts.ylines = vec![lcl, xbar, ucl];
        gopts.yline_labels = vec![
            (ucl, Self::fmt_qc_num(ucl, 7)),
            (xbar, Self::fmt_qc_num(xbar, 7)),
            (lcl, Self::fmt_qc_num(lcl, 7)),
        ];
        let series = vec![crate::graphics::Series {
            label: "Average".to_string(),
            kind: crate::graphics::PlotKind::Connected,
            xs,
            ys: means.clone(),
        }];
        let svg = crate::graphics::render_twoway_svg(&series, "Sample", &gopts)?;
        Ok((svg, means.len(), xbar, lcl, ucl, out_cnt, below_cnt, above_cnt))
    }

    pub(super) fn exec_rchart(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let nograph = split_option_tokens(opts_str).iter().any(|o| o.eq_ignore_ascii_case("nograph"));
        let (_, saving) = self.parse_graph_options(opts_str);
        let (svg, k, cl, lcl, ucl, out_cnt, below_cnt, above_cnt) =
            self.compute_rchart_svg_and_stats(&var_str, &qualifiers, opts_str)?;
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(k as f64));
        self.r_results.insert("central_line".to_string(), Cell::Number(cl));
        self.r_results.insert("lcl_r".to_string(), Cell::Number(lcl));
        self.r_results.insert("ucl_r".to_string(), Cell::Number(ucl));
        self.r_results.insert("out_r".to_string(), Cell::Number(out_cnt as f64));
        self.r_results.insert("below_r".to_string(), Cell::Number(below_cnt as f64));
        self.r_results.insert("above_r".to_string(), Cell::Number(above_cnt as f64));
        if !nograph {
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }
        if !quiet {
            println!("UCL = {}", Self::fmt_qc_num(ucl, 7));
            println!("CL  = {}", Self::fmt_qc_num(cl, 7));
            println!("LCL = {}", Self::fmt_qc_num(lcl, 7));
            println!("{}", Self::qc_out_note(out_cnt));
        }
        Ok(())
    }

    pub(super) fn exec_xchart(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let nograph = split_option_tokens(opts_str).iter().any(|o| o.eq_ignore_ascii_case("nograph"));
        let (_, saving) = self.parse_graph_options(opts_str);
        let (svg, k, xbar, lcl, ucl, out_cnt, below_cnt, above_cnt) =
            self.compute_xchart_svg_and_stats(&var_str, &qualifiers, opts_str)?;
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(k as f64));
        self.r_results.insert("xbar".to_string(), Cell::Number(xbar));
        self.r_results.insert("lcl_x".to_string(), Cell::Number(lcl));
        self.r_results.insert("ucl_x".to_string(), Cell::Number(ucl));
        self.r_results.insert("out_x".to_string(), Cell::Number(out_cnt as f64));
        self.r_results.insert("below_x".to_string(), Cell::Number(below_cnt as f64));
        self.r_results.insert("above_x".to_string(), Cell::Number(above_cnt as f64));
        if !nograph {
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }
        if !quiet {
            println!("UCL = {}", Self::fmt_qc_num(ucl, 7));
            println!("CL  = {}", Self::fmt_qc_num(xbar, 7));
            println!("LCL = {}", Self::fmt_qc_num(lcl, 7));
            println!("{}", Self::qc_out_note(out_cnt));
        }
        Ok(())
    }

    pub(super) fn exec_shewhart(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let nograph = split_option_tokens(opts_str).iter().any(|o| o.eq_ignore_ascii_case("nograph"));
        let (_, saving) = self.parse_graph_options(opts_str);
        let (x_svg, kx, xbar, lcl_x, ucl_x, out_x, below_x, above_x) =
            self.compute_xchart_svg_and_stats(&var_str, &qualifiers, opts_str)?;
        let (r_svg, _kr, cl_r, lcl_r, ucl_r, out_r, below_r, above_r) =
            self.compute_rchart_svg_and_stats(&var_str, &qualifiers, opts_str)?;
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(kx as f64));
        self.r_results.insert("xbar".to_string(), Cell::Number(xbar));
        self.r_results.insert("lcl_x".to_string(), Cell::Number(lcl_x));
        self.r_results.insert("ucl_x".to_string(), Cell::Number(ucl_x));
        self.r_results.insert("out_x".to_string(), Cell::Number(out_x as f64));
        self.r_results.insert("below_x".to_string(), Cell::Number(below_x as f64));
        self.r_results.insert("above_x".to_string(), Cell::Number(above_x as f64));
        self.r_results.insert("central_line".to_string(), Cell::Number(cl_r));
        self.r_results.insert("lcl_r".to_string(), Cell::Number(lcl_r));
        self.r_results.insert("ucl_r".to_string(), Cell::Number(ucl_r));
        self.r_results.insert("out_r".to_string(), Cell::Number(out_r as f64));
        self.r_results.insert("below_r".to_string(), Cell::Number(below_r as f64));
        self.r_results.insert("above_r".to_string(), Cell::Number(above_r as f64));
        if !nograph {
            let strip_svg = |s: &str| -> String {
                let body = s.split_once('>').map(|(_, r)| r).unwrap_or(s);
                body.strip_suffix("</svg>\n").or_else(|| body.strip_suffix("</svg>")).unwrap_or(body).to_string()
            };
            let combined = format!(
                "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"720\" height=\"1060\" viewBox=\"0 0 720 1060\">\n<g transform=\"translate(0,0)\">\n{}\n</g>\n<g transform=\"translate(0,530)\">\n{}\n</g>\n</svg>\n",
                strip_svg(&x_svg),
                strip_svg(&r_svg)
            );
            self.maybe_save_svg(&combined, saving)?;
            self.last_graph_svg = Some(combined);
        }
        if !quiet {
            println!("X chart: {}", Self::qc_out_note(out_x));
            println!("R chart: {}", Self::qc_out_note(out_r));
        }
        Ok(())
    }

    pub(super) fn exec_serrbar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() < 3 {
            return Err("serrbar requires mvar, svar, and xvar".to_string());
        }
        let (gopts, saving) = self.parse_graph_options(opts_str);
        let mut scale = 1.0_f64;
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["scale"]) {
                scale = inner.trim().parse::<f64>().unwrap_or(1.0);
            }
        }
        let (xs, ys, lo, hi) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mc = ds.column_index(&names[0])?;
            let sc = ds.column_index(&names[1])?;
            let xc = ds.column_index(&names[2])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut xs, mut ys, mut lo, mut hi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let (Some(m), Some(s), Some(x)) = (
                        ds.rows[r][mc].as_number(),
                        ds.rows[r][sc].as_number(),
                        ds.rows[r][xc].as_number(),
                    ) {
                        xs.push(x);
                        ys.push(m);
                        lo.push(m - scale * s);
                        hi.push(m + scale * s);
                    }
                }
            }
            (xs, ys, lo, hi)
        };
        let series = vec![
            crate::graphics::Series { label: names[0].clone(), kind: crate::graphics::PlotKind::Scatter, xs: xs.clone(), ys },
            crate::graphics::Series { label: "lower".to_string(), kind: crate::graphics::PlotKind::Scatter, xs: xs.clone(), ys: lo },
            crate::graphics::Series { label: "upper".to_string(), kind: crate::graphics::PlotKind::Scatter, xs, ys: hi },
        ];
        let svg = crate::graphics::render_twoway_svg(&series, &names[2], &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(serrbar rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_smooth(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        // Syntax: smooth smoother[,twice] varname [if] [in], generate(newvar)
        let trimmed = rest.trim();
        let (first_tok, after_first) = split_word(trimmed);
        let (smoother, mut twice, after_sm) = if let Some((sm, mod_tok)) = first_tok.split_once(',') {
            (sm.trim(), mod_tok.trim().eq_ignore_ascii_case("twice"), after_first.trim())
        } else {
            (first_tok.trim(), false, after_first.trim())
        };
        let (main, opts_str) = split_comma(after_sm);
        let mut vpart = main.trim();
        if let Some(after_tw) = vpart.strip_prefix("twice") {
            twice = true;
            vpart = after_tw.trim();
        }
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("twice") {
                twice = true;
            }
        }
        let (var_str, qualifiers) = split_qualifiers(vpart)?;
        let vname = var_str.trim();
        let Some(gn) = gen_var else {
            return Err("smooth requires generate(newvar)".to_string());
        };
        let (rows, ys) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut rows, mut ys) = (Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(y) = ds.rows[r][vc].as_number() {
                        rows.push(r);
                        ys.push(y);
                    }
                }
            }
            (rows, ys)
        };
        let running_median = |data: &[f64], w: usize| -> Vec<f64> {
            let n = data.len();
            if n == 0 || w <= 1 {
                return data.to_vec();
            }
            let half = w / 2;
            (0..n)
                .map(|i| {
                    let lo = i.saturating_sub(half);
                    let hi = (i + half + 1).min(n);
                    let mut win: Vec<f64> = data[lo..hi].to_vec();
                    win.sort_by(|a, b| a.total_cmp(b));
                    let m = win.len();
                    if m % 2 == 1 { win[m / 2] } else { 0.5 * (win[m / 2 - 1] + win[m / 2]) }
                })
                .collect()
        };
        let apply_smooth = |mut x: Vec<f64>| -> Vec<f64> {
            let sm_low = smoother.to_ascii_lowercase();
            let seq = if sm_low.is_empty() { "3rs" } else { sm_low.as_str() };
            for ch in seq.chars() {
                match ch {
                    '3' | '4' | '5' | '7' | '9' => {
                        let w = ch.to_digit(10).unwrap() as usize;
                        x = running_median(&x, w);
                    }
                    '2' => {
                        if x.len() >= 2 {
                            let mut out = x.clone();
                            for i in 1..x.len() {
                                out[i] = 0.5 * (x[i - 1] + x[i]);
                            }
                            x = out;
                        }
                    }
                    'h'
                        if x.len() >= 3 => {
                            let mut out = x.clone();
                            for i in 1..x.len() - 1 {
                                out[i] = 0.25 * x[i - 1] + 0.5 * x[i] + 0.25 * x[i + 1];
                            }
                            x = out;
                        }
                    _ => {}
                }
            }
            x
        };
        let mut sm = apply_smooth(ys.clone());
        if twice {
            let resid: Vec<f64> = ys.iter().zip(&sm).map(|(y, s)| y - s).collect();
            let r_sm = apply_smooth(resid);
            sm = sm.iter().zip(&r_sm).map(|(a, b)| a + b).collect();
        }
        let smoother_label = smoother.to_string();
        let ds = self.dataset.as_mut().unwrap();
        let nrows = ds.row_count();
        let mut col = vec![Cell::Missing; nrows];
        for (&r, &v) in rows.iter().zip(&sm) {
            col[r] = Cell::Number(v);
        }
        ds.variables.push(VariableMeta {
            name: gn.clone(),
            storage_type: VariableType::Float,
            format: "%9.0g".to_string(),
            value_label: String::new(),
            label: format!("{smoother_label} {vname}"),
        });
        for (r, c) in col.into_iter().enumerate() {
            ds.rows[r].push(c);
        }
        if !quiet {
            println!("({} observations smoothed)", sm.len());
        }
        Ok(())
    }

    pub(super) fn exec_spikeplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (main, weight_opt) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main)?;
        let names = split_names(&var_str);
        let Some(vname) = names.first() else {
            return Err("spikeplot requires a variable name".to_string());
        };
        let mut round_step: Option<f64> = None;
        let mut root_mode = false;
        let mut frac_mode = false;
        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "root" {
                root_mode = true;
            } else if low == "fraction" || low == "frac" {
                frac_mode = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["round"]) {
                round_step = inner.trim().parse::<f64>().ok().filter(|&v| v > 0.0);
            }
        }
        if root_mode && frac_mode {
            return Err(rc_err(198, "options root and fraction may not be combined"));
        }
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        let (xs, mut ys, x_label) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let x_lbl = if !ds.variables[vc].label.is_empty() {
                ds.variables[vc].label.clone()
            } else {
                ds.variables[vc].name.clone()
            };
            let wc = match &weight_opt {
                Some((_, wv)) => Some(ds.column_index(wv)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut bins: std::collections::BTreeMap<i64, (f64, f64)> = std::collections::BTreeMap::new();
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(raw_x) = ds.rows[r][vc].as_number() {
                        let x = if let Some(step) = round_step {
                            (raw_x / step).round() * step
                        } else {
                            raw_x
                        };
                        let w = wc.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(1.0);
                        let key = (x * 1e6).round() as i64;
                        let entry = bins.entry(key).or_insert((x, 0.0));
                        entry.1 += w;
                    }
                }
            }
            let xs: Vec<f64> = bins.values().map(|p| p.0).collect();
            let ys: Vec<f64> = bins.values().map(|p| p.1).collect();
            (xs, ys, x_lbl)
        };
        if root_mode {
            for y in &mut ys {
                *y = y.max(0.0).sqrt();
            }
            if gopts.ytitle.is_none() {
                gopts.ytitle = Some("Root of frequency".to_string());
            }
        } else if frac_mode {
            let total: f64 = ys.iter().sum();
            if total > 0.0 {
                for y in &mut ys {
                    *y /= total;
                }
            }
            if gopts.ytitle.is_none() {
                gopts.ytitle = Some("Fraction".to_string());
            }
        } else if gopts.ytitle.is_none() {
            gopts.ytitle = Some("Frequency".to_string());
        }
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some(x_label.clone());
        }
        let series = vec![crate::graphics::Series {
            label: vname.clone(),
            kind: crate::graphics::PlotKind::Bar,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, &x_label, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(spikeplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_sunflower(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() < 2 {
            return Err("sunflower requires yvar and xvar".to_string());
        }
        let mut binwid = 0.0_f64;
        let mut petalw = 1usize;
        let mut dark = 13usize;
        let (gopts, saving) = self.parse_graph_options(opts_str);
        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["binwid", "binw", "binwidth"]) {
                binwid = inner.trim().parse::<f64>().unwrap_or(0.0);
            } else if let Some(inner) = parse_paren_option(&opt, &["petalw", "petalweight", "pw"]) {
                petalw = inner.trim().parse::<usize>().unwrap_or(1).max(1);
            } else if let Some(inner) = parse_paren_option(&opt, &["dark"]) {
                dark = inner.trim().parse::<usize>().unwrap_or(13).max(1);
            }
        }
        let (xs, ys) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let yc = ds.column_index(&names[0])?;
            let xc = ds.column_index(&names[1])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut xs, mut ys) = (Vec::new(), Vec::new());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let (Some(x), Some(y)) = (ds.rows[r][xc].as_number(), ds.rows[r][yc].as_number()) {
                        xs.push(x);
                        ys.push(y);
                    }
                }
            }
            (xs, ys)
        };
        if xs.is_empty() {
            return Err("sunflower: no observations".to_string());
        }
        let xmin = xs.iter().cloned().fold(f64::INFINITY, f64::min);
        let xmax = xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let ymin = ys.iter().cloned().fold(f64::INFINITY, f64::min);
        let ymax = ys.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let median_of = |vals: &[f64]| -> f64 {
            let mut s = vals.to_vec();
            s.sort_by(f64::total_cmp);
            let m = s.len() / 2;
            if s.len().is_multiple_of(2) { 0.5 * (s[m - 1] + s[m]) } else { s[m] }
        };
        let xcenter = median_of(&xs);
        let ycenter = median_of(&ys);
        let xrng = (xmax - xmin).max(1e-12);
        let yrng = (ymax - ymin).max(1e-12);
        let dx = if binwid > 0.0 { binwid } else { xrng / 40.0 };
        // Match Stata `sunflower` default binar(r): binheight = binwidth * aspect * 2 / sqrt(3)
        let aspect = (yrng / xrng) * 1.1965;
        let bh = dx * aspect * 2.0 / 3.0_f64.sqrt();
        let dy = 0.75 * bh;
        // Hexagonal Voronoi binning anchored at (xcenter, ycenter)
        let mut counts: std::collections::BTreeMap<(i64, i64), usize> = std::collections::BTreeMap::new();
        for (&x, &y) in xs.iter().zip(&ys) {
            let row_c = ((y - ycenter) / dy).round() as i64;
            let mut best = (row_c, 0i64);
            let mut best_d = f64::INFINITY;
            for rr in (row_c - 1)..=(row_c + 1) {
                let cy = ycenter + (rr as f64) * dy;
                let shift = if rr % 2 != 0 { 0.5 * dx } else { 0.0 };
                let cc = ((x - xcenter - shift) / dx).round() as i64;
                let cx = xcenter + shift + (cc as f64) * dx;
                let ddx = (x - cx) / dx;
                let ddy = (y - cy) / (0.5 * bh);
                let dist = ddx * ddx + ddy * ddy;
                if dist < best_d {
                    best_d = dist;
                    best = (rr, cc);
                }
            }
            *counts.entry(best).or_insert(0) += 1;
        }
        let _ = (xcenter, ycenter, aspect);
        let max_obs = counts.values().copied().max().unwrap_or(0);
        let mut by_type_petals: std::collections::BTreeMap<(u8, usize), (usize, usize, usize)> = std::collections::BTreeMap::new();
        for &c in counts.values() {
            if c < 3 {
                continue;
            }
            if c < dark {
                let p = c;
                let e = by_type_petals.entry((0, p)).or_insert((0, 0, 0));
                e.0 += 1;
                e.1 += p;
                e.2 += c;
            } else {
                let p = ((c as f64) / (petalw as f64)).round() as usize;
                let e = by_type_petals.entry((1, p)).or_insert((0, 0, 0));
                e.0 += 1;
                e.1 += p * petalw;
                e.2 += c;
            }
        }
        let series = vec![crate::graphics::Series {
            label: names[0].clone(),
            kind: crate::graphics::PlotKind::Scatter,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, &names[1], &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("Bin width          = {}", coef_table::fmt_g(dx, 9));
            println!("Bin height         = {}", coef_table::fmt_g(bh, 9));
            println!("Bin aspect ratio   = {}", coef_table::fmt_g(aspect, 9));
            println!("Max obs in a bin   = {max_obs}");
            println!("Light              = 3");
            println!("Dark               = {dark}");
            println!("X-center           = {}", coef_table::fmt_g(xcenter, 9));
            println!("Y-center           = {}", coef_table::fmt_g(ycenter, 9));
            println!("Petal weight       = {petalw}");
            println!();
            println!("  Flower   Petal  No. of    No. of   No. of   No. of");
            println!("    type  weight  petals   flowers  est. obs  actual obs");
            println!("{}", "-".repeat(56));
            for (&(tp, petals), &(flowers, est_obs, act_obs)) in &by_type_petals {
                let (tname, pw) = if tp == 0 { ("light", 1) } else { ("dark", petalw) };
                println!("{tname:>8}  {pw:>6}  {petals:>6}  {flowers:>8}  {est_obs:>8}  {act_obs:>10}");
            }
        }
        Ok(())
    }

    pub(super) fn exec_marginsplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        const MP_PALETTE: [&str; 6] = [
            "#1a476f", // Stata navy
            "#90353b", // Stata maroon
            "#55752f", // Stata forest green
            "#e37e00", // Stata dark orange
            "#6e8e84", // Stata teal
            "#c10534", // Stata cranberry
        ];

        fn mp_xml_escape(s: &str) -> String {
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

        fn mp_nice_ticks(min_v: f64, max_v: f64, target_ticks: usize) -> (f64, f64, Vec<f64>) {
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

        fn mp_fmt_tick(v: f64) -> String {
            if v.abs() >= 1e6 || (v != 0.0 && v.abs() < 1e-3) {
                format!("{v:.2e}")
            } else if (v - v.round()).abs() < 1e-9 {
                format!("{}", v.round() as i64)
            } else {
                let s = format!("{v:.4}");
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            }
        }

        fn mp_strip_fv_prefix(raw: &str) -> &str {
            let t = raw.trim();
            if let Some((_, rhs)) = t.split_once('.') {
                rhs.trim()
            } else {
                t
            }
        }

        fn mp_parse_angle(opts_str: &str, allowed: &[&str]) -> Option<f64> {
            for opt in split_option_tokens(opts_str) {
                if let Some(inner) = parse_paren_option(&opt, allowed) {
                    let (_, sub) = split_comma(&inner);
                    for sopt in split_option_tokens(sub) {
                        if let Some(ang_s) = parse_paren_option(&sopt, &["angle", "ang"]) {
                            let low = ang_s.trim().to_ascii_lowercase();
                            return match low.as_str() {
                                "horizontal" | "horiz" | "0" => Some(0.0),
                                "vertical" | "vert" | "90" => Some(90.0),
                                "forty_five" | "45" => Some(45.0),
                                "rvertical" => Some(-90.0),
                                _ => ang_s.trim().parse::<f64>().ok().filter(|v| v.is_finite()),
                            };
                        }
                    }
                }
            }
            None
        }

        fn mp_parse_legend_overrides(opts_str: &str) -> Vec<(usize, String)> {
            let mut out = Vec::new();
            for opt in split_option_tokens(opts_str) {
                if let Some(leg_inner) = parse_paren_option(&opt, &["legend", "leg"]) {
                    for lopt in split_option_tokens(&leg_inner) {
                        if let Some(lbl_inner) = parse_paren_option(&lopt, &["lastlabel", "lastlab", "label", "lab"]) {
                            let (idx_tok, text_rest) = split_word(lbl_inner.trim());
                            if let Ok(idx) = idx_tok.parse::<usize>() {
                                let text = strip_quotes(text_rest.trim()).to_string();
                                if idx >= 1 && !text.is_empty() {
                                    out.push((idx, text));
                                }
                            }
                        }
                    }
                }
            }
            out
        }

        fn mp_parse_series_style(inner: &str) -> crate::graphics::SeriesStyle {
            let mut st = crate::graphics::SeriesStyle::default();
            for tok in split_option_tokens(inner) {
                if let Some(v) = parse_paren_option(&tok, &["lcolor", "lc", "color", "col"]) {
                    if let Some(c) = crate::graphics::parse_stata_color(&v) {
                        st.color = Some(c);
                    }
                } else if let Some(v) = parse_paren_option(&tok, &["lpattern", "lp"]) {
                    if let Some(da) = crate::graphics::parse_stata_lpattern(&v) {
                        st.dasharray = da;
                    }
                } else if let Some(v) = parse_paren_option(&tok, &["lwidth", "lw"]) {
                    if let Some(w) = crate::graphics::parse_stata_lwidth(&v) {
                        st.stroke_width = Some(w);
                    }
                }
            }
            st
        }

        fn mp_match_dim(req: &str, dim_names: &[String], used: &[usize]) -> Option<usize> {
            let rl = req.trim().to_ascii_lowercase();
            let rl_bare = mp_strip_fv_prefix(&rl);
            // Exact match
            for (i, dn) in dim_names.iter().enumerate() {
                if !used.contains(&i) && dn.eq_ignore_ascii_case(rl_bare) {
                    return Some(i);
                }
            }
            // Prefix match
            let cands: Vec<usize> = dim_names
                .iter()
                .enumerate()
                .filter(|(i, dn)| !used.contains(i) && dn.to_ascii_lowercase().starts_with(rl_bare))
                .map(|(i, _)| i)
                .collect();
            if cands.len() == 1 {
                return Some(cands[0]);
            }
            None
        }

        #[derive(Clone)]
        struct MpPoint {
            dims: Vec<String>,
            y: f64,
            ll: f64,
            ul: f64,
            has_ci: bool,
        }

        #[derive(Clone)]
        struct MpAddPlot {
            kind: String, // "scatter", "line", "connected"
            xs: Vec<f64>,
            ys: Vec<f64>,
            color: Option<String>,
        }

        let (_, opts_str) = split_comma(rest);
        let (gopts, saving) = self.parse_graph_options(opts_str);

        // Parse marginsplot-specific options
        let mut noci = false;
        let mut horizontal = false;
        let mut unique_pw = false;
        let mut yscale_reverse = false;
        let mut allxlabels = false;
        let mut recast = "connected".to_string();
        let mut recastci = "rcap".to_string();
        let mut xdim_req: Vec<String> = Vec::new();
        let mut plotdim_req: Vec<String> = Vec::new();
        let mut bydim_req: Vec<String> = Vec::new();
        let mut separator = ", ".to_string();
        let mut addplot_raw: Option<String> = None;
        let mut level_override: Option<f64> = None;
        let mut global_plot_style = crate::graphics::SeriesStyle::default();
        let mut per_plot_styles: std::collections::BTreeMap<usize, crate::graphics::SeriesStyle> =
            std::collections::BTreeMap::new();

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "noci" {
                noci = true;
            } else if low == "horizontal" || low == "horiz" {
                horizontal = true;
            } else if low == "unique" {
                unique_pw = true;
            } else if low == "allxlabels" || low == "allxlab" {
                allxlabels = true;
            } else if low == "noseparator" || low == "nosep" {
                separator.clear();
            } else if let Some(inner) = parse_paren_option(&opt, &["separator", "sep"]) {
                separator = strip_quotes(&inner).to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["recast"]) {
                let r = inner.trim().to_ascii_lowercase();
                recast = match r.as_str() {
                    "line" | "l" => "line".to_string(),
                    "scatter" | "sc" => "scatter".to_string(),
                    "connected" | "conn" => "connected".to_string(),
                    "bar" => "bar".to_string(),
                    other => other.to_string(),
                };
            } else if let Some(inner) = parse_paren_option(&opt, &["recastci"]) {
                let r = inner.trim().to_ascii_lowercase();
                recastci = match r.as_str() {
                    "rarea" => "rarea".to_string(),
                    "rspike" => "rspike".to_string(),
                    "rcap" | "rcapsym" => "rcap".to_string(),
                    "rline" => "rline".to_string(),
                    other => other.to_string(),
                };
            } else if let Some(inner) = parse_paren_option(&opt, &["xdimension", "xdim"]) {
                let (vars_part, _) = split_comma(&inner);
                xdim_req.extend(split_names(vars_part));
            } else if let Some(inner) = parse_paren_option(&opt, &["plotdimension", "plotdim", "plot"]) {
                let (vars_part, _) = split_comma(&inner);
                plotdim_req.extend(split_names(vars_part));
            } else if let Some(inner) = parse_paren_option(&opt, &["bydimension", "bydim", "by"]) {
                let (vars_part, _) = split_comma(&inner);
                bydim_req.extend(split_names(vars_part));
            } else if let Some(inner) = parse_paren_option(&opt, &["yscale", "ysc"]) {
                if inner.to_ascii_lowercase().contains("reverse") || inner.to_ascii_lowercase().contains("rev") {
                    yscale_reverse = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["addplot"]) {
                addplot_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    if lv > 0.0 && lv < 100.0 {
                        level_override = Some(lv);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["plotopts"]) {
                global_plot_style = mp_parse_series_style(&inner);
            } else if let Some(open) = opt.find('(') {
                if opt.ends_with(')') {
                    let name = opt[..open].trim().to_ascii_lowercase();
                    if let Some(rest_n) = name.strip_prefix("plot") {
                        if let Some(num_s) = rest_n.strip_suffix("opts") {
                            if let Ok(idx) = num_s.parse::<usize>() {
                                let inner = &opt[open + 1..opt.len() - 1];
                                if idx >= 1 {
                                    per_plot_styles.insert(idx - 1, mp_parse_series_style(inner));
                                }
                            }
                        }
                    }
                }
            }
        }

        let x_angle = mp_parse_angle(opts_str, &["xlabel", "xlab", "xla"]);
        let legend_overrides = mp_parse_legend_overrides(opts_str);

        // Extract margins estimates, SEs, CIs, and labels
        let is_margins_r = matches!(self.r_results.get("cmd"), Some(Cell::String(s)) if s == "margins")
            || matches!(self.r_results.get("cmd2"), Some(Cell::String(s)) if s == "margins");
        let e_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let is_after_proportion = !is_margins_r && e_cmd.eq_ignore_ascii_case("proportion");

        let (raw_labels, estimates, ses, lls, uls): MarginBounds =
            if let Some(b) = self.r_matrices.get("b") {
                let m = b.cols;
                let lbls: Vec<String> = if b.col_names.len() == m {
                    b.col_names.clone()
                } else {
                    (1..=m).map(|i| i.to_string()).collect()
                };
                let ests = b.data.clone();
                let mut ses_v = vec![f64::NAN; m];
                let mut lls_v = ests.clone();
                let mut uls_v = ests.clone();
                let level = level_override
                    .or_else(|| self.r_results.get("level").and_then(Cell::as_number))
                    .unwrap_or(self.level);
                let zcrit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
                if let Some(tbl) = self.r_matrices.get("table") {
                    if tbl.rows >= 6 && tbl.cols == m {
                        for i in 0..m {
                            let se = tbl.data[tbl.cols + i];
                            let ll = tbl.data[4 * tbl.cols + i];
                            let ul = tbl.data[5 * tbl.cols + i];
                            ses_v[i] = se;
                            if level_override.is_some() && se.is_finite() {
                                lls_v[i] = ests[i] - zcrit * se;
                                uls_v[i] = ests[i] + zcrit * se;
                            } else if ll.is_finite() && ul.is_finite() {
                                lls_v[i] = ll;
                                uls_v[i] = ul;
                            } else if se.is_finite() {
                                lls_v[i] = ests[i] - zcrit * se;
                                uls_v[i] = ests[i] + zcrit * se;
                            }
                        }
                    }
                } else if let Some(vm) = self.r_matrices.get("V") {
                    if vm.rows == m && vm.cols == m {
                        for i in 0..m {
                            let se = vm.data[i * m + i].max(0.0).sqrt();
                            ses_v[i] = se;
                            if se.is_finite() {
                                lls_v[i] = ests[i] - zcrit * se;
                                uls_v[i] = ests[i] + zcrit * se;
                            }
                        }
                    }
                }
                (lbls, ests, ses_v, lls_v, uls_v)
            } else if let Some(b) = self.e_matrices.get("b") {
                let m = b.cols;
                let lbls: Vec<String> = if b.col_names.len() == m {
                    b.col_names.clone()
                } else {
                    (1..=m).map(|i| i.to_string()).collect()
                };
                let ests = b.data.clone();
                let mut ses_v = vec![f64::NAN; m];
                let mut lls_v = ests.clone();
                let mut uls_v = ests.clone();
                let level = level_override.unwrap_or(self.level);
                let zcrit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
                if let Some(vm) = self.e_matrices.get("V") {
                    if vm.rows == m && vm.cols == m {
                        for i in 0..m {
                            let se = vm.data[i * m + i].max(0.0).sqrt();
                            ses_v[i] = se;
                            if se.is_finite() {
                                lls_v[i] = ests[i] - zcrit * se;
                                uls_v[i] = ests[i] + zcrit * se;
                            }
                        }
                    }
                }
                (lbls, ests, ses_v, lls_v, uls_v)
            } else if let Some(ref fit) = self.last_regression {
                let m = fit.coefs.len();
                let lbls = if fit.term_names.len() == m {
                    fit.term_names.clone()
                } else {
                    (1..=m).map(|i| i.to_string()).collect()
                };
                let level = level_override.unwrap_or(self.level);
                let zcrit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
                let lls_v: Vec<f64> = fit.coefs.iter().zip(&fit.ses).map(|(b, s)| b - zcrit * s).collect();
                let uls_v: Vec<f64> = fit.coefs.iter().zip(&fit.ses).map(|(b, s)| b + zcrit * s).collect();
                (lbls, fit.coefs.clone(), fit.ses.clone(), lls_v, uls_v)
            } else {
                return Err(crate::errors::rc_err(301, "previous command was not margins"));
            };

        if estimates.is_empty() {
            return Err(crate::errors::rc_err(301, "no margins results to plot"));
        }

        // Metadata from r() / e()
        let r_title = self.r_results.get("title").and_then(|c| match c {
            Cell::String(s) if !s.trim().is_empty() => Some(s.trim().to_string()),
            _ => None,
        });
        let r_margins_raw = self
            .r_results
            .get("margins")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.trim().to_string()),
                _ => None,
            })
            .unwrap_or_default();
        let r_margin_vars = self
            .r_results
            .get("margin_vars")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.trim().to_string()),
                _ => None,
            })
            .unwrap_or_default();
        let r_over = self
            .r_results
            .get("over")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.trim().to_string()),
                _ => None,
            })
            .unwrap_or_default();
        let over_vars: Vec<String> = split_names(&r_over);
        let est_cmd = self
            .r_results
            .get("est_cmd")
            .or_else(|| self.e_results.get("est_cmd"))
            .or_else(|| self.e_results.get("cmd"))
            .and_then(|c| match c {
                Cell::String(s) if !s.is_empty() && s != "margins" => Some(s.to_ascii_lowercase()),
                _ => None,
            })
            .unwrap_or_else(|| {
                if let Some(ref fit) = self.last_regression {
                    match fit.kind {
                        ModelKind::Logit => "logit",
                        ModelKind::Probit => "probit",
                        ModelKind::Cloglog => "cloglog",
                        ModelKind::Poisson => "poisson",
                        ModelKind::Nbreg => "nbreg",
                        _ => "regress",
                    }
                    .to_string()
                } else {
                    "regress".to_string()
                }
            });
        let depvar = self
            .e_results
            .get("depvar")
            .and_then(|c| match c {
                Cell::String(s) if !s.is_empty() => Some(s.clone()),
                _ => None,
            })
            .or_else(|| self.last_regression.as_ref().map(|r| r.depvar_name.clone()))
            .unwrap_or_default();
        let is_dydx = self.r_results.contains_key("derivatives")
            || r_title
                .as_deref()
                .is_some_and(|t| t.to_ascii_lowercase().contains("marginal effect"));
        let is_pwcompare = matches!(
            self.r_results.get("cmd"),
            Some(Cell::String(s)) if s.eq_ignore_ascii_case("pwcompare")
        );
        let is_contrast = is_pwcompare
            || matches!(self.r_results.get("cmd"), Some(Cell::String(s)) if s == "contrast")
            || r_title
                .as_deref()
                .is_some_and(|t| t.to_ascii_lowercase().starts_with("contrast"))
            || r_margins_raw.to_ascii_lowercase().contains("r.")
            || raw_labels.iter().any(|l| l.contains(" vs "));

        // Varying at() columns from r(at)
        let mut varying_at_cols: Vec<(String, Vec<f64>)> = Vec::new();
        if let Some(at_m) = self.r_matrices.get("at") {
            for ci in 0..at_m.cols {
                let mut uniq: Vec<f64> = Vec::new();
                let mut all_vals: Vec<f64> = Vec::with_capacity(at_m.rows);
                for ri in 0..at_m.rows {
                    let v = at_m.data[ri * at_m.cols + ci];
                    all_vals.push(v);
                    if v.is_finite() && !uniq.iter().any(|&u| (u - v).abs() < 1e-12) {
                        uniq.push(v);
                    }
                }
                if uniq.len() > 1 {
                    let cn = at_m
                        .col_names
                        .get(ci)
                        .cloned()
                        .unwrap_or_else(|| format!("at{ci}"));
                    varying_at_cols.push((cn, all_vals));
                }
            }
        }
        let varying_at_names: Vec<String> = varying_at_cols.iter().map(|(n, _)| n.clone()).collect();

        // Parse main variable names from r(margins) / r(margin_vars)
        let mut parsed_main_vars: Vec<String> = Vec::new();
        let mut contrast_lhs_var: Option<String> = None;
        let mut at_rhs_vars: Vec<String> = Vec::new();
        if let Some((lhs, rhs)) = r_margins_raw.split_once('@') {
            let lv = mp_strip_fv_prefix(lhs).to_string();
            if !lv.is_empty() {
                contrast_lhs_var = Some(lv.clone());
                parsed_main_vars.push(lv);
            }
            for part in rhs.split('#') {
                let rv = mp_strip_fv_prefix(part).to_string();
                if !rv.is_empty() {
                    at_rhs_vars.push(rv.clone());
                    parsed_main_vars.push(rv);
                }
            }
        } else {
            let src = if !r_margin_vars.is_empty() {
                r_margin_vars.as_str()
            } else {
                r_margins_raw.as_str()
            };
            for tok in split_names(src) {
                for part in tok.split(['#', '@']) {
                    let v = mp_strip_fv_prefix(part).to_string();
                    if !v.is_empty() && !parsed_main_vars.iter().any(|x| x.eq_ignore_ascii_case(&v)) {
                        parsed_main_vars.push(v);
                    }
                }
            }
        }

        // Compose unique identifying variable list for results-window message
        let mut id_vars: Vec<String> = Vec::new();
        if is_pwcompare && estimates.len() >= 2 && self.r_matrices.contains_key("V") {
            id_vars.push("_pw1".to_string());
            id_vars.push("_pw0".to_string());
        } else {
            for av in &varying_at_names {
                if !id_vars.iter().any(|x| x.eq_ignore_ascii_case(av)) {
                    id_vars.push(av.clone());
                }
            }
            for mv in split_names(&r_margin_vars) {
                if !id_vars.iter().any(|x| x.eq_ignore_ascii_case(&mv)) {
                    id_vars.push(mv);
                }
            }
            if id_vars.is_empty() && self.r_matrices.contains_key("at") {
                id_vars.push("_at".to_string());
            }
            if id_vars.is_empty() && is_after_proportion {
                if let Some(Cell::String(vl)) = self.e_results.get("varlist") {
                    id_vars.extend(split_names(vl));
                }
                if let Some(Cell::String(ov)) = self.e_results.get("over") {
                    for v in split_names(ov) {
                        if !id_vars.iter().any(|x| x.eq_ignore_ascii_case(&v)) {
                            id_vars.push(v);
                        }
                    }
                }
            }
        }

        // Emit results-window identifying-variables message
        if !quiet && !id_vars.is_empty() {
            if is_after_proportion {
                println!("Variables that uniquely identify proportions: {}", id_vars.join(" "));
            } else {
                println!("Variables that uniquely identify margins: {}", id_vars.join(" "));
            }
        }

        // Build structured MpPoint rows & dimension names
        let m_len = estimates.len();
        let all_have_at = raw_labels.iter().all(|l| l.contains('@'));
        let any_has_hash = raw_labels.iter().any(|l| l.contains('#'));
        let all_dot_at = raw_labels.iter().all(|l| l.ends_with("._at"));

        let mut dim_names: Vec<String> = Vec::new();
        let mut points: Vec<MpPoint> = Vec::with_capacity(m_len);

        if is_pwcompare && m_len >= 2 && self.r_matrices.contains_key("V") {
            let vm = self.r_matrices.get("V").unwrap();
            if vm.rows == m_len && vm.cols == m_len {
                let mut codes: Vec<String> = (1..=m_len).map(|i| i.to_string()).collect();
                if let Some(b_vs) = self.r_matrices.get("b_vs") {
                    let mut p = 0usize;
                    for i in 0..m_len {
                        for j in (i + 1)..m_len {
                            if let Some(cn) = b_vs.col_names.get(p) {
                                let core = cn.split('.').next().unwrap_or(cn.as_str());
                                if let Some((jc, ic)) = core.split_once("vs") {
                                    if !ic.is_empty() && !jc.is_empty() {
                                        codes[i] = ic.to_string();
                                        codes[j] = jc.to_string();
                                    }
                                }
                            }
                            p += 1;
                        }
                    }
                }
                let level = level_override
                    .or_else(|| self.r_results.get("level").and_then(Cell::as_number))
                    .unwrap_or(self.level);
                let is_bonf = matches!(
                    self.r_results.get("mcmethod_vs"),
                    Some(Cell::String(s)) if s.eq_ignore_ascii_case("bonferroni")
                );
                let n_pairs = m_len * (m_len - 1) / 2;
                let adj_alpha = if is_bonf && n_pairs > 0 {
                    (1.0 - level / 100.0) / n_pairs as f64
                } else {
                    1.0 - level / 100.0
                };
                let df_r = self.r_matrices.get("table").and_then(|tbl| {
                    if tbl.rows >= 7 && tbl.cols >= 1 {
                        let d = tbl.data[6 * tbl.cols];
                        if d.is_finite() && d > 0.0 {
                            Some(d)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                });
                let crit = if let Some(d) = df_r {
                    crate::regression::t_inv_two_sided(adj_alpha, d)
                } else {
                    crate::regression::normal_inv_cdf(1.0 - adj_alpha / 2.0)
                };
                if unique_pw {
                    dim_names.push("_pw".to_string());
                    for i in 0..m_len {
                        for j in (i + 1)..m_len {
                            let diff = estimates[j] - estimates[i];
                            let v = (vm.data[i * m_len + i] + vm.data[j * m_len + j]
                                - 2.0 * vm.data[i * m_len + j])
                            .max(0.0);
                            let se = v.sqrt();
                            let ll = diff - crit * se;
                            let ul = diff + crit * se;
                            let has_ci = !noci && se.is_finite() && se > 0.0;
                            points.push(MpPoint {
                                dims: vec![format!("{} vs {}", codes[j], codes[i])],
                                y: diff,
                                ll,
                                ul,
                                has_ci,
                            });
                        }
                    }
                } else {
                    dim_names.push("_pw0".to_string());
                    dim_names.push("_pw1".to_string());
                    for j in 0..m_len {
                        for i in 0..m_len {
                            if j == i {
                                continue;
                            }
                            let diff = estimates[j] - estimates[i];
                            let v = (vm.data[i * m_len + i] + vm.data[j * m_len + j]
                                - 2.0 * vm.data[i * m_len + j])
                            .max(0.0);
                            let se = v.sqrt();
                            let ll = diff - crit * se;
                            let ul = diff + crit * se;
                            let has_ci = !noci && se.is_finite() && se > 0.0;
                            points.push(MpPoint {
                                dims: vec![codes[i].clone(), codes[j].clone()],
                                y: diff,
                                ll,
                                ul,
                                has_ci,
                            });
                        }
                    }
                }
            }
        }

        if !points.is_empty() {
            // already populated from pwcompare
        } else if all_have_at {
            // e.g. "(Female vs Male)@20–29" or "(Diabetic vs Not diabetic)@20–29#Male"
            let first_rhs_len = raw_labels[0]
                .split_once('@')
                .map(|(_, r)| r.split('#').count())
                .unwrap_or(1);
            dim_names.push(contrast_lhs_var.clone().unwrap_or_else(|| "_contrast".to_string()));
            for j in 0..first_rhs_len {
                let name = at_rhs_vars
                    .get(j)
                    .cloned()
                    .or_else(|| parsed_main_vars.get(j + 1).cloned())
                    .unwrap_or_else(|| format!("_d{}", j + 1));
                dim_names.push(name);
            }
            for i in 0..m_len {
                let mut dims = Vec::with_capacity(dim_names.len());
                if let Some((lhs, rhs)) = raw_labels[i].split_once('@') {
                    dims.push(lhs.trim().to_string());
                    for p in rhs.split('#') {
                        dims.push(p.trim().to_string());
                    }
                } else {
                    dims.push(raw_labels[i].clone());
                }
                while dims.len() < dim_names.len() {
                    dims.push(String::new());
                }
                let has_ci = !noci
                    && lls[i].is_finite()
                    && uls[i].is_finite()
                    && (ses[i].is_finite() && ses[i] > 0.0 || (uls[i] - lls[i]).abs() > 1e-15);
                points.push(MpPoint {
                    dims,
                    y: estimates[i],
                    ll: lls[i],
                    ul: uls[i],
                    has_ci,
                });
            }
        } else if !raw_labels.is_empty()
            && raw_labels.iter().all(|l| l.starts_with('(') && l.contains(") "))
            && !any_has_hash
        {
            // e.g. "(2 vs 1) Male", "(2 vs 1) Female", ... from `contrast(atcontrast(...) marginswithin)`
            dim_names.push("_at".to_string());
            dim_names.push(
                parsed_main_vars
                    .first()
                    .cloned()
                    .or_else(|| over_vars.first().cloned())
                    .unwrap_or_else(|| "_d2".to_string()),
            );
            for i in 0..m_len {
                let (lhs, rhs) = raw_labels[i].split_once(") ").unwrap();
                let dims = vec![format!("{lhs})"), rhs.trim().to_string()];
                let has_ci = !noci
                    && lls[i].is_finite()
                    && uls[i].is_finite()
                    && (ses[i].is_finite() && ses[i] > 0.0 || (uls[i] - lls[i]).abs() > 1e-15);
                points.push(MpPoint {
                    dims,
                    y: estimates[i],
                    ll: lls[i],
                    ul: uls[i],
                    has_ci,
                });
            }
        } else if any_has_hash {
            let split_rows: Vec<Vec<String>> = raw_labels
                .iter()
                .map(|l| l.split('#').map(|p| p.trim().to_string()).collect())
                .collect();
            let n_dims = split_rows.iter().map(|r| r.len()).max().unwrap_or(1);
            let mut used_mv: Vec<String> = Vec::new();
            let mut kv_cols: Vec<Option<String>> = vec![None; n_dims];
            for (d, slot) in kv_cols.iter_mut().enumerate().take(n_dims) {
                let mut var_opt: Option<String> = None;
                let mut all_kv = true;
                for r in &split_rows {
                    if let Some(tok) = r.get(d) {
                        if let Some((k, _)) = tok.split_once('=') {
                            let kt = k.trim();
                            if !kt.is_empty() && !kt.contains(' ') {
                                match &var_opt {
                                    None => var_opt = Some(kt.to_string()),
                                    Some(prev) if prev.eq_ignore_ascii_case(kt) => {}
                                    _ => {
                                        all_kv = false;
                                        break;
                                    }
                                }
                            } else {
                                all_kv = false;
                                break;
                            }
                        } else {
                            all_kv = false;
                            break;
                        }
                    } else {
                        all_kv = false;
                        break;
                    }
                }
                if all_kv {
                    if let Some(vname) = var_opt {
                        used_mv.push(vname.clone());
                        *slot = Some(vname);
                    }
                }
            }
            // Check if column 0 is a flattened linear index `1..=(n_main * n_at)`
            // combining a single main factor variable with a single varying `at()` column
            // alongside `over()` variables (e.g. `margins agegrp, over(sex) at(bmi=(...))`).
            let unpacked_at_main: Option<(String, Vec<String>, String, Vec<f64>)> =
                if n_dims >= 2
                    && parsed_main_vars.len() == 1
                    && varying_at_cols.len() == 1
                    && kv_cols[0].is_none()
                {
                    let (ref av_name, ref av_vals) = varying_at_cols[0];
                    let n_at = av_vals.len();
                    let col0_idx: Option<Vec<usize>> = split_rows
                        .iter()
                        .map(|r| r.first().and_then(|s| s.parse::<usize>().ok()))
                        .collect();
                    if n_at > 1 {
                        if let Some(idxs) = col0_idx {
                            let max_idx = idxs.iter().copied().max().unwrap_or(0);
                            if max_idx >= 2 * n_at && max_idx % n_at == 0 {
                                let n_main = max_idx / n_at;
                                let mv_name = &parsed_main_vars[0];
                                let ds_levels: Vec<String> = if let Some(ds) = self.dataset.as_ref() {
                                    if let Ok(col) = ds.column_index(mv_name) {
                                        let mut nums: Vec<f64> = Vec::new();
                                        for r in 0..ds.row_count() {
                                            if let Some(v) = ds.rows[r][col].as_number() {
                                                if v.is_finite()
                                                    && !nums.iter().any(|&u| (u - v).abs() < 1e-12)
                                                {
                                                    nums.push(v);
                                                }
                                            }
                                        }
                                        nums.sort_by(|a, b| a.total_cmp(b));
                                        nums.into_iter()
                                            .map(|v| {
                                                let code = mp_fmt_tick(v);
                                                coef_table::lookup_value_label(
                                                    Some(ds),
                                                    mv_name,
                                                    &code,
                                                )
                                                .unwrap_or(code)
                                            })
                                            .collect()
                                    } else {
                                        Vec::new()
                                    }
                                } else {
                                    Vec::new()
                                };
                                if ds_levels.len() == n_main {
                                    Some((
                                        mv_name.clone(),
                                        ds_levels,
                                        av_name.clone(),
                                        av_vals.clone(),
                                    ))
                                } else {
                                    None
                                }
                            } else {
                                None
                            }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                };
            if let Some((mv_name, mv_levels, av_name, av_vals)) = unpacked_at_main {
                let n_at = av_vals.len();
                dim_names.push(mv_name);
                dim_names.push(av_name);
                for (d, kv) in kv_cols.iter().enumerate().skip(1).take(n_dims.saturating_sub(1)) {
                    if let Some(ref kv) = kv {
                        dim_names.push(kv.clone());
                    } else if let Some(ov) = over_vars.get(d - 1).cloned() {
                        dim_names.push(ov);
                    } else {
                        dim_names.push(format!("_d{}", d + 1));
                    }
                }
                for i in 0..m_len {
                    let mut dims = Vec::with_capacity(n_dims + 1);
                    let lin = split_rows[i]
                        .first()
                        .and_then(|s| s.parse::<usize>().ok())
                        .unwrap_or(1)
                        .saturating_sub(1);
                    let mi = (lin / n_at).min(mv_levels.len() - 1);
                    let ai = lin % n_at;
                    dims.push(mv_levels[mi].clone());
                    dims.push(mp_fmt_tick(av_vals[ai]));
                    for d in 1..n_dims {
                        let raw_tok = split_rows[i].get(d).cloned().unwrap_or_default();
                        let val = if kv_cols[d].is_some() {
                            raw_tok
                                .split_once('=')
                                .map(|(_, v)| v.trim().to_string())
                                .unwrap_or(raw_tok)
                        } else {
                            let vname = &dim_names[d + 1];
                            coef_table::lookup_value_label(self.dataset.as_ref(), vname, &raw_tok)
                                .unwrap_or(raw_tok)
                        };
                        dims.push(val);
                    }
                    let has_ci = !noci
                        && lls[i].is_finite()
                        && uls[i].is_finite()
                        && (ses[i].is_finite() && ses[i] > 0.0 || (uls[i] - lls[i]).abs() > 1e-15);
                    points.push(MpPoint {
                        dims,
                        y: estimates[i],
                        ll: lls[i],
                        ul: uls[i],
                        has_ci,
                    });
                }
            } else {
                for (d, kv) in kv_cols.iter().enumerate().take(n_dims) {
                    if let Some(ref kv) = kv {
                        dim_names.push(kv.clone());
                    } else {
                        // Check if looks like `_at` index (1, 2, ... when there is a main var and k_at > 1)
                        let all_small_int = split_rows.iter().all(|r| {
                            r.get(d)
                                .and_then(|s| s.parse::<usize>().ok())
                                .is_some()
                        });
                        let has_non_at_mv = parsed_main_vars
                            .iter()
                            .any(|mv| !used_mv.iter().any(|u| u.eq_ignore_ascii_case(mv)));
                        if d == 0
                            && all_small_int
                            && n_dims > 1
                            && has_non_at_mv
                            && self.r_results.get("k_at").and_then(Cell::as_number).unwrap_or(0.0) > 1.0
                        {
                            dim_names.push("_at".to_string());
                        } else if let Some(next_mv) = parsed_main_vars
                            .iter()
                            .find(|mv| !used_mv.iter().any(|u| u.eq_ignore_ascii_case(mv)))
                            .cloned()
                        {
                            used_mv.push(next_mv.clone());
                            dim_names.push(next_mv);
                        } else if let Some(next_ov) = over_vars
                            .iter()
                            .find(|ov| !used_mv.iter().any(|u| u.eq_ignore_ascii_case(ov)))
                            .cloned()
                        {
                            used_mv.push(next_ov.clone());
                            dim_names.push(next_ov);
                        } else {
                            dim_names.push(format!("_d{}", d + 1));
                        }
                    }
                }
                for i in 0..m_len {
                    let mut dims = Vec::with_capacity(n_dims);
                    for d in 0..n_dims {
                        let raw_tok = split_rows[i].get(d).cloned().unwrap_or_default();
                        let val = if kv_cols[d].is_some() {
                            raw_tok
                                .split_once('=')
                                .map(|(_, v)| v.trim().to_string())
                                .unwrap_or(raw_tok)
                        } else {
                            // Look up atlegend# for _at dimension or value label for numeric factor codes
                            let vname = &dim_names[d];
                            if vname == "_at" {
                                self.r_results
                                    .get(&format!("atlegend{raw_tok}"))
                                    .and_then(|c| match c {
                                        Cell::String(s) if !s.is_empty() => Some(s.clone()),
                                        _ => None,
                                    })
                                    .unwrap_or(raw_tok)
                            } else {
                                coef_table::lookup_value_label(self.dataset.as_ref(), vname, &raw_tok)
                                    .unwrap_or(raw_tok)
                            }
                        };
                        dims.push(val);
                    }
                    let has_ci = !noci
                        && lls[i].is_finite()
                        && uls[i].is_finite()
                        && (ses[i].is_finite() && ses[i] > 0.0 || (uls[i] - lls[i]).abs() > 1e-15);
                    points.push(MpPoint {
                        dims,
                        y: estimates[i],
                        ll: lls[i],
                        ul: uls[i],
                        has_ci,
                    });
                }
            }
        } else if all_dot_at && varying_at_cols.len() == 1 && varying_at_cols[0].1.len() == m_len {
            let (ref av_name, ref av_vals) = varying_at_cols[0];
            dim_names.push(av_name.clone());
            for i in 0..m_len {
                let has_ci = !noci
                    && lls[i].is_finite()
                    && uls[i].is_finite()
                    && (ses[i].is_finite() && ses[i] > 0.0 || (uls[i] - lls[i]).abs() > 1e-15);
                points.push(MpPoint {
                    dims: vec![mp_fmt_tick(av_vals[i])],
                    y: estimates[i],
                    ll: lls[i],
                    ul: uls[i],
                    has_ci,
                });
            }
        } else {
            let dname = if parsed_main_vars.len() == 1 {
                parsed_main_vars[0].clone()
            } else if !r_margin_vars.is_empty() {
                r_margin_vars.clone()
            } else if all_dot_at {
                "_at".to_string()
            } else {
                "Factor".to_string()
            };
            dim_names.push(dname.clone());
            for i in 0..m_len {
                let val = if parsed_main_vars.len() == 1 {
                    coef_table::lookup_value_label(self.dataset.as_ref(), &dname, &raw_labels[i])
                        .unwrap_or_else(|| raw_labels[i].clone())
                } else if !is_contrast && !is_pwcompare && !raw_labels[i].contains("asobserved") {
                    format!("{}, asobserved", raw_labels[i])
                } else {
                    raw_labels[i].clone()
                };
                let has_ci = !noci
                    && lls[i].is_finite()
                    && uls[i].is_finite()
                    && (ses[i].is_finite() && ses[i] > 0.0 || (uls[i] - lls[i]).abs() > 1e-15);
                points.push(MpPoint {
                    dims: vec![val],
                    y: estimates[i],
                    ll: lls[i],
                    ul: uls[i],
                    has_ci,
                });
            }
        }

        // Optional `unique` filter for pairwise comparisons (`a vs b`)
        if unique_pw && points.iter().any(|p| p.dims.iter().any(|s| s.contains(" vs "))) {
            let mut seen: std::collections::HashSet<(String, String)> = std::collections::HashSet::new();
            points.retain(|p| {
                let lbl = p.dims.join(" ");
                if let Some((a, b)) = lbl.split_once(" vs ") {
                    let (at, bt) = (a.trim().to_string(), b.trim().to_string());
                    let key = if at <= bt { (at, bt) } else { (bt, at) };
                    seen.insert(key)
                } else {
                    true
                }
            });
        }

        if points.is_empty() {
            return Err(crate::errors::rc_err(301, "no margins points to plot"));
        }

        let n_dims = dim_names.len();
        let unique_vals_for_dim = |d: usize| -> Vec<String> {
            let mut u = Vec::new();
            for p in &points {
                if let Some(v) = p.dims.get(d) {
                    if !u.contains(v) {
                        u.push(v.clone());
                    }
                }
            }
            u
        };
        let dim_is_numeric = |d: usize| -> bool {
            let u = unique_vals_for_dim(d);
            if u.len() < 2 {
                return false;
            }
            let all_f64 = u.iter().all(|s| s.parse::<f64>().is_ok_and(|v| v.is_finite()));
            if !all_f64 {
                return false;
            }
            let dn = &dim_names[d];
            if varying_at_names.iter().any(|a| a.eq_ignore_ascii_case(dn)) {
                return true;
            }
            // Don't treat a variable with dataset value labels as continuous
            if let Some(tok) = u.first() {
                if coef_table::lookup_value_label(self.dataset.as_ref(), dn, tok).is_some() {
                    return false;
                }
            }
            true
        };

        // Assign dimensions: by, x, plot
        let mut used_dims: Vec<usize> = Vec::new();
        let mut by_dims: Vec<usize> = Vec::new();
        for req in &bydim_req {
            if let Some(d) = mp_match_dim(req, &dim_names, &used_dims) {
                by_dims.push(d);
                used_dims.push(d);
            }
        }
        let mut x_dims: Vec<usize> = Vec::new();
        for req in &xdim_req {
            if let Some(d) = mp_match_dim(req, &dim_names, &used_dims) {
                x_dims.push(d);
                used_dims.push(d);
            }
        }
        if x_dims.is_empty() {
            // Default: first varying continuous at() dimension, else first non-_at/_contrast dim with >1 level, else first dim
            let at_cand = (0..n_dims).find(|&d| {
                !used_dims.contains(&d)
                    && varying_at_names.iter().any(|a| a.eq_ignore_ascii_case(&dim_names[d]))
                    && unique_vals_for_dim(d).len() > 1
            });
            let main_cand = (0..n_dims).find(|&d| {
                !used_dims.contains(&d)
                    && dim_names[d] != "_at"
                    && dim_names[d] != "_contrast"
                    && unique_vals_for_dim(d).len() > 1
            });
            let any_cand = (0..n_dims)
                .find(|&d| !used_dims.contains(&d) && unique_vals_for_dim(d).len() > 1)
                .or_else(|| (0..n_dims).find(|&d| !used_dims.contains(&d)));
            if let Some(d) = at_cand.or(main_cand).or(any_cand) {
                x_dims.push(d);
                used_dims.push(d);
            }
        }
        let mut plot_dims: Vec<usize> = Vec::new();
        for req in &plotdim_req {
            if let Some(d) = mp_match_dim(req, &dim_names, &used_dims) {
                plot_dims.push(d);
                used_dims.push(d);
            }
        }
        if plot_dims.is_empty() {
            for d in 0..n_dims {
                if !used_dims.contains(&d) && unique_vals_for_dim(d).len() > 1 {
                    plot_dims.push(d);
                    used_dims.push(d);
                }
            }
        }

        let x_is_continuous = x_dims.len() == 1 && dim_is_numeric(x_dims[0]);

        let join_dims = |p: &MpPoint, ds: &[usize], sep: &str| -> String {
            ds.iter()
                .filter_map(|&d| p.dims.get(d).map(String::as_str))
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join(sep)
        };

        // Ordered unique categories for x (if categorical), panels (by), and series (plot)
        let mut x_cats: Vec<String> = Vec::new();
        let mut panel_keys: Vec<String> = Vec::new();
        let mut series_keys: Vec<String> = Vec::new();
        for p in &points {
            if !x_is_continuous {
                let xk = join_dims(p, &x_dims, &separator);
                if !x_cats.contains(&xk) {
                    x_cats.push(xk);
                }
            }
            let bk = if by_dims.is_empty() {
                String::new()
            } else {
                join_dims(p, &by_dims, &separator)
            };
            if !panel_keys.contains(&bk) {
                panel_keys.push(bk);
            }
            let sk = if plot_dims.is_empty() {
                String::new()
            } else {
                join_dims(p, &plot_dims, &separator)
            };
            if !series_keys.contains(&sk) {
                series_keys.push(sk);
            }
        }
        if panel_keys.is_empty() {
            panel_keys.push(String::new());
        }
        if series_keys.is_empty() {
            series_keys.push(String::new());
        }

        // Apply legend(lastlabel(...)) / legend(label(...)) overrides
        let mut series_labels: Vec<String> = series_keys.clone();
        for (idx, txt) in &legend_overrides {
            if *idx >= 1 && *idx <= series_labels.len() {
                series_labels[*idx - 1] = txt.clone();
            }
        }

        // Parse optional addplot(scatter y x || ...)
        let mut addplots: Vec<MpAddPlot> = Vec::new();
        if let Some(ref ap_raw) = addplot_raw {
            if let Some(ds) = self.dataset.as_ref() {
                for chunk in ap_raw.split("||") {
                    let (cmd_part, ap_opts) = split_comma(chunk.trim());
                    let toks = split_names(cmd_part.trim());
                    if toks.len() < 3 {
                        continue;
                    }
                    let kind_low = toks[0].to_ascii_lowercase();
                    let kind = if kind_low.starts_with("sc") {
                        "scatter"
                    } else if kind_low.starts_with("li") {
                        "line"
                    } else if kind_low.starts_with("conn") {
                        "connected"
                    } else {
                        continue;
                    };
                    let yname = &toks[1];
                    let xname = &toks[2];
                    let (Ok(yc), Ok(xc)) = (ds.column_index(yname), ds.column_index(xname)) else {
                        continue;
                    };
                    let mut xs = Vec::new();
                    let mut ys = Vec::new();
                    for r in 0..ds.row_count() {
                        if let (Some(xv), Some(yv)) =
                            (ds.rows[r][xc].as_number(), ds.rows[r][yc].as_number())
                        {
                            if xv.is_finite() && yv.is_finite() {
                                xs.push(xv);
                                ys.push(yv);
                            }
                        }
                    }
                    let mut col_opt = None;
                    for aopt in split_option_tokens(ap_opts) {
                        if let Some(cv) = parse_paren_option(&aopt, &["mcolor", "mc", "lcolor", "lc", "color"]) {
                            col_opt = crate::graphics::parse_stata_color(&cv);
                        }
                    }
                    if !xs.is_empty() {
                        addplots.push(MpAddPlot {
                            kind: kind.to_string(),
                            xs,
                            ys,
                            color: col_opt,
                        });
                    }
                }
            }
        }

        // Compute default title & axis titles
        let pred_expr = match est_cmd.as_str() {
            "logit" | "logistic" | "probit" | "cloglog" => {
                if !depvar.is_empty() {
                    format!("Pr({depvar})")
                } else {
                    "Probability".to_string()
                }
            }
            "poisson" | "nbreg" => "Predicted number of events".to_string(),
            "proportion" => "Proportion".to_string(),
            _ => "Linear prediction".to_string(),
        };
        let default_title = if is_dydx {
            "Average marginal effects".to_string()
        } else {
            r_title.clone().unwrap_or_else(|| {
                if is_contrast {
                    "Contrasts of predictive margins".to_string()
                } else {
                    "Predictive margins".to_string()
                }
            })
        };
        let title_str = gopts.title.clone().unwrap_or(default_title);

        let default_val_title = if is_dydx {
            format!("Effects on {pred_expr}")
        } else if is_contrast {
            let expr_lc = if pred_expr == "Linear prediction" {
                "linear prediction".to_string()
            } else {
                pred_expr.clone()
            };
            format!("Contrasts of {expr_lc}")
        } else {
            pred_expr
        };
        let var_label_of = |name: &str| -> String {
            if let Some(ds) = self.dataset.as_ref() {
                if let Ok(col) = ds.column_index(name) {
                    let lbl = ds.variables[col].label.trim();
                    if !lbl.is_empty() {
                        return lbl.to_string();
                    }
                }
            }
            name.to_string()
        };
        let default_dim_title = if x_dims.len() == 1 {
            var_label_of(&dim_names[x_dims[0]])
        } else {
            x_dims
                .iter()
                .map(|&d| var_label_of(&dim_names[d]))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let (x_axis_title, y_axis_title) = if horizontal {
            (
                gopts.xtitle.clone().unwrap_or(default_val_title),
                gopts.ytitle.clone().unwrap_or(default_dim_title),
            )
        } else {
            (
                gopts.xtitle.clone().unwrap_or(default_dim_title),
                gopts.ytitle.clone().unwrap_or(default_val_title),
            )
        };

        // Compute global data bounds (shared across panels)
        let mut val_min = f64::INFINITY;
        let mut val_max = f64::NEG_INFINITY;
        let mut dim_min = f64::INFINITY;
        let mut dim_max = f64::NEG_INFINITY;
        for p in &points {
            if p.y.is_finite() {
                val_min = val_min.min(p.y);
                val_max = val_max.max(p.y);
            }
            if p.has_ci {
                if p.ll.is_finite() {
                    val_min = val_min.min(p.ll);
                }
                if p.ul.is_finite() {
                    val_max = val_max.max(p.ul);
                }
            }
            if x_is_continuous {
                if let Ok(xv) = p.dims[x_dims[0]].parse::<f64>() {
                    if xv.is_finite() {
                        dim_min = dim_min.min(xv);
                        dim_max = dim_max.max(xv);
                    }
                }
            }
        }
        for ap in &addplots {
            for (&xv, &yv) in ap.xs.iter().zip(&ap.ys) {
                if x_is_continuous {
                    dim_min = dim_min.min(xv);
                    dim_max = dim_max.max(xv);
                }
                val_min = val_min.min(yv);
                val_max = val_max.max(yv);
            }
        }
        if horizontal {
            for &xl in &gopts.xlines {
                if xl.is_finite() {
                    val_min = val_min.min(xl);
                    val_max = val_max.max(xl);
                }
            }
        } else {
            for &yl in &gopts.ylines {
                if yl.is_finite() {
                    val_min = val_min.min(yl);
                    val_max = val_max.max(yl);
                }
            }
            if x_is_continuous {
                for &xl in &gopts.xlines {
                    if xl.is_finite() {
                        dim_min = dim_min.min(xl);
                        dim_max = dim_max.max(xl);
                    }
                }
            }
        }
        if !val_min.is_finite() || !val_max.is_finite() {
            val_min = 0.0;
            val_max = 1.0;
        }
        let (mut v_lo, mut v_hi, mut v_ticks) = mp_nice_ticks(val_min, val_max, 5);
        if !horizontal {
            if let Some(ref yt) = gopts.yticks {
                if !yt.is_empty() {
                    v_ticks = yt.clone();
                    for &t in yt {
                        v_lo = v_lo.min(t);
                        v_hi = v_hi.max(t);
                    }
                }
            }
        } else if let Some(ref xt) = gopts.xticks {
            if !xt.is_empty() {
                v_ticks = xt.clone();
                for &t in xt {
                    v_lo = v_lo.min(t);
                    v_hi = v_hi.max(t);
                }
            }
        }
        if (v_hi - v_lo).abs() < 1e-12 {
            v_lo -= 1.0;
            v_hi += 1.0;
        }

        let (d_lo, d_hi, d_num_ticks) = if x_is_continuous {
            let (mut lo, mut hi, mut ticks) = mp_nice_ticks(dim_min, dim_max, 6);
            if !horizontal {
                if let Some(ref xt) = gopts.xticks {
                    if !xt.is_empty() {
                        ticks = xt.clone();
                        for &t in xt {
                            lo = lo.min(t);
                            hi = hi.max(t);
                        }
                    }
                }
            } else if let Some(ref yt) = gopts.yticks {
                if !yt.is_empty() {
                    ticks = yt.clone();
                    for &t in yt {
                        lo = lo.min(t);
                        hi = hi.max(t);
                    }
                }
            }
            let pad = (hi - lo).abs() * 0.03;
            (lo - pad, hi + pad, ticks)
        } else {
            let n = x_cats.len().max(1) as f64;
            (0.5, n + 0.5, (1..=x_cats.len()).map(|i| i as f64).collect())
        };

        // Determine layout geometry
        let n_panels = panel_keys.len();
        let has_by = !by_dims.is_empty() && n_panels > 1;
        let show_legend = !plot_dims.is_empty() && series_keys.len() > 1
            || !legend_overrides.is_empty() && series_keys.len() > 1;
        let has_angled_x = !horizontal && x_angle.is_some_and(|a| a.abs() > 1.0);

        let cols = if !has_by {
            1
        } else if n_panels <= 2 {
            n_panels
        } else if n_panels <= 4 {
            2
        } else {
            3
        };
        let rows = n_panels.div_ceil(cols);

        let ml = if horizontal { 120.0 } else { 72.0 };
        let mr = 28.0;
        let top_title_h = 34.0 + if gopts.subtitle.is_some() { 18.0 } else { 0.0 };
        let mt = 18.0 + top_title_h;
        let legend_h = if show_legend { 32.0 } else { 0.0 };
        let note_h = if gopts.note.is_some() { 18.0 } else { 0.0 };
        let ang_extra = if has_angled_x { 22.0 } else { 0.0 };
        let mb = 52.0 + ang_extra + legend_h + note_h;
        let header_h = if has_by { 22.0 } else { 0.0 };
        let gap_x = if cols > 1 { 24.0 } else { 0.0 };
        let gap_y = if rows > 1 { 34.0 } else { 0.0 };

        let svg_w: f64 = if cols == 1 {
            720.0
        } else if cols == 2 {
            860.0
        } else {
            980.0
        };
        let per_panel_h: f64 = if rows == 1 {
            360.0
        } else if rows == 2 {
            240.0
        } else {
            200.0
        };
        let total_plot_w = svg_w - ml - mr;
        let pw = (total_plot_w - gap_x * ((cols - 1) as f64)) / (cols as f64);
        let ph = per_panel_h;
        let svg_h = mt + (rows as f64) * (header_h + ph) + ((rows - 1) as f64) * gap_y + mb;

        let draw_line = recast != "scatter";
        let draw_markers = recast != "line" && !gopts.hide_markers;

        let mut svg = String::new();
        svg.push_str(&format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{svg_w}\" height=\"{svg_h}\" viewBox=\"0 0 {svg_w} {svg_h}\">\n"
        ));
        svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n");

        // Overall title & subtitle
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"15\" font-weight=\"bold\" fill=\"#1e2d53\">{}</text>\n",
            svg_w / 2.0,
            mp_xml_escape(&title_str)
        ));
        if let Some(ref sub) = gopts.subtitle {
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"44\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#333333\">{}</text>\n",
                svg_w / 2.0,
                mp_xml_escape(sub)
            ));
        }

        // Render each panel
        for (pidx, pkey) in panel_keys.iter().enumerate() {
            let col_i = pidx % cols;
            let row_i = pidx / cols;
            let pl = ml + (col_i as f64) * (pw + gap_x);
            let pt_outer = mt + (row_i as f64) * (header_h + ph + gap_y);
            let pt = pt_outer + header_h;

            // Panel header strip for by() / bydimension()
            if has_by {
                svg.push_str(&format!(
                    "<rect x=\"{pl:.2}\" y=\"{pt_outer:.2}\" width=\"{pw:.2}\" height=\"{header_h:.2}\" fill=\"#c8d6dc\" stroke=\"#99abb4\" stroke-width=\"1\"/>\n"
                ));
                svg.push_str(&format!(
                    "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" font-weight=\"bold\" fill=\"#1e2d53\">{}</text>\n",
                    pl + pw / 2.0,
                    pt_outer + 15.0,
                    mp_xml_escape(pkey)
                ));
            }

            // White panel background + frame (use <rect> so vertical edges aren't mistaken for CI <line>s)
            svg.push_str(&format!(
                "<rect x=\"{pl:.2}\" y=\"{pt:.2}\" width=\"{pw:.2}\" height=\"{ph:.2}\" fill=\"#ffffff\" stroke=\"#888888\" stroke-width=\"1\"/>\n"
            ));

            // Coordinate transforms
            let sd_h = |d: f64| -> f64 {
                if yscale_reverse {
                    pt + (d - d_lo) / (d_hi - d_lo) * ph
                } else {
                    pt + ph - (d - d_lo) / (d_hi - d_lo) * ph
                }
            };
            let sv_h = |v: f64| -> f64 { pl + (v - v_lo) / (v_hi - v_lo) * pw };
            let sd_v = |d: f64| -> f64 { pl + (d - d_lo) / (d_hi - d_lo) * pw };
            let sv_v = |v: f64| -> f64 { pt + ph - (v - v_lo) / (v_hi - v_lo) * ph };

            let to_px = |d: f64, v: f64| -> (f64, f64) {
                if horizontal {
                    (sv_h(v), sd_h(d))
                } else {
                    (sd_v(d), sv_v(v))
                }
            };

            // Gridlines & ticks
            if !horizontal {
                // Horizontal gridlines & y ticks (left column only for multi-column)
                for &vt in &v_ticks {
                    let py = sv_v(vt);
                    svg.push_str(&format!(
                        "<line x1=\"{pl:.2}\" y1=\"{py:.2}\" x2=\"{:.2}\" y2=\"{py:.2}\" stroke=\"#e6ecec\" stroke-width=\"1\"/>\n",
                        pl + pw
                    ));
                    if col_i == 0 {
                        svg.push_str(&format!(
                            "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"10.5\" fill=\"#222222\">{}</text>\n",
                            pl - 7.0,
                            py + 3.5,
                            mp_xml_escape(&mp_fmt_tick(vt))
                        ));
                    }
                }
                // X ticks (bottom row only, or all rows if single row)
                if row_i == rows - 1 || pidx + cols >= n_panels {
                    if x_is_continuous {
                        for &dt in &d_num_ticks {
                            let px = sd_v(dt);
                            svg.push_str(&format!(
                                "<line x1=\"{px:.2}\" y1=\"{:.2}\" x2=\"{px:.2}\" y2=\"{:.2}\" stroke=\"#444444\" stroke-width=\"1\"/>\n",
                                pt + ph,
                                pt + ph + 4.5
                            ));
                            let lbl = mp_fmt_tick(dt);
                            if let Some(ang) = x_angle.filter(|a| a.abs() > 1.0) {
                                let rot = -ang;
                                let anchor = if ang > 0.0 { "end" } else { "start" };
                                let ty = pt + ph + 14.0;
                                svg.push_str(&format!(
                                    "<text x=\"{px:.2}\" y=\"{ty:.2}\" text-anchor=\"{anchor}\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#222222\" transform=\"rotate({rot:.1} {px:.2} {ty:.2})\">{}</text>\n",
                                    mp_xml_escape(&lbl)
                                ));
                            } else {
                                svg.push_str(&format!(
                                    "<text x=\"{px:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"10.5\" fill=\"#222222\">{}</text>\n",
                                    pt + ph + 18.0,
                                    mp_xml_escape(&lbl)
                                ));
                            }
                        }
                    } else {
                        let k = x_cats.len();
                        let step = if allxlabels || k <= 12 {
                            1
                        } else {
                            ((k as f64) / 10.0).ceil() as usize
                        };
                        for (ci, clbl) in x_cats.iter().enumerate() {
                            if step > 1 && ci % step != 0 && ci != k - 1 {
                                continue;
                            }
                            let px = sd_v((ci + 1) as f64);
                            svg.push_str(&format!(
                                "<line x1=\"{px:.2}\" y1=\"{:.2}\" x2=\"{px:.2}\" y2=\"{:.2}\" stroke=\"#444444\" stroke-width=\"1\"/>\n",
                                pt + ph,
                                pt + ph + 4.5
                            ));
                            if let Some(ang) = x_angle.filter(|a| a.abs() > 1.0) {
                                let rot = -ang;
                                let anchor = if ang > 0.0 { "end" } else { "start" };
                                let ty = pt + ph + 14.0;
                                svg.push_str(&format!(
                                    "<text x=\"{px:.2}\" y=\"{ty:.2}\" text-anchor=\"{anchor}\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#222222\" transform=\"rotate({rot:.1} {px:.2} {ty:.2})\">{}</text>\n",
                                    mp_xml_escape(clbl)
                                ));
                            } else {
                                svg.push_str(&format!(
                                    "<text x=\"{px:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#222222\">{}</text>\n",
                                    pt + ph + 18.0,
                                    mp_xml_escape(clbl)
                                ));
                            }
                        }
                    }
                }
            } else {
                // Horizontal mode: value ticks on x-axis, category/dim ticks on y-axis
                for &vt in &v_ticks {
                    let px = sv_h(vt);
                    svg.push_str(&format!(
                        "<line x1=\"{px:.2}\" y1=\"{:.2}\" x2=\"{px:.2}\" y2=\"{:.2}\" stroke=\"#444444\" stroke-width=\"1\"/>\n",
                        pt + ph,
                        pt + ph + 4.5
                    ));
                    svg.push_str(&format!(
                        "<text x=\"{px:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"10.5\" fill=\"#222222\">{}</text>\n",
                        pt + ph + 18.0,
                        mp_xml_escape(&mp_fmt_tick(vt))
                    ));
                }
                if x_is_continuous {
                    for &dt in &d_num_ticks {
                        let py = sd_h(dt);
                        svg.push_str(&format!(
                            "<line x1=\"{pl:.2}\" y1=\"{py:.2}\" x2=\"{:.2}\" y2=\"{py:.2}\" stroke=\"#e6ecec\" stroke-width=\"1\"/>\n",
                            pl + pw
                        ));
                        svg.push_str(&format!(
                            "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#222222\">{}</text>\n",
                            pl - 7.0,
                            py + 3.5,
                            mp_xml_escape(&mp_fmt_tick(dt))
                        ));
                    }
                } else {
                    for (ci, clbl) in x_cats.iter().enumerate() {
                        let py = sd_h((ci + 1) as f64);
                        svg.push_str(&format!(
                            "<line x1=\"{pl:.2}\" y1=\"{py:.2}\" x2=\"{:.2}\" y2=\"{py:.2}\" stroke=\"#e6ecec\" stroke-width=\"1\"/>\n",
                            pl + pw
                        ));
                        svg.push_str(&format!(
                            "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#222222\">{}</text>\n",
                            pl - 7.0,
                            py + 3.5,
                            mp_xml_escape(clbl)
                        ));
                    }
                }
            }

            // Reference yline() / xline()
            for &yl in &gopts.ylines {
                if yl.is_finite() {
                    let py = if horizontal { sd_h(yl) } else { sv_v(yl) };
                    svg.push_str(&format!(
                        "<line data-yline=\"{}\" x1=\"{pl:.2}\" y1=\"{py:.2}\" x2=\"{:.2}\" y2=\"{py:.2}\" stroke=\"#c10534\" stroke-width=\"1.2\" stroke-dasharray=\"5,3\"/>\n",
                        mp_fmt_tick(yl),
                        pl + pw
                    ));
                }
            }
            for &xl in &gopts.xlines {
                if xl.is_finite() {
                    let px = if horizontal { sv_h(xl) } else { sd_v(xl) };
                    svg.push_str(&format!(
                        "<line data-xline=\"{}\" x1=\"{px:.2}\" y1=\"{pt:.2}\" x2=\"{px:.2}\" y2=\"{:.2}\" stroke=\"#c10534\" stroke-width=\"1.2\" stroke-dasharray=\"5,3\"/>\n",
                        mp_fmt_tick(xl),
                        pt + ph
                    ));
                }
            }

            // Optional addplot() layers (drawn behind margin curves)
            for (ap_idx, ap) in addplots.iter().enumerate() {
                let ap_color = ap
                    .color
                    .as_deref()
                    .unwrap_or(MP_PALETTE[(series_keys.len() + ap_idx) % MP_PALETTE.len()]);
                if ap.kind == "line" || ap.kind == "connected" {
                    let mut ap_pts: Vec<(f64, f64)> =
                        ap.xs.iter().copied().zip(ap.ys.iter().copied()).collect();
                    ap_pts.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let mut d = String::new();
                    for (k, &(xv, yv)) in ap_pts.iter().enumerate() {
                        let (px, py) = to_px(xv, yv);
                        if k == 0 {
                            d.push_str(&format!("M {px:.2} {py:.2}"));
                        } else {
                            d.push_str(&format!(" L {px:.2} {py:.2}"));
                        }
                    }
                    if !d.is_empty() {
                        svg.push_str(&format!(
                            "<path d=\"{d}\" fill=\"none\" stroke=\"{ap_color}\" stroke-width=\"1.4\"/>\n"
                        ));
                    }
                }
                if ap.kind == "scatter" || ap.kind == "connected" {
                    for (&xv, &yv) in ap.xs.iter().zip(&ap.ys) {
                        let (px, py) = to_px(xv, yv);
                        svg.push_str(&format!(
                            "<circle cx=\"{px:.2}\" cy=\"{py:.2}\" r=\"2.5\" fill=\"{ap_color}\" fill-opacity=\"0.65\"/>\n"
                        ));
                    }
                }
            }

            // Collect per-series points inside this panel
            let mut panel_series: PanelSeries = Vec::new();
            for (sidx, skey) in series_keys.iter().enumerate() {
                let mut spts: Vec<(f64, f64, f64, f64, bool)> = Vec::new();
                for p in &points {
                    let pbk = if by_dims.is_empty() {
                        String::new()
                    } else {
                        join_dims(p, &by_dims, &separator)
                    };
                    if pbk != *pkey {
                        continue;
                    }
                    let psk = if plot_dims.is_empty() {
                        String::new()
                    } else {
                        join_dims(p, &plot_dims, &separator)
                    };
                    if psk != *skey {
                        continue;
                    }
                    let d_coord = if x_is_continuous {
                        match p.dims[x_dims[0]].parse::<f64>() {
                            Ok(v) if v.is_finite() => v,
                            _ => continue,
                        }
                    } else {
                        let xk = join_dims(p, &x_dims, &separator);
                        match x_cats.iter().position(|c| c == &xk) {
                            Some(ci) => (ci + 1) as f64,
                            None => continue,
                        }
                    };
                    if p.y.is_finite() {
                        spts.push((d_coord, p.y, p.ll, p.ul, p.has_ci));
                    }
                }
                if !spts.is_empty() {
                    spts.sort_by(|a, b| a.0.total_cmp(&b.0));
                    panel_series.push((sidx, spts));
                }
            }

            let style_for = |sidx: usize| -> (String, f64, String) {
                let st = per_plot_styles.get(&sidx).unwrap_or(&global_plot_style);
                let color = st
                    .color
                    .clone()
                    .unwrap_or_else(|| MP_PALETTE[sidx % MP_PALETTE.len()].to_string());
                let sw = st.stroke_width.unwrap_or(1.8);
                let dash = match st.dasharray.as_deref() {
                    Some(da) if !da.is_empty() => format!(" stroke-dasharray=\"{da}\""),
                    _ => String::new(),
                };
                (color, sw, dash)
            };

            // Pass 1: Shaded confidence bands (recastci(rarea))
            if !noci && recastci == "rarea" {
                for (sidx, spts) in &panel_series {
                    let ci_pts: Vec<_> = spts.iter().filter(|t| t.4).collect();
                    if ci_pts.len() >= 2 {
                        let (color, _, _) = style_for(*sidx);
                        let mut d = String::new();
                        for (k, &&(dc, _, _, ul, _)) in ci_pts.iter().enumerate() {
                            let (px, py) = to_px(dc, ul);
                            if k == 0 {
                                d.push_str(&format!("M {px:.2} {py:.2}"));
                            } else {
                                d.push_str(&format!(" L {px:.2} {py:.2}"));
                            }
                        }
                        for &&(dc, _, ll, _, _) in ci_pts.iter().rev() {
                            let (px, py) = to_px(dc, ll);
                            d.push_str(&format!(" L {px:.2} {py:.2}"));
                        }
                        d.push_str(" Z");
                        svg.push_str(&format!(
                            "<path d=\"{d}\" fill=\"{color}\" fill-opacity=\"0.18\" stroke=\"none\"/>\n"
                        ));
                    }
                }
            }

            // Pass 2: Confidence interval stems + caps (rcap/rspike)
            if !noci && recastci != "rarea" {
                let draw_caps = recastci == "rcap";
                let cap = 3.5;
                for (sidx, spts) in &panel_series {
                    let (color, _, _) = style_for(*sidx);
                    for &(dc, _, ll, ul, has_ci) in spts {
                        if !has_ci || !ll.is_finite() || !ul.is_finite() {
                            continue;
                        }
                        let (px1, py1) = to_px(dc, ll);
                        let (px2, py2) = to_px(dc, ul);
                        svg.push_str(&format!(
                            "<line x1=\"{px1:.2}\" y1=\"{py1:.2}\" x2=\"{px2:.2}\" y2=\"{py2:.2}\" stroke=\"{color}\" stroke-width=\"1.2\"/>\n"
                        ));
                        if draw_caps {
                            if horizontal {
                                svg.push_str(&format!(
                                    "<line x1=\"{px1:.2}\" y1=\"{:.2}\" x2=\"{px1:.2}\" y2=\"{:.2}\" stroke=\"{color}\" stroke-width=\"1.2\"/>\n",
                                    py1 - cap,
                                    py1 + cap
                                ));
                                svg.push_str(&format!(
                                    "<line x1=\"{px2:.2}\" y1=\"{:.2}\" x2=\"{px2:.2}\" y2=\"{:.2}\" stroke=\"{color}\" stroke-width=\"1.2\"/>\n",
                                    py2 - cap,
                                    py2 + cap
                                ));
                            } else {
                                svg.push_str(&format!(
                                    "<line x1=\"{:.2}\" y1=\"{py1:.2}\" x2=\"{:.2}\" y2=\"{py1:.2}\" stroke=\"{color}\" stroke-width=\"1.2\"/>\n",
                                    px1 - cap,
                                    px1 + cap
                                ));
                                svg.push_str(&format!(
                                    "<line x1=\"{:.2}\" y1=\"{py2:.2}\" x2=\"{:.2}\" y2=\"{py2:.2}\" stroke=\"{color}\" stroke-width=\"1.2\"/>\n",
                                    px2 - cap,
                                    px2 + cap
                                ));
                            }
                        }
                    }
                }
            }

            // Pass 3: Connected lines / curves
            if draw_line {
                for (sidx, spts) in &panel_series {
                    let (color, sw, dash) = style_for(*sidx);
                    if !spts.is_empty() {
                        let mut d = String::new();
                        for (k, &(dc, yv, _, _, _)) in spts.iter().enumerate() {
                            let (px, py) = to_px(dc, yv);
                            if k == 0 {
                                d.push_str(&format!("M {px:.2} {py:.2}"));
                            } else {
                                d.push_str(&format!(" L {px:.2} {py:.2}"));
                            }
                        }
                        svg.push_str(&format!(
                            "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{sw:.2}\"{dash}/>\n"
                        ));
                    }
                }
            }

            // Pass 4: Markers
            if draw_markers {
                for (sidx, spts) in &panel_series {
                    let (color, _, _) = style_for(*sidx);
                    for &(dc, yv, _, _, _) in spts {
                        let (px, py) = to_px(dc, yv);
                        svg.push_str(&format!(
                            "<circle cx=\"{px:.2}\" cy=\"{py:.2}\" r=\"3.2\" fill=\"{color}\"/>\n"
                        ));
                    }
                }
            }
        }

        // Axis titles
        let x_title_y = svg_h - legend_h - note_h - 10.0;
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{x_title_y:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\">{}</text>\n",
            ml + total_plot_w / 2.0,
            mp_xml_escape(&x_axis_title)
        ));
        let y_title_cy = mt + (svg_h - mt - mb) / 2.0;
        svg.push_str(&format!(
            "<text x=\"18\" y=\"{y_title_cy:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\" transform=\"rotate(-90 18 {y_title_cy:.2})\">{}</text>\n",
            mp_xml_escape(&y_axis_title)
        ));

        // Legend
        if show_legend {
            let n_leg = series_labels.len();
            let ly = svg_h - note_h - 14.0;
            let step_x = (total_plot_w / (n_leg as f64)).min(180.0);
            for (sidx, lbl) in series_labels.iter().enumerate() {
                let st = per_plot_styles.get(&sidx).unwrap_or(&global_plot_style);
                let color = st
                    .color
                    .as_deref()
                    .unwrap_or(MP_PALETTE[sidx % MP_PALETTE.len()]);
                let lx = ml + (sidx as f64) * step_x;
                svg.push_str(&format!(
                    "<rect x=\"{lx:.2}\" y=\"{:.2}\" width=\"12\" height=\"10\" fill=\"{color}\"/>\n",
                    ly - 9.0
                ));
                svg.push_str(&format!(
                    "<text x=\"{:.2}\" y=\"{ly:.2}\" font-family=\"sans-serif\" font-size=\"10.5\" fill=\"#222222\">{}</text>\n",
                    lx + 16.0,
                    mp_xml_escape(lbl)
                ));
            }
        }

        // Note
        if let Some(ref note) = gopts.note {
            svg.push_str(&format!(
                "<text x=\"{ml:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#555555\">{}</text>\n",
                svg_h - 6.0,
                mp_xml_escape(note)
            ));
        }

        svg.push_str("</svg>\n");

        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(marginsplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_rocplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let is_rocreg = matches!(
            self.e_results.get("cmd"),
            Some(Cell::String(s)) if s == "rocreg"
        );
        if is_rocreg {
            return self.exec_rocregplot_impl(rest, quiet);
        }
        let (_, opts_str) = split_comma(rest);
        let confband = split_option_tokens(opts_str)
            .iter()
            .any(|o| o.to_ascii_lowercase().starts_with("confb") || o.eq_ignore_ascii_case("cb"));
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        let is_rocfit = matches!(
            self.e_results.get("cmd"),
            Some(Cell::String(s)) if s == "rocfit"
        );
        let (svg, area_opt, se_opt) = if is_rocfit {
            let a = self.e_results.get("area").and_then(Cell::as_number);
            let se_a = self.e_results.get("se_area").and_then(Cell::as_number);
            let (int_b, slope_b) = {
                let b_mat = self.e_matrices.get("b");
                let get_b = |want: &str, fallback: f64| -> f64 {
                    b_mat
                        .and_then(|m| {
                            m.col_names
                                .iter()
                                .position(|cn| cn.to_ascii_lowercase().contains(want))
                                .and_then(|j| m.data.get(j).copied())
                        })
                        .unwrap_or(fallback)
                };
                (get_b("intercept", 0.0), get_b("slope", 1.0))
            };
            let v_mat = self.e_matrices.get("V");
            let v_idx = |want: &str| -> Option<usize> {
                self.e_matrices
                    .get("b")
                    .and_then(|m| m.col_names.iter().position(|cn| cn.to_ascii_lowercase().contains(want)))
            };
            let (i_idx, s_idx) = (v_idx("intercept"), v_idx("slope"));
            let zcrit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
            let npts = 100usize;
            let mut fprs = Vec::with_capacity(npts + 2);
            let mut tprs = Vec::with_capacity(npts + 2);
            let mut lo_pts = Vec::with_capacity(npts + 2);
            let mut hi_pts = Vec::with_capacity(npts + 2);
            fprs.push(0.0); tprs.push(0.0); lo_pts.push(0.0); hi_pts.push(0.0);
            for k in 1..=npts {
                let f = (k as f64) / ((npts + 1) as f64);
                let zf = crate::regression::normal_inv_cdf(f);
                let eta = int_b + slope_b * zf;
                let se_eta = match (v_mat, i_idx, s_idx) {
                    (Some(vm), Some(ii), Some(si)) => {
                        let vaa = vm.data.get(ii * vm.cols + ii).copied().unwrap_or(0.0);
                        let vbb = vm.data.get(si * vm.cols + si).copied().unwrap_or(0.0);
                        let vab = vm.data.get(ii * vm.cols + si).copied().unwrap_or(0.0);
                        (vaa + 2.0 * zf * vab + zf * zf * vbb).max(0.0).sqrt()
                    }
                    _ => 0.0,
                };
                fprs.push(f);
                tprs.push(crate::regression::normal_cdf(eta));
                lo_pts.push(crate::regression::normal_cdf(eta - zcrit * se_eta));
                hi_pts.push(crate::regression::normal_cdf(eta + zcrit * se_eta));
            }
            fprs.push(1.0); tprs.push(1.0); lo_pts.push(1.0); hi_pts.push(1.0);

            if gopts.ytitle.is_none() { gopts.ytitle = Some("Sensitivity".to_string()); }
            if gopts.xtitle.is_none() { gopts.xtitle = Some("1 - specificity".to_string()); }
            gopts.xticks = Some(vec![0.0, 0.25, 0.5, 0.75, 1.0]);
            gopts.yticks = Some(vec![0.0, 0.25, 0.5, 0.75, 1.0]);
            if gopts.note.is_none() {
                if let (Some(av), Some(sv)) = (a, se_a) {
                    gopts.note = Some(format!("Area under curve = {av:.4} se(area) = {sv:.4}"));
                }
            }
            let series = vec![
                crate::graphics::Series { label: "ROC curve".to_string(), kind: crate::graphics::PlotKind::Line, xs: fprs.clone(), ys: tprs },
                crate::graphics::Series { label: "Reference".to_string(), kind: crate::graphics::PlotKind::Line, xs: vec![0.0, 1.0], ys: vec![0.0, 1.0] },
            ];
            let mut svg = crate::graphics::render_twoway_svg(&series, "1 - specificity", &gopts)?;
            if confband {
                // Inject confidence band polygon inside the [0,1]x[0,1] plot box
                let ml = 75.0_f64;
                let mr = 30.0_f64;
                let extra_top = (if gopts.title.is_some() { 25.0 } else { 0.0 })
                    + (if gopts.subtitle.is_some() { 18.0 } else { 0.0 });
                let extra_bot = 30.0 + (if gopts.note.is_some() { 18.0 } else { 0.0 });
                let h = 500.0 + extra_bot + (if gopts.subtitle.is_some() { 18.0 } else { 0.0 });
                let mt = 30.0 + extra_top;
                let mb = 65.0 + extra_bot;
                let pw = 720.0 - ml - mr;
                let ph = h - mt - mb;
                let sx = |x: f64| ml + x * pw;
                let sy = |y: f64| mt + ph - y * ph;
                let mut pts = String::new();
                for i in 0..fprs.len() {
                    pts.push_str(&format!("{:.2},{:.2} ", sx(fprs[i]), sy(hi_pts[i])));
                }
                for i in (0..fprs.len()).rev() {
                    pts.push_str(&format!("{:.2},{:.2} ", sx(fprs[i]), sy(lo_pts[i])));
                }
                let poly = format!(
                    "<polygon points=\"{}\" fill=\"#1a476f\" fill-opacity=\"0.18\" stroke=\"none\"/>\n",
                    pts.trim_end()
                );
                if let Some(pos) = svg.find("<path ") {
                    svg.insert_str(pos, &poly);
                }
            }
            (svg, a, se_a)
        } else {
            let (xs, ys): (Vec<f64>, Vec<f64>) = if let Some(ref fitted) = self.last_regression {
                if let Some(ds) = self.dataset.as_ref() {
                    if let Ok(yc) = ds.column_index(&fitted.depvar_name) {
                        let mut pairs: Vec<(f64, bool)> = Vec::new();
                        for r in 0..ds.row_count() {
                            if !fitted.sample_mask.get(r).copied().unwrap_or(false) {
                                continue;
                            }
                            if let (Some(score), Some(y)) =
                                (fitted.predict_xb(ds, r), ds.rows[r][yc].as_number())
                            {
                                if score.is_finite() {
                                    pairs.push((score, y > 0.0));
                                }
                            }
                        }
                        let pos = pairs.iter().filter(|&&(_, is_p)| is_p).count() as f64;
                        let neg = pairs.iter().filter(|&&(_, is_p)| !is_p).count() as f64;
                        if pos > 0.0 && neg > 0.0 {
                            pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
                            let mut fprs = vec![0.0];
                            let mut tprs = vec![0.0];
                            let mut tp = 0.0;
                            let mut fp = 0.0;
                            for &(_, is_p) in &pairs {
                                if is_p { tp += 1.0; } else { fp += 1.0; }
                                fprs.push(fp / neg);
                                tprs.push(tp / pos);
                            }
                            (fprs, tprs)
                        } else {
                            (vec![0.0, 1.0], vec![0.0, 1.0])
                        }
                    } else {
                        (vec![0.0, 1.0], vec![0.0, 1.0])
                    }
                } else {
                    (vec![0.0, 1.0], vec![0.0, 1.0])
                }
            } else {
                return Err(crate::errors::rc_err(301, "last estimates not found"));
            };
            let series = vec![
                crate::graphics::Series { label: "ROC".to_string(), kind: crate::graphics::PlotKind::Line, xs, ys },
                crate::graphics::Series { label: "Reference".to_string(), kind: crate::graphics::PlotKind::Line, xs: vec![0.0, 1.0], ys: vec![0.0, 1.0] },
            ];
            if gopts.ytitle.is_none() { gopts.ytitle = Some("Sensitivity".to_string()); }
            let svg = crate::graphics::render_twoway_svg(&series, "1 - Specificity", &gopts)?;
            (
                svg,
                self.e_results.get("area").and_then(Cell::as_number),
                self.e_results.get("se_area").and_then(Cell::as_number),
            )
        };
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            if let (Some(area), Some(se)) = (area_opt, se_opt) {
                println!("Area under curve = {area:.4} se(area) = {se:.4}");
            }
            println!("(rocplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    fn exec_rocregplot_impl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        const PALETTE: [&str; 6] = [
            "#1a476f", "#90353b", "#55752f", "#e37e00", "#6e8e84", "#c10534",
        ];
        const INV_SQRT_2PI: f64 = 0.398_942_280_401_432_7;
        let normal_pdf = |x: f64| INV_SQRT_2PI * (-0.5 * x * x).exp();
        let (_, opts_str) = split_comma(rest);
        let (mut gopts, saving) = self.parse_graph_options(opts_str);

        let mut classvars_opt: Option<Vec<String>> = None;
        let mut at_specs: Vec<(usize, Vec<(String, f64)>)> = Vec::new();
        let mut roc_vals: Vec<f64> = Vec::new();
        let mut invroc_vals: Vec<f64> = Vec::new();
        let mut bfile_opt: Option<String> = None;
        let mut btype = "n".to_string();
        let mut norefline = false;
        let mut level = self.level;

        let parse_nums = |s: &str| -> Vec<f64> {
            s.split(|c: char| c.is_whitespace() || c == ',')
                .filter_map(|t| t.trim().parse::<f64>().ok())
                .filter(|v| v.is_finite())
                .collect()
        };
        let parse_at = |s: &str| -> Vec<(String, f64)> {
            // Normalize spaces around '=' so `var = 1` and `var=1` both parse cleanly
            let mut norm = String::with_capacity(s.len());
            let chars: Vec<char> = s.chars().collect();
            for &ch in &chars {
                if ch == '=' {
                    while norm.ends_with(' ') {
                        norm.pop();
                    }
                    norm.push('=');
                } else if ch == ' ' && norm.ends_with('=') {
                    continue;
                } else {
                    norm.push(ch);
                }
            }
            let mut out = Vec::new();
            for tok in norm.split(|c: char| c.is_whitespace() || c == ',') {
                let t = tok.trim();
                if let Some((k, v)) = t.split_once('=') {
                    if let Ok(num) = v.trim().parse::<f64>() {
                        if num.is_finite() {
                            out.push((k.trim().to_string(), num));
                        }
                    }
                }
            }
            out
        };

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "norefline" || low == "noref" {
                norefline = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["classvars", "classvar"]) {
                let vs = split_names(inner.trim());
                if !vs.is_empty() {
                    classvars_opt = Some(vs);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["roc"]) {
                roc_vals.extend(parse_nums(inner.trim()));
            } else if let Some(inner) = parse_paren_option(&opt, &["invroc"]) {
                invroc_vals.extend(parse_nums(inner.trim()));
            } else if let Some(inner) = parse_paren_option(&opt, &["bfile"]) {
                let (fname, _) = split_comma(inner.trim());
                bfile_opt = Some(strip_quotes(fname.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["btype"]) {
                let t = inner.trim().to_ascii_lowercase();
                if matches!(t.as_str(), "n" | "p" | "bc") {
                    btype = t;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                if let Ok(v) = inner.trim().parse::<f64>() {
                    if v > 0.0 && v < 100.0 {
                        level = v;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_specs.push((0, parse_at(inner.trim())));
            } else if let Some(open) = opt.find('(') {
                if opt.ends_with(')') {
                    let name = opt[..open].trim().to_ascii_lowercase();
                    if let Some(num_s) = name.strip_prefix("at") {
                        if let Ok(idx) = num_s.parse::<usize>() {
                            let inner = &opt[open + 1..opt.len() - 1];
                            at_specs.push((idx, parse_at(inner.trim())));
                        }
                    }
                }
            }
        }
        at_specs.sort_by_key(|(idx, _)| *idx);

        // Extract rocreg metadata from e()
        let ref_name = match self.e_results.get("refvar") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "last estimates not found")),
        };
        let all_classvars: Vec<String> = self
            .e_results
            .get("classvars")
            .and_then(|c| match c {
                Cell::String(s) => Some(split_names(s)),
                _ => None,
            })
            .filter(|v| !v.is_empty())
            .or_else(|| {
                self.e_results.get("classvar").and_then(|c| match c {
                    Cell::String(s) if !s.trim().is_empty() => Some(vec![s.trim().to_string()]),
                    _ => None,
                })
            })
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let selected_cls: Vec<String> = match classvars_opt {
            Some(req) => {
                let mut out = Vec::new();
                for r in req {
                    if let Some(found) = all_classvars.iter().find(|c| c.eq_ignore_ascii_case(&r)) {
                        out.push(found.clone());
                    } else {
                        return Err(rc_err(111, format!("variable {r} not in estimation classvars")));
                    }
                }
                out
            }
            None => all_classvars.clone(),
        };
        let roccov_names: Vec<String> = self
            .e_results
            .get("roccov")
            .and_then(|c| match c {
                Cell::String(s) => Some(split_names(s)),
                _ => None,
            })
            .unwrap_or_default();
        let is_probit = match self.e_results.get("probit") {
            Some(Cell::Number(n)) => *n != 0.0,
            Some(Cell::String(s)) => s.trim().eq_ignore_ascii_case("probit"),
            _ => false,
        };
        let is_ml = matches!(
            self.e_results.get("ml"),
            Some(Cell::String(s)) if s.trim().eq_ignore_ascii_case("ml")
        );
        let sample_mask = self
            .e_sample
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;

        // Always use Stata 19 rocregplot axis titles unless explicitly overridden
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some("False-positive rate".to_string());
        }
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some("True-positive rate (ROC)".to_string());
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let ref_col = ds.column_index(&ref_name)?;
        let var_legend_label = |vname: &str| -> String {
            if let Ok(col) = ds.column_index(vname) {
                let lbl = ds.variables[col].label.trim();
                if !lbl.is_empty() {
                    return lbl.to_string();
                }
            }
            vname.to_string()
        };

        let compute_emp_roc = |cls_name: &str| -> (Vec<f64>, Vec<f64>) {
            let Ok(yc) = ds.column_index(cls_name) else {
                return (vec![0.0, 1.0], vec![0.0, 1.0]);
            };
            let mut pairs: Vec<(f64, bool)> = Vec::new();
            for r in 0..ds.row_count() {
                if !sample_mask.get(r).copied().unwrap_or(false) {
                    continue;
                }
                if let (Some(score), Some(y)) =
                    (ds.rows[r][yc].as_number(), ds.rows[r][ref_col].as_number())
                {
                    if score.is_finite() {
                        pairs.push((score, y != 0.0));
                    }
                }
            }
            let pos = pairs.iter().filter(|&&(_, is_p)| is_p).count() as f64;
            let neg = pairs.iter().filter(|&&(_, is_p)| !is_p).count() as f64;
            if pos <= 0.0 || neg <= 0.0 {
                return (vec![0.0, 1.0], vec![0.0, 1.0]);
            }
            pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
            let mut fprs = vec![0.0];
            let mut tprs = vec![0.0];
            let mut tp = 0.0;
            let mut fp = 0.0;
            for &(_, is_p) in &pairs {
                if is_p {
                    tp += 1.0;
                } else {
                    fp += 1.0;
                }
                fprs.push(fp / neg);
                tprs.push(tp / pos);
            }
            (fprs, tprs)
        };

        // --- Nonparametric rocregplot ---
        if !is_probit {
            let mut series = Vec::new();
            for cn in &selected_cls {
                let (fprs, tprs) = compute_emp_roc(cn);
                series.push(crate::graphics::Series {
                    label: var_legend_label(cn),
                    kind: crate::graphics::PlotKind::Line,
                    xs: fprs,
                    ys: tprs,
                });
            }
            if !norefline {
                series.push(crate::graphics::Series {
                    label: "Reference".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: vec![0.0, 1.0],
                    ys: vec![0.0, 1.0],
                });
            }
            let svg = crate::graphics::render_twoway_svg(&series, "False-positive rate", &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
            if !quiet {
                println!("(rocregplot rendered; use `graph export file.svg, replace` to save)");
            }
            return Ok(());
        }

        // --- Parametric probit rocregplot ---
        let b_mat = self
            .e_matrices
            .get("b")
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let v_mat = self
            .e_matrices
            .get("V")
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let multi_cls = all_classvars.len() > 1;
        let k_rc = roccov_names.len();
        let p_cls = k_rc + 2;

        let find_param_idx = |cls_name: &str, bare: &str| -> Option<usize> {
            // Exact equation + name match first
            if let Some(j) = (0..b_mat.cols).find(|&j| {
                b_mat.col_eqs.get(j).map(|e| e.eq_ignore_ascii_case(cls_name)).unwrap_or(false)
                    && b_mat.col_names.get(j).map(|n| n.eq_ignore_ascii_case(bare)).unwrap_or(false)
            }) {
                return Some(j);
            }
            if !multi_cls {
                if let Some(j) = (0..b_mat.cols).find(|&j| {
                    b_mat.col_names.get(j).map(|n| n.eq_ignore_ascii_case(bare)).unwrap_or(false)
                }) {
                    return Some(j);
                }
                if bare == "i_cons" {
                    if let Some(j) = (0..b_mat.cols).find(|&j| {
                        let eq = b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
                        let cn = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
                        eq.eq_ignore_ascii_case("i") && cn.eq_ignore_ascii_case("_cons")
                    }) {
                        return Some(j);
                    }
                }
            }
            None
        };

        // Load optional bootstrap replicate draws
        let boot_draws_opt: Option<Vec<Vec<f64>>> = if let Some(ref bf) = bfile_opt {
            let mut fname = bf.clone();
            if !fname.to_ascii_lowercase().ends_with(".dta") {
                fname.push_str(".dta");
            }
            let path = if Path::new(&fname).is_absolute() {
                PathBuf::from(&fname)
            } else {
                self.cwd.join(&fname)
            };
            let bds = Dataset::from_dta(&path)
                .map_err(|e| rc_err(601, format!("cannot open bfile {fname}: {e}")))?;
            // Map each selected classifier's parameter names to column indices in bds
            let mut col_map: Vec<usize> = Vec::with_capacity(p_cls);
            let c0 = &selected_cls[0];
            for rn in &roccov_names {
                if let Some(idx) = bds.variable_index(&format!("{c0}_b_{rn}")) {
                    col_map.push(idx);
                }
            }
            if let Some(idx) = bds.variable_index(&format!("{c0}_b_i_cons")) {
                col_map.push(idx);
            }
            if let Some(idx) = bds.variable_index(&format!("{c0}_b_s_cons")) {
                col_map.push(idx);
            }
            if col_map.len() != p_cls {
                col_map = (0..p_cls.min(bds.variables.len())).collect();
            }
            if col_map.len() == p_cls {
                let mut draws = Vec::with_capacity(bds.row_count());
                for row in &bds.rows {
                    let mut v = Vec::with_capacity(p_cls);
                    let mut ok = true;
                    for &ci in &col_map {
                        match row.get(ci).and_then(Cell::as_number) {
                            Some(x) if x.is_finite() => v.push(x),
                            _ => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if ok {
                        draws.push(v);
                    }
                }
                Some(draws)
            } else {
                None
            }
        } else if !is_ml {
            self.e_matrices
                .get("b_bs")
                .or_else(|| self.e_matrices.get("b_boot"))
                .map(|m| {
                    let mut draws = Vec::with_capacity(m.rows);
                    for r in 0..m.rows {
                        draws.push(m.data[r * m.cols..(r + 1) * m.cols].to_vec());
                    }
                    draws
                })
        } else {
            None
        };

        // Compute sample means of roccov variables (for unspecified covariates in at#())
        let mut rc_means = vec![0.0; k_rc];
        for (j, rn) in roccov_names.iter().enumerate() {
            if let Ok(col) = ds.column_index(rn) {
                let mut sum = 0.0;
                let mut cnt = 0.0;
                for r in 0..ds.row_count() {
                    if !sample_mask.get(r).copied().unwrap_or(false) {
                        continue;
                    }
                    if let Some(v) = ds.rows[r][col].as_number() {
                        if v.is_finite() {
                            sum += v;
                            cnt += 1.0;
                        }
                    }
                }
                if cnt > 0.0 {
                    rc_means[j] = sum / cnt;
                }
            }
        }

        let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
        let lvl_txt = coef_table::fmt_level(level);
        let fmt_num = |x: f64, w: usize| -> String {
            if !x.is_finite() {
                return format!("{:>w$}", ".");
            }
            let s = coef_table::fmt_g(x, w.min(9));
            format!("{s:>w$}")
        };
        let fmt_arg = |x: f64| -> String {
            if x > 0.0 && x < 1.0 {
                let s = format!("{x:.6}");
                let t = s.trim_end_matches('0').trim_end_matches('.');
                t.strip_prefix('0').unwrap_or(t).to_string()
            } else {
                let s = format!("{x:.6}");
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            }
        };
        let stata_pct = |sorted: &[f64], prob: f64| -> f64 {
            let m = sorted.len();
            if m == 0 {
                return f64::NAN;
            }
            if m == 1 {
                return sorted[0];
            }
            let h = prob.clamp(0.0, 1.0) * m as f64;
            let idx = h.floor() as usize;
            if (h - idx as f64).abs() < 1e-12 && idx >= 1 && idx < m {
                0.5 * (sorted[idx - 1] + sorted[idx])
            } else {
                let k = (h.ceil() as usize).clamp(1, m);
                sorted[k - 1]
            }
        };
        let boot_ci = |obs: f64, draws: &[f64]| -> (f64, f64, f64, f64, f64, f64, f64, f64) {
            let m = draws.len();
            if m < 2 {
                return (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
            }
            let mf = m as f64;
            let mean = draws.iter().sum::<f64>() / mf;
            let var = draws.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (mf - 1.0);
            let se = var.max(0.0).sqrt();
            let bias = mean - obs;
            let mut sorted = draws.to_vec();
            sorted.sort_by(f64::total_cmp);
            let alpha = 1.0 - level / 100.0;
            let p_lo = stata_pct(&sorted, alpha / 2.0);
            let p_hi = stata_pct(&sorted, 1.0 - alpha / 2.0);
            let n_lt = draws.iter().filter(|&&v| v < obs).count() as f64;
            let p0 = (n_lt / mf).clamp(1e-6, 1.0 - 1e-6);
            let z0 = crate::regression::normal_inv_cdf(p0);
            let bc_lo = stata_pct(&sorted, crate::regression::normal_cdf(2.0 * z0 - zcrit));
            let bc_hi = stata_pct(&sorted, crate::regression::normal_cdf(2.0 * z0 + zcrit));
            (bias, se, obs - zcrit * se, obs + zcrit * se, p_lo, p_hi, bc_lo, bc_hi)
        };

        // Helper: extract (theta_cls, V_cls) for one classifier
        let extract_cls_params = |cls_name: &str| -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
            let mut idxs = Vec::with_capacity(p_cls);
            for rn in &roccov_names {
                idxs.push(
                    find_param_idx(cls_name, rn)
                        .ok_or_else(|| format!("parameter {cls_name}:{rn} not found in e(b)"))?,
                );
            }
            idxs.push(
                find_param_idx(cls_name, "i_cons")
                    .ok_or_else(|| format!("parameter {cls_name}:i_cons not found in e(b)"))?,
            );
            idxs.push(
                find_param_idx(cls_name, "s_cons")
                    .ok_or_else(|| format!("parameter {cls_name}:s_cons not found in e(b)"))?,
            );
            let theta: Vec<f64> = idxs.iter().map(|&j| b_mat.data[j]).collect();
            let mut v_sub = vec![vec![0.0; p_cls]; p_cls];
            for a in 0..p_cls {
                for b in 0..p_cls {
                    v_sub[a][b] = v_mat.data[idxs[a] * v_mat.cols + idxs[b]];
                }
            }
            Ok((theta, v_sub))
        };

        let eval_roc = |theta: &[f64], x_rc: &[f64], u: f64| -> f64 {
            let mut a = theta[k_rc];
            for j in 0..k_rc {
                a += theta[j] * x_rc[j];
            }
            let s = theta[k_rc + 1];
            crate::regression::normal_cdf(a + s * crate::regression::normal_inv_cdf(u))
        };
        let eval_invroc = |theta: &[f64], x_rc: &[f64], r: f64| -> f64 {
            let mut a = theta[k_rc];
            for j in 0..k_rc {
                a += theta[j] * x_rc[j];
            }
            let s = theta[k_rc + 1];
            crate::regression::normal_cdf((crate::regression::normal_inv_cdf(r) - a) / s)
        };
        let delta_se_roc = |theta: &[f64], v_sub: &[Vec<f64>], x_rc: &[f64], u: f64| -> f64 {
            let zu = crate::regression::normal_inv_cdf(u);
            let mut eta = theta[k_rc] + theta[k_rc + 1] * zu;
            for j in 0..k_rc {
                eta += theta[j] * x_rc[j];
            }
            let phi = normal_pdf(eta);
            let mut g = Vec::with_capacity(p_cls);
            for &x in x_rc.iter().take(k_rc) {
                g.push(phi * x);
            }
            g.push(phi);
            g.push(phi * zu);
            let mut var = 0.0;
            for a in 0..p_cls {
                for b in 0..p_cls {
                    var += g[a] * v_sub[a][b] * g[b];
                }
            }
            var.max(0.0).sqrt()
        };
        let delta_se_invroc = |theta: &[f64], v_sub: &[Vec<f64>], x_rc: &[f64], r: f64| -> f64 {
            let zr = crate::regression::normal_inv_cdf(r);
            let mut a = theta[k_rc];
            for j in 0..k_rc {
                a += theta[j] * x_rc[j];
            }
            let s = theta[k_rc + 1];
            let eta = (zr - a) / s;
            let fac = -normal_pdf(eta) / s;
            let mut g = Vec::with_capacity(p_cls);
            for &x in x_rc.iter().take(k_rc) {
                g.push(fac * x);
            }
            g.push(fac);
            g.push(fac * eta);
            let mut var = 0.0;
            for i in 0..p_cls {
                for j in 0..p_cls {
                    var += g[i] * v_sub[i][j] * g[j];
                }
            }
            var.max(0.0).sqrt()
        };

        let mut series: Vec<crate::graphics::Series> = Vec::new();
        // (x, y, lo, hi, is_horiz, color)
        let mut overlays: Vec<(f64, f64, f64, f64, bool, &'static str)> = Vec::new();
        let npts = 100usize;

        let build_curve = |theta: &[f64], x_rc: &[f64]| -> (Vec<f64>, Vec<f64>) {
            let mut fprs = Vec::with_capacity(npts + 2);
            let mut tprs = Vec::with_capacity(npts + 2);
            fprs.push(0.0);
            tprs.push(0.0);
            for k in 1..=npts {
                let u = k as f64 / (npts + 1) as f64;
                fprs.push(u);
                tprs.push(eval_roc(theta, x_rc, u));
            }
            fprs.push(1.0);
            tprs.push(1.0);
            (fprs, tprs)
        };

        let print_stat_tables = |cls_name: &str,
                                 at_tag: RocAtTag<'_>,
                                 theta: &[f64],
                                 v_sub: &[Vec<f64>],
                                 x_rc: &[f64],
                                 color: &'static str,
                                 overlays: &mut Vec<(f64, f64, f64, f64, bool, &'static str)>| {
            let has_roc = !roc_vals.is_empty();
            let has_inv = !invroc_vals.is_empty();
            if !has_roc && !has_inv {
                return;
            }
            let print_one_mode = |is_inv: bool, args: &[f64], overlays: &mut Vec<(f64, f64, f64, f64, bool, &'static str)>| {
                if !quiet {
                    if let Some((at_i, _, _)) = at_tag {
                        if at_i <= 1 {
                            println!(
                                "{}",
                                if is_inv {
                                    "False-positive rate"
                                } else {
                                    "ROC curve"
                                }
                            );
                            println!("   Status    : {ref_name}");
                            println!("   Classifier: {cls_name}");
                        }
                        println!("Under covariates:");
                        println!("{:>24}", if at_i > 0 { format!("at{at_i}") } else { "at".to_string() });
                        for (j, rn) in roccov_names.iter().enumerate() {
                            println!("{:>14}  {:>10}", rn, fmt_num(x_rc[j], 10));
                        }
                    } else {
                        println!(
                            "{}",
                            if is_inv {
                                "False-positive rate"
                            } else {
                                "ROC curve"
                            }
                        );
                        println!("   Status    : {ref_name}");
                        println!("   Classifier: {cls_name}");
                    }
                    if is_ml {
                        println!("{}", "-".repeat(78));
                        println!(
                            "{:>14}   {:>11} {:>12}     [{lvl_txt}% conf. interval]",
                            if is_inv { "invROC" } else { "ROC" },
                            "Coefficient",
                            "Std. err."
                        );
                        println!("{}", "-".repeat(78));
                    } else {
                        println!("{}", "-".repeat(78));
                        println!(
                            "{:>14}   {:>11} {:>10} {:>10}     [{lvl_txt}% conf. interval]",
                            "", "Observed", "", "Bootstrap"
                        );
                        println!(
                            "{:>14}   {:>11} {:>10} {:>10}",
                            if is_inv { "invROC" } else { "ROC" },
                            "coefficient",
                            "Bias",
                            "std. err."
                        );
                        println!("{}", "-".repeat(78));
                    }
                }
                for &arg in args {
                    let obs = if is_inv {
                        eval_invroc(theta, x_rc, arg)
                    } else {
                        eval_roc(theta, x_rc, arg)
                    };
                    let (ci_l, ci_u) = if is_ml {
                        let se = if is_inv {
                            delta_se_invroc(theta, v_sub, x_rc, arg)
                        } else {
                            delta_se_roc(theta, v_sub, x_rc, arg)
                        };
                        let lo = obs - zcrit * se;
                        let hi = obs + zcrit * se;
                        if !quiet {
                            println!(
                                "{:>14}   {} {}     {} {}",
                                fmt_arg(arg),
                                fmt_num(obs, 11),
                                fmt_num(se, 12),
                                fmt_num(lo, 10),
                                fmt_num(hi, 10)
                            );
                        }
                        (lo, hi)
                    } else if let Some(ref draws) = boot_draws_opt {
                        let dvals: Vec<f64> = draws
                            .iter()
                            .map(|th| {
                                if is_inv {
                                    eval_invroc(th, x_rc, arg)
                                } else {
                                    eval_roc(th, x_rc, arg)
                                }
                            })
                            .filter(|v| v.is_finite())
                            .collect();
                        let (bias, se, nl, nh, pl, ph, bcl, bch) = boot_ci(obs, &dvals);
                        if !quiet {
                            println!(
                                "{:>14}   {} {} {}     {} {} (N)",
                                fmt_arg(arg),
                                fmt_num(obs, 11),
                                fmt_num(bias, 10),
                                fmt_num(se, 10),
                                fmt_num(nl, 10),
                                fmt_num(nh, 10)
                            );
                            println!("{:>56} {} {} (P)", "", fmt_num(pl, 10), fmt_num(ph, 10));
                            println!("{:>56} {} {} (BC)", "", fmt_num(bcl, 10), fmt_num(bch, 10));
                        }
                        match btype.as_str() {
                            "p" => (pl, ph),
                            "bc" => (bcl, bch),
                            _ => (nl, nh),
                        }
                    } else {
                        if !quiet {
                            println!(
                                "{:>14}   {} {:>10} {:>10}     {:>10} {:>10} (N)",
                                fmt_arg(arg),
                                fmt_num(obs, 11),
                                ".",
                                ".",
                                ".",
                                "."
                            );
                        }
                        (obs, obs)
                    };
                    if is_inv {
                        overlays.push((obs, arg, ci_l, ci_u, true, color));
                    } else {
                        overlays.push((arg, obs, ci_l, ci_u, false, color));
                    }
                }
                if !quiet {
                    println!("{}", "-".repeat(78));
                }
            };
            if has_roc {
                print_one_mode(false, &roc_vals, overlays);
            }
            if has_inv {
                print_one_mode(true, &invroc_vals, overlays);
            }
        };

        if !at_specs.is_empty() || k_rc > 0 {
            // Covariate-specific parametric ROC curves
            let cls_name = &selected_cls[0];
            let (theta, v_sub) = extract_cls_params(cls_name)?;
            let eff_ats: Vec<(usize, Vec<(String, f64)>)> = if at_specs.is_empty() {
                vec![(0, Vec::new())]
            } else {
                at_specs.clone()
            };
            for (curve_i, (at_idx, assigns)) in eff_ats.iter().enumerate() {
                let mut x_rc = rc_means.clone();
                for (var, val) in assigns {
                    if let Some(j) = roccov_names.iter().position(|rn| rn.eq_ignore_ascii_case(var)) {
                        x_rc[j] = *val;
                    }
                }
                let (fprs, tprs) = build_curve(&theta, &x_rc);
                let label = if *at_idx > 0 {
                    format!("At {at_idx}")
                } else if eff_ats.len() == 1 {
                    var_legend_label(cls_name)
                } else {
                    format!("At {}", curve_i + 1)
                };
                let color = PALETTE[curve_i % PALETTE.len()];
                series.push(crate::graphics::Series {
                    label,
                    kind: crate::graphics::PlotKind::Line,
                    xs: fprs,
                    ys: tprs,
                });
                print_stat_tables(
                    cls_name,
                    Some((*at_idx, assigns.as_slice(), &x_rc)),
                    &theta,
                    &v_sub,
                    &x_rc,
                    color,
                    &mut overlays,
                );
            }
        } else {
            // Marginal parametric ROC curves (single or multiple classifiers)
            let empty_x: Vec<f64> = Vec::new();
            for (ci, cls_name) in selected_cls.iter().enumerate() {
                let (theta, v_sub) = extract_cls_params(cls_name)?;
                let base_lbl = var_legend_label(cls_name);
                let color = PALETTE[ci % PALETTE.len()];
                let (emp_x, emp_y) = compute_emp_roc(cls_name);
                series.push(crate::graphics::Series {
                    label: base_lbl.clone(),
                    kind: crate::graphics::PlotKind::Scatter,
                    xs: emp_x,
                    ys: emp_y,
                });
                let (fprs, tprs) = build_curve(&theta, &empty_x);
                series.push(crate::graphics::Series {
                    label: format!("{base_lbl} fit"),
                    kind: crate::graphics::PlotKind::Line,
                    xs: fprs,
                    ys: tprs,
                });
                print_stat_tables(cls_name, None, &theta, &v_sub, &empty_x, color, &mut overlays);
            }
        }

        if !norefline {
            series.push(crate::graphics::Series {
                label: "Reference".to_string(),
                kind: crate::graphics::PlotKind::Line,
                xs: vec![0.0, 1.0],
                ys: vec![0.0, 1.0],
            });
        }

        let mut svg = crate::graphics::render_twoway_svg(&series, "False-positive rate", &gopts)?;
        if !overlays.is_empty() {
            let show_legend = series.len() > 1;
            let extra_top = (if gopts.title.is_some() { 25.0 } else { 0.0 })
                + (if gopts.subtitle.is_some() { 18.0 } else { 0.0 });
            let extra_bot = (if show_legend { 30.0 } else { 0.0 })
                + (if gopts.note.is_some() { 18.0 } else { 0.0 });
            let h = 500.0 + extra_bot + if gopts.subtitle.is_some() { 18.0 } else { 0.0 };
            let ml = 75.0_f64;
            let mr = 30.0_f64;
            let mt = 30.0 + extra_top;
            let mb = 65.0 + extra_bot;
            let pw = 720.0 - ml - mr;
            let ph = h - mt - mb;
            let sx = |x: f64| ml + x.clamp(0.0, 1.0) * pw;
            let sy = |y: f64| mt + ph - y.clamp(0.0, 1.0) * ph;
            let mut extra = String::new();
            for (x, y, lo, hi, is_horiz, color) in &overlays {
                if lo.is_finite() && hi.is_finite() {
                    if *is_horiz {
                        let (x1, x2, py) = (sx(*lo), sx(*hi), sy(*y));
                        extra.push_str(&format!(
                            "<line x1=\"{x1:.2}\" y1=\"{py:.2}\" x2=\"{x2:.2}\" y2=\"{py:.2}\" stroke=\"{color}\" stroke-width=\"1.8\"/>\n"
                        ));
                    } else {
                        let (px, y1, y2) = (sx(*x), sy(*lo), sy(*hi));
                        extra.push_str(&format!(
                            "<line x1=\"{px:.2}\" y1=\"{y1:.2}\" x2=\"{px:.2}\" y2=\"{y2:.2}\" stroke=\"{color}\" stroke-width=\"1.8\"/>\n"
                        ));
                    }
                }
                if x.is_finite() && y.is_finite() {
                    extra.push_str(&format!(
                        "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"4.2\" fill=\"{color}\" stroke=\"#ffffff\" stroke-width=\"1\"/>\n",
                        sx(*x),
                        sy(*y)
                    ));
                }
            }
            if let Some(pos) = svg.rfind("</svg>") {
                svg.insert_str(pos, &extra);
            }
        }
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(rocregplot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_qnorm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        let Some(vname) = names.first() else {
            return Err(rc_err(198, "qnorm requires a variable name"));
        };
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset loaded"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let vidx = ds
            .variable_index(vname)
            .ok_or_else(|| rc_err(111, format!("variable {vname} not found")))?;
        let mut vals: Vec<f64> = Vec::new();
        for (i, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            if let Some(v) = ds.rows[i][vidx].as_number() {
                if v.is_finite() {
                    vals.push(v);
                }
            }
        }
        if vals.len() < 2 {
            return Err(rc_err(2001, "insufficient observations for qnorm"));
        }
        vals.sort_by(|a, b| a.total_cmp(b));
        let n = vals.len();
        let mean = vals.iter().sum::<f64>() / (n as f64);
        let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / ((n - 1) as f64);
        let sd = var.sqrt();
        let mut xs = Vec::with_capacity(n);
        for i in 0..n {
            let p = ((i + 1) as f64) / ((n + 1) as f64);
            xs.push(mean + sd * normal_inv_cdf(p));
        }
        let lo = xs.first().copied().unwrap_or(0.0).min(vals[0]);
        let hi = xs.last().copied().unwrap_or(1.0).max(vals[n - 1]);
        let series = vec![
            crate::graphics::Series {
                label: vname.clone(),
                kind: crate::graphics::PlotKind::Scatter,
                xs,
                ys: vals,
            },
            crate::graphics::Series {
                label: "Normal".to_string(),
                kind: crate::graphics::PlotKind::Line,
                xs: vec![lo, hi],
                ys: vec![lo, hi],
            },
        ];
        let mut gopts = crate::graphics::GraphOptions::default();
        let mut save_path: Option<(String, bool)> = None;
        let mut name_opt: Option<String> = None;
        for opt in split_option_tokens(opts_str) {
            if let Some(v) = parse_paren_option(&opt, &["title"]) {
                gopts.title = Some(strip_quotes(v.trim()).to_string());
            } else if let Some(v) = parse_paren_option(&opt, &["name"]) {
                let (nm, _) = split_comma(&v);
                name_opt = Some(nm.trim().to_string());
            } else if let Some(v) = parse_paren_option(&opt, &["saving"]) {
                let (fnm, fopts) = split_comma(&v);
                save_path = Some((
                    strip_quotes(fnm.trim()).to_string(),
                    fopts.to_ascii_lowercase().contains("replace"),
                ));
            }
        }
        gopts.ytitle = Some(vname.clone());
        let svg = crate::graphics::render_twoway_svg(&series, "Inverse Normal", &gopts)?;
        if let Some(nm) = name_opt {
            if !nm.is_empty() {
                self.named_graphs.insert(nm, svg.clone());
            }
        }
        if let Some((fnm, replace)) = save_path {
            let mut path = self.resolve_path(&fnm)?;
            if path.extension().is_none() {
                path.set_extension("svg");
            }
            if path.exists() && !replace {
                return Err(rc_err(
                    602,
                    format!("file {} already exists; specify replace", path.display()),
                ));
            }
            if let Some(parent) = path.parent() {
                if !parent.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(parent);
                }
            }
            fs::write(&path, &svg)
                .map_err(|e| format!("could not write {}: {e}", path.display()))?;
        }
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(qnorm graph rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::scope_svg_ids;

    #[test]
    fn scope_svg_ids_respects_attribute_boundary() {
        let src = r##"<g data-id="keep"><clipPath id="clip0"></clipPath><rect clip-path="url(#clip0)" xlink:href="#clip0"/></g>"##;
        let got = scope_svg_ids(src, "gc0_");
        assert!(got.contains(r#"data-id="keep""#), "unexpected rewrite: {got}");
        assert!(got.contains(r#"id="gc0_clip0""#), "missing id rewrite: {got}");
        assert!(got.contains("url(#gc0_clip0)"), "missing url rewrite: {got}");
        assert!(got.contains(r##"xlink:href="#gc0_clip0""##), "missing href rewrite: {got}");
    }
}
