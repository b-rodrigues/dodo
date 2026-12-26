use super::*;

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
) -> Result<(f64, f64, f64, Vec<Option<f64>>, Vec<Option<f64>>), String> {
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

impl Interpreter {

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
            } else if let Some(inner) = parse_paren_option(&opt, &["xline", "xlin"]) {
                let (vals_part, _) = split_comma(&inner);
                for tok in vals_part.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        gopts.xlines.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["m", "msymbol", "msym"]) {
                let m = inner.trim().to_ascii_lowercase();
                if m == "none" || m == "i" {
                    gopts.hide_markers = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["xlabel", "xlab", "xla"]) {
                let (vals_part, _) = split_comma(&inner);
                let parsed = Self::parse_graph_numlist(&vals_part);
                if !parsed.is_empty() {
                    gopts.xticks = Some(parsed);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["xmtick", "xmti"]) {
                let (vals_part, _) = split_comma(&inner);
                let parsed = Self::parse_graph_numlist(&vals_part);
                if !parsed.is_empty() {
                    gopts.xmticks = Some(parsed);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["ylabel", "ylab", "yla"]) {
                let (vals_part, _) = split_comma(&inner);
                let parsed = Self::parse_graph_numlist(&vals_part);
                if !parsed.is_empty() {
                    gopts.yticks = Some(parsed);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["base"]) {
                if let Ok(v) = inner.trim().parse::<f64>() {
                    gopts.base = Some(v);
                }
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

    pub(super) fn exec_histogram(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&var_str);
        let Some(var) = tokens.first() else {
            return Err("histogram requires a variable name".to_string());
        };
        let (gopts, saving) = self.parse_graph_options(opts_str);
        let (svg, meta) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::graphics::render_histogram_svg(ds, var, &mask, &gopts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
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
        self.last_graph_svg = Some(svg);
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
                for opt in split_option_tokens(l_opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["degree", "deg"]) {
                        deg = inner.trim().parse::<usize>().unwrap_or(0);
                    } else if let Some(inner) = parse_paren_option(&opt, &["bwidth", "bw"]) {
                        bw_opt = inner.trim().parse::<f64>().ok();
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "k"]) {
                        kern = inner.trim().to_ascii_lowercase();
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
                    let bw = bw_opt.unwrap_or(0.2 * rng);
                    let ng = xs.len().min(50).max(2);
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
                    all_series.push(crate::graphics::Series {
                        label: "lpoly smooth".to_string(),
                        kind: crate::graphics::PlotKind::Line,
                        xs: gxs,
                        ys: gys,
                    });
                }
                continue;
            }
            has_non_kdensity = true;
            let mut kind = match ptype_low.as_str() {
                "scatter" | "sc" => crate::graphics::PlotKind::Scatter,
                "line" => crate::graphics::PlotKind::Line,
                "connected" | "con" | "conn" => crate::graphics::PlotKind::Connected,
                "bar" => crate::graphics::PlotKind::Bar,
                _ => {
                    if self.options.allow_gui_noop {
                        if !quiet {
                            println!("[dodo] skipping unsupported twoway plot type: {ptype}");
                        }
                        return Ok(());
                    }
                    return Err(format!(
                        "twoway plot type '{ptype}' is not supported (supported: scatter, line, connected, bar; pass --allow-gui-noop to skip)"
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
                    layer_style.color = crate::graphics::parse_stata_color(&inner);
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
        self.last_graph_svg = Some(svg);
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
                    self.last_graph_svg = Some(svg);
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
            self.last_graph_svg = Some(svg);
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
        // Fan & Gijbels (1996) rule-of-thumb bandwidth per [R] lpoly eq. (3):
        // fit global polynomial of degree p_eff + 3 (using p_eff = p+1 when p is even)
        // with trimming indicator w0 on [min + 0.05*range, max - 0.05*range].
        let bw = bw_opt.unwrap_or_else(|| {
            let p_eff = if degree % 2 == 0 { degree + 1 } else { degree };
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
            let mut sum_d2 = 0.0;
            let deriv_order = (p_eff + 1).min(q);
            let sd_pow = xsd.powi(deriv_order as i32);
            for i in 0..n {
                let z = (xs[i] - xmean) / xsd;
                let mut pred = 0.0;
                let mut zp = 1.0;
                for j in 0..cols {
                    pred += beta[j] * zp;
                    zp *= z;
                }
                rss += (ys[i] - pred).powi(2);
                if xs[i] >= w0_lo && xs[i] <= w0_hi {
                    let mut d = 0.0;
                    for j in deriv_order..cols {
                        let mut fac = 1.0;
                        for k in 0..deriv_order {
                            fac *= (j - k) as f64;
                        }
                        d += beta[j] * fac * z.powi((j - deriv_order) as i32);
                    }
                    let d_orig = d / sd_pow;
                    sum_d2 += d_orig * d_orig;
                }
            }
            let sigma2 = (rss / ((n - cols).max(1) as f64)).max(1e-12);
            let c_kp = match (kernel.as_str(), p_eff) {
                ("epanechnikov" | "epan", 1) => 0.76866,
                ("epanechnikov" | "epan", 3) => 1.45037,
                ("epan2", 1) => 1.71877,
                ("epan2", 3) => 3.24313,
                ("gaussian" | "normal", 1) => 0.77639,
                ("gaussian" | "normal", 3) => 1.16018,
                _ => 1.0,
            };
            if sum_d2 > 1e-18 {
                c_kp * (sigma2 * (w0_hi - w0_lo) / sum_d2).powf(1.0 / ((2 * p_eff + 3) as f64))
            } else {
                0.2 * rng
            }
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
            self.last_graph_svg = Some(svg);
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
            for i in 0..n {
                let yj = x_mat[i][j];
                for a in 0..q {
                    let xa = x_mat[i][other_cols[a]];
                    xty[a] += xa * yj;
                    for b in 0..q {
                        xtx[a][b] += xa * x_mat[i][other_cols[b]];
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
        let n_rows = (indices.len() + cols - 1) / cols;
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
                for b in 0..q { xtx[a][b] += xa * get(b); }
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
    ) -> Result<(String, usize, f64, f64, f64, usize, usize, usize), String> {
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
    ) -> Result<(String, usize, f64, f64, f64, usize, usize, usize), String> {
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
                    'h' => {
                        if x.len() >= 3 {
                            let mut out = x.clone();
                            for i in 1..x.len() - 1 {
                                out[i] = 0.25 * x[i - 1] + 0.5 * x[i] + 0.25 * x[i + 1];
                            }
                            x = out;
                        }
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
            if s.len() % 2 == 0 { 0.5 * (s[m - 1] + s[m]) } else { s[m] }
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
        let (_, opts_str) = split_comma(rest);
        let (gopts, saving) = self.parse_graph_options(opts_str);
        let (xs, ys): (Vec<f64>, Vec<f64>) = if let Some(b) = self.r_matrices.get("b") {
            ((1..=b.cols).map(|i| i as f64).collect(), b.data.clone())
        } else if let Some(ref fit) = self.last_regression {
            ((1..=fit.coefs.len()).map(|i| i as f64).collect(), fit.coefs.clone())
        } else if let Some(b) = self.e_matrices.get("b") {
            ((1..=b.cols).map(|i| i as f64).collect(), b.data.clone())
        } else {
            return Err(crate::errors::rc_err(301, "previous command was not margins"));
        };
        let series = vec![crate::graphics::Series {
            label: "Margins".to_string(),
            kind: crate::graphics::PlotKind::Connected,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, "Factor", &gopts)?;
        if !quiet {
            if let Some(Cell::String(mv)) = self.r_results.get("margin_vars") {
                if !mv.is_empty() {
                    println!("Variables that uniquely identify margins: {mv}");
                }
            }
        }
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
            for i in 0..chars.len() {
                if chars[i] == '=' {
                    while norm.ends_with(' ') {
                        norm.pop();
                    }
                    norm.push('=');
                } else if chars[i] == ' ' && norm.ends_with('=') {
                    continue;
                } else {
                    norm.push(chars[i]);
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
            for j in 0..k_rc {
                g.push(phi * x_rc[j]);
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
            for j in 0..k_rc {
                g.push(fac * x_rc[j]);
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
                                 at_tag: Option<(usize, &[(String, f64)], &[f64])>,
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
}
