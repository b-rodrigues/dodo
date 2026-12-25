use super::*;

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
            } else if let Some(inner) = parse_paren_option(&opt, &["xtitle", "xti"]) {
                gopts.xtitle = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ytitle", "yti"]) {
                gopts.ytitle = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (fname, sopts) = split_comma(&inner);
                let replace = sopts.to_ascii_lowercase().contains("replace");
                saving = Some((strip_quotes(fname.trim()).to_string(), replace));
            }
        }
        (gopts, saving)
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
        } else {
            let (main, opts) = split_comma(trimmed);
            layers.push(main.trim().to_string());
            trailing_opts = opts.trim().to_string();
        }

        let (gopts, saving) = self.parse_graph_options(&trailing_opts);
        let mut all_series = Vec::new();
        let mut x_label = String::new();

        for layer in &layers {
            let (l_main, _l_opts) = split_comma(layer);
            let (ptype, l_rest) = split_word(l_main.trim());
            let kind = match ptype.to_ascii_lowercase().as_str() {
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
                x_label = ds.variables[x_col].name.clone();
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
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
                all_series.push(crate::graphics::Series {
                    label: ds.variables[y_col].name.clone(),
                    kind,
                    xs,
                    ys,
                });
            }
        }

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
}
