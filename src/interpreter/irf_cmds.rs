//! Frequentist `irf` command suite for `dsge` and `dsgenl`.
//! Supports: `set`, `create`, `table`, `ctable`, `graph`, `cgraph`, `ograph`, `dir`, `describe`, `drop`.

use super::*;
use crate::output::println;
use crate::dsge::{compute_irfs, delta_method_vcov};
use crate::interpreter::parser::{parse_paren_option, split_comma, split_names, split_option_tokens, split_word};
use crate::regression::normal_inv_cdf;

pub(super) type IrfGrid = Vec<Vec<Vec<(f64, f64)>>>;

#[derive(Debug, Clone)]
pub(super) struct FreqIrfSet {
    #[allow(dead_code)]
    pub name: String,
    pub impulses: Vec<String>,
    pub responses: Vec<String>,
    pub steps: usize,
    pub clevel: f64,
    /// `irf[imp_idx][resp_idx][step]` -> `(mean, se)`
    pub irf: IrfGrid,
    pub oirf: Option<IrfGrid>,
    pub cirf: Option<IrfGrid>,
    pub coirf: Option<IrfGrid>,
}

fn ensure_irf_ext(raw: &str) -> String {
    let t = raw.trim().trim_matches('"');
    if t.to_ascii_lowercase().ends_with(".irf") {
        t.to_string()
    } else {
        format!("{t}.irf")
    }
}

fn parse_paren_groups(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0usize;
    let mut start = None;
    for (idx, ch) in s.char_indices() {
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
                    if let Some(st) = start.take() {
                        out.push(s[st..idx].trim().to_string());
                    }
                }
            }
            _ => {}
        }
    }
    out
}

pub(super) type IrfPanelData = (String, Vec<(f64, f64, f64)>);

pub(super) fn render_multi_panel_irf_svg(
    panels: &[IrfPanelData],
    yrescale: bool,
    show_ci: bool,
    title: &str,
) -> String {
    if panels.is_empty() {
        return "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"640\" height=\"420\"></svg>".to_string();
    }
    let n_p = panels.len();
    let cols = if n_p == 1 {
        1
    } else if n_p <= 4 {
        2
    } else {
        3
    };
    let rows = n_p.div_ceil(cols);
    let pw = 240.0_f64;
    let ph = 180.0_f64;
    let pad = 20.0_f64;
    let top_hdr = 28.0_f64;
    let w = (cols as f64) * pw + ((cols + 1) as f64) * pad;
    let h = (rows as f64) * ph + ((rows + 1) as f64) * pad + top_hdr;

    let mut g_min = f64::INFINITY;
    let mut g_max = f64::NEG_INFINITY;
    for (_, pts) in panels {
        for &(m, lo, hi) in pts {
            if show_ci {
                if lo.is_finite() { g_min = g_min.min(lo); }
                if hi.is_finite() { g_max = g_max.max(hi); }
            }
            if m.is_finite() {
                g_min = g_min.min(m);
                g_max = g_max.max(m);
            }
        }
    }
    if !g_min.is_finite() || !g_max.is_finite() {
        g_min = -1.0;
        g_max = 1.0;
    }

    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.0}\" height=\"{h:.0}\" viewBox=\"0 0 {w:.0} {h:.0}\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n\
         <text x=\"{:.1}\" y=\"19\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#1a202c\">{}</text>\n",
        w / 2.0,
        xml_esc(title)
    );

    for (idx, (ptitle, pts)) in panels.iter().enumerate() {
        let col = idx % cols;
        let row = idx / cols;
        let x0 = pad + (col as f64) * (pw + pad);
        let y0 = top_hdr + pad + (row as f64) * (ph + pad);
        let ax_l = x0 + 38.0;
        let ax_r = x0 + pw - 10.0;
        let ax_t = y0 + 24.0;
        let ax_b = y0 + ph - 26.0;
        let plot_w = ax_r - ax_l;
        let plot_h = ax_b - ax_t;

        let (mut ymin, mut ymax) = if yrescale {
            let mut mn = f64::INFINITY;
            let mut mx = f64::NEG_INFINITY;
            for &(m, lo, hi) in pts {
                if show_ci {
                    if lo.is_finite() { mn = mn.min(lo); }
                    if hi.is_finite() { mx = mx.max(hi); }
                }
                if m.is_finite() {
                    mn = mn.min(m);
                    mx = mx.max(m);
                }
            }
            if !mn.is_finite() || !mx.is_finite() { (-1.0, 1.0) } else { (mn, mx) }
        } else {
            (g_min, g_max)
        };
        if (ymax - ymin).abs() < 1e-12 {
            ymin -= 0.5;
            ymax += 0.5;
        } else {
            let margin = 0.08 * (ymax - ymin);
            ymin -= margin;
            ymax += margin;
        }

        let max_s = (pts.len().saturating_sub(1)).max(1) as f64;
        let sx = |s: usize| ax_l + (s as f64 / max_s) * plot_w;
        let sy = |v: f64| ax_b - ((v - ymin) / (ymax - ymin)) * plot_h;

        svg.push_str(&format!(
            "<rect x=\"{ax_l:.1}\" y=\"{ax_t:.1}\" width=\"{plot_w:.1}\" height=\"{plot_h:.1}\" fill=\"none\" stroke=\"#cbd5e0\" stroke-width=\"1\"/>\n\
             <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#2d3748\">{}</text>\n",
            (ax_l + ax_r) / 2.0,
            y0 + 15.0,
            xml_esc(ptitle)
        ));

        if ymin <= 0.0 && ymax >= 0.0 {
            let zy = sy(0.0);
            svg.push_str(&format!(
                "<line x1=\"{ax_l:.1}\" y1=\"{zy:.1}\" x2=\"{ax_r:.1}\" y2=\"{zy:.1}\" stroke=\"#a0aec0\" stroke-dasharray=\"3,3\" stroke-width=\"0.8\"/>\n"
            ));
        }
        if show_ci && pts.len() >= 2 {
            let mut poly = Vec::with_capacity(pts.len() * 2);
            for (s, &(_, _, hi)) in pts.iter().enumerate() {
                if hi.is_finite() {
                    poly.push(format!("{:.1},{:.1}", sx(s), sy(hi)));
                }
            }
            for (s, &(_, lo, _)) in pts.iter().enumerate().rev() {
                if lo.is_finite() {
                    poly.push(format!("{:.1},{:.1}", sx(s), sy(lo)));
                }
            }
            if poly.len() >= 3 {
                svg.push_str(&format!(
                    "<polygon points=\"{}\" fill=\"#90cdf4\" fill-opacity=\"0.35\" stroke=\"none\"/>\n",
                    poly.join(" ")
                ));
            }
        }
        let line_pts: Vec<String> = pts
            .iter()
            .enumerate()
            .filter(|(_, &(m, _, _))| m.is_finite())
            .map(|(s, &(m, _, _))| format!("{:.1},{:.1}", sx(s), sy(m)))
            .collect();
        if line_pts.len() >= 2 {
            svg.push_str(&format!(
                "<polyline fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1.8\" points=\"{}\"/>\n",
                line_pts.join(" ")
            ));
        }
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"8\" fill=\"#4a5568\">{ymax:.2}</text>\n\
             <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"8\" fill=\"#4a5568\">{ymin:.2}</text>\n\
             <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"8\" fill=\"#4a5568\">0</text>\n\
             <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"8\" fill=\"#4a5568\">{max_s:.0}</text>\n",
            ax_l - 4.0,
            ax_t + 8.0,
            ax_l - 4.0,
            ax_b,
            ax_l,
            ax_b + 12.0,
            ax_r,
            ax_b + 12.0
        ));
    }
    svg.push_str("</svg>\n");
    svg
}

pub(super) fn render_overlay_irf_svg(
    series: &[(String, Vec<f64>)],
    title: &str,
) -> String {
    let colors = ["#1a476f", "#c53030", "#2f855a", "#d69e2e", "#6b46c1", "#2b6cb0"];
    let w = 640.0_f64;
    let h = 420.0_f64;
    let ax_l = 64.0_f64;
    let ax_r = 610.0_f64;
    let ax_t = 44.0_f64;
    let ax_b = 356.0_f64;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    let mut max_s = 1usize;
    for (_, vals) in series {
        max_s = max_s.max(vals.len().saturating_sub(1));
        for &v in vals {
            if v.is_finite() {
                ymin = ymin.min(v);
                ymax = ymax.max(v);
            }
        }
    }
    if !ymin.is_finite() || !ymax.is_finite() {
        ymin = -1.0;
        ymax = 1.0;
    } else if (ymax - ymin).abs() < 1e-12 {
        ymin -= 0.5;
        ymax += 0.5;
    } else {
        let mg = 0.08 * (ymax - ymin);
        ymin -= mg;
        ymax += mg;
    }
    let sx = |s: usize| ax_l + (s as f64 / (max_s.max(1) as f64)) * (ax_r - ax_l);
    let sy = |v: f64| ax_b - ((v - ymin) / (ymax - ymin)) * (ax_b - ax_t);
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.0}\" height=\"{h:.0}\" viewBox=\"0 0 {w:.0} {h:.0}\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n\
         <text x=\"{:.1}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"13\" fill=\"#1a202c\">{}</text>\n\
         <rect x=\"{ax_l:.1}\" y=\"{ax_t:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"none\" stroke=\"#cbd5e0\" stroke-width=\"1\"/>\n",
        w / 2.0,
        xml_esc(title),
        ax_r - ax_l,
        ax_b - ax_t
    );
    for (idx, (lbl, vals)) in series.iter().enumerate() {
        let color = colors[idx % colors.len()];
        let pts: Vec<String> = vals
            .iter()
            .enumerate()
            .filter(|(_, v)| v.is_finite())
            .map(|(s, &v)| format!("{:.1},{:.1}", sx(s), sy(v)))
            .collect();
        if pts.len() >= 2 {
            svg.push_str(&format!(
                "<polyline fill=\"none\" stroke=\"{color}\" stroke-width=\"2\" points=\"{}\"/>\n",
                pts.join(" ")
            ));
        }
        let ly = 382.0 + ((idx / 3) as f64) * 16.0;
        let lx = 90.0 + ((idx % 3) as f64) * 180.0;
        svg.push_str(&format!(
            "<line x1=\"{lx:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{color}\" stroke-width=\"2\"/>\n\
             <text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#2d3748\">{}</text>\n",
            ly - 3.0,
            lx + 18.0,
            ly - 3.0,
            lx + 24.0,
            ly,
            xml_esc(lbl)
        ));
    }
    svg.push_str("</svg>\n");
    svg
}

fn xml_esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

pub(in crate::interpreter) fn extract_top_level_paren_groups(s: &str) -> Result<Vec<&str>, String> {
    let mut out = Vec::new();
    let bytes = s.as_bytes();
    let mut i = 0usize;
    let mut in_quote = false;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'"' {
            in_quote = !in_quote;
            i += 1;
            continue;
        }
        if !in_quote && b == b'(' {
            let start = i + 1;
            let mut depth = 1usize;
            i += 1;
            let mut found = None;
            while i < bytes.len() {
                let c = bytes[i];
                if c == b'"' {
                    in_quote = !in_quote;
                } else if !in_quote {
                    if c == b'(' {
                        depth += 1;
                    } else if c == b')' {
                        depth -= 1;
                        if depth == 0 {
                            found = Some(i);
                            break;
                        }
                    }
                }
                i += 1;
            }
            let Some(end) = found else {
                return Err(rc_err(198, "unbalanced parentheses in irf cgraph"));
            };
            out.push(&s[start..end]);
            i = end + 1;
            continue;
        }
        i += 1;
    }
    Ok(out)
}

impl Interpreter {
    pub(super) fn exec_irf(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_word(rest.trim());
        let (sub, after_owned) = if let Some((s, o)) = sub_raw.split_once(',') {
            (s, format!(",{o} {after}"))
        } else {
            (sub_raw, after.to_string())
        };
        match sub.to_ascii_lowercase().as_str() {
            "set" => self.exec_irf_set(&after_owned, quiet),
            "create" => {
                if self.last_xtvar.is_some()
                    && matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "xtvar")
                {
                    self.exec_xt_irf_create(&after_owned, quiet)
                } else {
                    self.exec_irf_create(&after_owned, quiet)
                }
            }
            "table" => self.exec_irf_table(&after_owned, quiet),
            "ctable" => self.exec_irf_table(&after_owned, quiet),
            "graph" => {
                let want_xt = if !self.xt_irf_sets.is_empty() {
                    let (_, o_raw) = split_comma(after_owned.trim());
                    let req = split_option_tokens(o_raw)
                        .into_iter()
                        .find_map(|tok| parse_paren_option(&tok, &["irf"]));
                    match req {
                        Some(nm) => {
                            let names = split_names(&nm);
                            names.iter().any(|n| self.xt_irf_sets.contains_key(n))
                                || self.irf_store.values().all(HashMap::is_empty)
                        }
                        None => {
                            matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "xtvar")
                                || self.irf_store.values().all(HashMap::is_empty)
                        }
                    }
                } else {
                    false
                };
                if want_xt {
                    self.exec_xt_irf_graph(&after_owned)
                } else {
                    self.exec_irf_graph(&after_owned, quiet)
                }
            }
            "cgraph" => {
                let want_xt = if !self.xt_irf_sets.is_empty() {
                    let (main_cg, _) = split_comma(after_owned.trim());
                    let groups = extract_top_level_paren_groups(main_cg)?;
                    let mut irf_names: Vec<&str> = Vec::new();
                    for g in groups {
                        let (spec_part, _) = split_comma(g);
                        if let Some(first) = spec_part.split_whitespace().next() {
                            irf_names.push(first);
                        }
                    }
                    if !irf_names.is_empty() {
                        let any_xt = irf_names.iter().any(|nm| self.xt_irf_sets.contains_key(*nm));
                        let any_std = irf_names.iter().any(|nm| {
                            self.irf_store.values().any(|b| b.contains_key(*nm))
                        });
                        any_xt || !any_std
                    } else {
                        matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "xtvar")
                            || self.irf_store.values().all(HashMap::is_empty)
                    }
                } else {
                    false
                };
                if want_xt {
                    self.exec_xt_irf_cgraph(&after_owned)
                } else {
                    self.exec_irf_graph(&after_owned, quiet)
                }
            }
            "ograph" => self.exec_irf_ograph(&after_owned, quiet),
            "dir" => self.exec_irf_dir(quiet),
            "describe" | "des" | "d" => self.exec_irf_describe(&after_owned, quiet),
            "drop" => self.exec_irf_drop(&after_owned),
            "" => Err(rc_err(198, "irf requires a subcommand")),
            other => Err(rc_err(198, format!("irf subcommand '{other}' is not implemented"))),
        }
    }

    fn exec_irf_set(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let replace = split_option_tokens(opts)
            .iter()
            .any(|t| t.eq_ignore_ascii_case("replace"));
        let fname = main.trim();
        if fname.is_empty() {
            self.active_irf_file = None;
            return Ok(());
        }
        let file = ensure_irf_ext(fname);
        let path = self.resolve_path(&file)?;
        let exists = self.irf_store.contains_key(&file) || path.exists();
        if !exists || replace {
            let _ = fs::write(&path, b"irf\n");
            self.irf_store.insert(file.clone(), HashMap::new());
            if !quiet {
                println!("(file {file} created)");
            }
        }
        self.active_irf_file = Some(path);
        self.active_irf_key = Some(file.clone());
        if !quiet {
            println!("(file {file} now active)");
        }
        Ok(())
    }

    fn exec_irf_create(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (name_raw, opts_raw) = split_comma(rest.trim());
        let irf_name = name_raw.trim().to_string();
        if irf_name.is_empty() {
            return Err(rc_err(198, "irf create requires an irfname"));
        }
        let mut steps = 8usize;
        let mut level = self.level;
        let mut replace = false;
        let mut set_file: Option<(String, bool)> = None;
        for tok in split_option_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["step", "steps"]) {
                steps = inner.trim().parse::<usize>().unwrap_or(8);
            } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            } else if let Some(inner) = parse_paren_option(&tok, &["set"]) {
                let (fnm, sub) = split_comma(&inner);
                set_file = Some((
                    ensure_irf_ext(fnm),
                    sub.to_ascii_lowercase().contains("replace"),
                ));
            }
        }
        if let Some((file, rep)) = set_file {
            let set_arg = if rep {
                format!("{file}, replace")
            } else {
                file
            };
            self.exec_irf_set(&set_arg, quiet)?;
        }
        let key = self
            .active_irf_key
            .clone()
            .ok_or_else(|| rc_err(198, "no active IRF file; use irf set"))?;

        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last DSGE estimation results not found"))?;
        let ns = est.model.n_shock();
        let ny = est.model.n_control();
        let nx = est.model.n_state();
        let nvar = ny + nx;
        let (vals, vcov) = delta_method_vcov(&est, |_th, sol| {
            let irfs = compute_irfs(&est.model, sol, steps);
            let mut flat = Vec::with_capacity(ns * nvar * (steps + 1));
            for shock_irfs in irfs.iter().take(ns) {
                for var_irf in shock_irfs.iter().take(nvar) {
                    flat.extend_from_slice(var_irf);
                }
            }
            flat
        })?;
        let mut irf_3d = vec![vec![vec![(0.0, 0.0); steps + 1]; nvar]; ns];
        let mut idx = 0usize;
        for shock_row in irf_3d.iter_mut().take(ns) {
            for var_row in shock_row.iter_mut().take(nvar) {
                for slot in var_row.iter_mut().take(steps + 1) {
                    let m = vals[idx];
                    let se = if vcov[idx][idx] > 1e-24 {
                        vcov[idx][idx].sqrt()
                    } else {
                        0.0
                    };
                    *slot = (m, se);
                    idx += 1;
                }
            }
        }
        let mut responses = est.model.controls.clone();
        responses.extend(est.model.states.iter().cloned());
        let iset = FreqIrfSet {
            name: irf_name.clone(),
            impulses: est.model.shocks.clone(),
            responses,
            steps,
            clevel: level,
            irf: irf_3d,
            oirf: None,
            cirf: None,
            coirf: None,
        };
        let bucket = self.irf_store.entry(key.clone()).or_default();
        if replace && !bucket.contains_key(&irf_name) && !quiet {
            println!("(irfname {irf_name} not found in {key})");
        }
        bucket.insert(irf_name, iset);
        if !quiet {
            println!("(file {key} updated)");
        }
        Ok(())
    }

    fn exec_irf_dir(&self, quiet: bool) -> Result<(), String> {
        if !quiet {
            if let Some(ref key) = self.active_irf_key {
                if let Some(bucket) = self.irf_store.get(key) {
                    let mut names: Vec<&String> = bucket.keys().collect();
                    names.sort();
                    for nm in names {
                        println!("  {nm}");
                    }
                }
            }
        }
        Ok(())
    }

    fn exec_irf_describe(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let want = rest.trim();
        let Some(ref key) = self.active_irf_key else {
            return Err(rc_err(198, "no active IRF file"));
        };
        if !quiet {
            if let Some(bucket) = self.irf_store.get(key) {
                for (nm, iset) in bucket {
                    if !want.is_empty() && nm != want {
                        continue;
                    }
                    println!(
                        "{nm}: impulses=({}) responses=({}) steps={}",
                        iset.impulses.join(" "),
                        iset.responses.join(" "),
                        iset.steps
                    );
                }
            }
        }
        Ok(())
    }

    fn exec_irf_drop(&mut self, rest: &str) -> Result<(), String> {
        let names = split_names(rest);
        if let Some(ref key) = self.active_irf_key {
            if let Some(bucket) = self.irf_store.get_mut(key) {
                for nm in &names {
                    bucket.remove(nm);
                }
            }
        }
        for nm in &names {
            self.xt_irf_sets.remove(nm);
        }
        Ok(())
    }

    fn exec_irf_table(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (stat_raw, opts_raw) = split_comma(rest.trim());
        let stat = stat_raw.split_whitespace().next().unwrap_or("irf").to_ascii_lowercase();
        let mut irf_names = Vec::new();
        let mut impulses = Vec::new();
        let mut responses = Vec::new();
        for tok in split_option_tokens(opts_raw) {
            if let Some(inner) = parse_paren_option(&tok, &["irf"]) {
                irf_names = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["impulse", "imp"]) {
                impulses = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["response", "res"]) {
                responses = split_names(&inner);
            }
        }
        let key = self
            .active_irf_key
            .as_ref()
            .ok_or_else(|| rc_err(198, "no active IRF file"))?;
        let bucket = self
            .irf_store
            .get(key)
            .ok_or_else(|| rc_err(198, "no IRF results found"))?;
        if irf_names.is_empty() {
            let mut ks: Vec<String> = bucket.keys().cloned().collect();
            ks.sort();
            irf_names = ks;
        }
        if !quiet {
            for nm in &irf_names {
                let Some(iset) = bucket.get(nm) else { continue };
                let series = match stat.as_str() {
                    "oirf" => iset.oirf.as_ref().unwrap_or(&iset.irf),
                    "cirf" => iset.cirf.as_ref().unwrap_or(&iset.irf),
                    "coirf" => iset.coirf.as_ref().unwrap_or(&iset.irf),
                    _ => &iset.irf,
                };
                let imps = if impulses.is_empty() { iset.impulses.clone() } else { impulses.clone() };
                let resps = if responses.is_empty() { iset.responses.clone() } else { responses.clone() };
                let z = -normal_inv_cdf((1.0 - iset.clevel / 100.0) / 2.0);
                println!("Results from {nm}");
                println!("  step  {:>9}      Lower      Upper", stat.as_str());
                for imp in &imps {
                    let Some(ii) = iset.impulses.iter().position(|x| x == imp) else { continue };
                    for resp in &resps {
                        let Some(ri) = iset.responses.iter().position(|x| x == resp) else { continue };
                        println!("  impulse = {imp}, response = {resp}");
                        for (s, &(m, se)) in series[ii][ri].iter().enumerate() {
                            println!("  {:>4}  {:>9.5}  {:>9.5}  {:>9.5}", s, m, m - z * se, m + z * se);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn exec_irf_graph(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_raw) = split_comma(rest.trim());
        let mut irf_names = Vec::new();
        let mut impulses = Vec::new();
        let mut responses = Vec::new();
        let mut noci = false;
        let mut yrescale = false;
        let mut gname: Option<String> = None;
        let mut nodraw = false;
        for tok in split_option_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "noci" {
                noci = true;
            } else if low == "nodraw" {
                nodraw = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["irf"]) {
                irf_names = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["impulse", "imp"]) {
                impulses = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["response", "res"]) {
                responses = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["byopts"]) {
                if inner.to_ascii_lowercase().contains("yrescale") {
                    yrescale = true;
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["name"]) {
                let (nm, _) = split_comma(&inner);
                gname = Some(nm.trim().to_string());
            }
        }
        let key = self
            .active_irf_key
            .as_ref()
            .ok_or_else(|| rc_err(198, "no active IRF file"))?
            .clone();
        let bucket = self
            .irf_store
            .get(&key)
            .ok_or_else(|| rc_err(198, "no IRF results found"))?;
        if irf_names.is_empty() {
            let mut ks: Vec<String> = bucket.keys().cloned().collect();
            ks.sort();
            irf_names = ks;
        }
        let mut panels = Vec::new();
        for nm in &irf_names {
            let Some(iset) = bucket.get(nm) else { continue };
            let imps = if impulses.is_empty() { iset.impulses.clone() } else { impulses.clone() };
            let resps = if responses.is_empty() { iset.responses.clone() } else { responses.clone() };
            let z = -normal_inv_cdf((1.0 - iset.clevel / 100.0) / 2.0);
            for imp in &imps {
                let Some(ii) = iset.impulses.iter().position(|x| x == imp) else { continue };
                for resp in &resps {
                    let Some(ri) = iset.responses.iter().position(|x| x == resp) else { continue };
                    let pts: Vec<(f64, f64, f64)> = iset.irf[ii][ri]
                        .iter()
                        .map(|&(m, se)| (m, m - z * se, m + z * se))
                        .collect();
                    panels.push((format!("{nm}, {imp}, {resp}"), pts));
                }
            }
        }
        let svg = render_multi_panel_irf_svg(&panels, yrescale, !noci, "Impulse-response functions");
        if let Some(nm) = gname {
            self.named_graphs.insert(nm, svg.clone());
        }
        if !nodraw {
            self.last_graph_svg = Some(svg);
        }
        if !quiet {
            println!("(irf graph rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    fn exec_irf_ograph(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_raw) = split_comma(rest.trim());
        let mut gname: Option<String> = None;
        let mut nodraw = false;
        for tok in split_option_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "nodraw" {
                nodraw = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["name"]) {
                let (nm, _) = split_comma(&inner);
                gname = Some(nm.trim().to_string());
            }
        }
        let key = self
            .active_irf_key
            .as_ref()
            .ok_or_else(|| rc_err(198, "no active IRF file"))?
            .clone();
        let bucket = self
            .irf_store
            .get(&key)
            .ok_or_else(|| rc_err(198, "no IRF results found"))?;
        let mut series = Vec::new();
        for grp in parse_paren_groups(main) {
            let parts = split_names(&grp);
            if parts.len() < 3 {
                continue;
            }
            let (inm, imp, resp) = (&parts[0], &parts[1], &parts[2]);
            let Some(iset) = bucket.get(inm) else { continue };
            let Some(ii) = iset.impulses.iter().position(|x| x == imp) else { continue };
            let Some(ri) = iset.responses.iter().position(|x| x == resp) else { continue };
            let vals: Vec<f64> = iset.irf[ii][ri].iter().map(|&(m, _)| m).collect();
            series.push((format!("{inm}: irf of {imp} -> {resp}"), vals));
        }
        let svg = render_overlay_irf_svg(&series, "Overlay IRF");
        if let Some(nm) = gname {
            self.named_graphs.insert(nm, svg.clone());
        }
        if !nodraw {
            self.last_graph_svg = Some(svg);
        }
        if !quiet {
            println!("(irf ograph rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }
}
