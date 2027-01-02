#![allow(clippy::needless_range_loop)]
//! Unified `[ST]` postestimation dispatchers: `predict`, `stcurve`, `estat gofplot`.

use crate::graphics::{GraphOptions, PlotKind, Series};
use crate::interpreter::{
    parse_numlist, parse_paren_option, rc_err, split_comma, split_option_tokens, Interpreter,
};
use crate::output::println;
use crate::st::{eval_dist, render_st_svg, StModelState};

fn parse_at_assignments(raw: &str) -> Vec<(String, Vec<f64>)> {
    let mut out = Vec::new();
    let s = raw.trim();
    if s.is_empty() {
        return out;
    }
    // Handle `var=(0 1)`, `var=(20(10)50)`, `var=5`
    let mut i = 0;
    let bytes = s.as_bytes();
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        // Skip `(mean)` / `(zero)` / `(p75)` prefix if present
        if bytes[i] == b'(' {
            if let Some(end) = s[i..].find(')') {
                i += end + 1;
                continue;
            }
        }
        let start = i;
        while i < bytes.len() && bytes[i] != b'=' && !bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let var = s[start..i].trim().to_string();
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'=' {
            if !var.is_empty() && !var.starts_with('_') {
                out.push((var, Vec::new()));
            }
            continue;
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i < bytes.len() && bytes[i] == b'(' {
            let mut depth = 0i32;
            let vs = i + 1;
            while i < bytes.len() {
                if bytes[i] == b'(' {
                    depth += 1;
                } else if bytes[i] == b')' {
                    depth -= 1;
                    if depth == 0 {
                        let inner = &s[vs..i];
                        i += 1;
                        let vals: Vec<f64> = parse_numlist(inner)
                            .unwrap_or_default()
                            .into_iter()
                            .filter_map(|x| x.parse::<f64>().ok())
                            .collect();
                        if !vals.is_empty() {
                            out.push((var, vals));
                        }
                        break;
                    }
                }
                i += 1;
            }
        } else {
            let vs = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if let Ok(v) = s[vs..i].parse::<f64>() {
                out.push((var, vec![v]));
            }
        }
    }
    out
}

impl Interpreter {
    /// Unified `predict` dispatcher for active `[ST]` models (`stcox`, `streg`, `stcrreg`).
    pub(in crate::interpreter) fn exec_st_predict(&mut self, rest: &str) -> Result<bool, String> {
        let Some(model) = self.last_st_model.clone() else {
            return Ok(false);
        };
        match model {
            StModelState::Stcox(ref m) => self.exec_stcox_predict(m, rest)?,
            StModelState::Streg(ref m) => self.exec_streg_predict(m, rest)?,
            StModelState::Stcrreg(ref m) => self.exec_stcrreg_predict(m, rest)?,
            StModelState::Stintreg(ref m) => self.exec_stintreg_predict(m, rest)?,
            StModelState::Stintcox(ref m) => self.exec_stintcox_predict(m, rest)?,
            StModelState::Stmgintcox(ref m) => self.exec_stmgintcox_predict(m, rest)?,
        }
        Ok(true)
    }

    /// Unified `stcurve` for `[ST]` models (`stcox`, `streg`, `stcrreg`, `stintreg`, `stintcox`, `stmgintcox`).
    pub(in crate::interpreter) fn exec_stcurve_st(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let model = self
            .last_st_model
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_main, options) = split_comma(rest);
        let mut func = "survival".to_string();
        let mut has_at = false;
        let mut at_specs: Vec<(String, Vec<f64>)> = Vec::new();
        let mut at_groups: Vec<Vec<(String, f64)>> = Vec::new();
        let mut range_opt: Option<(f64, f64)> = None;
        let mut title: Option<String> = None;
        let mut alpha1 = false;
        let mut unconditional = false;
        let mut sepevents = false;
        let mut attmeans = false;
        let mut atframe_name: Option<String> = None;
        let mut event_opt: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "survival" | "surv" | "s" => func = "survival".to_string(),
                "hazard" | "haz" | "h" => func = "hazard".to_string(),
                "cumhaz" | "cumh" => func = "cumhaz".to_string(),
                "cif" => func = "cif".to_string(),
                "alpha1" => alpha1 = true,
                "unconditional" => unconditional = true,
                "sepevents" => sepevents = true,
                "attmeans" => attmeans = true,
                _ => {
                    if let Some(inner) = parse_paren_option(&opt, &["atframe"]) {
                        atframe_name = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["event", "events"]) {
                        event_opt = Some(inner.trim().trim_matches('"').to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                        has_at = true;
                        at_specs.extend(parse_at_assignments(&inner));
                    } else if low.starts_with("at") && low.contains('(') {
                        if let Some(lp) = opt.find('(') {
                            let prefix = &low[..lp];
                            if prefix[2..].chars().all(|c| c.is_ascii_digit()) {
                                has_at = true;
                                let inner = opt[lp + 1..opt.len().saturating_sub(1)].trim();
                                let pair: Vec<(String, f64)> = parse_at_assignments(inner)
                                    .into_iter()
                                    .map(|(v, vs)| (v, vs[0]))
                                    .collect();
                                if !pair.is_empty() {
                                    at_groups.push(pair);
                                }
                            }
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["range"]) {
                        let vals: Vec<f64> = inner
                            .split_whitespace()
                            .filter_map(|s| s.parse::<f64>().ok())
                            .collect();
                        if vals.len() >= 2 {
                            range_opt = Some((vals[0], vals[1]));
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                        title = Some(inner.trim().trim_matches('"').to_string());
                    }
                }
            }
        }

        // Validate at() / at1() / at2() variable names against active model covariates.
        if has_at {
            let allowed_vars: Vec<String> = match &model {
                StModelState::Stcox(m) => m.term_names.clone(),
                StModelState::Streg(m) => m.term_names.clone(),
                StModelState::Stcrreg(m) => m.term_names.clone(),
                StModelState::Stintreg(m) => m.term_names.clone(),
                StModelState::Stintcox(m) => m.term_names.clone(),
                StModelState::Stmgintcox(m) => {
                    if let Some(ref ev) = event_opt {
                        let ev_idx = m
                            .event_labels
                            .iter()
                            .position(|l| l.eq_ignore_ascii_case(ev))
                            .or_else(|| ev.parse::<usize>().ok().and_then(|k| k.checked_sub(1)));
                        if let Some(idx) = ev_idx {
                            m.eq_term_names.get(idx).cloned().unwrap_or_default()
                        } else {
                            Vec::new()
                        }
                    } else if let Some(first) = m.eq_term_names.first() {
                        // Without event(), covariates in at() must exist in ALL events
                        first
                            .iter()
                            .filter(|nm| m.eq_term_names.iter().all(|eq| eq.contains(nm)))
                            .cloned()
                            .collect()
                    } else {
                        Vec::new()
                    }
                }
            };
            let var_in_model = |vn: &str| -> bool {
                let vl = vn.to_ascii_lowercase();
                if vl == "_c" || vl == "_f" || vl == "(zero)_c" || vl == "(base)_f" {
                    return true;
                }
                allowed_vars.iter().any(|tn| {
                    let tl = tn.to_ascii_lowercase();
                    tl == vl || tl.ends_with(&format!(".{vl}")) || tl.split_once(':').map(|(_, r)| r == vl).unwrap_or(false)
                })
            };
            for (vn, _) in &at_specs {
                if !var_in_model(vn) {
                    return Err(rc_err(322, format!("variable {vn} not found in list of covariates")));
                }
            }
            for grp in &at_groups {
                for (vn, _) in grp {
                    if !var_in_model(vn) {
                        return Err(rc_err(322, format!("variable {vn} not found in list of covariates")));
                    }
                }
            }
        }

        if !quiet {
            if let Some(ref fnm) = atframe_name {
                println!("note: covariate values from frame {fnm} used to evaluate function.");
            } else if attmeans {
                println!("note: function evaluated at time-specific means of covariates.");
            } else if has_at {
                println!("note: function evaluated at specified values of selected covariates.");
            } else if matches!(&model, StModelState::Stintcox(m) if !m.tvc_vars.is_empty()) {
                println!("note: function evaluated at overall means of covariates, multiplied by _t for tvc() variables.");
            } else {
                println!("note: function evaluated at overall means of covariates.");
            }
        }

        let mut series = Vec::new();
        match model {
            StModelState::Stcox(ref m) => {
                let mut profiles: Vec<(String, f64)> = Vec::new();
                if !at_groups.is_empty() {
                    for (gi, grp) in at_groups.iter().enumerate() {
                        let mut x = m.mean_x.clone();
                        for (vn, val) in grp {
                            if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                                if pos < x.len() {
                                    x[pos] = *val;
                                }
                            }
                        }
                        let eta: f64 = x.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                        profiles.push((format!("at{}", gi + 1), eta));
                    }
                } else if !at_specs.is_empty() {
                    let multi = at_specs.iter().find(|(_, vs)| vs.len() > 1);
                    if let Some((mv, mvals)) = multi {
                        for &mv_v in mvals {
                            let mut x = m.mean_x.clone();
                            for (vn, vs) in &at_specs {
                                let use_v = if vn == mv { mv_v } else { vs[0] };
                                if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                                    if pos < x.len() {
                                        x[pos] = use_v;
                                    }
                                }
                            }
                            let eta: f64 = x.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                            profiles.push((format!("{mv}={mv_v}"), eta));
                        }
                    } else {
                        let mut x = m.mean_x.clone();
                        for (vn, vs) in &at_specs {
                            if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                                if pos < x.len() {
                                    x[pos] = vs[0];
                                }
                            }
                        }
                        let eta: f64 = x.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                        profiles.push(("specified".to_string(), eta));
                    }
                } else {
                    let eta: f64 = m.mean_x.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                    profiles.push(("at means".to_string(), eta));
                }
                for (lbl, eta) in profiles {
                    let mult = eta.clamp(-30.0, 30.0).exp();
                    let mut xs = vec![0.0];
                    let mut ys = vec![if func == "survival" { 1.0 } else { 0.0 }];
                    let mut cum_h = 0.0;
                    for i in 0..m.base_curve_t.len() {
                        let t = m.base_curve_t[i];
                        if let Some((r0, r1)) = range_opt {
                            if t < r0 || t > r1 {
                                continue;
                            }
                        }
                        cum_h += m.base_curve_h[i] * mult;
                        let y = match func.as_str() {
                            "cumhaz" => cum_h,
                            "hazard" => m.base_curve_h[i] * mult,
                            _ => m.base_curve_s[i].powf(mult),
                        };
                        xs.push(t);
                        ys.push(y);
                    }
                    series.push(Series {
                        label: lbl,
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                }
            }
            StModelState::Streg(ref m) => {
                let (t0, t1) = range_opt.unwrap_or((m.t_min.max(1e-3), m.t_max.max(1.0)));
                let anc1 = if m.k_anc1 > 0 { m.params[m.k_main] } else { 0.0 };
                let anc2 = if m.k_anc2 > 0 {
                    m.params[m.k_main + m.k_anc1]
                } else {
                    0.0
                };
                let mut profiles = Vec::new();
                if let Some((mv, mvals)) = at_specs.iter().find(|(_, vs)| vs.len() > 1) {
                    for &v in mvals {
                        let mut x = m.mean_x.clone();
                        if let Some(pos) = m.term_names.iter().position(|n| n == mv) {
                            x[pos] = v;
                        }
                        let eta: f64 = x.iter().zip(m.params[..m.k_main].iter()).map(|(a, b)| a * b).sum();
                        profiles.push((format!("{mv}={v}"), eta));
                    }
                } else {
                    let mut x = m.mean_x.clone();
                    for (vn, vs) in &at_specs {
                        if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                            x[pos] = vs[0];
                        }
                    }
                    let eta: f64 = x.iter().zip(m.params[..m.k_main].iter()).map(|(a, b)| a * b).sum();
                    profiles.push((
                        if alpha1 {
                            "alpha=1".to_string()
                        } else if unconditional {
                            "unconditional".to_string()
                        } else {
                            "at means".to_string()
                        },
                        eta,
                    ));
                }
                let n_grid = 80usize;
                for (lbl, eta) in profiles {
                    let mut xs = Vec::with_capacity(n_grid);
                    let mut ys = Vec::with_capacity(n_grid);
                    for g in 0..n_grid {
                        let t = t0 + (t1 - t0) * (g as f64) / ((n_grid - 1) as f64);
                        let (lnh, h, _) = eval_dist(m.dist, m.aft, t.max(1e-6), eta, anc1, anc2);
                        let y = match func.as_str() {
                            "hazard" => {
                                let base_h = lnh.exp();
                                if unconditional && m.theta.is_some() {
                                    let th = m.theta.unwrap_or(0.0);
                                    let h_cum = h.max(0.0);
                                    if m.frailty.as_deref() == Some("gamma") {
                                        base_h / (1.0 + th * h_cum)
                                    } else {
                                        base_h / (1.0 + 2.0 * th * h_cum).sqrt()
                                    }
                                } else {
                                    base_h
                                }
                            }
                            "cumhaz" => h.max(0.0),
                            _ => (-h.max(0.0)).exp(),
                        };
                        if y.is_finite() {
                            xs.push(t);
                            ys.push(y);
                        }
                    }
                    series.push(Series {
                        label: lbl,
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                }
            }
            StModelState::Stcrreg(ref m) => {
                let mut profiles = Vec::new();
                if let Some((mv, mvals)) = at_specs.iter().find(|(_, vs)| vs.len() > 1) {
                    for &v in mvals {
                        let mut x = m.mean_x.clone();
                        for (vn, vs) in &at_specs {
                            let uv = if vn == mv { v } else { vs[0] };
                            if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                                if pos < x.len() {
                                    x[pos] = uv;
                                }
                            }
                        }
                        let eta: f64 = x.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                        profiles.push((format!("{mv}={v}"), eta));
                    }
                } else {
                    let mut x = m.mean_x.clone();
                    for (vn, vs) in &at_specs {
                        if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                            if pos < x.len() {
                                x[pos] = vs[0];
                            }
                        }
                    }
                    let eta: f64 = x.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                    profiles.push(("CIF".to_string(), eta));
                }
                for (lbl, eta) in profiles {
                    let mult = eta.clamp(-30.0, 30.0).exp();
                    let mut xs = vec![0.0];
                    let mut ys = vec![0.0];
                    for i in 0..m.curve_t.len() {
                        let t = m.curve_t[i];
                        if let Some((r0, r1)) = range_opt {
                            if t < r0 || t > r1 {
                                continue;
                            }
                        }
                        let csh = m.curve_csh[i] * mult;
                        let cif = 1.0 - (-csh).exp();
                        xs.push(t);
                        ys.push(if func == "cumhaz" { csh } else { cif });
                    }
                    series.push(Series {
                        label: lbl,
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                }
            }
            StModelState::Stintreg(ref m) => {
                let (t0, t1) = range_opt.unwrap_or((m.t_min.max(1e-3), m.t_max.max(1.0)));
                let anc1 = if m.k_anc1 > 0 { m.params[m.k_main] } else { 0.0 };
                let anc2 = if m.k_anc2 > 0 {
                    m.params[m.k_main + m.k_anc1]
                } else {
                    0.0
                };
                let mut profiles = Vec::new();
                if let Some((mv, mvals)) = at_specs.iter().find(|(_, vs)| vs.len() > 1) {
                    for &v in mvals {
                        let mut x = m.mean_x.clone();
                        for (vn, vs) in &at_specs {
                            let uv = if vn == mv { v } else { vs[0] };
                            if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                                if pos < x.len() {
                                    x[pos] = uv;
                                }
                            }
                        }
                        let eta: f64 = x.iter().zip(m.params[..m.k_main].iter()).map(|(a, b)| a * b).sum();
                        profiles.push((format!("{mv}={v}"), eta));
                    }
                } else {
                    let mut x = m.mean_x.clone();
                    for (vn, vs) in &at_specs {
                        if let Some(pos) = m.term_names.iter().position(|n| n == vn) {
                            if pos < x.len() {
                                x[pos] = vs[0];
                            }
                        }
                    }
                    let eta: f64 = x.iter().zip(m.params[..m.k_main].iter()).map(|(a, b)| a * b).sum();
                    profiles.push(("at means".to_string(), eta));
                }
                let n_grid = 80usize;
                for (lbl, eta) in profiles {
                    let mut xs = Vec::with_capacity(n_grid);
                    let mut ys = Vec::with_capacity(n_grid);
                    for g in 0..n_grid {
                        let t = t0 + (t1 - t0) * (g as f64) / ((n_grid - 1) as f64);
                        let (lnh, h, _) = eval_dist(m.dist, m.aft, t.max(1e-6), eta, anc1, anc2);
                        let y = match func.as_str() {
                            "hazard" => lnh.exp(),
                            "cumhaz" => h.max(0.0),
                            _ => (-h.max(0.0)).exp(),
                        };
                        if y.is_finite() {
                            xs.push(t);
                            ys.push(y);
                        }
                    }
                    series.push(Series {
                        label: lbl,
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                }
            }
            StModelState::Stintcox(ref m) => {
                let match_var_pos = |names: &[String], vn: &str| -> Option<usize> {
                    names.iter().position(|n| {
                        n.eq_ignore_ascii_case(vn)
                            || n.to_ascii_lowercase().ends_with(&format!(".{}", vn.to_ascii_lowercase()))
                    })
                };
                if let Some(ref fnm) = atframe_name {
                    let frame_ds = self
                        .frames
                        .get(fnm)
                        .and_then(|o| o.as_ref())
                        .ok_or_else(|| rc_err(111, format!("frame {fnm} not found")))?;
                    let t_col = m.time_var.as_deref().and_then(|tv| frame_ds.variable_index(tv));
                    let n_f = frame_ds.row_count();
                    let mut recs: Vec<(f64, Vec<f64>)> = Vec::with_capacity(n_f);
                    for r in 0..n_f {
                        let rt = t_col
                            .and_then(|tc| frame_ds.rows[r][tc].as_number())
                            .unwrap_or(0.0);
                        let mut x = vec![0.0_f64; m.k_main];
                        for j in 0..m.k_main {
                            let tn = &m.term_names[j];
                            if let Some((lvl_s, vname)) = tn.split_once('.') {
                                if let Some(col) = frame_ds.variable_index(vname) {
                                    let val = frame_ds.rows[r][col].as_number().unwrap_or(0.0);
                                    let lvl = lvl_s.parse::<f64>().unwrap_or(0.0);
                                    x[j] = if (val - lvl).abs() < 1e-9 { 1.0 } else { 0.0 };
                                }
                            } else if let Some(col) = frame_ds.variable_index(tn) {
                                x[j] = frame_ds.rows[r][col].as_number().unwrap_or(0.0);
                            }
                        }
                        recs.push((rt, x));
                    }
                    recs.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let mut xs = vec![0.0];
                    let mut ys = vec![if func == "survival" { 1.0 } else { 0.0 }];
                    let mut ch = 0.0;
                    for i in 0..m.jump_times.len() {
                        let t = m.jump_times[i];
                        if let Some((r0, r1)) = range_opt {
                            if t < r0 || t > r1 {
                                continue;
                            }
                        }
                        let xv = if let Some(pos) = recs.iter().rposition(|(rt, _)| *rt <= t + 1e-12) {
                            &recs[pos].1
                        } else if !recs.is_empty() {
                            &recs[0].1
                        } else {
                            &m.mean_x[..m.k_main]
                        };
                        let eta: f64 = xv.iter().zip(m.beta[..m.k_main].iter()).map(|(a, b)| a * b).sum();
                        let mult = eta.clamp(-30.0, 30.0).exp();
                        ch += m.base_haz[i] * mult;
                        let y = match func.as_str() {
                            "cumhaz" => ch,
                            "hazard" => m.base_haz[i] * mult,
                            _ => (-ch).exp(),
                        };
                        xs.push(t);
                        ys.push(y);
                    }
                    series.push(Series {
                        label: format!("atframe({fnm})"),
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                } else if attmeans && !m.time_specific_means.is_empty() {
                    let mut xs = vec![0.0];
                    let mut ys = vec![if func == "survival" { 1.0 } else { 0.0 }];
                    let mut ch = 0.0;
                    for i in 0..m.jump_times.len() {
                        let t = m.jump_times[i];
                        if let Some((r0, r1)) = range_opt {
                            if t < r0 || t > r1 {
                                continue;
                            }
                        }
                        let xv = m.time_specific_means.get(i).unwrap_or(&m.mean_x);
                        let eta: f64 = xv.iter().zip(m.beta.iter()).map(|(a, b)| a * b).sum();
                        let mult = eta.clamp(-30.0, 30.0).exp();
                        ch += m.base_haz[i] * mult;
                        let y = match func.as_str() {
                            "cumhaz" => ch,
                            "hazard" => m.base_haz[i] * mult,
                            _ => (-ch).exp(),
                        };
                        xs.push(t);
                        ys.push(y);
                    }
                    series.push(Series {
                        label: "at time-specific means".to_string(),
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                } else {
                    let mut profiles: Vec<(String, Vec<f64>, Vec<f64>)> = Vec::new();
                    let build_x = |override_mv: Option<(&str, f64)>| -> (Vec<f64>, Vec<f64>) {
                        let mut xm = m.mean_x[..m.k_main.min(m.mean_x.len())].to_vec();
                        let mut xt = if m.k_tvc > 0 {
                            m.mean_x[m.k_main..].to_vec()
                        } else {
                            Vec::new()
                        };
                        for (vn, vs) in &at_specs {
                            let uv = if let Some((mv, mv_v)) = override_mv {
                                if vn == mv { mv_v } else { vs[0] }
                            } else {
                                vs[0]
                            };
                            if let Some(pos) = match_var_pos(&m.term_names[..m.k_main], vn) {
                                if pos < xm.len() {
                                    xm[pos] = uv;
                                }
                            }
                            if m.k_tvc > 0 {
                                if let Some(pos) = match_var_pos(&m.tvc_names, vn) {
                                    if pos < xt.len() {
                                        xt[pos] = uv;
                                    }
                                }
                            }
                        }
                        (xm, xt)
                    };
                    if let Some((mv, mvals)) = at_specs.iter().find(|(_, vs)| vs.len() > 1) {
                        for &v in mvals {
                            let (xm, xt) = build_x(Some((mv, v)));
                            profiles.push((format!("{mv}={v}"), xm, xt));
                        }
                    } else {
                        let (xm, xt) = build_x(None);
                        profiles.push(("at means".to_string(), xm, xt));
                    }
                    for (lbl, xm, xt) in profiles {
                        let eta_main: f64 = xm.iter().zip(m.beta[..m.k_main].iter()).map(|(a, b)| a * b).sum();
                        let eta_tvc_base: f64 = if m.k_tvc > 0 {
                            xt.iter().zip(m.beta[m.k_main..].iter()).map(|(a, b)| a * b).sum()
                        } else {
                            0.0
                        };
                        let mut xs = vec![0.0];
                        let mut ys = vec![if func == "survival" { 1.0 } else { 0.0 }];
                        let mut ch = 0.0;
                        for i in 0..m.jump_times.len() {
                            let t = m.jump_times[i];
                            if let Some((r0, r1)) = range_opt {
                                if t < r0 || t > r1 {
                                    continue;
                                }
                            }
                            let gt = crate::st::interval::eval_texp(m.texp.as_deref(), t);
                            let mult = (eta_main + gt * eta_tvc_base).clamp(-30.0, 30.0).exp();
                            ch += m.base_haz[i] * mult;
                            let y = match func.as_str() {
                                "cumhaz" => ch,
                                "hazard" => m.base_haz[i] * mult,
                                _ => (-ch).exp(),
                            };
                            xs.push(t);
                            ys.push(y);
                        }
                        series.push(Series {
                            label: lbl,
                            kind: PlotKind::Line,
                            xs,
                            ys,
                        });
                    }
                }
            }
            StModelState::Stmgintcox(ref m) => {
                for (ei, ev_lbl) in m.event_labels.iter().enumerate() {
                    let mut xs = vec![0.0];
                    let mut ys = vec![if func == "survival" { 1.0 } else { 0.0 }];
                    let mut ch = 0.0;
                    for i in 0..m.jump_times[ei].len() {
                        let t = m.jump_times[ei][i];
                        if let Some((r0, r1)) = range_opt {
                            if t < r0 || t > r1 {
                                continue;
                            }
                        }
                        ch += m.base_haz[ei][i];
                        let y = match func.as_str() {
                            "cumhaz" => ch,
                            "hazard" => m.base_haz[ei][i],
                            _ => m.base_surv[ei][i],
                        };
                        xs.push(t);
                        ys.push(y);
                    }
                    series.push(Series {
                        label: if sepevents {
                            format!("{ev_lbl} (sep)")
                        } else {
                            ev_lbl.clone()
                        },
                        kind: PlotKind::Line,
                        xs,
                        ys,
                    });
                }
            }
        }
        let _ = sepevents;
        let opts = GraphOptions {
            title: Some(title.unwrap_or_else(|| format!("stcurve ({func})"))),
            xtitle: Some("Analysis time".to_string()),
            ytitle: Some(func),
            ..Default::default()
        };
        let svg = render_st_svg(&series, &opts)?;
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    /// `estat gofplot` for `[ST]` models (`stcox`, `streg`, `stintreg`, `stintcox`, `stmgintcox`).
    pub(in crate::interpreter) fn exec_estat_gofplot(
        &mut self,
        rest: &str,
        _quiet: bool,
    ) -> Result<(), String> {
        let model = self
            .last_st_model
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_main, options) = split_comma(rest);
        let mut stratify = false;
        let mut separate = false;
        let mut km_mode = false;
        let mut tag = String::new();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "stratify" => stratify = true,
                "separate" | "sepevents" => separate = true,
                "km" => km_mode = true,
                _ => {
                    tag.push_str(&low);
                    tag.push(' ');
                }
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let d_col = ds.variable_index("_d");
        let t_col = ds.variable_index("_t");

        let mut pairs: Vec<(f64, bool, usize)> = Vec::new();
        match model {
            StModelState::Stcox(ref m) => {
                let dc = d_col.ok_or_else(|| rc_err(119, "data not stset"))?;
                for r in 0..ds.row_count() {
                    if m.sample_mask[r] && m.csnell[r].is_finite() {
                        let d = ds.rows[r][dc].as_number().unwrap_or(0.0) != 0.0;
                        let st = if stratify { m.row_stratum[r] } else { 0 };
                        pairs.push((m.csnell[r], d, st));
                    }
                }
            }
            StModelState::Streg(ref m) => {
                let dc = d_col.ok_or_else(|| rc_err(119, "data not stset"))?;
                let tc = t_col.ok_or_else(|| rc_err(119, "data not stset"))?;
                let anc1 = if m.k_anc1 > 0 { m.params[m.k_main] } else { 0.0 };
                let anc2 = if m.k_anc2 > 0 {
                    m.params[m.k_main + m.k_anc1]
                } else {
                    0.0
                };
                for r in 0..ds.row_count() {
                    if !m.sample_mask[r] {
                        continue;
                    }
                    let t = ds.rows[r][tc].as_number().unwrap_or(f64::NAN);
                    let d = ds.rows[r][dc].as_number().unwrap_or(0.0) != 0.0;
                    let mut eta = 0.0;
                    if m.has_const && m.k_main > 0 {
                        eta = m.params[m.k_main - 1];
                    }
                    let (_, h, lns) = eval_dist(m.dist, m.aft, t, eta, anc1, anc2);
                    let cs = if h.is_finite() { h } else { -lns };
                    if cs.is_finite() {
                        pairs.push((cs, d, 0));
                    }
                }
            }
            StModelState::Stintcox(ref m) => {
                for r in 0..ds.row_count() {
                    if m.sample_mask[r] && m.pred_mgale[r].is_finite() {
                        pairs.push((1.0 - m.pred_mgale[r], true, 0));
                    }
                }
            }
            StModelState::Stintreg(ref m) => {
                let lc = ds.variable_index(&m.t_l_var);
                let uc = ds.variable_index(&m.t_u_var);
                if let (Some(lc), Some(uc)) = (lc, uc) {
                    let anc1 = if m.k_anc1 > 0 { m.params[m.k_main] } else { 0.0 };
                    let anc2 = if m.k_anc2 > 0 { m.params[m.k_main + m.k_anc1] } else { 0.0 };
                    let eta = if m.has_const && m.k_main > 0 {
                        m.params[m.k_main - 1]
                    } else {
                        0.0
                    };
                    for r in 0..ds.row_count() {
                        if !m.sample_mask[r] {
                            continue;
                        }
                        let t = ds.rows[r][lc]
                            .as_number()
                            .or_else(|| ds.rows[r][uc].as_number())
                            .unwrap_or(f64::NAN);
                        if t > 0.0 && t.is_finite() {
                            let (_, h, lns) = eval_dist(m.dist, m.aft, t, eta, anc1, anc2);
                            let cs = if h.is_finite() { h } else { -lns };
                            if cs.is_finite() {
                                pairs.push((cs, true, 0));
                            }
                        }
                    }
                }
            }
            StModelState::Stmgintcox(ref m) => {
                for (ei, _) in m.event_labels.iter().enumerate() {
                    for (j, &bs) in m.base_surv[ei].iter().enumerate() {
                        let cs = -bs.max(1e-12).ln();
                        let st = if separate { ei } else { 0 };
                        pairs.push((cs, j + 1 < m.base_surv[ei].len(), st));
                    }
                }
            }
            StModelState::Stcrreg(_) => {
                return Err(rc_err(321, "estat gofplot not appropriate after stcrreg"));
            }
        }

        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut max_x = 0.0_f64;
        let mut by_st: std::collections::BTreeMap<usize, Vec<(f64, bool)>> =
            std::collections::BTreeMap::new();
        for (cs, d, st) in pairs {
            max_x = max_x.max(cs);
            by_st.entry(st).or_default().push((cs, d));
        }
        let mut series = Vec::new();
        for (st, pts) in by_st {
            let n_all = pts.len();
            let mut h_na = 0.0_f64;
            let mut xs = Vec::with_capacity(n_all);
            let mut ys = Vec::with_capacity(n_all);
            for (idx, &(cs, d)) in pts.iter().enumerate() {
                if d {
                    let n_risk = (n_all - idx) as f64;
                    h_na += 1.0 / n_risk.max(1.0);
                }
                xs.push(cs);
                ys.push(h_na);
            }
            series.push(Series {
                label: format!("stratum {st} {}", tag.trim()),
                kind: PlotKind::Line,
                xs,
                ys,
            });
        }
        series.push(Series {
            label: "45-deg reference".to_string(),
            kind: PlotKind::Line,
            xs: vec![0.0, max_x.max(1.0)],
            ys: vec![0.0, max_x.max(1.0)],
        });
        let title = if km_mode {
            "Goodness-of-fit plot (KM)"
        } else if separate {
            "Goodness-of-fit plot (separate)"
        } else {
            "Goodness-of-fit plot"
        };
        let opts = GraphOptions {
            title: Some(format!("{title} {}", tag.trim())),
            xtitle: Some("Cox-Snell residual".to_string()),
            ytitle: Some("Cumulative hazard".to_string()),
            ..Default::default()
        };
        let svg = render_st_svg(&series, &opts)?;
        self.last_graph_svg = Some(svg);
        Ok(())
    }
}
