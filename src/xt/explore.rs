//! Pure computation helpers for `[XT]` exploration & graphics commands:
//! `xtdescribe`, `xtsum`, `xttab`, `xttrans`, `xtdata`, and `xtline`.

use std::collections::{BTreeMap, HashMap};

use crate::dataset::{Cell, Dataset};
use crate::xt::{build_panel_index, stata_quantile, value_label_text, xml_escape, PanelKey};

// ---------------------------------------------------------------------------
// xtdescribe
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtdescribeResult {
    pub pvar: String,
    pub tvar: Option<String>,
    pub pmin: String,
    pub p2: String,
    pub pmax: String,
    pub t1: String,
    pub t2: String,
    pub tmax: String,
    pub n_panels: usize,
    pub total_obs: usize,
    pub t_max_obs: usize,
    pub t_quantiles: [f64; 7], // min, 5, 25, 50, 75, 95, max
    pub mean_t: f64,
    pub sd_t: f64,
    pub tdelta: f64,
    pub tdeltas: String,
    pub span: usize,
    pub per_col: usize,
    pub has_dups: bool,
    pub patterns: Vec<(usize, f64, f64, String)>, // freq, pct, cum, pattern
    pub other_freq: usize,
    pub other_pct: f64,
    pub total_pattern: String,
}

#[allow(clippy::too_many_arguments)]
pub fn compute_xtdescribe(
    ds: &Dataset,
    pcol: usize,
    tcol: Option<usize>,
    mask: &[bool],
    tdelta: f64,
    tdeltas: &str,
    max_patterns: usize,
    width: usize,
) -> XtdescribeResult {
    let row_valid = |r: usize| -> bool {
        if !mask.get(r).copied().unwrap_or(false) {
            return false;
        }
        if ds.rows[r][pcol].is_missing() {
            return false;
        }
        if let Some(tc) = tcol {
            if ds.rows[r][tc].as_number().is_none() {
                return false;
            }
        }
        true
    };
    let valid_mask: Vec<bool> = (0..ds.row_count()).map(row_valid).collect();
    let idx = build_panel_index(ds, pcol, tcol, &valid_mask);
    let n_panels = idx.panels.len();
    let total_obs = idx.rows.len();
    let mut t_lens: Vec<f64> = idx.panels.iter().map(|(_, g)| g.len() as f64).collect();
    t_lens.sort_by(|a, b| a.total_cmp(b));
    let t_max_obs = t_lens.last().copied().unwrap_or(0.0) as usize;
    let t_quantiles = if t_lens.is_empty() {
        [0.0; 7]
    } else {
        [
            t_lens[0],
            stata_quantile(&t_lens, 5.0),
            stata_quantile(&t_lens, 25.0),
            stata_quantile(&t_lens, 50.0),
            stata_quantile(&t_lens, 75.0),
            stata_quantile(&t_lens, 95.0),
            t_lens[t_lens.len() - 1],
        ]
    };
    let mean_t = if n_panels > 0 {
        total_obs as f64 / n_panels as f64
    } else {
        0.0
    };
    let sd_t = if n_panels > 1 {
        let var: f64 = t_lens.iter().map(|x| (x - mean_t).powi(2)).sum::<f64>()
            / ((n_panels - 1) as f64);
        var.sqrt()
    } else {
        0.0
    };

    let fmt_p = |pk: &PanelKey| -> String {
        match pk {
            PanelKey::Num(_, bits) => {
                let v = f64::from_bits(*bits);
                if (v - v.round()).abs() < 1e-9 {
                    format!("{}", v.round() as i64)
                } else {
                    format!("{v}")
                }
            }
            PanelKey::Str(s) => s.clone(),
        }
    };
    let pmin = idx.panels.first().map(|(k, _)| fmt_p(k)).unwrap_or_default();
    let p2 = idx.panels.get(1).map(|(k, _)| fmt_p(k)).unwrap_or_default();
    let pmax = idx.panels.last().map(|(k, _)| fmt_p(k)).unwrap_or_default();

    let Some(tc) = tcol else {
        return XtdescribeResult {
            pvar: ds.variables[pcol].name.clone(),
            tvar: None,
            pmin,
            p2,
            pmax,
            t1: String::new(),
            t2: String::new(),
            tmax: String::new(),
            n_panels,
            total_obs,
            t_max_obs,
            t_quantiles,
            mean_t,
            sd_t,
            tdelta,
            tdeltas: tdeltas.to_string(),
            span: 0,
            per_col: 1,
            has_dups: false,
            patterns: Vec::new(),
            other_freq: 0,
            other_pct: 0.0,
            total_pattern: String::new(),
        };
    };

    let tfmt = ds.variables[tc].format.trim();
    let mut tvals_all: Vec<f64> = Vec::with_capacity(total_obs);
    for &r in &idx.rows {
        if let Some(tv) = ds.rows[r][tc].as_number() {
            tvals_all.push(tv);
        }
    }
    tvals_all.sort_by(|a, b| a.total_cmp(b));
    let fmt_t = |v: f64| -> String {
        let s = crate::expression::format_with_stata_fmt(v, tfmt);
        if !s.is_empty() {
            s
        } else if (v - v.round()).abs() < 1e-9 && v.abs() < 1e15 {
            format!("{}", v.round() as i64)
        } else {
            format!("{v}")
        }
    };
    let tmin = tvals_all.first().copied().unwrap_or(0.0);
    let tmax_val = tvals_all.last().copied().unwrap_or(0.0);
    let t1 = if tvals_all.is_empty() {
        String::new()
    } else {
        fmt_t(tmin)
    };
    let t2 = if tvals_all.len() >= 2 {
        fmt_t(tmin + tdelta)
    } else {
        String::new()
    };
    let tmax = if tvals_all.is_empty() {
        String::new()
    } else {
        fmt_t(tmax_val)
    };
    let span = if tvals_all.is_empty() || tdelta <= 0.0 {
        0
    } else {
        ((tmax_val - tmin) / tdelta).round().max(0.0) as usize + 1
    };
    let width = width.max(1);
    let per_col = if span == 0 {
        1
    } else {
        span.div_ceil(width).max(1)
    };
    let n_cols = if span == 0 { 0 } else { span.div_ceil(per_col) };
    let mut has_dups = false;
    let mut counts: HashMap<String, usize> = HashMap::new();
    let mut any_in_col = vec![false; n_cols];
    for (_, grp) in &idx.panels {
        let mut bins = vec![0usize; n_cols];
        let mut prev_t: Option<f64> = None;
        for &r in grp {
            if let Some(tv) = ds.rows[r][tc].as_number() {
                if let Some(pt) = prev_t {
                    if (tv - pt).abs() <= 1e-12 {
                        has_dups = true;
                    }
                }
                prev_t = Some(tv);
                let pos = ((tv - tmin) / tdelta).round().max(0.0) as usize;
                let bin = (pos / per_col).min(n_cols.saturating_sub(1));
                if bin < n_cols {
                    bins[bin] += 1;
                    any_in_col[bin] = true;
                }
            }
        }
        let pat: String = bins
            .iter()
            .map(|&c| match c {
                0 => '.',
                1..=9 => (b'0' + c as u8) as char,
                _ => 'X',
            })
            .collect();
        *counts.entry(pat).or_insert(0) += 1;
    }
    let mut pat_vec: Vec<(String, usize)> = counts.into_iter().collect();
    pat_vec.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let take_n = max_patterns.min(pat_vec.len());
    let mut cum = 0.0;
    let mut patterns = Vec::with_capacity(take_n);
    for (pat, freq) in pat_vec.iter().take(take_n) {
        let pct = 100.0 * (*freq as f64) / (n_panels.max(1) as f64);
        cum += pct;
        patterns.push((*freq, pct, cum, pat.clone()));
    }
    let other_freq: usize = pat_vec.iter().skip(take_n).map(|(_, f)| *f).sum();
    let other_pct = 100.0 * (other_freq as f64) / (n_panels.max(1) as f64);
    let total_pattern: String = any_in_col
        .iter()
        .map(|&b| if b { 'X' } else { '.' })
        .collect();
    XtdescribeResult {
        pvar: ds.variables[pcol].name.clone(),
        tvar: Some(ds.variables[tc].name.clone()),
        pmin,
        p2,
        pmax,
        t1,
        t2,
        tmax,
        n_panels,
        total_obs,
        t_max_obs,
        t_quantiles,
        mean_t,
        sd_t,
        tdelta,
        tdeltas: tdeltas.to_string(),
        span,
        per_col,
        has_dups,
        patterns,
        other_freq,
        other_pct,
        total_pattern,
    }
}

// ---------------------------------------------------------------------------
// xtsum
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct XtsumVarStats {
    pub name: String,
    pub n_obs: usize,
    pub n_panels: usize,
    pub t_bar: f64,
    pub mean: f64,
    pub sd: f64,
    pub min: f64,
    pub max: f64,
    pub sd_b: f64,
    pub min_b: f64,
    pub max_b: f64,
    pub sd_w: f64,
    pub min_w: f64,
    pub max_w: f64,
}

pub fn compute_xtsum_var(ds: &Dataset, pcol: usize, vcol: usize, mask: &[bool]) -> XtsumVarStats {
    let idx = build_panel_index(ds, pcol, None, mask);
    let mut all_vals = Vec::new();
    let mut p_means = Vec::new();
    let mut p_vals: Vec<(f64, Vec<f64>)> = Vec::new();
    for (_, grp) in &idx.panels {
        let mut vals = Vec::new();
        for &r in grp {
            if let Some(v) = ds.rows[r][vcol].as_number() {
                vals.push(v);
                all_vals.push(v);
            }
        }
        if !vals.is_empty() {
            let m = vals.iter().sum::<f64>() / vals.len() as f64;
            p_means.push(m);
            p_vals.push((m, vals));
        }
    }
    let n_obs = all_vals.len();
    let n_panels = p_means.len();
    if n_obs == 0 {
        return XtsumVarStats {
            name: ds.variables[vcol].name.clone(),
            n_obs: 0,
            n_panels: 0,
            t_bar: 0.0,
            mean: f64::NAN,
            sd: f64::NAN,
            min: f64::NAN,
            max: f64::NAN,
            sd_b: f64::NAN,
            min_b: f64::NAN,
            max_b: f64::NAN,
            sd_w: f64::NAN,
            min_w: f64::NAN,
            max_w: f64::NAN,
        };
    }
    let t_bar = n_obs as f64 / n_panels as f64;
    let mean = all_vals.iter().sum::<f64>() / n_obs as f64;
    let sd = if n_obs > 1 {
        (all_vals.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / (n_obs - 1) as f64).sqrt()
    } else {
        0.0
    };
    let min = all_vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max = all_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    let mean_b = p_means.iter().sum::<f64>() / n_panels as f64;
    let sd_b = if n_panels > 1 {
        (p_means.iter().map(|&m| (m - mean_b).powi(2)).sum::<f64>() / (n_panels - 1) as f64).sqrt()
    } else {
        0.0
    };
    let min_b = p_means.iter().copied().fold(f64::INFINITY, f64::min);
    let max_b = p_means.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    let mut ss_w = 0.0;
    let mut min_w = f64::INFINITY;
    let mut max_w = f64::NEG_INFINITY;
    for (pm, vals) in &p_vals {
        for &v in vals {
            let dev = v - pm;
            ss_w += dev * dev;
            let centered = dev + mean;
            if centered < min_w {
                min_w = centered;
            }
            if centered > max_w {
                max_w = centered;
            }
        }
    }
    let sd_w = if n_obs > 1 {
        (ss_w / (n_obs - 1) as f64).sqrt()
    } else {
        0.0
    };

    XtsumVarStats {
        name: ds.variables[vcol].name.clone(),
        n_obs,
        n_panels,
        t_bar,
        mean,
        sd,
        min,
        max,
        sd_b,
        min_b,
        max_b,
        sd_w,
        min_w,
        max_w,
    }
}

// ---------------------------------------------------------------------------
// xttab & xttrans
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct XttabRow {
    pub label: String,
    pub overall_freq: usize,
    pub overall_pct: f64,
    pub between_freq: usize,
    pub between_pct: f64,
    pub within_pct: f64,
}

#[derive(Debug, Clone)]
pub struct XttabResult {
    pub var_name: String,
    pub rows: Vec<XttabRow>,
    pub total_obs: usize,
    pub total_between: usize,
    pub total_between_pct: f64,
    pub total_within_pct: f64,
    pub n_panels: usize,
}

pub fn compute_xttab(ds: &Dataset, pcol: usize, vcol: usize, mask: &[bool]) -> XttabResult {
    let idx = build_panel_index(ds, pcol, None, mask);
    let mut cat_keys: BTreeMap<PanelKey, (String, usize, usize, f64)> = BTreeMap::new();
    let mut total_obs = 0usize;
    let mut n_panels = 0usize;
    for (_, grp) in &idx.panels {
        let mut per_cat: BTreeMap<PanelKey, (String, usize)> = BTreeMap::new();
        let mut p_total = 0usize;
        for &r in grp {
            let cell = &ds.rows[r][vcol];
            let Some(ck) = PanelKey::from_cell(cell) else {
                continue;
            };
            p_total += 1;
            total_obs += 1;
            let disp = match cell {
                Cell::Number(v) => {
                    if let Some(s) = value_label_text(ds, vcol, *v) {
                        s
                    } else if (v - v.round()).abs() < 1e-9 {
                        format!("{}", v.round() as i64)
                    } else {
                        format!("{v}")
                    }
                }
                Cell::String(s) => s.clone(),
                _ => ".".to_string(),
            };
            let entry = per_cat.entry(ck).or_insert((disp, 0));
            entry.1 += 1;
        }
        if p_total == 0 {
            continue;
        }
        n_panels += 1;
        for (ck, (disp, cnt)) in per_cat {
            let entry = cat_keys.entry(ck).or_insert((disp, 0, 0, 0.0));
            entry.1 += cnt;
            entry.2 += 1;
            entry.3 += (cnt as f64) / (p_total as f64);
        }
    }

    let mut rows = Vec::with_capacity(cat_keys.len());
    let mut total_between = 0usize;
    for (_, (label, o_freq, b_freq, w_sum)) in cat_keys {
        total_between += b_freq;
        rows.push(XttabRow {
            label,
            overall_freq: o_freq,
            overall_pct: 100.0 * (o_freq as f64) / (total_obs.max(1) as f64),
            between_freq: b_freq,
            between_pct: 100.0 * (b_freq as f64) / (n_panels.max(1) as f64),
            within_pct: 100.0 * w_sum / (b_freq.max(1) as f64),
        });
    }
    let total_between_pct = 100.0 * (total_between as f64) / (n_panels.max(1) as f64);
    let total_within_pct = if total_between > 0 {
        100.0 * (n_panels as f64) / (total_between as f64)
    } else {
        0.0
    };

    XttabResult {
        var_name: ds.variables[vcol].name.clone(),
        rows,
        total_obs,
        total_between,
        total_between_pct,
        total_within_pct,
        n_panels,
    }
}

#[derive(Debug, Clone)]
pub struct XttransResult {
    pub var_name: String,
    pub labels: Vec<String>,
    pub counts: Vec<Vec<usize>>,
    pub row_totals: Vec<usize>,
    pub col_totals: Vec<usize>,
    pub n_trans: usize,
}

pub fn compute_xttrans(
    ds: &Dataset,
    pcol: usize,
    tcol: Option<usize>,
    vcol: usize,
    mask: &[bool],
) -> XttransResult {
    let idx = build_panel_index(ds, pcol, tcol, mask);
    let fmt_val = |cell: &Cell| -> String {
        match cell {
            Cell::Number(v) => {
                if let Some(s) = value_label_text(ds, vcol, *v) {
                    return s;
                }
                if (v - v.round()).abs() < 1e-9 {
                    format!("{}", v.round() as i64)
                } else {
                    format!("{v}")
                }
            }
            Cell::String(s) => s.clone(),
            _ => ".".to_string(),
        }
    };

    // Collect distinct non-missing categories appearing in transitions
    let mut pairs: Vec<(PanelKey, PanelKey, String, String)> = Vec::new();
    let mut cat_labels: BTreeMap<PanelKey, String> = BTreeMap::new();
    for (_, grp) in &idx.panels {
        for w in grp.windows(2) {
            let c0 = &ds.rows[w[0]][vcol];
            let c1 = &ds.rows[w[1]][vcol];
            if let (Some(k0), Some(k1)) = (PanelKey::from_cell(c0), PanelKey::from_cell(c1)) {
                let l0 = fmt_val(c0);
                let l1 = fmt_val(c1);
                cat_labels.entry(k0.clone()).or_insert_with(|| l0.clone());
                cat_labels.entry(k1.clone()).or_insert_with(|| l1.clone());
                pairs.push((k0, k1, l0, l1));
            }
        }
    }
    let keys: Vec<PanelKey> = cat_labels.keys().cloned().collect();
    let labels: Vec<String> = cat_labels.values().cloned().collect();
    let key_idx: HashMap<PanelKey, usize> = keys
        .into_iter()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect();
    let m = labels.len();
    let mut counts = vec![vec![0usize; m]; m];
    let mut row_totals = vec![0usize; m];
    let mut col_totals = vec![0usize; m];
    let mut n_trans = 0usize;
    for (k0, k1, _, _) in pairs {
        let i = key_idx[&k0];
        let j = key_idx[&k1];
        counts[i][j] += 1;
        row_totals[i] += 1;
        col_totals[j] += 1;
        n_trans += 1;
    }
    XttransResult {
        var_name: ds.variables[vcol].name.clone(),
        labels,
        counts,
        row_totals,
        col_totals,
        n_trans,
    }
}

// ---------------------------------------------------------------------------
// xtline SVG renderer (trellis & overlay)
// ---------------------------------------------------------------------------

const XTLINE_PALETTE: [&str; 8] = [
    "#1a476f", "#90353b", "#55752f", "#e37e00", "#6e8e84", "#c10534", "#938dd2", "#cac27e",
];

#[derive(Debug, Clone)]
pub struct XtlinePanel {
    pub title: String,
    pub series: Vec<(String, Vec<(f64, f64)>)>, // (var_label, sorted (t, y) points)
}

pub fn render_xtline_svg(
    panels: &[XtlinePanel],
    overlay: bool,
    title: Option<&str>,
    xtitle: &str,
    ytitle: &str,
    t_fmt: &str,
) -> String {
    let w = 800.0_f64;
    let h = 520.0_f64;
    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    ));
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{w}\" height=\"{h}\" fill=\"#eaf2f3\"/>\n"
    ));

    let mut xmin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    for p in panels {
        for (_, pts) in &p.series {
            for &(x, y) in pts {
                if x < xmin {
                    xmin = x;
                }
                if x > xmax {
                    xmax = x;
                }
                if y < ymin {
                    ymin = y;
                }
                if y > ymax {
                    ymax = y;
                }
            }
        }
    }
    if !xmin.is_finite() {
        xmin = 0.0;
        xmax = 1.0;
    }
    if !ymin.is_finite() {
        ymin = 0.0;
        ymax = 1.0;
    }
    if (xmax - xmin).abs() < 1e-12 {
        xmax = xmin + 1.0;
    }
    if (ymax - ymin).abs() < 1e-12 {
        ymax = ymin + 1.0;
    } else {
        let pad = 0.04 * (ymax - ymin);
        ymin -= pad;
        ymax += pad;
    }

    let fmt_x = |v: f64| -> String {
        let s = crate::expression::format_with_stata_fmt(v, t_fmt);
        if !s.is_empty() {
            s
        } else {
            format!("{v:.0}")
        }
    };

    if let Some(ttl) = title {
        out.push_str(&format!(
            "<text x=\"{}\" y=\"26\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\" fill=\"#1e2d53\">{}</text>\n",
            w / 2.0,
            xml_escape(ttl)
        ));
    }
    let top_pad = if title.is_some() { 40.0 } else { 18.0 };

    if overlay || panels.len() <= 1 {
        let px = 78.0;
        let py = top_pad + 10.0;
        let pw = w - px - 30.0;
        let ph = h - py - 88.0;
        out.push_str(&format!(
            "<rect x=\"{px}\" y=\"{py}\" width=\"{pw}\" height=\"{ph}\" fill=\"#ffffff\" stroke=\"#999999\"/>\n"
        ));
        // Grid & ticks
        for k in 0..=4 {
            let frac = k as f64 / 4.0;
            let yv = ymin + frac * (ymax - ymin);
            let sy = py + ph - frac * ph;
            out.push_str(&format!(
                "<line x1=\"{px}\" y1=\"{sy:.1}\" x2=\"{:.1}\" y2=\"{sy:.1}\" stroke=\"#eaf2f3\"/>\n",
                px + pw
            ));
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222\">{yv:.0}</text>\n",
                px - 8.0,
                sy + 4.0
            ));
        }
        for k in 0..=2 {
            let frac = k as f64 / 2.0;
            let xv = xmin + frac * (xmax - xmin);
            let sx = px + frac * pw;
            out.push_str(&format!(
                "<text x=\"{sx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222\">{}</text>\n",
                py + ph + 18.0,
                xml_escape(&fmt_x(xv))
            ));
        }
        let mut legend_items = Vec::new();
        let mut color_idx = 0usize;
        for p in panels {
            for (vlabel, pts) in &p.series {
                if pts.is_empty() {
                    continue;
                }
                let col = XTLINE_PALETTE[color_idx % XTLINE_PALETTE.len()];
                color_idx += 1;
                let mut d = String::new();
                for (i, &(x, y)) in pts.iter().enumerate() {
                    let sx = px + (x - xmin) / (xmax - xmin) * pw;
                    let sy = py + ph - (y - ymin) / (ymax - ymin) * ph;
                    if i == 0 {
                        d.push_str(&format!("M{sx:.1},{sy:.1}"));
                    } else {
                        d.push_str(&format!(" L{sx:.1},{sy:.1}"));
                    }
                }
                out.push_str(&format!(
                    "<path d=\"{d}\" fill=\"none\" stroke=\"{col}\" stroke-width=\"1.6\"/>\n"
                ));
                let lbl = if vlabel.is_empty() {
                    p.title.clone()
                } else if panels.len() == 1 {
                    vlabel.clone()
                } else {
                    format!("{} ({vlabel})", p.title)
                };
                legend_items.push((col, lbl));
            }
        }
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222\">{}</text>\n",
            px + pw / 2.0,
            py + ph + 38.0,
            xml_escape(xtitle)
        ));
        out.push_str(&format!(
            "<text x=\"22\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222\" transform=\"rotate(-90 22 {:.1})\">{}</text>\n",
            py + ph / 2.0,
            py + ph / 2.0,
            xml_escape(ytitle)
        ));
        if overlay && !legend_items.is_empty() {
            let ly = h - 22.0;
            let step = (pw / legend_items.len().min(6) as f64).min(150.0);
            for (i, (col, lbl)) in legend_items.iter().take(6).enumerate() {
                let lx = px + (i as f64) * step;
                out.push_str(&format!(
                    "<line x1=\"{lx:.1}\" y1=\"{ly:.1}\" x2=\"{:.1}\" y2=\"{ly:.1}\" stroke=\"{col}\" stroke-width=\"2.2\"/>\n",
                    lx + 18.0
                ));
                out.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222\">{}</text>\n",
                    lx + 24.0,
                    ly + 4.0,
                    xml_escape(lbl)
                ));
            }
        }
    } else {
        // Trellis small multiples
        let n = panels.len();
        let ncols = (n as f64).sqrt().ceil() as usize;
        let nrows = n.div_ceil(ncols);
        let gap_x = 18.0;
        let gap_y = 28.0;
        let left = 64.0;
        let right = 20.0;
        let bottom = 46.0;
        let cell_w = (w - left - right - gap_x * (ncols.saturating_sub(1) as f64)) / ncols as f64;
        let cell_h =
            (h - top_pad - bottom - gap_y * (nrows.saturating_sub(1) as f64)) / nrows as f64;
        for (idx, p) in panels.iter().enumerate() {
            let r = idx / ncols;
            let c = idx % ncols;
            let px = left + c as f64 * (cell_w + gap_x);
            let py = top_pad + 18.0 + r as f64 * (cell_h + gap_y);
            let pw = cell_w;
            let ph = (cell_h - 18.0).max(20.0);
            out.push_str(&format!(
                "<rect x=\"{px:.1}\" y=\"{:.1}\" width=\"{pw:.1}\" height=\"18\" fill=\"#c6d3df\" stroke=\"#999\"/>\n",
                py - 18.0
            ));
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#1e2d53\">{}</text>\n",
                px + pw / 2.0,
                py - 5.0,
                xml_escape(&p.title)
            ));
            out.push_str(&format!(
                "<rect x=\"{px:.1}\" y=\"{py:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#ffffff\" stroke=\"#999\"/>\n"
            ));
            for (si, (_, pts)) in p.series.iter().enumerate() {
                if pts.is_empty() {
                    continue;
                }
                let col = XTLINE_PALETTE[si % XTLINE_PALETTE.len()];
                let mut d = String::new();
                for (i, &(x, y)) in pts.iter().enumerate() {
                    let sx = px + (x - xmin) / (xmax - xmin) * pw;
                    let sy = py + ph - (y - ymin) / (ymax - ymin) * ph;
                    if i == 0 {
                        d.push_str(&format!("M{sx:.1},{sy:.1}"));
                    } else {
                        d.push_str(&format!(" L{sx:.1},{sy:.1}"));
                    }
                }
                out.push_str(&format!(
                    "<path d=\"{d}\" fill=\"none\" stroke=\"{col}\" stroke-width=\"1.4\"/>\n"
                ));
            }
            if c == 0 {
                out.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222\">{ymax:.0}</text>\n",
                    px - 5.0,
                    py + 9.0
                ));
                out.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222\">{ymin:.0}</text>\n",
                    px - 5.0,
                    py + ph
                ));
            }
            if r == nrows - 1 || idx + ncols >= n {
                out.push_str(&format!(
                    "<text x=\"{px:.1}\" y=\"{:.1}\" text-anchor=\"start\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222\">{}</text>\n",
                    py + ph + 12.0,
                    xml_escape(&fmt_x(xmin))
                ));
                out.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#222\">{}</text>\n",
                    px + pw,
                    py + ph + 12.0,
                    xml_escape(&fmt_x(xmax))
                ));
            }
        }
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#222\">{}</text>\n",
            left + (w - left - right) / 2.0,
            h - 10.0,
            xml_escape(xtitle)
        ));
    }

    out.push_str("</svg>\n");
    out
}
