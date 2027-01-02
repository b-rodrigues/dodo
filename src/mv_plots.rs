#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity)]
//! Pure headless SVG renderers for Stata 19 `[MV]` multivariate plots:
//! `screeplot`, `loadingplot`, `scoreplot`, `biplot`, `cabiplot`,
//! `caprojection`, `mcaplot`, `mcaprojection`, `mdsconfig`, `mdsshepard`,
//! `procoverlay`, and `cluster dendrogram`.

use std::collections::BTreeMap;
use std::fmt::Write;

const W: f64 = 720.0;
const H: f64 = 480.0;
const ML: f64 = 72.0;
const MR: f64 = 36.0;
const MT: f64 = 52.0;
const MB: f64 = 62.0;

fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}

fn nice_bounds(vals: &[f64], pad_frac: f64, include_zero: bool) -> (f64, f64) {
    let mut lo = vals.iter().copied().filter(|v| v.is_finite()).fold(f64::INFINITY, f64::min);
    let mut hi = vals.iter().copied().filter(|v| v.is_finite()).fold(f64::NEG_INFINITY, f64::max);
    if !lo.is_finite() || !hi.is_finite() {
        return (-1.0, 1.0);
    }
    if include_zero {
        lo = lo.min(0.0);
        hi = hi.max(0.0);
    }
    if (hi - lo).abs() < 1e-12 {
        lo -= 1.0;
        hi += 1.0;
    } else {
        let pad = (hi - lo) * pad_frac;
        lo -= pad;
        hi += pad;
    }
    (lo, hi)
}

fn svg_open(title: &str, subtitle: &str) -> String {
    let mut s = String::with_capacity(2048);
    let _ = writeln!(
        s,
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.0} {H:.0}" width="{W:.0}" height="{H:.0}" font-family="sans-serif">"##
    );
    let _ = writeln!(s, r##"<rect width="{W:.0}" height="{H:.0}" fill="#ffffff"/>"##);
    let _ = writeln!(
        s,
        r##"<text x="{:.1}" y="26" text-anchor="middle" font-size="16" font-weight="600" fill="#1a1a1a">{}</text>"##,
        W / 2.0,
        esc(title)
    );
    if !subtitle.is_empty() {
        let _ = writeln!(
            s,
            r##"<text x="{:.1}" y="43" text-anchor="middle" font-size="12" fill="#555555">{}</text>"##,
            W / 2.0,
            esc(subtitle)
        );
    }
    s
}

#[allow(clippy::too_many_arguments)]
fn draw_axes(
    s: &mut String,
    x_lo: f64,
    x_hi: f64,
    y_lo: f64,
    y_hi: f64,
    x_label: &str,
    y_label: &str,
    ref_zero: bool,
) {
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let tx = |x: f64| ML + (x - x_lo) / (x_hi - x_lo) * pw;
    let ty = |y: f64| MT + ph - (y - y_lo) / (y_hi - y_lo) * ph;

    // Frame
    let _ = writeln!(
        s,
        r##"<rect x="{ML:.1}" y="{MT:.1}" width="{pw:.1}" height="{ph:.1}" fill="#fafafa" stroke="#333333" stroke-width="1"/>"##
    );
    // Grid & ticks (5 ticks per axis)
    for i in 0..=4 {
        let frac = i as f64 / 4.0;
        let xv = x_lo + frac * (x_hi - x_lo);
        let px = tx(xv);
        let _ = writeln!(
            s,
            r##"<line x1="{px:.1}" y1="{MT:.1}" x2="{px:.1}" y2="{:.1}" stroke="#e2e2e2" stroke-width="1"/>"##,
            MT + ph
        );
        let _ = writeln!(
            s,
            r##"<text x="{px:.1}" y="{:.1}" text-anchor="middle" font-size="10" fill="#333333">{xv:.2}</text>"##,
            MT + ph + 16.0
        );
        let yv = y_lo + frac * (y_hi - y_lo);
        let py = ty(yv);
        let _ = writeln!(
            s,
            r##"<line x1="{ML:.1}" y1="{py:.1}" x2="{:.1}" y2="{py:.1}" stroke="#e2e2e2" stroke-width="1"/>"##,
            ML + pw
        );
        let _ = writeln!(
            s,
            r##"<text x="{:.1}" y="{:.1}" text-anchor="end" font-size="10" fill="#333333">{yv:.2}</text>"##,
            ML - 8.0,
            py + 3.5
        );
    }
    if ref_zero {
        if x_lo < 0.0 && x_hi > 0.0 {
            let zx = tx(0.0);
            let _ = writeln!(
                s,
                r##"<line x1="{zx:.1}" y1="{MT:.1}" x2="{zx:.1}" y2="{:.1}" stroke="#999999" stroke-width="1" stroke-dasharray="4,3"/>"##,
                MT + ph
            );
        }
        if y_lo < 0.0 && y_hi > 0.0 {
            let zy = ty(0.0);
            let _ = writeln!(
                s,
                r##"<line x1="{ML:.1}" y1="{zy:.1}" x2="{:.1}" y2="{zy:.1}" stroke="#999999" stroke-width="1" stroke-dasharray="4,3"/>"##,
                ML + pw
            );
        }
    }
    if !x_label.is_empty() {
        let _ = writeln!(
            s,
            r##"<text x="{:.1}" y="{:.1}" text-anchor="middle" font-size="12" fill="#222222">{}</text>"##,
            ML + pw / 2.0,
            H - 16.0,
            esc(x_label)
        );
    }
    if !y_label.is_empty() {
        let yc = MT + ph / 2.0;
        let _ = writeln!(
            s,
            r##"<text x="18" y="{yc:.1}" text-anchor="middle" font-size="12" fill="#222222" transform="rotate(-90 18 {yc:.1})">{}</text>"##,
            esc(y_label)
        );
    }
}

pub fn render_screeplot(
    evals: &[f64],
    title: &str,
    subtitle: &str,
    show_mean: bool,
    ci_bands: Option<&[(f64, f64)]>,
) -> String {
    let mut s = svg_open(title, subtitle);
    let n = evals.len();
    if n == 0 {
        s.push_str("</svg>\n");
        return s;
    }
    let mut y_vals = evals.to_vec();
    let bands = ci_bands.filter(|b| b.len() == n);
    if let Some(b) = bands {
        for &(lo, hi) in b {
            if lo.is_finite() {
                y_vals.push(lo);
            }
            if hi.is_finite() {
                y_vals.push(hi);
            }
        }
    }
    let (y_lo, y_hi) = nice_bounds(&y_vals, 0.1, true);
    let x_lo = 0.5;
    let x_hi = n as f64 + 0.5;
    draw_axes(&mut s, x_lo, x_hi, y_lo, y_hi, "Number", "Eigenvalue", false);
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let tx = |x: f64| ML + (x - x_lo) / (x_hi - x_lo) * pw;
    let ty = |y: f64| MT + ph - (y - y_lo) / (y_hi - y_lo) * ph;

    if let Some(b) = bands {
        let mut poly = String::new();
        let mut hi_pts = String::new();
        let mut lo_pts = String::new();
        for (i, &(_, hi)) in b.iter().enumerate() {
            let p = format!("{:.1},{:.1}", tx((i + 1) as f64), ty(hi));
            if i > 0 {
                poly.push(' ');
                hi_pts.push(' ');
            }
            poly.push_str(&p);
            hi_pts.push_str(&p);
        }
        for (i, &(lo, _)) in b.iter().enumerate().rev() {
            let p = format!("{:.1},{:.1}", tx((i + 1) as f64), ty(lo));
            poly.push(' ');
            poly.push_str(&p);
            if !lo_pts.is_empty() {
                lo_pts.push(' ');
            }
            lo_pts.push_str(&p);
        }
        let _ = writeln!(
            s,
            r##"<polygon fill="#1f5a8a" fill-opacity="0.18" stroke="none" points="{poly}"/>"##
        );
        let _ = writeln!(
            s,
            r##"<polyline fill="none" stroke="#1f5a8a" stroke-opacity="0.55" stroke-width="1" stroke-dasharray="3,3" points="{hi_pts}"/>"##
        );
        let _ = writeln!(
            s,
            r##"<polyline fill="none" stroke="#1f5a8a" stroke-opacity="0.55" stroke-width="1" stroke-dasharray="3,3" points="{lo_pts}"/>"##
        );
    }

    if show_mean {
        let mean_ev: f64 = evals.iter().sum::<f64>() / n as f64;
        let my = ty(mean_ev);
        let _ = writeln!(
            s,
            r##"<line x1="{ML:.1}" y1="{my:.1}" x2="{:.1}" y2="{my:.1}" stroke="#c0392b" stroke-width="1.2" stroke-dasharray="6,4"/>"##,
            ML + pw
        );
    }
    let mut pts = String::new();
    for (i, &ev) in evals.iter().enumerate() {
        let px = tx((i + 1) as f64);
        let py = ty(ev);
        if i > 0 {
            pts.push(' ');
        }
        let _ = write!(pts, "{px:.1},{py:.1}");
    }
    let _ = writeln!(
        s,
        r##"<polyline fill="none" stroke="#1f5a8a" stroke-width="2" points="{pts}"/>"##
    );
    for (i, &ev) in evals.iter().enumerate() {
        let px = tx((i + 1) as f64);
        let py = ty(ev);
        let _ = writeln!(
            s,
            r##"<circle cx="{px:.1}" cy="{py:.1}" r="4" fill="#1f5a8a" stroke="#ffffff" stroke-width="1"/>"##
        );
    }
    s.push_str("</svg>\n");
    s
}

#[allow(clippy::too_many_arguments)]
pub fn render_scatter_2d(
    title: &str,
    subtitle: &str,
    x_label: &str,
    y_label: &str,
    points: &[(f64, f64, String, usize)], // (x, y, label, series_idx)
    arrows: &[(f64, f64, String)],       // optional vectors from origin
    max_labels: usize,
    ref_zero: bool,
) -> String {
    let mut s = svg_open(title, subtitle);
    let mut xs: Vec<f64> = points.iter().map(|p| p.0).collect();
    let mut ys: Vec<f64> = points.iter().map(|p| p.1).collect();
    for a in arrows {
        xs.push(a.0);
        ys.push(a.1);
    }
    let (x_lo, x_hi) = nice_bounds(&xs, 0.14, !arrows.is_empty() || ref_zero);
    let (y_lo, y_hi) = nice_bounds(&ys, 0.14, !arrows.is_empty() || ref_zero);
    draw_axes(&mut s, x_lo, x_hi, y_lo, y_hi, x_label, y_label, ref_zero);
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let tx = |x: f64| ML + (x - x_lo) / (x_hi - x_lo) * pw;
    let ty = |y: f64| MT + ph - (y - y_lo) / (y_hi - y_lo) * ph;
    let palette = ["#1f5a8a", "#c0392b", "#27ae60", "#8e44ad", "#d35400"];

    if !arrows.is_empty() {
        let ox = tx(0.0);
        let oy = ty(0.0);
        for (ax, ay, lbl) in arrows {
            let ex = tx(*ax);
            let ey = ty(*ay);
            let _ = writeln!(
                s,
                r##"<line x1="{ox:.1}" y1="{oy:.1}" x2="{ex:.1}" y2="{ey:.1}" stroke="#c0392b" stroke-width="1.6"/>"##
            );
            let _ = writeln!(
                s,
                r##"<circle cx="{ex:.1}" cy="{ey:.1}" r="3" fill="#c0392b"/>"##
            );
            let _ = writeln!(
                s,
                r##"<text x="{:.1}" y="{:.1}" font-size="10" fill="#8b1e14">{}</text>"##,
                ex + 4.0,
                ey - 4.0,
                esc(lbl)
            );
        }
    }

    let label_step = if points.len() <= max_labels || max_labels == 0 {
        1
    } else {
        (points.len() / max_labels).max(1)
    };
    for (idx, (x, y, lbl, ser)) in points.iter().enumerate() {
        if !x.is_finite() || !y.is_finite() {
            continue;
        }
        let px = tx(*x);
        let py = ty(*y);
        let color = palette[ser % palette.len()];
        let r = if *ser == 1 { 4.2 } else { 3.6 };
        let _ = writeln!(
            s,
            r##"<circle cx="{px:.1}" cy="{py:.1}" r="{r:.1}" fill="{color}" fill-opacity="0.88"/>"##
        );
        if !lbl.is_empty() && idx % label_step == 0 {
            let _ = writeln!(
                s,
                r##"<text x="{:.1}" y="{:.1}" font-size="9.5" fill="{color}">{}</text>"##,
                px + 5.0,
                py - 4.0,
                esc(lbl)
            );
        }
    }
    s.push_str("</svg>\n");
    s
}

pub fn render_projection_plot(
    title: &str,
    subtitle: &str,
    coords: &[Vec<f64>],
    labels: &[String],
    groups: &[usize],
) -> String {
    let mut s = svg_open(title, subtitle);
    let n_dims = coords.first().map_or(0, Vec::len);
    if n_dims == 0 || coords.is_empty() {
        s.push_str("</svg>\n");
        return s;
    }
    let flat: Vec<f64> = coords.iter().flat_map(|r| r.iter().copied()).collect();
    let (y_lo, y_hi) = nice_bounds(&flat, 0.12, true);
    let x_lo = 0.5;
    let x_hi = n_dims as f64 + 0.5;
    draw_axes(&mut s, x_lo, x_hi, y_lo, y_hi, "Dimension", "Coordinate", true);
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let tx = |x: f64| ML + (x - x_lo) / (x_hi - x_lo) * pw;
    let ty = |y: f64| MT + ph - (y - y_lo) / (y_hi - y_lo) * ph;
    let palette = ["#1f5a8a", "#c0392b", "#27ae60", "#8e44ad", "#d35400"];

    for (i, row) in coords.iter().enumerate() {
        let g = groups.get(i).copied().unwrap_or(0);
        let color = palette[g % palette.len()];
        for (d, &v) in row.iter().enumerate().take(n_dims) {
            let px = tx((d + 1) as f64);
            let py = ty(v);
            let _ = writeln!(s, r##"<circle cx="{px:.1}" cy="{py:.1}" r="3.5" fill="{color}"/>"##);
            if let Some(lbl) = labels.get(i) {
                let _ = writeln!(
                    s,
                    r##"<text x="{:.1}" y="{:.1}" font-size="9" fill="{color}">{}</text>"##,
                    px + 5.0,
                    py + 3.0,
                    esc(lbl)
                );
            }
        }
    }
    s.push_str("</svg>\n");
    s
}

pub fn render_shepard_plot(
    title: &str,
    subtitle: &str,
    dissim: &[f64],
    fitted: &[f64],
    disparities: Option<&[f64]>,
) -> String {
    let mut s = svg_open(title, subtitle);
    let mut ys: Vec<f64> = fitted.to_vec();
    if let Some(disp) = disparities {
        ys.extend_from_slice(disp);
    }
    let (x_lo, x_hi) = nice_bounds(dissim, 0.08, true);
    let (y_lo, y_hi) = nice_bounds(&ys, 0.08, true);
    draw_axes(&mut s, x_lo, x_hi, y_lo, y_hi, "Dissimilarities", "Fitted distances", false);
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let tx = |x: f64| ML + (x - x_lo) / (x_hi - x_lo) * pw;
    let ty = |y: f64| MT + ph - (y - y_lo) / (y_hi - y_lo) * ph;

    // 45-degree reference line
    let d_lo = x_lo.max(y_lo);
    let d_hi = x_hi.min(y_hi);
    if d_hi > d_lo {
        let _ = writeln!(
            s,
            r##"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="#888888" stroke-width="1" stroke-dasharray="5,4"/>"##,
            tx(d_lo), ty(d_lo), tx(d_hi), ty(d_hi)
        );
    }
    for (x, y) in dissim.iter().zip(fitted) {
        let _ = writeln!(
            s,
            r##"<circle cx="{:.1}" cy="{:.1}" r="3" fill="#1f5a8a" fill-opacity="0.72"/>"##,
            tx(*x), ty(*y)
        );
    }
    if let Some(disp) = disparities {
        let mut pairs: Vec<(f64, f64)> = dissim.iter().copied().zip(disp.iter().copied()).collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let pts: String = pairs
            .iter()
            .map(|(x, y)| format!("{:.1},{:.1}", tx(*x), ty(*y)))
            .collect::<Vec<_>>()
            .join(" ");
        let _ = writeln!(
            s,
            r##"<polyline fill="none" stroke="#c0392b" stroke-width="1.8" points="{pts}"/>"##
        );
    }
    s.push_str("</svg>\n");
    s
}

pub fn render_procoverlay(
    title: &str,
    subtitle: &str,
    target_xy: &[(f64, f64)],
    fitted_xy: &[(f64, f64)],
    labels: &[String],
) -> String {
    let mut s = svg_open(title, subtitle);
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for &(x, y) in target_xy.iter().chain(fitted_xy.iter()) {
        xs.push(x);
        ys.push(y);
    }
    let (x_lo, x_hi) = nice_bounds(&xs, 0.14, true);
    let (y_lo, y_hi) = nice_bounds(&ys, 0.14, true);
    draw_axes(&mut s, x_lo, x_hi, y_lo, y_hi, "Dimension 1", "Dimension 2", true);
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let tx = |x: f64| ML + (x - x_lo) / (x_hi - x_lo) * pw;
    let ty = |y: f64| MT + ph - (y - y_lo) / (y_hi - y_lo) * ph;

    for (i, (&(txp, typ), &(fxp, fyp))) in target_xy.iter().zip(fitted_xy.iter()).enumerate() {
        let _ = writeln!(
            s,
            r##"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="#888888" stroke-width="1"/>"##,
            tx(txp), ty(typ), tx(fxp), ty(fyp)
        );
        let _ = writeln!(
            s,
            r##"<circle cx="{:.1}" cy="{:.1}" r="3.8" fill="#1f5a8a"/>"##,
            tx(txp), ty(typ)
        );
        let _ = writeln!(
            s,
            r##"<rect x="{:.1}" y="{:.1}" width="6" height="6" fill="#c0392b"/>"##,
            tx(fxp) - 3.0, ty(fyp) - 3.0
        );
        if let Some(lbl) = labels.get(i) {
            let _ = writeln!(
                s,
                r##"<text x="{:.1}" y="{:.1}" font-size="9" fill="#333333">{}</text>"##,
                tx(txp) + 5.0, ty(typ) - 4.0, esc(lbl)
            );
        }
    }
    s.push_str("</svg>\n");
    s
}

pub fn render_dendrogram(
    title: &str,
    subtitle: &str,
    n: usize,
    merges: &[(usize, usize, f64, usize)],
    leaf_labels: &[String],
    horizontal: bool,
    cut_value: Option<f64>,
) -> String {
    let mut s = svg_open(title, subtitle);
    if n == 0 || merges.is_empty() {
        s.push_str("</svg>\n");
        return s;
    }
    // Determine left-to-right leaf order via DFS from root merge.
    let root_id = n + merges.len() - 1;
    let mut children: BTreeMap<usize, (usize, usize, f64)> = BTreeMap::new();
    for (idx, &(a, b, h, _sz)) in merges.iter().enumerate() {
        children.insert(n + idx, (a, b, h));
    }
    let mut order: Vec<usize> = Vec::with_capacity(n);
    let mut stack = vec![root_id];
    while let Some(node) = stack.pop() {
        if let Some(&(a, b, _)) = children.get(&node) {
            stack.push(b);
            stack.push(a);
        } else {
            order.push(node);
        }
    }
    let mut node_pos: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
    for (pos, &leaf) in order.iter().enumerate() {
        node_pos.insert(leaf, (pos as f64, 0.0));
    }
    let max_h = merges
        .iter()
        .map(|m| m.2)
        .fold(0.0_f64, f64::max)
        .max(1e-12);
    let (h_lo, h_hi) = (0.0, max_h * 1.12);
    let l_lo = -0.5;
    let l_hi = n as f64 - 0.5;
    if horizontal {
        draw_axes(&mut s, h_lo, h_hi, l_lo, l_hi, "Dissimilarity measure", "Observation", false);
    } else {
        draw_axes(&mut s, l_lo, l_hi, h_lo, h_hi, "Observation", "Dissimilarity measure", false);
    }
    let pw = W - ML - MR;
    let ph = H - MT - MB;
    let map_xy = |leaf_x: f64, h: f64| -> (f64, f64) {
        if horizontal {
            (
                ML + (h - h_lo) / (h_hi - h_lo) * pw,
                MT + ph - (leaf_x - l_lo) / (l_hi - l_lo) * ph,
            )
        } else {
            (
                ML + (leaf_x - l_lo) / (l_hi - l_lo) * pw,
                MT + ph - (h - h_lo) / (h_hi - h_lo) * ph,
            )
        }
    };

    for (idx, &(a, b, h, _sz)) in merges.iter().enumerate() {
        let Some(&(xa, ha)) = node_pos.get(&a) else { continue; };
        let Some(&(xb, hb)) = node_pos.get(&b) else { continue; };
        let (p1x, p1y) = map_xy(xa, ha);
        let (p2x, p2y) = map_xy(xa, h);
        let (p3x, p3y) = map_xy(xb, h);
        let (p4x, p4y) = map_xy(xb, hb);
        let _ = writeln!(
            s,
            r##"<polyline fill="none" stroke="#1f5a8a" stroke-width="1.5" points="{p1x:.1},{p1y:.1} {p2x:.1},{p2y:.1} {p3x:.1},{p3y:.1} {p4x:.1},{p4y:.1}"/>"##
        );
        node_pos.insert(n + idx, (0.5 * (xa + xb), h));
    }

    if let Some(cv) = cut_value {
        let (cx1, cy1) = map_xy(l_lo, cv);
        let (cx2, cy2) = map_xy(l_hi, cv);
        let _ = writeln!(
            s,
            r##"<line x1="{cx1:.1}" y1="{cy1:.1}" x2="{cx2:.1}" y2="{cy2:.1}" stroke="#c0392b" stroke-width="1.2" stroke-dasharray="5,4"/>"##
        );
    }

    let step = if order.len() <= 24 { 1 } else { (order.len() / 24).max(1) };
    for (pos, &leaf) in order.iter().enumerate().step_by(step) {
        let lbl = leaf_labels
            .get(leaf)
            .cloned()
            .unwrap_or_else(|| format!("{}", leaf + 1));
        let (lx, ly) = map_xy(pos as f64, 0.0);
        if horizontal {
            let _ = writeln!(
                s,
                r##"<text x="{:.1}" y="{:.1}" text-anchor="end" font-size="8.5" fill="#333333">{}</text>"##,
                lx - 4.0, ly + 3.0, esc(&lbl)
            );
        } else {
            let _ = writeln!(
                s,
                r##"<text x="{lx:.1}" y="{:.1}" text-anchor="middle" font-size="8.5" fill="#333333">{}</text>"##,
                ly + 12.0, esc(&lbl)
            );
        }
    }
    s.push_str("</svg>\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn renders_valid_distinct_svgs() {
        let scree = render_screeplot(&[3.0, 1.5, 0.7, 0.2], "Scree", "", true, None);
        let scree_ci = render_screeplot(
            &[3.0, 1.5, 0.7, 0.2],
            "Scree CI",
            "",
            false,
            Some(&[(2.5, 3.5), (1.2, 1.8), (0.5, 0.9), (0.1, 0.3)]),
        );
        assert!(scree_ci.contains("<polygon"));
        let scatter = render_scatter_2d(
            "Scores",
            "",
            "Dim 1",
            "Dim 2",
            &[(1.0, -0.5, "a".into(), 0), (-0.8, 0.9, "b".into(), 1)],
            &[(0.7, 0.4, "v1".into())],
            10,
            true,
        );
        let dend = render_dendrogram(
            "Tree",
            "",
            3,
            &[(0, 1, 1.0, 2), (3, 2, 2.5, 3)],
            &["a".into(), "b".into(), "c".into()],
            false,
            Some(1.5),
        );
        let shep = render_shepard_plot(
            "Shepard",
            "",
            &[1.0, 2.0, 3.0],
            &[1.1, 1.9, 3.1],
            Some(&[1.0, 2.0, 3.0]),
        );
        for svg in [&scree, &scatter, &dend, &shep] {
            assert!(svg.starts_with("<svg "));
            assert!(svg.trim_end().ends_with("</svg>"));
        }
        assert_ne!(scree, scatter);
        assert_ne!(dend, shep);
    }
}
