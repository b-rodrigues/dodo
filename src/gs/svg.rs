use crate::gs::solver::{Direction, SolvedBounds};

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

/// Generates a self-contained headless SVG boundary plot for `graphbounds` + `graph export`.
pub fn render_bounds_svg(bounds: &SolvedBounds, title: &str, xtitle: &str, xdim_looks: bool) -> String {
    let (w, h, pad) = (640.0, 420.0, 60.0);
    let xs_raw: Vec<f64> = if xdim_looks {
        (1..=bounds.t.len()).map(|i| i as f64).collect()
    } else if let Some(ref lvls) = bounds.info_levels {
        lvls.clone()
    } else {
        bounds.t.clone()
    };
    let (x_min, x_max) = if xdim_looks || bounds.info_levels.is_some() {
        let lo = xs_raw.first().copied().unwrap_or(0.0);
        let hi = xs_raw.last().copied().unwrap_or(1.0);
        let span = (hi - lo).max(1.0);
        (lo - 0.05 * span, hi + 0.05 * span)
    } else {
        (
            xs_raw.first().copied().unwrap_or(0.0).min(0.0),
            xs_raw.last().copied().unwrap_or(1.0).max(1.0),
        )
    };
    let title = xml_escape(title);
    let xtitle = xml_escape(xtitle);

    let mut y_vals = vec![bounds.z_fixed, -bounds.z_fixed, 0.0];
    for (&e, &f) in bounds.eff_upper.iter().zip(&bounds.fut_upper) {
        if let Some(ev) = e {
            y_vals.push(ev);
            if bounds.direction.is_two_sided() { y_vals.push(-ev); }
        }
        if let Some(fv) = f {
            y_vals.push(fv);
            if bounds.direction.is_two_sided() { y_vals.push(-fv); }
        }
    }
    let y_min = y_vals.iter().copied().fold(f64::INFINITY, f64::min) - 0.5;
    let y_max = y_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 0.5;
    let map_x = |x: f64| pad + (x - x_min) / (x_max - x_min).max(1e-9) * (w - 2.0 * pad);
    let map_y = |y: f64| h - pad - (y - y_min) / (y_max - y_min).max(1e-9) * (h - 2.0 * pad);

    let sign = if matches!(bounds.direction, Direction::Lower) { -1.0 } else { 1.0 };
    let mut eff_pts = Vec::new();
    let mut fut_pts = Vec::new();
    for (i, &xv) in xs_raw.iter().enumerate() {
        if let Some(ev) = bounds.eff_upper[i] {
            eff_pts.push(format!("{:.1},{:.1}", map_x(xv), map_y(sign * ev)));
        }
        if let Some(fv) = bounds.fut_upper[i] {
            fut_pts.push(format!("{:.1},{:.1}", map_x(xv), map_y(sign * fv)));
        }
    }

    let mut svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="100%" height="100%" fill="#ffffff"/>
<text x="{cx}" y="28" text-anchor="middle" font-family="sans-serif" font-size="14">{title}</text>
<line x1="{pad}" y1="{y_axis}" x2="{x_right}" y2="{y_axis}" stroke="#333333"/>
<line x1="{pad}" y1="{pad}" x2="{pad}" y2="{y_axis}" stroke="#333333"/>
<text x="{cx}" y="{xt_y}" text-anchor="middle" font-family="sans-serif" font-size="12">{xtitle}</text>
"##,
        cx = 0.5 * w,
        y_axis = h - pad,
        x_right = w - pad,
        xt_y = h - 16.0,
    );
    if !eff_pts.is_empty() {
        svg.push_str(&format!(r##"<polyline fill="none" stroke="#1f77b4" stroke-width="2" points="{}"/>"##, eff_pts.join(" ")));
    }
    if !fut_pts.is_empty() {
        svg.push_str(&format!(r##"<polyline fill="none" stroke="#d62728" stroke-width="2" stroke-dasharray="5,4" points="{}"/>"##, fut_pts.join(" ")));
    }
    svg.push_str("</svg>\n");
    svg
}
