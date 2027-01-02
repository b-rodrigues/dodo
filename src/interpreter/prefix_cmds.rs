use super::*;
use crate::output::{print, println};
use super::coef_table::{fmt_g, fmt_int_commas, fmt_level, lookup_value_label};
use crate::regression::{
    chi2_sf, expand_rhs_design, f_inv, f_sf, fit_ols, invtukeyprob, invert_matrix, normal_cdf,
    normal_inv_cdf, t_inv_two_sided, t_two_sided_p, tukeyprob, wald_stat, FittedRegression,
    ModelKind, VceMode, WeightSpec,
};

type SuestModelScores = Result<
    (Vec<usize>, Vec<f64>, Vec<(String, String)>, Vec<Vec<f64>>, Vec<Vec<f64>>),
    String,
>;
type WaldRow = (usize, f64, usize, usize, f64, f64, Option<f64>);

#[inline]
fn pc_normal_pdf(x: f64) -> f64 {
    const INV_SQRT_2PI: f64 = 0.3989422804014327;
    INV_SQRT_2PI * (-0.5 * x * x).exp()
}

#[inline]
fn pc_logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let ex = x.exp();
        ex / (1.0 + ex)
    }
}

#[inline]
fn draw_uniform(rng: &RefCell<crate::rng::Mt64>) -> f64 {
    (rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
}

#[inline]
fn draw_idx(rng: &RefCell<crate::rng::Mt64>, upper: usize) -> usize {
    let u = draw_uniform(rng);
    ((u * (upper as f64)).floor() as usize).min(upper.saturating_sub(1))
}

fn draw_normal(rng: &RefCell<crate::rng::Mt64>) -> f64 {
    let u1 = draw_uniform(rng).max(1e-15);
    let u2 = draw_uniform(rng);
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

/// Marsaglia-Tsang Gamma(shape, 1) sampler with boost for shape < 1.
fn draw_gamma(rng: &RefCell<crate::rng::Mt64>, shape: f64) -> f64 {
    if shape < 1.0 {
        let g = draw_gamma(rng, shape + 1.0);
        let u = draw_uniform(rng).max(1e-300);
        return g * u.powf(1.0 / shape);
    }
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / (9.0 * d).sqrt();
    for _ in 0..10_000 {
        let x = draw_normal(rng);
        let v = 1.0 + c * x;
        if v <= 0.0 {
            continue;
        }
        let v3 = v * v * v;
        let u = draw_uniform(rng);
        let x2 = x * x;
        if u < 1.0 - 0.0331 * x2 * x2 || u.max(1e-300).ln() < 0.5 * x2 + d * (1.0 - v3 + v3.ln()) {
            return d * v3;
        }
    }
    shape
}

fn format_with_stata_fmt(x: f64, fmt_opt: Option<&str>, fallback_p: bool) -> String {
    if !x.is_finite() || x >= 8.98e307 {
        return ".".to_string();
    }
    if let Some(f) = fmt_opt {
        let s = f.trim().trim_start_matches('%');
        if let Some(core) = s.strip_suffix('f').or_else(|| s.strip_suffix('F')) {
            if let Some((_, dec_s)) = core.split_once('.') {
                if let Ok(dec) = dec_s.parse::<usize>() {
                    let v = if x == 0.0 { 0.0 } else { x };
                    return format!("{v:.dec$}");
                }
            }
        }
    }
    if fallback_p {
        format!("{x:.3}")
    } else {
        coef_table::fmt_g(x, 9)
    }
}

fn group_rows_by_vars(ds: &Dataset, rows: &[usize], var_names: &[String]) -> Result<Vec<Vec<usize>>, String> {
    let cols: Vec<usize> = var_names
        .iter()
        .map(|v| ds.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let mut map: HashMap<Vec<String>, Vec<usize>> = HashMap::new();
    for &r in rows {
        let key: Vec<String> = cols
            .iter()
            .map(|&c| crate::regression::cell_key_string(&ds.rows[r][c]))
            .collect();
        map.entry(key).or_default().push(r);
    }
    let mut groups: Vec<Vec<usize>> = map.into_values().collect();
    groups.sort_by_key(|g| g[0]);
    Ok(groups)
}

/// Split tokens allowing parenthesized groups `(v1 v2)` to stay together as a single block.
/// Stops when a top-level `if`, `in`, or `[weight]` qualifier begins.
fn parse_model_blocks(s: &str) -> (Vec<Vec<String>>, String) {
    let chars: Vec<char> = s.chars().collect();
    let n = chars.len();
    let mut i = 0usize;
    let mut blocks: Vec<Vec<String>> = Vec::new();
    let mut tail_start = n;

    while i < n {
        while i < n && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= n {
            break;
        }
        if chars[i] == '[' {
            tail_start = i;
            break;
        }
        if chars[i] == '(' {
            let start = i + 1;
            let mut depth = 1usize;
            i += 1;
            while i < n && depth > 0 {
                match chars[i] {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    _ => {}
                }
                i += 1;
            }
            let inner: String = chars[start..i].iter().collect();
            if i < n {
                i += 1;
            }
            let toks: Vec<String> = inner.split_whitespace().map(str::to_string).collect();
            if !toks.is_empty() {
                blocks.push(toks);
            }
        } else {
            let start = i;
            while i < n && !chars[i].is_whitespace() && chars[i] != '(' && chars[i] != '[' {
                i += 1;
            }
            let tok: String = chars[start..i].iter().collect();
            if tok.eq_ignore_ascii_case("if") || tok.eq_ignore_ascii_case("in") {
                tail_start = start;
                break;
            }
            if !tok.is_empty() {
                blocks.push(vec![tok]);
            }
        }
    }
    let tail: String = chars[tail_start..].iter().collect();
    (blocks, tail.trim().to_string())
}

/// Resolve a bare variable abbreviation (no `.` or `#`) to its full dataset variable name.
fn resolve_term_display(ds: &Dataset, tok: &str) -> String {
    if tok.contains('.') || tok.contains('#') {
        return tok.to_string();
    }
    if let Ok(idx) = ds.column_index(tok) {
        return ds.variables[idx].name.clone();
    }
    tok.to_string()
}

fn block_display_label(ds: &Dataset, toks: &[String]) -> String {
    toks.iter()
        .map(|t| resolve_term_display(ds, t))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Exact Clopper-Pearson binomial CI for `c` successes out of `n` trials.
fn exact_binom_ci(c: usize, n: usize, alpha: f64) -> (f64, f64) {
    if n == 0 {
        return (f64::NAN, f64::NAN);
    }
    let cf = c as f64;
    let nf = n as f64;
    let lo = if c == 0 {
        0.0
    } else {
        let d1 = 2.0 * cf;
        let d2 = 2.0 * (nf - cf + 1.0);
        let f_q = f_inv(d1, d2, alpha / 2.0);
        if f_q.is_finite() && f_q > 0.0 {
            (d1 * f_q) / (d2 + d1 * f_q)
        } else {
            0.0
        }
    };
    let hi = if c >= n {
        1.0
    } else {
        let d1 = 2.0 * (cf + 1.0);
        let d2 = 2.0 * (nf - cf);
        let f_q = f_inv(d1, d2, 1.0 - alpha / 2.0);
        if f_q.is_finite() && f_q > 0.0 {
            (d1 * f_q) / (d2 + d1 * f_q)
        } else {
            1.0
        }
    };
    (lo.clamp(0.0, 1.0), hi.clamp(0.0, 1.0))
}

/// Next lexicographic permutation of a slice; returns `false` when already at the last permutation.
fn next_permutation<T: PartialOrd>(a: &mut [T]) -> bool {
    if a.len() < 2 {
        return false;
    }
    let mut i = a.len() - 2;
    loop {
        if a[i] < a[i + 1] {
            break;
        }
        if i == 0 {
            a.reverse();
            return false;
        }
        i -= 1;
    }
    let mut j = a.len() - 1;
    while !a[i].lt(&a[j]) {
        j -= 1;
    }
    a.swap(i, j);
    a[i + 1..].reverse();
    true
}

fn cell_sort_key(c: &Cell) -> (u8, f64, String) {
    match c {
        Cell::Number(v) => (0, *v, String::new()),
        Cell::String(s) => (1, 0.0, s.clone()),
        Cell::Missing => (2, 0.0, String::new()),
        Cell::ExtendedMissing(e) => (3, e.code() as f64, String::new()),
    }
}

/// Replace calls to `func_name(...)` in `expr`, invoking `mapper` with the trimmed inner argument.
fn replace_fn_calls(expr: &str, func_names: &[&str], mapper: &dyn Fn(&str) -> Result<String, String>) -> Result<String, String> {
    let chars: Vec<char> = expr.chars().collect();
    let n = chars.len();
    let mut out = String::with_capacity(expr.len() + 32);
    let mut i = 0usize;
    let mut in_quotes = false;
    while i < n {
        let ch = chars[i];
        if ch == '"' {
            in_quotes = !in_quotes;
            out.push(ch);
            i += 1;
            continue;
        }
        if !in_quotes && (ch.is_ascii_alphabetic() || ch == '_') {
            let prev_ok = i == 0 || !(chars[i - 1].is_ascii_alphanumeric() || chars[i - 1] == '_' || chars[i - 1] == '.');
            if prev_ok {
                let start = i;
                while i < n && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                    i += 1;
                }
                let word: String = chars[start..i].iter().collect();
                let word_low = word.to_ascii_lowercase();
                if i < n && chars[i] == '(' && func_names.iter().any(|&fnm| word_low == fnm) {
                    let arg_start = i + 1;
                    let mut depth = 1usize;
                    let mut j = arg_start;
                    let mut iq = false;
                    while j < n && depth > 0 {
                        match chars[j] {
                            '"' => iq = !iq,
                            '(' if !iq => depth += 1,
                            ')' if !iq => {
                                depth -= 1;
                                if depth == 0 {
                                    break;
                                }
                            }
                            _ => {}
                        }
                        j += 1;
                    }
                    if depth == 0 {
                        let inner: String = chars[arg_start..j].iter().collect();
                        let replacement = mapper(inner.trim())?;
                        out.push_str(&replacement);
                        i = j + 1;
                        continue;
                    }
                }
                out.push_str(&word);
                continue;
            }
        }
        out.push(ch);
        i += 1;
    }
    Ok(out)
}

/// Convert a single Stata term name (e.g. `lwt`, `2.race`, `c.x#c.x`, `_cons`) into an expression.
fn term_name_to_expr(name: &str) -> String {
    let t = name.trim();
    if t == "_cons" {
        return "1".to_string();
    }
    if t.contains('#') {
        let parts: Vec<String> = t.split('#').map(term_name_to_expr).collect();
        return format!("({})", parts.join("*"));
    }
    if let Some((lvl_s, vname)) = t.split_once('.') {
        let cleaned = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
        if cleaned.is_empty() {
            // c.var or i.var
            return vname.to_string();
        }
        return format!("(({vname})=={cleaned})");
    }
    t.to_string()
}

fn format_cat_code(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

fn regression_eq_list(reg: &FittedRegression) -> Vec<String> {
    let mut eq_list: Vec<String> = Vec::new();
    for nm in reg.param_names() {
        let eq = nm.split_once(':').map(|(e, _)| e.to_string()).unwrap_or_default();
        if !eq_list.contains(&eq) {
            eq_list.push(eq);
        }
    }
    eq_list
}

fn resolve_outcome_value(reg: &FittedRegression, ds: Option<&Dataset>, raw: &str) -> Option<f64> {
    let trimmed = strip_quotes(raw.trim());
    if let Some(idx_s) = trimmed.strip_prefix('#') {
        let k = idx_s.trim().parse::<usize>().ok()?.checked_sub(1)?;
        return reg.categories.get(k).copied();
    }
    if let Ok(v) = trimmed.parse::<f64>() {
        return reg
            .categories
            .iter()
            .copied()
            .find(|&c| (c - v).abs() < 1e-9)
            .or(Some(v));
    }
    let ds = ds?;
    let col = ds.column_index(&reg.depvar_name).ok().unwrap_or(reg.depvar_col);
    let lname = ds.variables.get(col)?.value_label.as_str();
    if lname.is_empty() {
        return None;
    }
    let sl = ds.value_labels.iter().find(|s| s.name() == lname)?;
    sl.entries()
        .iter()
        .find(|e| e.label().eq_ignore_ascii_case(trimmed))
        .map(|e| e.value() as f64)
}

/// Build an explicit `_b[...]` linear predictor expression for `eqspec` (empty, `#k`, eqname, or value label).
fn build_xb_expr(reg: &FittedRegression, ds: Option<&Dataset>, eqspec: &str) -> String {
    let names = reg.param_names();
    let eq_list = regression_eq_list(reg);
    let spec = strip_quotes(eqspec.trim());
    let target_eq: Option<String> = if spec.is_empty() {
        eq_list.first().cloned()
    } else if let Some(num_s) = spec.strip_prefix('#') {
        num_s
            .trim()
            .parse::<usize>()
            .ok()
            .and_then(|n| n.checked_sub(1))
            .and_then(|idx| eq_list.get(idx).cloned())
    } else if let Some(found) = eq_list.iter().find(|e| e.eq_ignore_ascii_case(spec)) {
        Some(found.clone())
    } else if reg.kind == ModelKind::Mlogit {
        if let Some(oc) = resolve_outcome_value(reg, ds, spec) {
            if reg.base_outcome.is_some_and(|b| (b - oc).abs() < 1e-9) {
                return "0".to_string();
            }
            let cs = format_cat_code(oc);
            eq_list.iter().find(|e| e.eq_ignore_ascii_case(&cs)).cloned()
        } else {
            None
        }
    } else {
        eq_list
            .iter()
            .find(|eq| {
                lookup_value_label(ds, &reg.depvar_name, eq)
                    .is_some_and(|lbl| lbl.eq_ignore_ascii_case(spec))
            })
            .cloned()
    };
    let Some(target_eq) = target_eq else {
        return "0".to_string();
    };
    let mut parts: Vec<String> = Vec::new();
    for (j, nm) in names.iter().enumerate() {
        if j >= reg.coefs.len() {
            break;
        }
        let (eq, bare) = nm.split_once(':').unwrap_or(("", nm.as_str()));
        if eq != target_eq {
            continue;
        }
        if bare.starts_with('/') {
            continue;
        }
        if bare == "_cons" {
            parts.push(format!("_b[{nm}]"));
        } else {
            let x_expr = term_name_to_expr(bare);
            parts.push(format!("_b[{nm}]*{x_expr}"));
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        format!("({})", parts.join("+"))
    }
}

/// Build an explicit prediction formula referencing `xb()` / `_b[...]`.
fn build_predict_expr(reg: &FittedRegression, ds: Option<&Dataset>, opt: &str) -> String {
    let trimmed = opt.trim();
    let low = trimmed.to_ascii_lowercase();
    let normalized = trimmed.replace(',', " ");
    let mut outcome_arg: Option<String> = None;
    let mut has_xb = low == "xb";
    for tok in split_option_tokens(&normalized) {
        if let Some(inner) = parse_paren_option(&tok, &["outcome", "o"]) {
            outcome_arg = Some(inner);
        } else if tok.eq_ignore_ascii_case("xb") {
            has_xb = true;
        }
    }

    if reg.kind == ModelKind::Mlogit {
        let eq_list = regression_eq_list(reg);
        let outcome_code = if let Some(ref raw_out) = outcome_arg {
            resolve_outcome_value(reg, ds, raw_out)
        } else {
            reg.categories.first().copied()
        };
        if let Some(oc) = outcome_code {
            let is_base = reg.base_outcome.is_some_and(|b| (b - oc).abs() < 1e-9);
            if has_xb {
                if is_base {
                    return "0".to_string();
                }
                let cs = format_cat_code(oc);
                return build_xb_expr(reg, ds, &cs);
            }
            let mut denom_terms = vec!["1".to_string()];
            for eq in &eq_list {
                let xb_m = build_xb_expr(reg, ds, eq);
                denom_terms.push(format!("exp({xb_m})"));
            }
            let denom = denom_terms.join("+");
            if is_base {
                return format!("(1/({denom}))");
            }
            let cs = format_cat_code(oc);
            if eq_list.iter().any(|e| e.eq_ignore_ascii_case(&cs)) {
                let xb_k = build_xb_expr(reg, ds, &cs);
                return format!("(exp({xb_k})/({denom}))");
            }
        }
    }

    if has_xb && outcome_arg.is_none() {
        return build_xb_expr(reg, ds, "");
    }
    if low == "pr" || low == "p" || low == "mu" || low == "mean" || low.is_empty() {
        let xb = build_xb_expr(reg, ds, "");
        return match reg.kind {
            ModelKind::Logit | ModelKind::Clogit => format!("invlogit({xb})"),
            ModelKind::Probit => format!("normal({xb})"),
            ModelKind::Cloglog => format!("(1-exp(-exp({xb})))"),
            ModelKind::Poisson | ModelKind::Nbreg | ModelKind::Stcox => format!("exp({xb})"),
            _ => xb,
        };
    }
    build_xb_expr(reg, ds, "")
}

/// Parse a simple linear constraint like `tenure = 0`, `x1 - x2 = 1`, `x1 = x2` into `(R, rhs, label)`.
fn parse_linear_constraint(spec: &str, param_names: &[String]) -> Result<(Vec<f64>, f64, String), String> {
    let p = param_names.len();
    let trimmed = spec.trim();
    let (lhs, rhs_s) = if let Some(eq_pos) = find_top_level_char(trimmed, '=') {
        (trimmed[..eq_pos].trim(), trimmed[eq_pos + 1..].trim())
    } else {
        (trimmed, "0")
    };

    let mut r = vec![0.0; p];
    let norm_op = |op: &str| -> String {
        let ol = op.trim().to_ascii_lowercase();
        if let Some(num) = ol
            .strip_suffix("bn")
            .or_else(|| ol.strip_suffix('b'))
            .or_else(|| ol.strip_suffix('o'))
        {
            if !num.is_empty() && num.parse::<f64>().is_ok() {
                return num.to_string();
            }
        }
        ol
    };
    let part_match = |param_part: &str, query_part: &str, allow_prefix: bool| -> bool {
        let pp = param_part.trim().to_ascii_lowercase();
        let qp = query_part.trim().to_ascii_lowercase();
        if pp == qp {
            return true;
        }
        if let Some((qop, qvar)) = qp.split_once('.') {
            if let Some((pop, pvar)) = pp.split_once('.') {
                if norm_op(qop) == norm_op(pop) {
                    return pvar == qvar || (allow_prefix && pvar.starts_with(qvar));
                }
            }
            return false;
        }
        let pbase = if let Some((pop, pvar)) = pp.split_once('.') {
            if pop == "c" || pop == "co" {
                pvar
            } else {
                pp.as_str()
            }
        } else {
            pp.as_str()
        };
        pbase == qp || (allow_prefix && pbase.starts_with(&qp))
    };
    let find_idx = |tok: &str| -> Result<usize, String> {
        let t = tok.trim();
        let inner = t
            .strip_prefix("_b[")
            .and_then(|s| s.strip_suffix(']'))
            .unwrap_or(t);
        if let Some(i) = param_names.iter().position(|n| n == inner) {
            return Ok(i);
        }
        if let Some(i) = param_names.iter().position(|n| n.eq_ignore_ascii_case(inner)) {
            return Ok(i);
        }
        // Exact match ignoring equation prefix or `c.` prefix
        if let Some(i) = param_names.iter().position(|n| {
            let bare = n.split_once(':').map(|(_, b)| b).unwrap_or(n);
            let pparts: Vec<&str> = bare.split('#').collect();
            let qparts: Vec<&str> = inner.split('#').collect();
            pparts.len() == qparts.len()
                && pparts
                    .iter()
                    .zip(qparts.iter())
                    .all(|(pp, qp)| part_match(pp, qp, false))
        }) {
            return Ok(i);
        }
        // Unambiguous Stata unabbreviation match (supports `ten`, `ttl`, `ten#ttl`)
        let qparts: Vec<&str> = inner.split('#').collect();
        let matches: Vec<usize> = param_names
            .iter()
            .enumerate()
            .filter_map(|(i, n)| {
                let bare = n.split_once(':').map(|(_, b)| b).unwrap_or(n);
                let pparts: Vec<&str> = bare.split('#').collect();
                if pparts.len() == qparts.len()
                    && pparts
                        .iter()
                        .zip(qparts.iter())
                        .all(|(pp, qp)| part_match(pp, qp, true))
                {
                    Some(i)
                } else {
                    None
                }
            })
            .collect();
        if matches.len() == 1 {
            return Ok(matches[0]);
        }
        if matches.len() > 1 {
            return Err(format!("coefficient '{inner}' is ambiguous"));
        }
        if let Some(i) = param_names.iter().position(|n| {
            let bare = n.split_once(':').map(|(_, b)| b).unwrap_or(n);
            bare.rsplit_once('.').is_some_and(|(_, v)| v.eq_ignore_ascii_case(inner))
        }) {
            return Ok(i);
        }
        Err(format!("coefficient '{inner}' not found"))
    };

    let parse_side = |expr: &str, side_sign: f64, r_out: &mut [f64], rhs_out: &mut f64| -> Result<(), String> {
        let mut terms: Vec<(f64, String)> = Vec::new();
        let mut cur = String::new();
        let mut sign = 1.0;
        let mut depth = 0usize;
        for ch in expr.chars() {
            match ch {
                '[' | '(' => {
                    depth += 1;
                    cur.push(ch);
                }
                ']' | ')' => {
                    depth = depth.saturating_sub(1);
                    cur.push(ch);
                }
                '+' if depth == 0 && !cur.trim().is_empty() => {
                    terms.push((sign, cur.trim().to_string()));
                    cur.clear();
                    sign = 1.0;
                }
                '-' if depth == 0 && !cur.trim().is_empty() => {
                    terms.push((sign, cur.trim().to_string()));
                    cur.clear();
                    sign = -1.0;
                }
                '-' if depth == 0 && cur.trim().is_empty() => {
                    sign = -sign;
                }
                '+' if depth == 0 && cur.trim().is_empty() => {}
                _ => cur.push(ch),
            }
        }
        if !cur.trim().is_empty() {
            terms.push((sign, cur.trim().to_string()));
        }
        for (sgn, tok) in terms {
            if let Ok(num) = tok.parse::<f64>() {
                *rhs_out -= side_sign * sgn * num;
                continue;
            }
            let (coef, name) = if let Some((c_s, nm)) = tok.split_once('*') {
                if let Ok(c) = c_s.trim().parse::<f64>() {
                    (c, nm.trim())
                } else if let Ok(c) = nm.trim().parse::<f64>() {
                    (c, c_s.trim())
                } else {
                    (1.0, tok.as_str())
                }
            } else {
                (1.0, tok.as_str())
            };
            let idx = find_idx(name)?;
            r_out[idx] += side_sign * sgn * coef;
        }
        Ok(())
    };

    let mut rhs_val = 0.0;
    parse_side(lhs, 1.0, &mut r, &mut rhs_val)?;
    if let Ok(v) = rhs_s.parse::<f64>() {
        rhs_val += v;
    } else if !rhs_s.is_empty() {
        parse_side(rhs_s, -1.0, &mut r, &mut rhs_val)?;
    }
    // Canonical label matching Stata output (e.g. `tenure - ttl_exp = 0`, `1.collgrad - 1.union = 1`)
    let mut parts_lbl: Vec<String> = Vec::new();
    for (j, &w) in r.iter().enumerate() {
        if w.abs() < 1e-12 {
            continue;
        }
        let nm = &param_names[j];
        if parts_lbl.is_empty() {
            if (w - 1.0).abs() < 1e-12 {
                parts_lbl.push(nm.clone());
            } else if (w + 1.0).abs() < 1e-12 {
                parts_lbl.push(format!("- {nm}"));
            } else {
                parts_lbl.push(format!("{}*{nm}", fmt_g(w, 9)));
            }
        } else if (w - 1.0).abs() < 1e-12 {
            parts_lbl.push(format!("+ {nm}"));
        } else if (w + 1.0).abs() < 1e-12 {
            parts_lbl.push(format!("- {nm}"));
        } else if w > 0.0 {
            parts_lbl.push(format!("+ {}*{nm}", fmt_g(w, 9)));
        } else {
            parts_lbl.push(format!("- {}*{nm}", fmt_g(-w, 9)));
        }
    }
    let rhs_txt = if rhs_val.abs() < 1e-12 {
        "0".to_string()
    } else {
        fmt_g(rhs_val, 9)
    };
    let label = if parts_lbl.is_empty() {
        if find_top_level_char(trimmed, '=').is_some() {
            format!("{lhs} = {rhs_s}")
        } else {
            format!("{trimmed} = 0")
        }
    } else {
        format!("{} = {rhs_txt}", parts_lbl.join(" "))
    };
    Ok((r, rhs_val, label))
}

/// Bron-Kerbosch maximal cliques for compact letter display (CLD).
/// `non_sig[i][j]` is true iff margins `i` and `j` are NOT significantly different.
pub(super) fn compute_cld_groups(non_sig: &[Vec<bool>]) -> (Vec<String>, usize) {
    let k = non_sig.len();
    let mut cliques: Vec<Vec<usize>> = Vec::new();
    fn bk(
        r: &mut Vec<usize>,
        mut p: Vec<usize>,
        mut x: Vec<usize>,
        adj: &[Vec<bool>],
        out: &mut Vec<Vec<usize>>,
    ) {
        if p.is_empty() && x.is_empty() {
            let mut c = r.clone();
            c.sort_unstable();
            out.push(c);
            return;
        }
        let u = p.first().or_else(|| x.first()).copied().unwrap_or(0);
        let candidates: Vec<usize> = p.iter().copied().filter(|&v| v == u || !adj[u][v]).collect();
        for v in candidates {
            r.push(v);
            let p_next: Vec<usize> = p.iter().copied().filter(|&w| w != v && adj[v][w]).collect();
            let x_next: Vec<usize> = x.iter().copied().filter(|&w| w != v && adj[v][w]).collect();
            bk(r, p_next, x_next, adj, out);
            r.pop();
            p.retain(|&w| w != v);
            x.push(v);
        }
    }
    let mut r = Vec::new();
    let p: Vec<usize> = (0..k).collect();
    let x = Vec::new();
    bk(&mut r, p, x, non_sig, &mut cliques);

    // Filter out redundant cliques that don't add any uncovered pair? No, maximal cliques match Stata
    // for ordered means. Sort by (first element, last element).
    cliques.sort_by(|a, b| a[0].cmp(&b[0]).then_with(|| a.last().cmp(&b.last())));

    let letter_for = |idx: usize| -> String {
        if idx < 26 {
            ((b'A' + idx as u8) as char).to_string()
        } else {
            let mut n = idx;
            let mut s = String::new();
            loop {
                s.push((b'A' + (n % 26) as u8) as char);
                if n < 26 {
                    break;
                }
                n = n / 26 - 1;
            }
            s.chars().rev().collect()
        }
    };

    let mut labels = vec![String::new(); k];
    for (ci, clique) in cliques.iter().enumerate() {
        let ltr = letter_for(ci);
        for &m in clique {
            labels[m].push_str(&ltr);
        }
    }
    (labels, cliques.len())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum MCompareMethod {
    NoAdjust,
    Bonferroni,
    Sidak,
    Scheffe,
    Tukey,
    Snk,
    Duncan,
    Dunnett,
}

impl MCompareMethod {
    fn parse(raw: &str) -> Result<Self, String> {
        let low = raw.split_whitespace().next().unwrap_or("").to_ascii_lowercase();
        if low.is_empty() || "noadjust".starts_with(&low) {
            Ok(Self::NoAdjust)
        } else if "bonferroni".starts_with(&low) {
            Ok(Self::Bonferroni)
        } else if "sidak".starts_with(&low) {
            Ok(Self::Sidak)
        } else if "scheffe".starts_with(&low) {
            Ok(Self::Scheffe)
        } else if "tukey".starts_with(&low) {
            Ok(Self::Tukey)
        } else if low == "snk" {
            Ok(Self::Snk)
        } else if "duncan".starts_with(&low) {
            Ok(Self::Duncan)
        } else if "dunnett".starts_with(&low) {
            Ok(Self::Dunnett)
        } else {
            Err(rc_err(198, format!("mcompare({raw}) is not supported")))
        }
    }

    fn key(self) -> &'static str {
        match self {
            Self::NoAdjust => "noadjust",
            Self::Bonferroni => "bonferroni",
            Self::Sidak => "sidak",
            Self::Scheffe => "scheffe",
            Self::Tukey => "tukey",
            Self::Snk => "snk",
            Self::Duncan => "duncan",
            Self::Dunnett => "dunnett",
        }
    }

    fn title(self) -> &'static str {
        match self {
            Self::NoAdjust => "Unadjusted",
            Self::Bonferroni => "Bonferroni",
            Self::Sidak => "Sidak",
            Self::Scheffe => "Scheffe",
            Self::Tukey => "Tukey",
            Self::Snk => "SNK",
            Self::Duncan => "Duncan",
            Self::Dunnett => "Dunnett",
        }
    }
}

/// Lanczos approximation to `ln(Gamma(z))` for `z > 0`.
fn pc_ln_gamma(z: f64) -> f64 {
    const P: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = P[0];
    for (i, &c) in P.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

/// Two-sided Dunnett many-one t CDF for `m = k - 1` balanced comparisons (rho = 0.5), infinite df:
/// `P(max_i |X_i| <= c) = \int_{-\infty}^\infty \phi(z) [\Phi(z + c\sqrt{2}) - \Phi(z - c\sqrt{2})]^m dz`.
fn dunnett_cdf_inf(m: f64, c: f64) -> f64 {
    if c <= 0.0 {
        return 0.0;
    }
    let a = c * std::f64::consts::SQRT_2;
    let z_max = 9.0_f64;
    let n_steps = 128usize;
    let h = z_max / (n_steps as f64);
    let mut sum = 0.0_f64;
    for i in 0..n_steps {
        let z = (i as f64 + 0.5) * h;
        let phi = pc_normal_pdf(z);
        let diff = (normal_cdf(z + a) - normal_cdf(z - a)).clamp(0.0, 1.0);
        if diff > 0.0 {
            sum += phi * diff.powf(m);
        }
    }
    (2.0 * sum * h).clamp(0.0, 1.0)
}

/// Two-sided Dunnett many-one t CDF for `m = k - 1` balanced comparisons and residual `df`.
fn dunnett_cdf(m: f64, df: Option<f64>, c: f64) -> f64 {
    if c <= 0.0 || !c.is_finite() {
        return if c <= 0.0 { 0.0 } else { 1.0 };
    }
    let mf = m.max(1.0);
    let Some(nu) = df else {
        return dunnett_cdf_inf(mf, c);
    };
    if !nu.is_finite() || nu <= 0.0 || nu >= 1e6 {
        return dunnett_cdf_inf(mf, c);
    }
    let half_nu = 0.5 * nu;
    let log_c = 2.0_f64.ln() + half_nu * half_nu.ln() - pc_ln_gamma(half_nu);
    let sigma_t = 1.0 / (2.0 * nu).sqrt();
    let t_lo = -(8.5 * sigma_t).max(16.0 / nu).min(20.0);
    let t_hi = (7.5 * sigma_t).min(3.5);
    let n_steps = 128usize;
    let h = (t_hi - t_lo) / (n_steps as f64);
    let mut sum = 0.0_f64;
    for i in 0..n_steps {
        let t = t_lo + (i as f64 + 0.5) * h;
        let s = t.exp();
        let log_wt = log_c + nu * t - half_nu * s * s;
        if log_wt > -60.0 {
            sum += log_wt.exp() * dunnett_cdf_inf(mf, c * s);
        }
    }
    (sum * h).clamp(0.0, 1.0)
}

/// Inverse two-sided Dunnett many-one t CDF.
fn inv_dunnett_cdf(m: f64, df: Option<f64>, p: f64) -> f64 {
    let mut lo = 0.0_f64;
    let mut hi = 4.0_f64;
    while dunnett_cdf(m, df, hi) < p && hi < 1e4 {
        hi *= 2.0;
    }
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if dunnett_cdf(m, df, mid) < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-11 * hi.max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

fn collect_indicator_cols(term: &crate::regression::DesignTerm, out: &mut Vec<usize>) {
    match term {
        crate::regression::DesignTerm::Indicator { col, .. } => {
            if !out.contains(col) {
                out.push(*col);
            }
        }
        crate::regression::DesignTerm::Product(parts) => {
            for p in parts {
                collect_indicator_cols(p, out);
            }
        }
        crate::regression::DesignTerm::Continuous(_) => {}
    }
}

/// Compute adjusted p-value and critical multiplier for pairwise comparison `|t|`
/// given `k` margins, `m_comp` total comparisons, residual `df` (`None` = normal), and `alpha`.
fn mcompare_p_and_crit(
    method: MCompareMethod,
    abs_t: f64,
    k: usize,
    m_comp: usize,
    df: Option<f64>,
    alpha: f64,
    rank_span: usize,
) -> (f64, f64) {
    let base_p = |t_abs: f64| match df {
        Some(d) => t_two_sided_p(t_abs, d),
        None => 2.0 * (1.0 - normal_cdf(t_abs)),
    };
    let base_crit = |a: f64| match df {
        Some(d) => t_inv_two_sided(a, d),
        None => normal_inv_cdf(1.0 - a / 2.0),
    };
    let m = (m_comp.max(1)) as f64;
    let kf = (k.max(2)) as f64;
    match method {
        MCompareMethod::NoAdjust => (base_p(abs_t), base_crit(alpha)),
        MCompareMethod::Bonferroni => ((m * base_p(abs_t)).min(1.0), base_crit(alpha / m)),
        MCompareMethod::Sidak => {
            let p_u = base_p(abs_t);
            let p_adj = 1.0 - (1.0 - p_u).powf(m);
            let a_c = 1.0 - (1.0 - alpha).powf(1.0 / m);
            (p_adj.clamp(0.0, 1.0), base_crit(a_c))
        }
        MCompareMethod::Scheffe => {
            let d1 = kf - 1.0;
            let f_val = abs_t * abs_t / d1;
            let (p, crit) = match df {
                Some(d2) => (
                    f_sf(f_val, d1, d2),
                    (d1 * f_inv(d1, d2, 1.0 - alpha)).max(0.0).sqrt(),
                ),
                None => (
                    chi2_sf(abs_t * abs_t, d1),
                    // Approximate chi2 quantile via Wilson-Hilferty / bisection
                    {
                        let mut lo = 0.0_f64;
                        let mut hi = d1 + 10.0 * d1.sqrt() + 10.0;
                        while chi2_sf(hi, d1) > alpha && hi < 1e8 {
                            hi *= 2.0;
                        }
                        for _ in 0..80 {
                            let mid = 0.5 * (lo + hi);
                            if chi2_sf(mid, d1) > alpha {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        (0.5 * (lo + hi)).sqrt()
                    },
                ),
            };
            (p.clamp(0.0, 1.0), crit)
        }
        MCompareMethod::Tukey => {
            let q = abs_t * std::f64::consts::SQRT_2;
            let p = tukeyprob(kf, df, q).map(|cdf| 1.0 - cdf).unwrap_or_else(|| base_p(abs_t));
            let crit = invtukeyprob(kf, df, 1.0 - alpha)
                .map(|qc| qc / std::f64::consts::SQRT_2)
                .unwrap_or_else(|| base_crit(alpha));
            (p.clamp(0.0, 1.0), crit)
        }
        MCompareMethod::Snk => {
            let rf = (rank_span.max(2)) as f64;
            let q = abs_t * std::f64::consts::SQRT_2;
            let p = tukeyprob(rf, df, q).map(|cdf| 1.0 - cdf).unwrap_or_else(|| base_p(abs_t));
            let crit = invtukeyprob(rf, df, 1.0 - alpha)
                .map(|qc| qc / std::f64::consts::SQRT_2)
                .unwrap_or_else(|| base_crit(alpha));
            (p.clamp(0.0, 1.0), crit)
        }
        MCompareMethod::Duncan => {
            let rf = (rank_span.max(2)) as f64;
            let alpha_r = 1.0 - (1.0 - alpha).powf(rf - 1.0);
            let q = abs_t * std::f64::consts::SQRT_2;
            let p_raw = tukeyprob(rf, df, q).map(|cdf| 1.0 - cdf).unwrap_or_else(|| base_p(abs_t));
            let p = 1.0 - (1.0 - p_raw).powf(1.0 / (rf - 1.0));
            let crit = invtukeyprob(rf, df, 1.0 - alpha_r)
                .map(|qc| qc / std::f64::consts::SQRT_2)
                .unwrap_or_else(|| base_crit(alpha));
            (p.clamp(0.0, 1.0), crit)
        }
        MCompareMethod::Dunnett => {
            let m_d = (kf - 1.0).max(1.0);
            let p_adj = 1.0 - dunnett_cdf(m_d, df, abs_t);
            let crit = inv_dunnett_cdf(m_d, df, 1.0 - alpha);
            (p_adj.clamp(0.0, 1.0), crit)
        }
    }
}

/// Extract model score vectors `s_i` (`N_est x p`) and bread matrix `B = (-H)^{-1}` (`p x p`)
/// for `suest`. Also returns `(active_rows, expanded_coefs, eq_labels)` where `eq_labels` maps
/// each parameter to `(eq_name, var_name)` before prefixing with model name.
#[allow(clippy::needless_range_loop)]
fn compute_suest_model_scores(
    ds: &Dataset,
    reg: &FittedRegression,
    svy_w_col: Option<usize>,
) -> SuestModelScores {
    let est_rows: Vec<usize> = reg
        .sample_mask
        .iter()
        .enumerate()
        .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
        .collect();
    let n = est_rows.len();
    if n == 0 {
        return Err("suest: estimation sample is empty".to_string());
    }

    match reg.kind {
        ModelKind::Ols | ModelKind::Areg => {
            let k = reg.terms.len() + if reg.noconstant { 0 } else { 1 };
            let p = k + 1; // + lnvar
            let mut x_rows = Vec::with_capacity(n);
            let mut e_vec = Vec::with_capacity(n);
            let mut rss = 0.0;
            for &r in &est_rows {
                let cells = &ds.rows[r];
                let yv = cells[reg.depvar_col].as_number().unwrap_or(0.0);
                let mut xr = Vec::with_capacity(k);
                for term in &reg.terms {
                    xr.push(term.eval(cells).unwrap_or(0.0));
                }
                if !reg.noconstant {
                    xr.push(1.0);
                }
                let xb: f64 = xr.iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
                let ei = yv - xb;
                rss += ei * ei;
                x_rows.push(xr);
                e_vec.push(ei);
            }
            let df = n.saturating_sub(k).max(1) as f64;
            let sigma2 = (rss / df).max(1e-30);
            let lnvar = sigma2.ln();

            let mut xtx = vec![vec![0.0; k]; k];
            for xr in &x_rows {
                for a in 0..k {
                    for b in a..k {
                        xtx[a][b] += xr[a] * xr[b];
                    }
                }
            }
            for a in 0..k {
                for b in 0..a {
                    xtx[a][b] = xtx[b][a];
                }
            }
            let xtx_inv = invert_matrix(&xtx)?;
            let mut bread = vec![vec![0.0; p]; p];
            for a in 0..k {
                for b in 0..k {
                    bread[a][b] = xtx_inv[a][b];
                }
            }
            bread[k][k] = 2.0 / (n as f64);

            let mut scores = vec![vec![0.0; p]; n];
            for i in 0..n {
                let ei = e_vec[i];
                for a in 0..k {
                    scores[i][a] = ei * x_rows[i][a];
                }
                scores[i][k] = 0.5 * (ei * ei / sigma2 - 1.0);
            }

            let mut coefs = reg.coefs[..k.min(reg.coefs.len())].to_vec();
            while coefs.len() < k {
                coefs.push(0.0);
            }
            coefs.push(lnvar);

            let pnames = reg.param_names();
            let mut eq_labels = Vec::with_capacity(p);
            for j in 0..k {
                let nm = pnames.get(j).cloned().unwrap_or_else(|| "_cons".to_string());
                eq_labels.push(("mean".to_string(), nm));
            }
            eq_labels.push(("lnvar".to_string(), "_cons".to_string()));
            Ok((est_rows, coefs, eq_labels, bread, scores))
        }
        ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog | ModelKind::Poisson => {
            let k = reg.terms.len() + if reg.noconstant { 0 } else { 1 };
            let mut x_rows = Vec::with_capacity(n);
            let mut y_vec = Vec::with_capacity(n);
            for &r in &est_rows {
                let cells = &ds.rows[r];
                let yv = cells[reg.depvar_col].as_number().unwrap_or(0.0);
                let mut xr = Vec::with_capacity(k);
                for term in &reg.terms {
                    xr.push(term.eval(cells).unwrap_or(0.0));
                }
                if !reg.noconstant {
                    xr.push(1.0);
                }
                x_rows.push(xr);
                y_vec.push(yv);
            }
            let mut hess = vec![vec![0.0; k]; k];
            let mut scores = vec![vec![0.0; k]; n];
            for i in 0..n {
                let eta: f64 = x_rows[i].iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
                let yi = y_vec[i];
                let (s_i, h_i) = match reg.kind {
                    ModelKind::Logit => {
                        let p = pc_logistic(eta);
                        (yi - p, p * (1.0 - p))
                    }
                    ModelKind::Probit => {
                        let phi = pc_normal_pdf(eta);
                        let cdf = normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                        let g = if yi != 0.0 { phi / cdf } else { -phi / (1.0 - cdf) };
                        let h = g * (g + eta);
                        (g, h)
                    }
                    ModelKind::Cloglog => {
                        let ee = eta.clamp(-30.0, 10.0).exp();
                        let mu = (1.0 - (-ee).exp()).clamp(1e-15, 1.0 - 1e-15);
                        let dmu = ee * (1.0 - mu);
                        let s = (yi - mu) / (mu * (1.0 - mu)) * dmu;
                        let h = (dmu * dmu) / (mu * (1.0 - mu));
                        (s, h)
                    }
                    ModelKind::Poisson => {
                        let mu = eta.clamp(-30.0, 30.0).exp();
                        (yi - mu, mu)
                    }
                    _ => unreachable!(),
                };
                for a in 0..k {
                    scores[i][a] = s_i * x_rows[i][a];
                    for b in a..k {
                        hess[a][b] += h_i * x_rows[i][a] * x_rows[i][b];
                    }
                }
            }
            for a in 0..k {
                for b in 0..a {
                    hess[a][b] = hess[b][a];
                }
            }
            let bread = invert_matrix(&hess)?;
            let pnames = reg.param_names();
            let eq_labels: Vec<(String, String)> = (0..k)
                .map(|j| {
                    let nm = pnames.get(j).cloned().unwrap_or_else(|| "_cons".to_string());
                    (reg.depvar_name.clone(), nm)
                })
                .collect();
            Ok((est_rows, reg.coefs[..k].to_vec(), eq_labels, bread, scores))
        }
        ModelKind::Mlogit => {
            let categories = &reg.categories;
            let base_outcome = reg.base_outcome.unwrap_or_else(|| categories.first().copied().unwrap_or(0.0));
            let non_base: Vec<f64> = categories
                .iter()
                .copied()
                .filter(|&c| (c - base_outcome).abs() >= 1e-9)
                .collect();
            let n_eq = non_base.len();
            let k_per_eq = reg.terms.len() + if reg.noconstant { 0 } else { 1 };
            let d_full = n_eq * k_per_eq;
            if d_full != reg.coefs.len() {
                return Err("suest: mlogit coefficient dimension mismatch".to_string());
            }

            let mut x_rows = Vec::with_capacity(n);
            let mut y_eq = Vec::with_capacity(n);
            for &r in &est_rows {
                let cells = &ds.rows[r];
                let yv = cells[reg.depvar_col].as_number().unwrap_or(0.0);
                let mut xr = Vec::with_capacity(k_per_eq);
                for term in &reg.terms {
                    xr.push(term.eval(cells).unwrap_or(0.0));
                }
                if !reg.noconstant {
                    xr.push(1.0);
                }
                x_rows.push(xr);
                let pos = if (yv - base_outcome).abs() < 1e-9 {
                    None
                } else {
                    non_base.iter().position(|&c| (c - yv).abs() < 1e-9)
                };
                y_eq.push(pos);
            }

            // Identify active (non-omitted) parameters
            let active_idx: Vec<usize> = (0..d_full)
                .filter(|&j| !(reg.coefs[j] == 0.0 && reg.ses[j] == 0.0))
                .collect();
            let d_act = active_idx.len();

            let mut hess_sub = vec![vec![0.0; d_act]; d_act];
            let mut obs_scores_full = vec![vec![0.0; d_full]; n];
            let mut probs = vec![0.0; n_eq];
            for i in 0..n {
                let mut max_eta = 0.0_f64;
                for m in 0..n_eq {
                    let mut e = 0.0;
                    for j in 0..k_per_eq {
                        e += x_rows[i][j] * reg.coefs[m * k_per_eq + j];
                    }
                    if e > max_eta {
                        max_eta = e;
                    }
                    probs[m] = e;
                }
                let mut denom = (-max_eta).exp();
                for m in 0..n_eq {
                    let ex = (probs[m] - max_eta).exp();
                    probs[m] = ex;
                    denom += ex;
                }
                for m in 0..n_eq {
                    probs[m] /= denom;
                }
                for m in 0..n_eq {
                    let ind = if y_eq[i] == Some(m) { 1.0 } else { 0.0 };
                    let s = ind - probs[m];
                    for j in 0..k_per_eq {
                        obs_scores_full[i][m * k_per_eq + j] = s * x_rows[i][j];
                    }
                }
                for ai in 0..d_act {
                    let fi = active_idx[ai];
                    let mi = fi / k_per_eq;
                    let xi = x_rows[i][fi % k_per_eq];
                    for aj in ai..d_act {
                        let fj = active_idx[aj];
                        let mj = fj / k_per_eq;
                        let xj = x_rows[i][fj % k_per_eq];
                        let h_ml = probs[mi] * (if mi == mj { 1.0 } else { 0.0 } - probs[mj]);
                        hess_sub[ai][aj] += h_ml * xi * xj;
                    }
                }
            }
            for a in 0..d_act {
                for b in 0..a {
                    hess_sub[a][b] = hess_sub[b][a];
                }
            }
            let bread_sub = invert_matrix(&hess_sub)?;
            let mut bread = vec![vec![0.0; d_full]; d_full];
            for ai in 0..d_act {
                for aj in 0..d_act {
                    bread[active_idx[ai]][active_idx[aj]] = bread_sub[ai][aj];
                }
            }
            // Zero out scores on omitted indices
            for s in &mut obs_scores_full {
                for j in 0..d_full {
                    if !active_idx.contains(&j) {
                        s[j] = 0.0;
                    }
                }
            }

            let eq_labels: Vec<(String, String)> = reg
                .param_names()
                .into_iter()
                .map(|raw| {
                    let (eq_raw, var) = raw.split_once(':').unwrap_or(("", raw.as_str()));
                    let eq_lbl = lookup_value_label(Some(ds), &reg.depvar_name, eq_raw)
                        .unwrap_or_else(|| eq_raw.to_string());
                    (eq_lbl, var.to_string())
                })
                .collect();
            Ok((est_rows, reg.coefs.clone(), eq_labels, bread, obs_scores_full))
        }
        ModelKind::Ologit | ModelKind::Oprobit => {
            let is_logit = reg.kind == ModelKind::Ologit;
            let k_x = reg.terms.len();
            let outcomes = &reg.categories;
            let n_cut = outcomes.len().saturating_sub(1);
            let p_tot = k_x + n_cut;
            let betas = &reg.coefs[..k_x];
            let cutpoints = &reg.coefs[k_x..k_x + n_cut];
            let cdf = |z: f64| {
                if is_logit {
                    pc_logistic(z)
                } else {
                    normal_cdf(z)
                }
            };
            let pdf = |z: f64| {
                if is_logit {
                    let pr = pc_logistic(z);
                    pr * (1.0 - pr)
                } else {
                    pc_normal_pdf(z)
                }
            };
            let mut outcome_map: HashMap<i64, usize> = HashMap::new();
            for (oi, &ov) in outcomes.iter().enumerate() {
                outcome_map.insert(ov.round() as i64, oi);
            }
            let w_col = reg
                .extra_e
                .get("wvar")
                .and_then(|c| {
                    if let Cell::String(wn) = c {
                        if wn == "__dodo_svy_effw" {
                            None
                        } else {
                            ds.column_index(wn).ok()
                        }
                    } else {
                        None
                    }
                })
                .or(svy_w_col);
            let mut obs_scores = vec![vec![0.0_f64; p_tot]; n];
            let mut hess = vec![vec![0.0_f64; p_tot]; p_tot];
            for (i, &r) in est_rows.iter().enumerate() {
                let cells = &ds.rows[r];
                let wi = w_col
                    .and_then(|c| cells[c].as_number())
                    .unwrap_or(1.0);
                let yv = cells[reg.depvar_col].as_number().unwrap_or(0.0);
                let Some(&oi) = outcome_map.get(&(yv.round() as i64)) else {
                    continue;
                };
                let mut x = Vec::with_capacity(k_x);
                for term in &reg.terms {
                    x.push(term.eval(cells).unwrap_or(0.0));
                }
                let eta: f64 = x.iter().zip(betas.iter()).map(|(a, b)| a * b).sum();
                let hi = if oi < n_cut {
                    cutpoints[oi] - eta
                } else {
                    f64::INFINITY
                };
                let lo = if oi > 0 {
                    cutpoints[oi - 1] - eta
                } else {
                    f64::NEG_INFINITY
                };
                let fhi = if hi.is_finite() { cdf(hi) } else { 1.0 };
                let flo = if lo.is_finite() { cdf(lo) } else { 0.0 };
                let prob = (fhi - flo).max(1e-15);
                let phi_hi = if hi.is_finite() { pdf(hi) } else { 0.0 };
                let phi_lo = if lo.is_finite() { pdf(lo) } else { 0.0 };
                let dphi = |z: f64| {
                    if is_logit {
                        let pr = pc_logistic(z);
                        let pf = pr * (1.0 - pr);
                        pf * (1.0 - 2.0 * pr)
                    } else {
                        -z * pc_normal_pdf(z)
                    }
                };
                let dphi_hi = if hi.is_finite() { dphi(hi) } else { 0.0 };
                let dphi_lo = if lo.is_finite() { dphi(lo) } else { 0.0 };
                let r_hi = phi_hi / prob;
                let r_lo = phi_lo / prob;
                let d_eta = r_lo - r_hi;
                for j in 0..k_x {
                    obs_scores[i][j] = d_eta * x[j];
                }
                if oi < n_cut {
                    obs_scores[i][k_x + oi] = r_hi;
                }
                if oi > 0 {
                    obs_scores[i][k_x + oi - 1] = -r_lo;
                }
                // Exact negative Hessian -d^2 ln(P_i) / d(theta) d(theta)'
                let h_ee = d_eta * d_eta - (dphi_hi - dphi_lo) / prob;
                for a in 0..k_x {
                    for b in a..k_x {
                        hess[a][b] += wi * h_ee * x[a] * x[b];
                    }
                }
                if oi < n_cut {
                    let h_hh = r_hi * r_hi - dphi_hi / prob;
                    let h_eh = d_eta * r_hi + dphi_hi / prob;
                    for a in 0..k_x {
                        hess[a][k_x + oi] += wi * h_eh * x[a];
                    }
                    hess[k_x + oi][k_x + oi] += wi * h_hh;
                }
                if oi > 0 {
                    let h_ll = r_lo * r_lo + dphi_lo / prob;
                    let h_el = -d_eta * r_lo - dphi_lo / prob;
                    for a in 0..k_x {
                        hess[a][k_x + oi - 1] += wi * h_el * x[a];
                    }
                    hess[k_x + oi - 1][k_x + oi - 1] += wi * h_ll;
                }
                if oi > 0 && oi < n_cut {
                    let h_hl = -r_hi * r_lo;
                    hess[k_x + oi - 1][k_x + oi] += wi * h_hl;
                }
            }
            for a in 0..p_tot {
                for b in 0..a {
                    hess[a][b] = hess[b][a];
                }
            }
            let bread = invert_matrix(&hess)?;
            let coefs = reg.coefs[..p_tot].to_vec();
            let mut eq_labels = Vec::with_capacity(p_tot);
            for j in 0..k_x {
                let nm = reg.term_names.get(j).cloned().unwrap_or_default();
                eq_labels.push((reg.depvar_name.clone(), nm));
            }
            for ci in 0..n_cut {
                eq_labels.push(("/".to_string(), format!("cut{}", ci + 1)));
            }
            Ok((est_rows, coefs, eq_labels, bread, obs_scores))
        }
        _ => Err(format!(
            "suest: model type {:?} is not yet supported for score computation",
            reg.kind
        )),
    }
}

impl Interpreter {
    // =========================================================================
    // 1. jackknife — [R] jackknife
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_jackknife(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("jackknife requires ': command'".to_string());
        };
        let jk_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("jackknife requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(jk_part);
        let mut cluster_vars: Vec<String> = Vec::new();
        let mut idcluster_var: Option<String> = None;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut keep_pseudo = false;
        let mut use_mse = false;
        let mut force_rclass = false;
        let mut force_eclass = false;
        let mut n_expr: Option<String> = None;
        let mut nodrop = false;
        let mut noisily = false;
        let mut notable = false;
        let mut noheader = false;
        let mut nolegend = false;
        let mut title_opt: Option<String> = None;
        let mut reject_expr: Option<String> = None;
        let mut level = self.level;
        let mut eform_label: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["idcluster"]) {
                idcluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["reject"]) {
                reject_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["eform"]) {
                eform_label = Some(strip_quotes(inner.trim()).to_string());
            } else if low == "keep" {
                keep_pseudo = true;
                nodrop = true;
            } else if low == "mse" {
                use_mse = true;
            } else if low == "rclass" {
                force_rclass = true;
            } else if low == "eclass" {
                force_eclass = true;
            } else if low == "nodrop" {
                nodrop = true;
            } else if low == "noisily" || low == "trace" {
                noisily = true;
            } else if low == "notable" {
                notable = true;
            } else if low == "noheader" {
                noheader = true;
                nolegend = true;
            } else if low == "nolegend" {
                nolegend = true;
            } else if low == "eform" {
                eform_label = Some("exp(b)".to_string());
            } else if low == "or" {
                eform_label = Some("Odds ratio".to_string());
            } else if low == "irr" {
                eform_label = Some("IRR".to_string());
            } else if low == "hr" {
                eform_label = Some("Haz. ratio".to_string());
            } else if low == "shr" {
                eform_label = Some("SHR".to_string());
            } else if low == "rrr" {
                eform_label = Some("RRR".to_string());
            } else if low == "double"
                || low == "nodots"
                || low == "dots"
                || low == "verbose"
                || low == "coeflegend"
                || low == "noci"
                || low == "nopvalues"
                || low == "noomitted"
                || low == "vsquish"
                || low == "noemptycells"
                || low == "baselevels"
                || low == "allbaselevels"
                || low == "nofvlabel"
                || low == "nolstretch"
                || parse_paren_option(&opt, &["dots", "fvwrap", "fvwrapon", "cformat", "pformat", "sformat"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("jackknife option is not implemented: {opt}")));
            }
        }

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_orig = orig_ds.row_count();
        if n_orig < 2 {
            return Err(rc_err(2001, "jackknife requires at least 2 observations"));
        }

        // Run command once on full dataset
        self.exec_command(cmd, true)?;
        let orig_reg = self.last_regression.clone();
        let orig_e_results = self.e_results.clone();
        let orig_e_matrices = self.e_matrices.clone();
        let orig_e_sample = self.e_sample.clone();
        let orig_r_results = self.r_results.clone();

        let exp_trimmed = exp_str.trim();
        let use_coef_list = exp_trimmed.is_empty() || exp_trimmed == "_b";
        let exp_specs = if use_coef_list {
            Vec::new()
        } else {
            parse_exp_list(exp_trimmed)?
        };
        let (names, obs_vals, exprs_opt, orig_expr_labels): (
            Vec<String>,
            Vec<f64>,
            Option<Vec<String>>,
            Vec<String>,
        ) = if use_coef_list {
            let reg = orig_reg.as_ref().ok_or_else(|| {
                "jackknife: no estimation results found and no exp_list specified".to_string()
            })?;
            let pnames = reg.param_names();
            let lbls: Vec<String> = pnames.iter().map(|n| format!("_b[{n}]")).collect();
            (pnames, reg.coefs.clone(), None, lbls)
        } else {
            let mut ns = Vec::with_capacity(exp_specs.len());
            let mut vs = Vec::with_capacity(exp_specs.len());
            let mut es = Vec::with_capacity(exp_specs.len());
            let mut ls = Vec::with_capacity(exp_specs.len());
            let env = self.scalar_env();
            for (idx, (n, e)) in exp_specs.into_iter().enumerate() {
                let v = evaluate(&e, &env)?.as_number().unwrap_or(f64::NAN);
                let nm = if n.starts_with("_stat_") {
                    format!("_jk_{}", idx + 1)
                } else {
                    n
                };
                ls.push(e.clone());
                ns.push(nm);
                vs.push(v);
                es.push(e);
            }
            (ns, vs, Some(es), ls)
        };
        let k = names.len();
        if k == 0 {
            return Err("jackknife: no statistics to collect".to_string());
        }

        // Determine n() source
        let n_func_opt: Option<String> = if let Some(ref ne) = n_expr {
            Some(ne.clone())
        } else if force_eclass {
            Some("e(N)".to_string())
        } else if force_rclass {
            Some("r(N)".to_string())
        } else if use_coef_list || orig_e_results.get("N").and_then(Cell::as_number).is_some() {
            Some("e(N)".to_string())
        } else if orig_r_results.get("N").and_then(Cell::as_number).is_some() {
            Some("r(N)".to_string())
        } else {
            None
        };
        let orig_n_used: Option<f64> = n_func_opt.as_ref().and_then(|nf| {
            let env = self.scalar_env();
            evaluate(nf, &env).ok().and_then(|c| c.as_number())
        });

        // Determine sample rows
        let sample_rows: Vec<usize> = if !nodrop {
            if let Some(ref mask) = orig_e_sample {
                if mask.len() == n_orig && mask.iter().any(|&b| b) {
                    mask.iter()
                        .enumerate()
                        .filter_map(|(i, &b)| if b { Some(i) } else { None })
                        .collect()
                } else {
                    (0..n_orig).collect()
                }
            } else if let Some(ref reg) = orig_reg {
                if reg.sample_mask.len() == n_orig && reg.sample_mask.iter().any(|&b| b) {
                    reg.sample_mask
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &b)| if b { Some(i) } else { None })
                        .collect()
                } else {
                    (0..n_orig).collect()
                }
            } else {
                (0..n_orig).collect()
            }
        } else if let Some(ref mask) = orig_e_sample {
            if mask.len() == n_orig && mask.iter().any(|&b| b) {
                mask.iter()
                    .enumerate()
                    .filter_map(|(i, &b)| if b { Some(i) } else { None })
                    .collect()
            } else {
                (0..n_orig).collect()
            }
        } else {
            (0..n_orig).collect()
        };

        let units: Vec<Vec<usize>> = if !cluster_vars.is_empty() {
            group_rows_by_vars(&orig_ds, &sample_rows, &cluster_vars)?
        } else {
            sample_rows.iter().map(|&r| vec![r]).collect()
        };

        let is_clustered = !cluster_vars.is_empty();
        let mut valid_reps: Vec<(usize, Vec<f64>)> = Vec::with_capacity(units.len());
        let mut n_misreps = 0usize;

        for (uidx, drop_rows) in units.iter().enumerate() {
            let mut drop_flag = vec![false; n_orig];
            for &r in drop_rows {
                drop_flag[r] = true;
            }
            let mut jk_ds = orig_ds.clone();
            jk_ds.rows = orig_ds
                .rows
                .iter()
                .enumerate()
                .filter_map(|(i, row)| if !drop_flag[i] { Some(row.clone()) } else { None })
                .collect();
            self.dataset = Some(jk_ds);
            if self.exec_command(cmd, !noisily).is_err() {
                n_misreps += 1;
                continue;
            }
            // Check if leaving out this unit actually changed n_used
            if let (Some(nf), Some(orig_nu)) = (&n_func_opt, orig_n_used) {
                let env = self.scalar_env();
                if let Ok(Cell::Number(nu)) = evaluate(nf, &env) {
                    if (nu - orig_nu).abs() < 0.5 && !is_clustered {
                        continue;
                    }
                }
            }
            if let Some(ref rej) = reject_expr {
                let env = self.scalar_env();
                if let Ok(c) = evaluate(rej, &env) {
                    if c.as_number().is_some_and(|v| v != 0.0) {
                        n_misreps += 1;
                        continue;
                    }
                }
            }
            let rep_vals: Option<Vec<f64>> = if let Some(ref exprs) = exprs_opt {
                let env = self.scalar_env();
                let mut rv = Vec::with_capacity(k);
                let mut ok = true;
                for e in exprs {
                    if let Ok(c) = evaluate(e, &env) {
                        if let Some(v) = c.as_number() {
                            if v.is_finite() {
                                rv.push(v);
                                continue;
                            }
                        }
                    }
                    ok = false;
                    break;
                }
                if ok { Some(rv) } else { None }
            } else if let Some(ref r) = self.last_regression {
                if r.coefs.len() == k && r.coefs.iter().all(|v| v.is_finite()) {
                    Some(r.coefs.clone())
                } else {
                    None
                }
            } else {
                None
            };
            if let Some(rv) = rep_vals {
                valid_reps.push((uidx, rv));
            } else {
                n_misreps += 1;
            }
        }

        // Restore original dataset
        let mut final_ds = orig_ds;
        let n_reps = valid_reps.len();
        if n_reps < 2 {
            self.dataset = Some(final_ds);
            return Err(format!("jackknife failed: only {n_reps} successful replications"));
        }

        let nr = n_reps as f64;
        // Pseudovalues: pv_j = N * theta_obs - (N - 1) * theta_(j)
        let mut pseudos: Vec<Vec<f64>> = Vec::with_capacity(n_reps);
        for (_, rv) in &valid_reps {
            let pv: Vec<f64> = (0..k)
                .map(|m| nr * obs_vals[m] - (nr - 1.0) * rv[m])
                .collect();
            pseudos.push(pv);
        }
        let mut mean_rep = vec![0.0; k];
        let mut mean_pv = vec![0.0; k];
        for (_, rv) in &valid_reps {
            for m in 0..k {
                mean_rep[m] += rv[m];
            }
        }
        for pv in &pseudos {
            for m in 0..k {
                mean_pv[m] += pv[m];
            }
        }
        for m in 0..k {
            mean_rep[m] /= nr;
            mean_pv[m] /= nr;
        }
        let b_jk = if use_mse { mean_rep.clone() } else { mean_pv.clone() };

        let mut v_jk = vec![vec![0.0; k]; k];
        if use_mse {
            let scale = (nr - 1.0) / nr;
            for (_, rv) in &valid_reps {
                for a in 0..k {
                    let da = rv[a] - obs_vals[a];
                    for c in 0..k {
                        v_jk[a][c] += scale * da * (rv[c] - obs_vals[c]);
                    }
                }
            }
        } else {
            let scale = 1.0 / (nr * (nr - 1.0));
            for pv in &pseudos {
                for a in 0..k {
                    let da = pv[a] - mean_pv[a];
                    for c in 0..k {
                        v_jk[a][c] += scale * da * (pv[c] - mean_pv[c]);
                    }
                }
            }
        }
        let se_jk: Vec<f64> = (0..k).map(|m| v_jk[m][m].max(0.0).sqrt()).collect();
        let df_r = n_reps - 1;
        let n_obs_disp = if is_clustered {
            orig_n_used.map(|v| v.round() as usize).unwrap_or(sample_rows.len())
        } else {
            n_reps
        };

        // Keep pseudovalues if requested
        let mut pseudo_names = Vec::new();
        if keep_pseudo {
            for m in 0..k {
                let mut col_cells = vec![Cell::Missing; n_orig];
                for (ri, &(uidx, _)) in valid_reps.iter().enumerate() {
                    if let Some(&first_row) = units[uidx].first() {
                        col_cells[first_row] = Cell::Number(pseudos[ri][m]);
                    }
                }
                let vname: String = names[m]
                    .chars()
                    .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
                    .collect();
                if final_ds.variable_index(&vname).is_some() {
                    let _ = final_ds.drop_variable(&vname);
                }
                final_ds.add_variable(vname.clone(), VariableType::Double, col_cells)?;
                if let Some(meta) = final_ds.variables.last_mut() {
                    meta.label = format!("pseudovalues: {}", orig_expr_labels[m]);
                    meta.format = "%9.0g".to_string();
                }
                pseudo_names.push(vname);
            }
            if let Some(ref idc) = idcluster_var {
                let mut id_cells = vec![Cell::Missing; n_orig];
                for (uidx, grp) in units.iter().enumerate() {
                    for &r in grp {
                        id_cells[r] = Cell::Number((uidx + 1) as f64);
                    }
                }
                if final_ds.variable_index(idc).is_some() {
                    let _ = final_ds.drop_variable(idc);
                }
                final_ds.add_variable(idc.clone(), VariableType::Long, id_cells)?;
            }
        }
        self.dataset = Some(final_ds);

        // Save replicate dataset if saving(...) requested
        if let Some(ref spath) = saving_path {
            let fname = if spath.to_ascii_lowercase().ends_with(".dta") {
                spath.clone()
            } else {
                format!("{spath}.dta")
            };
            let full_path = self.resolve_path(&fname)?;
            if full_path.exists() && !saving_replace {
                return Err(rc_err(602, format!("file {} already exists; specify replace", full_path.display())));
            }
            let vars: Vec<VariableMeta> = names
                .iter()
                .map(|nm| VariableMeta {
                    name: sanitize_stat_varname("_jk", nm),
                    storage_type: VariableType::Double,
                    format: "%9.0g".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                })
                .collect();
            let rows: Vec<Vec<Cell>> = valid_reps
                .iter()
                .map(|(_, rv)| rv.iter().map(|&v| Cell::Number(v)).collect())
                .collect();
            let jk_save_ds = Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: format!("jackknife: {cmd}"),
                timestamp: None,
                variables: vars,
                rows,
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
            };
            jk_save_ds.to_dta(&full_path)?;
        }

        // Compute model F-statistic if jackknifing coefficients of an estimation command
        let (f_stat, wald_chi2) = if use_coef_list {
            if let Some(ref reg) = orig_reg {
                let df_m = reg.df_m;
                if df_m > 0 && df_m <= k {
                    let mut rm = vec![vec![0.0; k]; df_m];
                    for j in 0..df_m {
                        rm[j][j] = 1.0;
                    }
                    let chi2 = wald_stat(&obs_vals, &v_jk, &rm, &vec![0.0; df_m]).ok();
                    let f = chi2.map(|w| w / (df_m as f64));
                    (f, chi2)
                } else {
                    (None, None)
                }
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };

        // Populate e() results
        let cmdname = split_word(cmd).0.to_string();
        if use_coef_list && orig_reg.is_some() {
            self.e_results = orig_e_results.clone();
            self.e_matrices = orig_e_matrices;
        } else {
            self.e_results.clear();
            self.e_matrices.clear();
        }
        self.e_sample = orig_e_sample;
        self.e_results.insert("N".to_string(), Cell::Number(n_obs_disp as f64));
        self.e_results.insert("N_reps".to_string(), Cell::Number(n_reps as f64));
        self.e_results.insert("N_misreps".to_string(), Cell::Number(n_misreps as f64));
        self.e_results.insert("df_r".to_string(), Cell::Number(df_r as f64));
        self.e_results.insert("k_exp".to_string(), Cell::Number(k as f64));
        self.e_results.insert("vce".to_string(), Cell::String("jackknife".to_string()));
        self.e_results.insert("vcetype".to_string(), Cell::String("Jackknife".to_string()));
        self.e_results.insert("prefix".to_string(), Cell::String("jackknife".to_string()));
        self.last_irt = None;
        self.e_results.insert("cmdname".to_string(), Cell::String(cmdname.clone()));
        self.e_results.insert(
            "cmd".to_string(),
            Cell::String(if use_coef_list { cmdname.clone() } else { "jackknife".to_string() }),
        );
        self.e_results.insert("command".to_string(), Cell::String(cmd.to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(format!("jackknife {rest}")));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        if is_clustered {
            self.e_results.insert("N_clust".to_string(), Cell::Number(n_reps as f64));
            self.e_results.insert("cluster".to_string(), Cell::String(cluster_vars.join(" ")));
        }
        if !pseudo_names.is_empty() {
            self.e_results.insert("pseudo".to_string(), Cell::String(pseudo_names.join(" ")));
        }
        if use_mse {
            self.e_results.insert("mse".to_string(), Cell::String("mse".to_string()));
        }
        if let Some(ref f) = f_stat {
            self.e_results.insert("F".to_string(), Cell::Number(*f));
            if let Some(ref reg) = orig_reg {
                if reg.df_m > 0 && df_r > 0 {
                    self.e_results.insert(
                        "p".to_string(),
                        Cell::Number(f_sf(*f, reg.df_m as f64, df_r as f64)),
                    );
                }
            }
        }
        if let Some(ref w) = wald_chi2 {
            self.e_results.insert("chi2".to_string(), Cell::Number(*w));
        }
        for (i, expr) in orig_expr_labels.iter().enumerate() {
            self.e_results.insert(format!("exp{}", i + 1), Cell::String(expr.clone()));
        }

        if let Some(ref reg) = orig_reg {
            self.e_matrices.insert("V_modelbased".to_string(), sq_to_matrix(&reg.vcov, &names));
        }
        self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&obs_vals, &names));
        self.e_matrices.insert("b_jk".to_string(), vec_to_row_matrix(&b_jk, &names));
        self.e_matrices.insert("V".to_string(), sq_to_matrix(&v_jk, &names));

        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for m in 0..k {
            b_map.insert(names[m].clone(), obs_vals[m]);
            se_map.insert(names[m].clone(), se_jk[m]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        if use_coef_list {
            if let Some(mut reg) = orig_reg.clone() {
                if reg.coefs.len() == k {
                    reg.coefs = obs_vals.clone();
                    reg.ses = se_jk.clone();
                    reg.vcov = v_jk.clone();
                    reg.df_r = df_r;
                    reg.f_stat = f_stat;
                    reg.chi2 = wald_chi2;
                    if is_clustered {
                        reg.n_clust = Some(n_reps);
                    }
                    self.r_matrices.insert("table".to_string(), build_r_table(&reg));
                    self.last_regression = Some(reg);
                }
            }
        } else {
            self.last_regression = None;
            let synth = FittedRegression {
                kind: ModelKind::Ols,
                depvar_col: 0,
                depvar_name: String::new(),
                term_names: names.clone(),
                terms: Vec::new(),
                coefs: obs_vals.clone(),
                ses: se_jk.clone(),
                vcov: v_jk.clone(),
                noconstant: true,
                sample_mask: Vec::new(),
                n_obs: n_obs_disp,
                df_m: k,
                df_r,
                df_a: None,
                absvar: None,
                mss: 0.0,
                rss: 0.0,
                r2: 0.0,
                r2_a: 0.0,
                rmse: 0.0,
                f_stat: None,
                ll: None,
                ll_0: None,
                chi2: None,
                r2_p: None,
                rank: k,
                vce: VceMode::Ols,
                n_clust: if is_clustered { Some(n_reps) } else { None },
                offset_col: None,
                offset_is_log: false,
                categories: Vec::new(),
                base_outcome: None,
                extra_e: HashMap::new(),
            };
            self.r_matrices.insert("table".to_string(), build_r_table(&synth));
        }

        if !quiet {
            let alpha = 1.0 - level / 100.0;
            let crit = t_inv_two_sided(alpha, df_r as f64);
            let title = title_opt.unwrap_or_else(|| {
                if use_coef_list {
                    orig_e_results
                        .get("title")
                        .map(format_cell_for_display)
                        .filter(|s| !s.is_empty())
                        .unwrap_or_else(|| {
                            if cmdname.eq_ignore_ascii_case("regress") {
                                "Linear regression".to_string()
                            } else if cmdname.eq_ignore_ascii_case("xtlogit")
                                && orig_e_results
                                    .get("model")
                                    .map(format_cell_for_display)
                                    .as_deref()
                                    == Some("fe")
                            {
                                "Conditional fixed-effects logistic regression".to_string()
                            } else {
                                "Jackknife results".to_string()
                            }
                        })
                } else {
                    "Jackknife results".to_string()
                }
            });
            if !noheader {
                println!("{title:<48}Number of obs = {:>9}", fmt_int_commas(n_obs_disp));
                println!("{:<48}Replications  = {:>9}", "", fmt_int_commas(n_reps));
                if use_coef_list {
                    if let (Some(Cell::String(ivar)), Some(ng)) = (
                        orig_e_results.get("ivar"),
                        orig_e_results.get("N_g").and_then(Cell::as_number),
                    ) {
                        let gmin = orig_e_results
                            .get("g_min")
                            .and_then(Cell::as_number)
                            .unwrap_or(0.0);
                        let gavg = orig_e_results
                            .get("g_avg")
                            .and_then(Cell::as_number)
                            .unwrap_or(0.0);
                        let gmax = orig_e_results
                            .get("g_max")
                            .and_then(Cell::as_number)
                            .unwrap_or(0.0);
                        println!(
                            "{:<48}Number of groups = {:>6}",
                            format!("Group variable: {ivar}"),
                            fmt_int_commas(ng.round() as usize)
                        );
                        println!("{:<48}Obs per group:", "");
                        println!("{:<48}             min = {:>6}", "", gmin.round() as usize);
                        println!("{:<48}             avg = {:>6.1}", "", gavg);
                        println!("{:<48}             max = {:>6}", "", gmax.round() as usize);
                    }
                    if let Some(ref reg) = orig_reg {
                        if let Some(f) = f_stat {
                            let fp = f_sf(f, reg.df_m as f64, df_r as f64);
                            println!("{:<48}F({}, {})   = {:>9.2}", "", reg.df_m, df_r, f);
                            println!("{:<48}Prob > F      = {:>9.4}", "", fp);
                        }
                        if let Some(ll) = reg.ll {
                            println!("Log likelihood = {ll:.5}");
                        }
                        if matches!(reg.kind, ModelKind::Ols | ModelKind::Areg) {
                            println!("{:<48}R-squared     = {:>9.4}", "", reg.r2);
                            println!("{:<48}Adj R-squared = {:>9.4}", "", reg.r2_a);
                            println!("{:<48}Root MSE      = {:>9.4}", "", reg.rmse);
                        }
                    }
                }
                if !nolegend {
                    println!("      Command: {cmd}");
                    if !use_coef_list {
                        for (nm, expr) in names.iter().zip(orig_expr_labels.iter()) {
                            println!("{nm:>13}: {expr}");
                        }
                        if let Some(ref nf) = n_func_opt {
                            println!("{:>13}: {nf}", "n()");
                        }
                    }
                }
                if is_clustered {
                    println!(
                        "                               (Replications based on {n_reps} clusters in {})",
                        cluster_vars.join(" ")
                    );
                }
            }
            if !notable {
                let dep = if use_coef_list {
                    orig_reg.as_ref().map(|r| r.depvar_name.as_str()).unwrap_or("")
                } else {
                    ""
                };
                let coef_hdr = eform_label.as_deref().unwrap_or("Coefficient");
                println!("{}", "-".repeat(78));
                println!("{:>26}{:>10}", "", "Jackknife");
                println!(
                    "{dep:>12}   {coef_hdr:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                    "std. err.", "t", "P>|t|", fmt_level(level)
                );
                println!("{}", "-".repeat(78));
                for m in 0..k {
                    let b = obs_vals[m];
                    let se = se_jk[m];
                    let t = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                    let p = if t.is_finite() { t_two_sided_p(t.abs(), df_r as f64) } else { f64::NAN };
                    let (mut lo, mut hi) = (b - crit * se, b + crit * se);
                    let (mut cd, mut sed) = (b, se);
                    if eform_label.is_some() && names[m] != "_cons" {
                        let eb = b.exp();
                        cd = eb;
                        sed = eb * se;
                        lo = lo.exp();
                        hi = hi.exp();
                    }
                    let t_s = if t.is_finite() { format!("{t:>7.2}") } else { "      .".to_string() };
                    let p_s = if p.is_finite() { format!("{p:>8.3}") } else { "       .".to_string() };
                    println!(
                        "{:>12}   {:>11} {:>10} {t_s} {p_s} {:>11} {:>11}",
                        names[m],
                        fmt_g(cd, 9),
                        fmt_g(sed, 9),
                        fmt_g(lo, 9),
                        fmt_g(hi, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }
        }
        Ok(())
    }

    // =========================================================================
    // 2. permute — [R] permute
    // =========================================================================
    pub(super) fn exec_permute(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return self.exec_permute_replay(rest, quiet);
        };
        let pm_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("permute requires a command after ':'".to_string());
        }
        let (main_spec, options) = split_comma(pm_part);
        let (permvar_raw, exp_str) = split_word(main_spec.trim());
        if permvar_raw.is_empty() {
            return Err("permute requires permvar exp_list".to_string());
        }
        let mut reps: usize = 100;
        let mut enumerate = false;
        let mut seed_opt: Option<u64> = None;
        let mut strata_vars: Vec<String> = Vec::new();
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut standardize = false;
        let mut level = self.level;
        let mut title_opt: Option<String> = None;
        let mut nowarning = false;
        let mut noisily = false;
        let mut noheader = false;
        let mut nolegend = false;
        let mut nodrop = false;
        let mut dots_every: Option<usize> = None;
        let mut reject_expr: Option<String> = None;
        let mut eps = 1e-7_f64;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid reps({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| rc_err(198, format!("invalid rseed({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["strata"]) {
                strata_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["dots"]) {
                let d = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid dots({inner})")))?;
                dots_every = if d == 0 { None } else { Some(d) };
            } else if let Some(inner) = parse_paren_option(&opt, &["reject"]) {
                reject_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["eps"]) {
                eps = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid eps({inner})")))?;
            } else if low == "enumerate" {
                enumerate = true;
            } else if low == "standardize" {
                standardize = true;
            } else if low == "nowarning" {
                nowarning = true;
            } else if low == "noisily" || low == "trace" {
                noisily = true;
                dots_every = None;
            } else if low == "noheader" {
                noheader = true;
                nolegend = true;
            } else if low == "nolegend" {
                nolegend = true;
            } else if low == "nodrop" {
                nodrop = true;
            } else if low == "nodots" {
                dots_every = None;
            } else if low == "dots" {
                dots_every = Some(1);
            } else if low == "verbose" {
                // accepted
            } else {
                return Err(rc_err(198, format!("permute option is not implemented: {opt}")));
            }
        }
        if noisily {
            dots_every = None;
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }

        let (pcol, permvar_name, n_orig, strata_groups, orig_perm_col) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let pc = ds.column_index(permvar_raw)?;
            let pname = ds.variables[pc].name.clone();
            let n = ds.row_count();
            if n < 2 {
                return Err(rc_err(2001, "permute requires at least 2 observations"));
            }
            let all_rows: Vec<usize> = (0..n).collect();
            let sg = if strata_vars.is_empty() {
                vec![all_rows]
            } else {
                group_rows_by_vars(ds, &all_rows, &strata_vars)?
            };
            let orig_col: Vec<Cell> = ds.rows.iter().map(|r| r[pc].clone()).collect();
            (pc, pname, n, sg, orig_col)
        };

        // Run command once on observed data
        let prev_e_sample = self.e_sample.take();
        self.exec_command(cmd, true)?;
        let cmd_set_esample = self.e_sample.is_some();
        let active_esample = if !nodrop { self.e_sample.clone() } else { None };
        let _ = prev_e_sample;
        if !quiet && !nowarning && !cmd_set_esample {
            let cmdname = split_word(cmd).0;
            println!("warning: {cmdname} does not set e(sample), so no observations will be excluded");
        }

        let exp_specs = parse_exp_list(exp_str.trim())?;
        if exp_specs.is_empty() {
            return Err("permute requires at least one expression in exp_list".to_string());
        }
        let k = exp_specs.len();
        let mut names = Vec::with_capacity(k);
        let mut obs_vals = Vec::with_capacity(k);
        let mut exprs = Vec::with_capacity(k);
        {
            let env = self.scalar_env();
            for (idx, (nm, e)) in exp_specs.into_iter().enumerate() {
                let v = evaluate(&e, &env)?.as_number().unwrap_or(f64::NAN);
                let lbl = if nm.starts_with("_stat_") {
                    format!("_pm_{}", idx + 1)
                } else {
                    nm
                };
                names.push(lbl);
                obs_vals.push(v);
                exprs.push(e);
            }
        }

        // Refine strata groups by e(sample) if present and !nodrop
        let perm_groups: Vec<Vec<usize>> = if let Some(ref mask) = active_esample {
            strata_groups
                .into_iter()
                .map(|g| g.into_iter().filter(|&r| r < mask.len() && mask[r]).collect::<Vec<_>>())
                .filter(|g| g.len() > 1)
                .collect()
        } else {
            strata_groups
        };
        let n_obs_used = active_esample
            .as_ref()
            .map(|m| m.iter().filter(|&&b| b).count())
            .unwrap_or(n_orig);

        let rngstate_str = self.rng_state.borrow().to_state_string();
        let mut samples: Vec<Vec<f64>> = Vec::with_capacity(if enumerate { 1024 } else { reps });
        let mut n_done = 0usize;
        let mut has_missing = false;
        let show_dots = !quiet && !noisily && dots_every.is_some_and(|d| d > 0);
        let d_step = dots_every.unwrap_or(1).max(1);
        let d_label = d_step.saturating_mul(10);
        let mut printed_enum_banner = false;

        if enumerate {
            if perm_groups.len() != 1 {
                return Err("permute enumerate currently supports a single stratum".to_string());
            }
            let grp = &perm_groups[0];
            let mut vals: Vec<Cell> = grp.iter().map(|&r| orig_perm_col[r].clone()).collect();
            vals.sort_by(|a, b| cell_sort_key(a).partial_cmp(&cell_sort_key(b)).unwrap_or(std::cmp::Ordering::Equal));
            // Wrap in sortable key struct
            let mut indexed: Vec<(u8, f64, String, Cell)> = vals
                .into_iter()
                .map(|c| {
                    let (t, v, s) = cell_sort_key(&c);
                    (t, v, s, c)
                })
                .collect();
            let mut order: Vec<usize> = (0..indexed.len()).collect();
            let _ = &mut order;
            let keys: Vec<(u8, u64, String)> = indexed
                .iter()
                .map(|(t, v, s, _)| (*t, v.to_bits(), s.clone()))
                .collect();
            let mut perm_idx: Vec<usize> = Vec::with_capacity(keys.len());
            // Deduplicate initial sorted keys via integer ranks
            let mut rank_keys: Vec<usize> = Vec::with_capacity(keys.len());
            let mut uniq: Vec<(u8, u64, String)> = Vec::new();
            for ky in &keys {
                if let Some(pos) = uniq.iter().position(|u| u == ky) {
                    rank_keys.push(pos);
                } else {
                    rank_keys.push(uniq.len());
                    uniq.push(ky.clone());
                }
            }
            // Exact multinomial count N! / (n1! * ... * nk!) for banner and dots
            let gcd_u128 = |mut a: u128, mut b: u128| -> u128 {
                while b != 0 {
                    let t = a % b;
                    a = b;
                    b = t;
                }
                a
            };
            let mut counts = vec![0usize; uniq.len()];
            for &rk in &rank_keys {
                counts[rk] += 1;
            }
            let mut total_est: Option<u128> = Some(1);
            let mut rem = rank_keys.len() as u128;
            for &c in &counts {
                let c_u = c as u128;
                for i in 1..=c_u {
                    let num = rem - c_u + i;
                    total_est = total_est.and_then(|acc| {
                        let g = gcd_u128(acc, i);
                        let d = i / g;
                        (acc / g).checked_mul(num / d)
                    });
                }
                rem -= c_u;
            }
            if !quiet {
                if let Some(tot) = total_est {
                    if let Ok(tot_usize) = usize::try_from(tot) {
                        println!(
                            "(enumerating all {} possible permutations)",
                            fmt_int_commas(tot_usize)
                        );
                        printed_enum_banner = true;
                        if show_dots {
                            print!("Permutations ({}): ", fmt_int_commas(tot_usize));
                        }
                    } else if show_dots {
                        print!("Permutations: ");
                    }
                } else if show_dots {
                    print!("Permutations: ");
                }
            }
            let max_enum = 1_000_000usize;
            loop {
                perm_idx.clear();
                let mut used = vec![false; indexed.len()];
                for &rk in &rank_keys {
                    if let Some(pos) = (0..indexed.len()).find(|&idx| {
                        !used[idx] && {
                            let (t, v, s, _) = &indexed[idx];
                            uniq[rk] == (*t, v.to_bits(), s.clone())
                        }
                    }) {
                        used[pos] = true;
                        perm_idx.push(pos);
                    }
                }
                if let Some(ds) = self.dataset.as_mut() {
                    for (i, &r) in grp.iter().enumerate() {
                        ds.rows[r][pcol] = indexed[perm_idx[i]].3.clone();
                    }
                }
                n_done += 1;
                let mut iter_ok = true;
                if self.exec_command(cmd, !noisily).is_ok() {
                    let env = self.scalar_env();
                    let mut rv = Vec::with_capacity(k);
                    for e in &exprs {
                        let v = evaluate(e, &env).ok().and_then(|c| c.as_number()).unwrap_or(f64::NAN);
                        if !v.is_finite() {
                            has_missing = true;
                            iter_ok = false;
                        }
                        rv.push(v);
                    }
                    samples.push(rv);
                } else {
                    has_missing = true;
                    iter_ok = false;
                    samples.push(vec![f64::NAN; k]);
                }
                if show_dots {
                    if n_done.is_multiple_of(d_label) {
                        print!("{}", fmt_int_commas(n_done));
                    } else if n_done.is_multiple_of(d_step) {
                        print!("{}", if iter_ok { "." } else { "x" });
                    }
                }
                if n_done >= max_enum || !next_permutation(&mut rank_keys) {
                    break;
                }
            }
            if show_dots {
                println!(" done");
            }
            indexed.clear();
        } else {
            if show_dots {
                print!("Permutations ({}): ", fmt_int_commas(reps));
            }
            // Standard Monte Carlo Fisher-Yates shuffle per stratum
            let mut work_vals: Vec<Vec<Cell>> = perm_groups
                .iter()
                .map(|g| g.iter().map(|&r| orig_perm_col[r].clone()).collect())
                .collect();
            for _ in 0..reps {
                if let Some(ds) = self.dataset.as_mut() {
                    for (gi, grp) in perm_groups.iter().enumerate() {
                        let wv = &mut work_vals[gi];
                        let len = wv.len();
                        for i in (1..len).rev() {
                            let j = draw_idx(&self.rng_state, i + 1);
                            wv.swap(i, j);
                        }
                        for (i, &r) in grp.iter().enumerate() {
                            ds.rows[r][pcol] = wv[i].clone();
                        }
                    }
                }
                n_done += 1;
                let ok = self.exec_command(cmd, !noisily).is_ok();
                let mut iter_ok = ok;
                if !ok {
                    has_missing = true;
                    samples.push(vec![f64::NAN; k]);
                } else if let Some(ref rej) = reject_expr {
                    let env = self.scalar_env();
                    if evaluate(rej, &env).ok().and_then(|c| c.as_number()).is_some_and(|v| v != 0.0) {
                        has_missing = true;
                        iter_ok = false;
                        samples.push(vec![f64::NAN; k]);
                    } else {
                        let env = self.scalar_env();
                        let mut rv = Vec::with_capacity(k);
                        for e in &exprs {
                            let v = evaluate(e, &env).ok().and_then(|c| c.as_number()).unwrap_or(f64::NAN);
                            if !v.is_finite() {
                                has_missing = true;
                                iter_ok = false;
                            }
                            rv.push(v);
                        }
                        samples.push(rv);
                    }
                } else {
                    let env = self.scalar_env();
                    let mut rv = Vec::with_capacity(k);
                    for e in &exprs {
                        let v = evaluate(e, &env).ok().and_then(|c| c.as_number()).unwrap_or(f64::NAN);
                        if !v.is_finite() {
                            has_missing = true;
                            iter_ok = false;
                        }
                        rv.push(v);
                    }
                    samples.push(rv);
                }
                if show_dots {
                    if n_done.is_multiple_of(d_label) {
                        print!("{}", fmt_int_commas(n_done));
                    } else if n_done.is_multiple_of(d_step) {
                        print!("{}", if iter_ok { "." } else { "x" });
                    }
                }
            }
            if show_dots {
                println!(" done");
            }
        }

        // Restore original permvar column
        if let Some(ds) = self.dataset.as_mut() {
            for (r, cell) in orig_perm_col.into_iter().enumerate() {
                ds.rows[r][pcol] = cell;
            }
        }

        let default_title = if enumerate {
            "Enumeration permutation results"
        } else {
            "Monte Carlo permutation results"
        };
        let title = title_opt.unwrap_or_else(|| default_title.to_string());

        // Save permutation dataset if saving(...) requested
        if let Some(ref spath) = saving_path {
            let fname = if spath.to_ascii_lowercase().ends_with(".dta") {
                spath.clone()
            } else {
                format!("{spath}.dta")
            };
            let full_path = self.resolve_path(&fname)?;
            if full_path.exists() && !saving_replace {
                return Err(rc_err(602, format!("file {} already exists; specify replace", full_path.display())));
            }
            let vars: Vec<VariableMeta> = names
                .iter()
                .map(|nm| {
                    let clean: String = nm
                        .chars()
                        .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
                        .collect();
                    let vname = if clean.is_empty() {
                        "_pm_1".to_string()
                    } else if clean.starts_with(|c: char| c.is_ascii_digit()) {
                        format!("_{clean}")
                    } else {
                        clean
                    };
                    VariableMeta {
                        name: vname,
                        storage_type: VariableType::Double,
                        format: "%9.0g".to_string(),
                        label: String::new(),
                        value_label: String::new(),
                    }
                })
                .collect();
            let rows: Vec<Vec<Cell>> = samples
                .iter()
                .map(|rv| rv.iter().map(|&v| if v.is_finite() { Cell::Number(v) } else { Cell::Missing }).collect())
                .collect();
            let mut save_ds = Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: format!("permute: {cmd}"),
                timestamp: None,
                variables: vars,
                rows,
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
            };
            {
                use dta::stata::dta::characteristic::CharacteristicTarget;
                let _ = save_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "prefix",
                    "permute",
                );
                let _ = save_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "N",
                    &n_obs_used.to_string(),
                );
                let _ = save_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "command",
                    cmd,
                );
                let _ = save_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "permvar",
                    &permvar_name,
                );
                let _ = save_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "title",
                    &title,
                );
                if !rngstate_str.is_empty() {
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Dataset,
                        "rngstate",
                        &rngstate_str,
                    );
                }
                if enumerate {
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Dataset,
                        "enumerate",
                        "enumerate",
                    );
                }
                if !strata_vars.is_empty() {
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Dataset,
                        "strata",
                        &strata_vars.join(" "),
                    );
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Dataset,
                        "N_strata",
                        &perm_groups.len().to_string(),
                    );
                }
                for (j, nm) in names.iter().enumerate() {
                    let vn = save_ds.variables[j].name.clone();
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Variable(vn.clone()),
                        "observed",
                        &format!("{:.17e}", obs_vals[j]),
                    );
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Variable(vn.clone()),
                        "exp",
                        &exprs[j],
                    );
                    let _ = save_ds.set_characteristic(
                        CharacteristicTarget::Variable(vn),
                        "colname",
                        nm,
                    );
                }
            }
            save_ds.to_dta(&full_path)?;
        }

        if enumerate && !quiet && !printed_enum_banner {
            println!(
                "(enumerating all {} possible permutations)",
                fmt_int_commas(n_done)
            );
        }

        let n_strata_opt = if strata_vars.is_empty() {
            None
        } else {
            Some(perm_groups.len())
        };
        self.finish_permute_results(
            PermuteSummary {
                cmd: cmd.to_string(),
                permvar_name,
                strata_vars,
                n_strata: n_strata_opt,
                enumerate,
                standardize,
                level,
                title,
                noheader,
                nolegend,
                eps,
                n_obs_used,
                n_done,
                has_missing,
                rngstate_str,
                names,
                exprs,
                obs_vals,
                samples,
            },
            quiet,
        )
    }

    fn exec_permute_replay(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let (main, options) = split_comma(rest);
        let mut standardize = false;
        let mut level = self.level;
        let mut title_opt: Option<String> = None;
        let mut noheader = false;
        let mut nolegend = false;
        let mut eps = 1e-7_f64;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["eps"]) {
                eps = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid eps({inner})")))?;
            } else if low == "standardize" {
                standardize = true;
            } else if low == "noheader" {
                noheader = true;
                nolegend = true;
            } else if low == "nolegend" {
                nolegend = true;
            } else if low == "verbose" {
                // accepted
            } else {
                return Err(rc_err(198, format!("permute option is not implemented: {opt}")));
            }
        }

        let main_trim = main.trim();
        let main_low = main_trim.to_ascii_lowercase();
        let using_pos = main_low
            .find(" using ")
            .map(|p| (p, p + 7))
            .or_else(|| if main_low.starts_with("using ") { Some((0, 6)) } else { None });
        let (using_path, varlist_str) = if let Some((pos, after_pos)) = using_pos {
            let before = main_trim[..pos].trim();
            let after = main_trim[after_pos..].trim();
            (Some(strip_quotes(after).to_string()), before)
        } else {
            (None, main_trim)
        };

        let owned_ds;
        let ds: &Dataset = if let Some(p) = using_path {
            let fname = if p.to_ascii_lowercase().ends_with(".dta") {
                p
            } else {
                format!("{p}.dta")
            };
            let full_path = self.resolve_path(&fname)?;
            owned_ds = Dataset::from_dta(&full_path)?;
            &owned_ds
        } else {
            self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?
        };

        let ds_char = |key: &str| -> Option<String> {
            ds.characteristics
                .iter()
                .find(|c| c.target() == &CharacteristicTarget::Dataset && c.name() == key)
                .map(|c| c.value().to_string())
        };
        let var_char = |vname: &str, key: &str| -> Option<String> {
            ds.characteristics
                .iter()
                .find(|c| {
                    c.target() == &CharacteristicTarget::Variable(vname.to_string())
                        && c.name() == key
                })
                .map(|c| c.value().to_string())
        };

        let col_indices: Vec<usize> = if !varlist_str.is_empty() {
            let mut idxs = Vec::new();
            for nm in split_names(varlist_str) {
                idxs.push(ds.column_index(&nm)?);
            }
            idxs
        } else {
            (0..ds.variables.len()).collect()
        };
        if col_indices.is_empty() {
            return Err(rc_err(198, "permute: no variables found"));
        }

        let k = col_indices.len();
        let n_done = ds.row_count();
        let mut names = Vec::with_capacity(k);
        let mut exprs = Vec::with_capacity(k);
        let mut obs_vals = Vec::with_capacity(k);
        for &ci in &col_indices {
            let vname = &ds.variables[ci].name;
            let disp_name = var_char(vname, "colname").unwrap_or_else(|| vname.clone());
            let exp_s = var_char(vname, "exp").unwrap_or_else(|| vname.clone());
            let obs_v = var_char(vname, "observed")
                .and_then(|s| s.trim().parse::<f64>().ok())
                .unwrap_or(f64::NAN);
            names.push(disp_name);
            exprs.push(exp_s);
            obs_vals.push(obs_v);
        }

        let mut has_missing = false;
        let mut samples = Vec::with_capacity(n_done);
        for row in &ds.rows {
            let mut rv = Vec::with_capacity(k);
            for &ci in &col_indices {
                let v = row[ci].as_number().unwrap_or(f64::NAN);
                if !v.is_finite() {
                    has_missing = true;
                }
                rv.push(v);
            }
            samples.push(rv);
        }

        let enumerate = ds_char("enumerate").is_some_and(|s| s.trim().eq_ignore_ascii_case("enumerate"));
        let cmd = ds_char("command").unwrap_or_else(|| {
            ds.dataset_label
                .strip_prefix("permute: ")
                .unwrap_or("")
                .to_string()
        });
        let permvar_name = ds_char("permvar").unwrap_or_default();
        let n_obs_used = ds_char("N")
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(0);
        let strata_vars = ds_char("strata")
            .map(|s| split_names(&s))
            .unwrap_or_default();
        let n_strata = ds_char("N_strata")
            .and_then(|s| s.trim().parse::<usize>().ok())
            .or(if strata_vars.is_empty() { None } else { Some(0) });
        let rngstate_str = ds_char("rngstate").unwrap_or_default();
        let default_title = if enumerate {
            "Enumeration permutation results"
        } else {
            "Monte Carlo permutation results"
        };
        let title = title_opt
            .or_else(|| ds_char("title"))
            .unwrap_or_else(|| default_title.to_string());

        self.finish_permute_results(
            PermuteSummary {
                cmd,
                permvar_name,
                strata_vars,
                n_strata,
                enumerate,
                standardize,
                level,
                title,
                noheader,
                nolegend,
                eps,
                n_obs_used,
                n_done,
                has_missing,
                rngstate_str,
                names,
                exprs,
                obs_vals,
                samples,
            },
            quiet,
        )
    }

    fn finish_permute_results(&mut self, p: PermuteSummary, quiet: bool) -> Result<(), String> {
        let PermuteSummary {
            cmd,
            permvar_name,
            strata_vars,
            n_strata,
            enumerate,
            standardize,
            level,
            title,
            noheader,
            nolegend,
            eps,
            n_obs_used,
            n_done,
            has_missing,
            rngstate_str,
            names,
            exprs,
            obs_vals,
            samples,
        } = p;
        let k = names.len();

        // Compute permutation p-values, SEs, and CIs
        let alpha = 1.0 - level / 100.0;
        let zcrit = normal_inv_cdf(1.0 - alpha / 2.0);

        let mut n_valid = vec![0usize; k];
        let mut c_lo = vec![0usize; k];
        let mut c_hi = vec![0usize; k];
        let mut p_lo = vec![0.0; k];
        let mut p_hi = vec![0.0; k];
        let mut p_two = vec![0.0; k];
        let mut se_lo = vec![0.0; k];
        let mut se_hi = vec![0.0; k];
        let mut se_two = vec![0.0; k];
        let mut ci_lo = vec![vec![0.0; k]; 2];
        let mut ci_hi = vec![vec![0.0; k]; 2];
        let mut ci_two = vec![vec![0.0; k]; 2];
        let mut b_std = vec![0.0; k];

        for m in 0..k {
            let t_obs = obs_vals[m];
            let valid: Vec<f64> = samples.iter().filter_map(|s| if s[m].is_finite() { Some(s[m]) } else { None }).collect();
            let n_v = valid.len();
            n_valid[m] = n_v;
            if n_v == 0 || !t_obs.is_finite() {
                p_lo[m] = f64::NAN;
                p_hi[m] = f64::NAN;
                p_two[m] = f64::NAN;
                continue;
            }
            let cl = valid.iter().filter(|&&v| v <= t_obs + eps).count();
            let ch = valid.iter().filter(|&&v| v >= t_obs - eps).count();
            c_lo[m] = cl;
            c_hi[m] = ch;
            let nf = n_v as f64;
            let pl = (cl as f64) / nf;
            let ph = (ch as f64) / nf;
            let pt = (2.0 * pl.min(ph)).min(1.0);
            p_lo[m] = pl;
            p_hi[m] = ph;
            p_two[m] = pt;
            se_lo[m] = (pl * (1.0 - pl) / nf).max(0.0).sqrt();
            se_hi[m] = (ph * (1.0 - ph) / nf).max(0.0).sqrt();
            let (l1, u1) = exact_binom_ci(cl, n_v, alpha);
            let (l2, u2) = exact_binom_ci(ch, n_v, alpha);
            ci_lo[0][m] = l1;
            ci_lo[1][m] = u1;
            ci_hi[0][m] = l2;
            ci_hi[1][m] = u2;
            // Two-sided: c2 = min(n, 2 * min(c_lo, c_hi)), Wald binomial SE & CI per Stata manual
            let c2 = (2 * cl.min(ch)).min(n_v);
            let p2 = (c2 as f64) / nf;
            let s2 = (p2 * (1.0 - p2) / nf).max(0.0).sqrt();
            se_two[m] = s2;
            ci_two[0][m] = (p2 - zcrit * s2).max(0.0);
            ci_two[1][m] = (p2 + zcrit * s2).min(1.0);

            let mean_t = valid.iter().sum::<f64>() / nf;
            let var_t = valid.iter().map(|&v| (v - mean_t).powi(2)).sum::<f64>() / nf;
            b_std[m] = if var_t > 0.0 { (t_obs - mean_t) / var_t.sqrt() } else { f64::NAN };
        }

        // Store r() results
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_obs_used as f64));
        self.r_results.insert("N_reps".to_string(), Cell::Number(n_done as f64));
        self.r_results.insert("n_reps".to_string(), Cell::Number(n_done as f64));
        self.r_results.insert("k_exp".to_string(), Cell::Number(k as f64));
        self.r_results.insert("k_eexp".to_string(), Cell::Number(0.0));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("cmd".to_string(), Cell::String("permute".to_string()));
        self.r_results.insert("command".to_string(), Cell::String(cmd.clone()));
        self.r_results.insert("permvar".to_string(), Cell::String(permvar_name.clone()));
        self.r_results.insert("title".to_string(), Cell::String(title.clone()));
        if !rngstate_str.is_empty() {
            self.r_results.insert("rngstate".to_string(), Cell::String(rngstate_str));
        }
        if enumerate {
            self.r_results.insert("enumerate".to_string(), Cell::String("enumerate".to_string()));
        }
        if !strata_vars.is_empty() {
            let ns = n_strata.unwrap_or(0);
            self.r_results.insert("N_strata".to_string(), Cell::Number(ns as f64));
            self.r_results.insert("n_strata".to_string(), Cell::Number(ns as f64));
            self.r_results.insert("strata".to_string(), Cell::String(strata_vars.join(" ")));
        }
        if has_missing {
            self.r_results.insert("missing".to_string(), Cell::String("missing".to_string()));
        }
        for (i, expr) in exprs.iter().enumerate() {
            self.r_results.insert(format!("exp{}", i + 1), Cell::String(expr.clone()));
        }
        let mk_ci_mat = |ci: &[Vec<f64>]| StataMatrix {
            rows: 2,
            cols: k,
            data: ci.iter().flat_map(|r| r.iter().copied()).collect(),
            row_names: vec!["ll".to_string(), "ul".to_string()],
            row_eqs: vec![String::new(); 2],
            col_names: names.clone(),
            col_eqs: vec![String::new(); k],
        };
        let to_f = |v: &[usize]| -> Vec<f64> { v.iter().map(|&x| x as f64).collect() };
        self.r_matrices.insert("b".to_string(), vec_to_row_matrix(&obs_vals, &names));
        if standardize {
            self.r_matrices.insert("b_std".to_string(), vec_to_row_matrix(&b_std, &names));
        }
        self.r_matrices.insert("n".to_string(), vec_to_row_matrix(&to_f(&n_valid), &names));
        self.r_matrices.insert("c_lower".to_string(), vec_to_row_matrix(&to_f(&c_lo), &names));
        self.r_matrices.insert("c_upper".to_string(), vec_to_row_matrix(&to_f(&c_hi), &names));
        self.r_matrices.insert("p_lower".to_string(), vec_to_row_matrix(&p_lo, &names));
        self.r_matrices.insert("p_upper".to_string(), vec_to_row_matrix(&p_hi, &names));
        self.r_matrices.insert("p_twosided".to_string(), vec_to_row_matrix(&p_two, &names));
        self.r_matrices.insert("se_p_lower".to_string(), vec_to_row_matrix(&se_lo, &names));
        self.r_matrices.insert("se_p_upper".to_string(), vec_to_row_matrix(&se_hi, &names));
        self.r_matrices.insert("se_p_twosided".to_string(), vec_to_row_matrix(&se_two, &names));
        self.r_matrices.insert("ci_p_lower".to_string(), mk_ci_mat(&ci_lo));
        self.r_matrices.insert("ci_p_upper".to_string(), mk_ci_mat(&ci_hi));
        self.r_matrices.insert("ci_p_twosided".to_string(), mk_ci_mat(&ci_two));

        if !quiet {
            if !noheader {
                println!(
                    "{title:<50}Number of observations = {:>7}",
                    fmt_int_commas(n_obs_used)
                );
                if !strata_vars.is_empty() {
                    let ns = n_strata.unwrap_or(0);
                    println!(
                        "Permutation variable: {permvar_name:<28}Number of strata       = {:>7}",
                        fmt_int_commas(ns)
                    );
                    println!(
                        "{:<50}Number of permutations = {:>7}",
                        "",
                        fmt_int_commas(n_done)
                    );
                } else {
                    println!(
                        "Permutation variable: {permvar_name:<28}Number of permutations = {:>7}",
                        fmt_int_commas(n_done)
                    );
                }
                if !nolegend {
                    println!("      Command: {cmd}");
                    for (nm, expr) in names.iter().zip(exprs.iter()) {
                        println!("{nm:>13}: {expr}");
                    }
                }
            }
            let fmt_p4 = |v: f64| -> String {
                if !v.is_finite() {
                    return ".".to_string();
                }
                let s = format!("{v:.4}");
                if let Some(r) = s.strip_prefix("0.") {
                    format!(".{r}")
                } else {
                    s
                }
            };
            let t_hdr = if standardize { "T(obs,std)" } else { "T(obs)" };
            if enumerate {
                println!("{}", "-".repeat(62));
                println!(
                    "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8}",
                    "T", t_hdr, "Test", "c", "n", "p"
                );
                println!("{}", "-".repeat(62));
                for m in 0..k {
                    let disp_t = if standardize { b_std[m] } else { obs_vals[m] };
                    println!(
                        "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8}",
                        names[m],
                        fmt_g(disp_t, 9),
                        "lower",
                        c_lo[m],
                        n_valid[m],
                        fmt_p4(p_lo[m])
                    );
                    println!(
                        "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8}",
                        "",
                        "",
                        "upper",
                        c_hi[m],
                        n_valid[m],
                        fmt_p4(p_hi[m])
                    );
                    println!(
                        "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8}",
                        "",
                        "",
                        "two-sided",
                        "",
                        "",
                        fmt_p4(p_two[m])
                    );
                }
                println!("{}", "-".repeat(62));
                println!();
                println!("Notes: For lower one-sided test, c = #{{T <= T(obs)}} and p = p_lower = c/n.");
                println!("       For upper one-sided test, c = #{{T >= T(obs)}} and p = p_upper = c/n.");
                println!("       For two-sided test, p = 2*min(p_lower, p_upper).");
            } else {
                println!("{}", "-".repeat(88));
                println!(
                    "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8} {:>8}   [{}% CI(p)]",
                    "T", t_hdr, "Test", "c", "n", "p", "SE(p)", fmt_level(level)
                );
                println!("{}", "-".repeat(88));
                for m in 0..k {
                    let disp_t = if standardize { b_std[m] } else { obs_vals[m] };
                    println!(
                        "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8} {:>8} {:>8} {:>8}",
                        names[m],
                        fmt_g(disp_t, 9),
                        "lower",
                        c_lo[m],
                        n_valid[m],
                        fmt_p4(p_lo[m]),
                        fmt_p4(se_lo[m]),
                        fmt_p4(ci_lo[0][m]),
                        fmt_p4(ci_lo[1][m])
                    );
                    println!(
                        "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8} {:>8} {:>8} {:>8}",
                        "",
                        "",
                        "upper",
                        c_hi[m],
                        n_valid[m],
                        fmt_p4(p_hi[m]),
                        fmt_p4(se_hi[m]),
                        fmt_p4(ci_hi[0][m]),
                        fmt_p4(ci_hi[1][m])
                    );
                    println!(
                        "{:>12} {:>10} {:>10} {:>8} {:>8} {:>8} {:>8} {:>8} {:>8}",
                        "",
                        "",
                        "two-sided",
                        "",
                        "",
                        fmt_p4(p_two[m]),
                        fmt_p4(se_two[m]),
                        fmt_p4(ci_two[0][m]),
                        fmt_p4(ci_two[1][m])
                    );
                }
                println!("{}", "-".repeat(88));
                println!();
                println!("Notes: For lower one-sided test, c = #{{T <= T(obs)}} and p = p_lower = c/n.");
                println!("       For upper one-sided test, c = #{{T >= T(obs)}} and p = p_upper = c/n.");
                println!("       For two-sided test, p = 2*min(p_lower, p_upper); SE and CI approximate.");
            }
        }
        Ok(())
    }
}

struct PermuteSummary {
    cmd: String,
    permvar_name: String,
    strata_vars: Vec<String>,
    n_strata: Option<usize>,
    enumerate: bool,
    standardize: bool,
    level: f64,
    title: String,
    noheader: bool,
    nolegend: bool,
    eps: f64,
    n_obs_used: usize,
    n_done: usize,
    has_missing: bool,
    rngstate_str: String,
    names: Vec<String>,
    exprs: Vec<String>,
    obs_vals: Vec<f64>,
    samples: Vec<Vec<f64>>,
}

impl Interpreter {

    // =========================================================================
    // 3. wildbootstrap — [R] wildbootstrap
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_wildbootstrap(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            // Replay last wildbootstrap results
            let is_wb = matches!(
                self.e_results.get("cmd0"),
                Some(Cell::String(s)) if s == "wildbootstrap"
            );
            let Some(wb_mat) = self.e_matrices.get("wboot") else {
                return Err(rc_err(301, "last wildbootstrap estimates not found"));
            };
            if !is_wb || wb_mat.cols < 5 {
                return Err(rc_err(301, "last wildbootstrap estimates not found"));
            }
            let get_str = |k: &str, d: &str| -> String {
                match self.e_results.get(k) {
                    Some(Cell::String(s)) => s.clone(),
                    _ => d.to_string(),
                }
            };
            let get_num = |k: &str| -> f64 {
                self.e_results.get(k).and_then(Cell::as_number).unwrap_or(0.0)
            };
            if !quiet {
                let errorweight = get_str("wb_weight", "rademacher");
                let ptype = get_str("wb_ptype", "equal");
                let lvl_str = get_str("wb_level", "95");
                let clust_name = get_str("clustvar", "");
                let depvar_name = get_str("depvar", "");
                let est_cmd = get_str("cmd", "regress");
                let n = get_num("N") as usize;
                let g = get_num("N_clust") as usize;
                let min_c = get_num("min_c") as usize;
                let max_c = get_num("max_c") as usize;
                let avg_c = get_num("avg_c");
                let is_sym = ptype == "symmetric";
                let ew_title = match errorweight.as_str() {
                    "mammen" => "Mammen",
                    "webb" => "Webb",
                    "normal" => "Normal",
                    "gamma" => "Gamma",
                    _ => "Rademacher",
                };
                let est_title = match est_cmd.as_str() {
                    "areg" => "Linear regression, absorbing indicators",
                    "xtreg" => "Fixed-effects linear regression",
                    _ => "Linear regression",
                };
                println!("{:<48}Number of obs      = {:>7}", "Wild cluster bootstrap", fmt_int_commas(n));
                println!("{est_title:<48}Number of clusters = {:>7}", fmt_int_commas(g));
                println!("{:<48}Cluster size:", "");
                println!("{:<48}             min = {:>7}", format!("Cluster variable: {clust_name}"), min_c);
                println!("{:<48}             avg = {:>7.1}", format!("Error weight: {ew_title}"), avg_c);
                println!("{:<48}             max = {:>7}", "", max_c);
                println!("{}", "-".repeat(78));
                let p_hdr = if is_sym { "P>|t|" } else { "p-value" };
                println!(
                    "{:>16}   {:>11} {:>8} {:>9}     [{}% conf. interval]",
                    depvar_name, "Estimate", "t", p_hdr, lvl_str
                );
                println!("{}", "-".repeat(78));
                let c_hdr = if wb_mat.rows == 1 { "constraint" } else { "constraints" };
                println!("{c_hdr}");
                for r in 0..wb_mat.rows {
                    let lbl = wb_mat.row_names.get(r).map(String::as_str).unwrap_or("");
                    let est = wb_mat.data[r * wb_mat.cols];
                    let t = wb_mat.data[r * wb_mat.cols + 1];
                    let p = wb_mat.data[r * wb_mat.cols + 2];
                    let lo = wb_mat.data[r * wb_mat.cols + 3];
                    let hi = wb_mat.data[r * wb_mat.cols + 4];
                    println!(
                        "{lbl:>16}   {:>11} {:>8.2} {:>9.3} {:>12} {:>12}",
                        fmt_g(est, 9),
                        t,
                        p,
                        fmt_g(lo, 9),
                        fmt_g(hi, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }
            return Ok(());
        }
        let (main, options) = split_comma(trimmed);
        let (estimator_raw, after_est) = split_word(main.trim());
        let estimator = estimator_raw.to_ascii_lowercase();
        if !matches!(estimator.as_str(), "regress" | "reg" | "areg" | "xtreg") {
            return Err(rc_err(198, format!("wildbootstrap does not support estimator '{estimator_raw}'")));
        }

        let mut cluster_var: Option<String> = None;
        let mut reps: usize = 1000;
        let mut seed_opt: Option<u64> = None;
        let mut ptype = "equal".to_string();
        let mut errorweight = "rademacher".to_string();
        let mut coef_list: Option<Vec<String>> = None;
        let mut test_specs: Vec<String> = Vec::new();
        let mut level = self.level;
        let mut noconstant = false;
        let mut noci = false;
        let mut absorb_var: Option<String> = None;
        let mut cistop_first = false;
        let mut blocksize_opt: Option<usize> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid reps({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| rc_err(198, format!("invalid rseed({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["ptype"]) {
                let p = inner.trim().to_ascii_lowercase();
                if p.starts_with("sym") {
                    ptype = "symmetric".to_string();
                } else if p.starts_with("eq") {
                    ptype = "equal".to_string();
                } else {
                    return Err(rc_err(198, format!("invalid ptype({inner})")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["errorweight", "weight"]) {
                let w = inner.trim().to_ascii_lowercase();
                if matches!(w.as_str(), "rademacher" | "mammen" | "webb" | "normal" | "gamma") {
                    errorweight = w;
                } else {
                    return Err(rc_err(198, format!("invalid errorweight({inner})")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["coefficients", "coef"]) {
                coef_list = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["test"]) {
                let t = inner.trim();
                if t.starts_with('(') {
                    test_specs = split_parenthesized_exprs(t)?;
                } else {
                    test_specs.push(t.to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["absorb"]) {
                absorb_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["cistop"]) {
                cistop_first = inner.trim().eq_ignore_ascii_case("first");
            } else if is_noconstant_opt(&opt) {
                noconstant = true;
            } else if low == "noci" {
                noci = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["blocksize"]) {
                blocksize_opt = inner.trim().parse::<usize>().ok();
            } else if low == "hascons"
                || parse_paren_option(&opt, &["cformat", "pformat", "sformat"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("wildbootstrap option is not implemented: {opt}")));
            }
        }
        let _ = (absorb_var, cistop_first);

        if cluster_var.is_none() && estimator == "xtreg" {
            cluster_var = self.panel_var.clone();
        }
        let clust_name = cluster_var
            .ok_or_else(|| rc_err(198, "wildbootstrap requires cluster(varname)"))?;

        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }

        // Adjust reps if alpha/2 * reps (equal) or alpha * reps (symmetric) is not an integer
        let alpha = 1.0 - level / 100.0;
        let is_sym = ptype == "symmetric";
        let unit = if is_sym { alpha } else { alpha / 2.0 };
        let prod = unit * (reps as f64);
        if (prod - prod.round()).abs() > 1e-6 && unit > 1e-6 {
            let new_reps = (prod.ceil() / unit).round() as usize;
            if new_reps > reps && new_reps <= reps + 10000 {
                if !quiet {
                    println!("note: setting repetitions to {}.", fmt_int_commas(new_reps));
                }
                reps = new_reps;
            }
        }

        // Fit unrestricted cluster-robust OLS model and store as active `regress` results
        let (main_no_w, weight_clause) = split_weight_clause(after_est)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let raw_tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = raw_tokens.split_first() else {
            return Err("wildbootstrap requires a dependent variable".to_string());
        };
        let ds = self.dataset.clone().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mask = self.selected_mask(&ds, &qualifiers)?;
        let weight = match &weight_clause {
            Some((kind, var_name)) => Some(WeightSpec {
                kind: *kind,
                col: ds.column_index(var_name)?,
            }),
            None => None,
        };
        let fitted = fit_ols(
            &ds,
            depvar,
            rhs_tokens,
            &mask,
            noconstant,
            VceMode::Cluster(clust_name.clone()),
            weight,
        )?;
        let param_names = fitted.param_names();
        let k = fitted.coefs.len();

        // Store unrestricted model so subsequent `regress` replays it
        self.e_results = fitted.to_e_results();
        self.e_results.insert(
            "cmdline".to_string(),
            Cell::String(format!("regress {after_est}, vce(cluster {clust_name})")),
        );
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&fitted.coefs, &param_names));
        self.e_matrices.insert("V".to_string(), sq_to_matrix(&fitted.vcov, &param_names));
        self.e_sample = Some(fitted.sample_mask.clone());
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        self.last_regression = Some(fitted.clone());

        // Build constraints list
        let constraints: Vec<(Vec<f64>, f64, String)> = if !test_specs.is_empty() {
            test_specs
                .iter()
                .map(|s| parse_linear_constraint(s, &param_names))
                .collect::<Result<Vec<_>, _>>()?
        } else if let Some(ref cl) = coef_list {
            let mut out = Vec::new();
            for nm in cl {
                out.push(parse_linear_constraint(&format!("{nm} = 0"), &param_names)?);
            }
            out
        } else {
            let mut out = Vec::new();
            for (j, nm) in param_names.iter().enumerate() {
                if nm == "_cons" || (fitted.coefs[j] == 0.0 && fitted.ses[j] == 0.0) {
                    continue;
                }
                let mut r = vec![0.0; k];
                r[j] = 1.0;
                out.push((r, 0.0, format!("{nm} = 0")));
            }
            out
        };

        // Extract X, y, cluster IDs on estimation sample
        let est_rows: Vec<usize> = fitted
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| if b { Some(i) } else { None })
            .collect();
        let n = est_rows.len();
        let ccol = ds.column_index(&clust_name)?;
        let mut clust_map: HashMap<String, usize> = HashMap::new();
        let mut clust_of_obs: Vec<usize> = Vec::with_capacity(n);
        let mut x_rows: Vec<Vec<f64>> = Vec::with_capacity(n);
        let mut y_vec: Vec<f64> = Vec::with_capacity(n);

        for &r in &est_rows {
            let cells = &ds.rows[r];
            let ckey = crate::regression::cell_key_string(&cells[ccol]);
            let next_id = clust_map.len();
            let cid = *clust_map.entry(ckey).or_insert(next_id);
            clust_of_obs.push(cid);
            let mut xr = Vec::with_capacity(k);
            for term in &fitted.terms {
                xr.push(term.eval(cells).unwrap_or(0.0));
            }
            if !fitted.noconstant {
                xr.push(1.0);
            }
            x_rows.push(xr);
            y_vec.push(cells[fitted.depvar_col].as_number().unwrap_or(0.0));
        }
        let g = clust_map.len();
        if g < 2 {
            return Err("wildbootstrap requires at least 2 clusters".to_string());
        }
        let mut clust_sizes = vec![0usize; g];
        for &cid in &clust_of_obs {
            clust_sizes[cid] += 1;
        }
        let min_c = *clust_sizes.iter().min().unwrap_or(&0);
        let max_c = *clust_sizes.iter().max().unwrap_or(&0);
        let avg_c = (n as f64) / (g as f64);

        // Precompute (X'X)^{-1} and per-cluster M_g = X_g' X_g, X_g' y_g
        let mut xtx = vec![vec![0.0; k]; k];
        let mut m_g = vec![vec![vec![0.0; k]; k]; g];
        let mut xy_g = vec![vec![0.0; k]; g];
        for i in 0..n {
            let cid = clust_of_obs[i];
            let xr = &x_rows[i];
            let yi = y_vec[i];
            for a in 0..k {
                xy_g[cid][a] += xr[a] * yi;
                for b in a..k {
                    let prod = xr[a] * xr[b];
                    xtx[a][b] += prod;
                    m_g[cid][a][b] += prod;
                }
            }
        }
        for a in 0..k {
            for b in 0..a {
                xtx[a][b] = xtx[b][a];
            }
        }
        for cid in 0..g {
            for a in 0..k {
                for b in 0..a {
                    m_g[cid][a][b] = m_g[cid][b][a];
                }
            }
        }
        let xtx_inv = invert_matrix(&xtx)?;
        let crve_scale = (g as f64 * (n - 1) as f64) / ((g - 1) as f64 * (n - k) as f64);

        // Helper: draw a single wild weight
        let draw_w = |rng: &RefCell<crate::rng::Mt64>, wtype: &str| -> f64 {
            match wtype {
                "rademacher" => {
                    if draw_uniform(rng) < 0.5 { -1.0 } else { 1.0 }
                }
                "mammen" => {
                    let sq5 = 5.0_f64.sqrt();
                    let phi = (1.0 + sq5) / 2.0;
                    if draw_uniform(rng) < phi / sq5 { 1.0 - phi } else { phi }
                }
                "webb" => {
                    const WEBB: [f64; 6] = [
                        -1.224744871391589,
                        -1.0,
                        -std::f64::consts::FRAC_1_SQRT_2,
                        std::f64::consts::FRAC_1_SQRT_2,
                        1.0,
                        1.224744871391589,
                    ];
                    WEBB[draw_idx(rng, 6)]
                }
                "normal" => draw_normal(rng),
                "gamma" => {
                    let mut s = 0.0;
                    for _ in 0..4 {
                        s += -draw_uniform(rng).max(1e-15).ln();
                    }
                    0.5 * s - 2.0
                }
                _ => if draw_uniform(rng) < 0.5 { -1.0 } else { 1.0 },
            }
        };

        let mut results: Vec<(String, f64, f64, f64, f64, f64)> = Vec::with_capacity(constraints.len());

        for (r_vec, r0, label) in &constraints {
            if !quiet {
                println!(
                    "Performing {} replications for p-value for {label} ...",
                    fmt_int_commas(reps)
                );
            }
            // Compute d = (X'X)^{-1} R', denom = R d
            let mut d = vec![0.0; k];
            for a in 0..k {
                for b in 0..k {
                    d[a] += xtx_inv[a][b] * r_vec[b];
                }
            }
            let r_d: f64 = r_vec.iter().zip(d.iter()).map(|(a, b)| a * b).sum();
            if r_d <= 0.0 {
                results.push((label.clone(), f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN));
                continue;
            }
            let rb_hat: f64 = r_vec.iter().zip(fitted.coefs.iter()).map(|(a, b)| a * b).sum();
            let mut r_vr = 0.0;
            for a in 0..k {
                for b in 0..k {
                    r_vr += r_vec[a] * fitted.vcov[a][b] * r_vec[b];
                }
            }
            let se_obs = r_vr.max(0.0).sqrt();
            let t_obs = if se_obs > 0.0 { (rb_hat - r0) / se_obs } else { f64::NAN };

            // Linear decomposition of restricted beta: b_tilde(r) = b0 + r * b1
            let b1: Vec<f64> = d.iter().map(|&v| v / r_d).collect();
            let b0: Vec<f64> = (0..k).map(|a| fitted.coefs[a] - b1[a] * rb_hat).collect();

            // Per-cluster u0_g = (X'X)^{-1} (X_g' y_g - M_g b0), u1_g = -(X'X)^{-1} (M_g b1)
            // p0_g = R u0_g, p1_g = R u1_g, w_g = M_g d
            let mut u0 = vec![vec![0.0; k]; g];
            let mut u1 = vec![vec![0.0; k]; g];
            let mut p0 = vec![0.0; g];
            let mut p1 = vec![0.0; g];
            let mut w_g = vec![vec![0.0; k]; g];
            for cid in 0..g {
                let mut g0 = vec![0.0; k];
                let mut g1 = vec![0.0; k];
                for a in 0..k {
                    let mut mb0 = 0.0;
                    let mut mb1 = 0.0;
                    let mut md = 0.0;
                    for b in 0..k {
                        mb0 += m_g[cid][a][b] * b0[b];
                        mb1 += m_g[cid][a][b] * b1[b];
                        md += m_g[cid][a][b] * d[b];
                    }
                    g0[a] = xy_g[cid][a] - mb0;
                    g1[a] = -mb1;
                    w_g[cid][a] = md;
                }
                for a in 0..k {
                    let mut s0 = 0.0;
                    let mut s1 = 0.0;
                    for b in 0..k {
                        s0 += xtx_inv[a][b] * g0[b];
                        s1 += xtx_inv[a][b] * g1[b];
                    }
                    u0[cid][a] = s0;
                    u1[cid][a] = s1;
                }
                p0[cid] = r_vec.iter().zip(u0[cid].iter()).map(|(a, b)| a * b).sum();
                p1[cid] = r_vec.iter().zip(u1[cid].iter()).map(|(a, b)| a * b).sum();
            }

            // Draw G x reps wild weights and precompute quadratic forms (N0, N1, A, B, C)
            let mut v_mat = vec![0.0_f64; g * reps];
            for b in 0..reps {
                for cid in 0..g {
                    v_mat[b * g + cid] = draw_w(&self.rng_state, &errorweight);
                }
            }
            let mut n0_b = vec![0.0_f64; reps];
            let mut n1_b = vec![0.0_f64; reps];
            let mut a_b = vec![0.0_f64; reps];
            let mut b_b = vec![0.0_f64; reps];
            let mut c_b = vec![0.0_f64; reps];
            let mut db0 = vec![0.0_f64; k];
            let mut db1 = vec![0.0_f64; k];

            for b in 0..reps {
                let v_slice = &v_mat[b * g..(b + 1) * g];
                for a in 0..k {
                    db0[a] = 0.0;
                    db1[a] = 0.0;
                }
                let mut num0 = 0.0;
                let mut num1 = 0.0;
                for cid in 0..g {
                    let v = v_slice[cid];
                    num0 += v * p0[cid];
                    num1 += v * p1[cid];
                    for a in 0..k {
                        db0[a] += v * u0[cid][a];
                        db1[a] += v * u1[cid][a];
                    }
                }
                n0_b[b] = num0;
                n1_b[b] = num1;
                let mut sa = 0.0;
                let mut sb = 0.0;
                let mut sc = 0.0;
                for cid in 0..g {
                    let v = v_slice[cid];
                    let mut wd0 = 0.0;
                    let mut wd1 = 0.0;
                    for a in 0..k {
                        wd0 += w_g[cid][a] * db0[a];
                        wd1 += w_g[cid][a] * db1[a];
                    }
                    let q0 = v * p0[cid] - wd0;
                    let q1 = v * p1[cid] - wd1;
                    sa += q0 * q0;
                    sb += q0 * q1;
                    sc += q1 * q1;
                }
                a_b[b] = sa;
                b_b[b] = sb;
                c_b[b] = sc;
            }

            let eval_t_stats = |r_val: f64, out: &mut [f64]| {
                for b in 0..reps {
                    let num = n0_b[b] + r_val * n1_b[b];
                    let den = (crve_scale * (a_b[b] + 2.0 * r_val * b_b[b] + r_val * r_val * c_b[b]))
                        .max(1e-30)
                        .sqrt();
                    out[b] = num / den;
                }
            };

            let mut t_boot = vec![0.0_f64; reps];
            eval_t_stats(*r0, &mut t_boot);
            let rf = reps as f64;
            let p_val = if is_sym {
                let cnt = t_boot.iter().filter(|&&tb| tb.abs() > t_obs.abs()).count();
                (cnt as f64) / rf
            } else {
                let p1 = (t_boot.iter().filter(|&&tb| tb > t_obs).count() as f64) / rf;
                let p2 = (t_boot.iter().filter(|&&tb| tb < t_obs).count() as f64) / rf;
                (2.0 * p1.min(p2)).min(1.0)
            };

            // Compute CI by inverting hypothesis test H0: R b = r
            let (mut ci_lo, mut ci_hi) = (f64::NAN, f64::NAN);
            if !noci && se_obs > 0.0 && se_obs.is_finite() {
                if !quiet {
                    let short_lbl = label.strip_suffix(" = 0").unwrap_or(label);
                    println!("Computing confidence interval for {short_lbl}");
                }
                let p1_at = |r_val: f64, buf: &mut [f64]| -> f64 {
                    eval_t_stats(r_val, buf);
                    let to = (rb_hat - r_val) / se_obs;
                    (buf.iter().filter(|&&tb| tb > to).count() as f64) / rf
                };
                let p2_at = |r_val: f64, buf: &mut [f64]| -> f64 {
                    eval_t_stats(r_val, buf);
                    let to = (rb_hat - r_val) / se_obs;
                    (buf.iter().filter(|&&tb| tb < to).count() as f64) / rf
                };
                let ps_at = |r_val: f64, buf: &mut [f64]| -> f64 {
                    eval_t_stats(r_val, buf);
                    let to = ((rb_hat - r_val) / se_obs).abs();
                    (buf.iter().filter(|&&tb| tb.abs() > to).count() as f64) / rf
                };

                let target = if is_sym { alpha } else { alpha / 2.0 };
                let step = se_obs * 3.0;
                // Lower bound: as r decreases below rb_hat, p1(r) / pS(r) decreases toward 0
                let mut lo_a = rb_hat - step;
                let mut lo_b = rb_hat;
                let f_lo = |r_val: f64, buf: &mut [f64]| {
                    if is_sym { ps_at(r_val, buf) } else { p1_at(r_val, buf) }
                };
                let mut expand = 0;
                while f_lo(lo_a, &mut t_boot) > target && expand < 20 {
                    lo_a -= step * 2.0_f64.powi(expand);
                    expand += 1;
                }
                for _ in 0..48 {
                    let mid = 0.5 * (lo_a + lo_b);
                    if f_lo(mid, &mut t_boot) <= target {
                        lo_a = mid;
                    } else {
                        lo_b = mid;
                    }
                    if (lo_b - lo_a) <= 1e-8 * se_obs.max(1.0) {
                        break;
                    }
                }
                ci_lo = 0.5 * (lo_a + lo_b);

                // Upper bound: as r increases above rb_hat, p2(r) / pS(r) decreases toward 0
                let mut hi_a = rb_hat;
                let mut hi_b = rb_hat + step;
                let f_hi = |r_val: f64, buf: &mut [f64]| {
                    if is_sym { ps_at(r_val, buf) } else { p2_at(r_val, buf) }
                };
                let mut expand = 0;
                while f_hi(hi_b, &mut t_boot) > target && expand < 20 {
                    hi_b += step * 2.0_f64.powi(expand);
                    expand += 1;
                }
                for _ in 0..48 {
                    let mid = 0.5 * (hi_a + hi_b);
                    if f_hi(mid, &mut t_boot) > target {
                        hi_a = mid;
                    } else {
                        hi_b = mid;
                    }
                    if (hi_b - hi_a) <= 1e-8 * se_obs.max(1.0) {
                        break;
                    }
                }
                ci_hi = 0.5 * (hi_a + hi_b);
            }

            results.push((label.clone(), rb_hat, t_obs, p_val, ci_lo, ci_hi));
        }

        // Store wildbootstrap e() results and r(table)
        let n_cns = results.len();
        let row_labels: Vec<String> = results.iter().map(|(l, ..)| l.clone()).collect();
        let wb_block = blocksize_opt.unwrap_or(reps);
        self.e_results.insert("cmd0".to_string(), Cell::String("wildbootstrap".to_string()));
        self.e_results.insert("wb_stat".to_string(), Cell::String("t".to_string()));
        self.e_results.insert("wb_weight".to_string(), Cell::String(errorweight.clone()));
        self.e_results.insert("wb_ptype".to_string(), Cell::String(ptype.clone()));
        self.e_results.insert("wb_level".to_string(), Cell::String(fmt_level(level)));
        self.e_results.insert(
            "wb_cistop".to_string(),
            Cell::String(if cistop_first { "first" } else { "largest" }.to_string()),
        );
        self.e_results.insert("N_wbreps".to_string(), Cell::Number(reps as f64));
        self.e_results.insert("wb_block".to_string(), Cell::Number(wb_block as f64));
        self.e_results.insert("n_wbcns".to_string(), Cell::Number(n_cns as f64));
        self.e_results.insert("min_c".to_string(), Cell::Number(min_c as f64));
        self.e_results.insert("max_c".to_string(), Cell::Number(max_c as f64));
        self.e_results.insert("avg_c".to_string(), Cell::Number(avg_c));

        let mut wboot_data = Vec::with_capacity(n_cns * 5);
        let mut pci_data = Vec::with_capacity(n_cns * 2);
        let mut cns_data = Vec::with_capacity(n_cns * (k + 1));
        for (i, &(_, est, t, p, lo, hi)) in results.iter().enumerate() {
            wboot_data.extend_from_slice(&[est, t, p, lo, hi]);
            pci_data.extend_from_slice(&[lo, hi]);
            cns_data.extend_from_slice(&constraints[i].0);
            cns_data.push(constraints[i].1);
        }
        self.e_matrices.insert(
            "wboot".to_string(),
            StataMatrix {
                rows: n_cns,
                cols: 5,
                data: wboot_data,
                row_names: row_labels.clone(),
                row_eqs: vec![String::new(); n_cns],
                col_names: vec![
                    "b".to_string(),
                    "t".to_string(),
                    "pvalue".to_string(),
                    "ll".to_string(),
                    "ul".to_string(),
                ],
                col_eqs: vec![String::new(); 5],
            },
        );
        self.e_matrices.insert(
            "wb_pci".to_string(),
            StataMatrix {
                rows: n_cns,
                cols: 2,
                data: pci_data,
                row_names: row_labels.clone(),
                row_eqs: vec![String::new(); n_cns],
                col_names: vec!["ll".to_string(), "ul".to_string()],
                col_eqs: vec![String::new(); 2],
            },
        );
        let mut cns_col_names = param_names.clone();
        cns_col_names.push("_r".to_string());
        self.e_matrices.insert(
            "wb_Cns".to_string(),
            StataMatrix {
                rows: n_cns,
                cols: k + 1,
                data: cns_data,
                row_names: row_labels.clone(),
                row_eqs: vec![String::new(); n_cns],
                col_names: cns_col_names,
                col_eqs: vec![String::new(); k + 1],
            },
        );
        let mut rtab_data = vec![0.0; 5 * n_cns];
        for (c, &(_, est, t, p, lo, hi)) in results.iter().enumerate() {
            rtab_data[c] = est;
            rtab_data[n_cns + c] = t;
            rtab_data[2 * n_cns + c] = p;
            rtab_data[3 * n_cns + c] = lo;
            rtab_data[4 * n_cns + c] = hi;
        }
        self.r_matrices.insert(
            "table".to_string(),
            StataMatrix {
                rows: 5,
                cols: n_cns,
                data: rtab_data,
                row_names: vec![
                    "b".to_string(),
                    "t".to_string(),
                    "pvalue".to_string(),
                    "ll".to_string(),
                    "ul".to_string(),
                ],
                row_eqs: vec![String::new(); 5],
                col_names: row_labels,
                col_eqs: vec![String::new(); n_cns],
            },
        );

        if !quiet {
            let ew_title = match errorweight.as_str() {
                "mammen" => "Mammen",
                "webb" => "Webb",
                "normal" => "Normal",
                "gamma" => "Gamma",
                _ => "Rademacher",
            };
            let est_title = match estimator.as_str() {
                "areg" => "Linear regression, absorbing indicators",
                "xtreg" => "Fixed-effects linear regression",
                _ => "Linear regression",
            };
            println!("{:<48}Number of obs      = {:>7}", "Wild cluster bootstrap", fmt_int_commas(n));
            println!("{est_title:<48}Number of clusters = {:>7}", fmt_int_commas(g));
            println!("{:<48}Cluster size:", "");
            println!("{:<48}             min = {:>7}", format!("Cluster variable: {clust_name}"), min_c);
            println!("{:<48}             avg = {:>7.1}", format!("Error weight: {ew_title}"), avg_c);
            println!("{:<48}             max = {:>7}", "", max_c);
            println!("{}", "-".repeat(78));
            let p_hdr = if is_sym { "P>|t|" } else { "p-value" };
            println!(
                "{:>16}   {:>11} {:>8} {:>9}     [{}% conf. interval]",
                fitted.depvar_name,
                "Estimate",
                "t",
                p_hdr,
                fmt_level(level)
            );
            println!("{}", "-".repeat(78));
            let c_hdr = if results.len() == 1 { "constraint" } else { "constraints" };
            println!("{c_hdr}");
            for (lbl, est, t, p, lo, hi) in &results {
                println!(
                    "{lbl:>16}   {:>11} {:>8.2} {:>9.3} {:>12} {:>12}",
                    fmt_g(*est, 9),
                    t,
                    p,
                    fmt_g(*lo, 9),
                    fmt_g(*hi, 9)
                );
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    // =========================================================================
    // 4. rwgen — [R] rwgen
    // =========================================================================
    pub(super) fn exec_rwgen(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (sub_raw, after_sub) = split_word(main.trim());
        let sub = sub_raw.to_ascii_lowercase();
        if sub != "bsample" && sub != "bayes" {
            return Err(rc_err(198, format!("rwgen subcommand '{sub_raw}' is not supported; use bsample or bayes")));
        }
        let (stub_and_qual, qualifiers) = split_qualifiers(after_sub)?;
        let stub = split_word(stub_and_qual.trim()).0.to_string();
        if stub.is_empty() {
            return Err(rc_err(198, "rwgen requires a stub variable name"));
        }

        let mut reps: usize = 50;
        let mut size_expr: Option<String> = None;
        let mut strata_vars: Vec<String> = Vec::new();
        let mut cluster_vars: Vec<String> = Vec::new();
        let mut idcluster_var: Option<String> = None;
        let mut seed_opt: Option<u64> = None;
        let mut prior_raw: Option<String> = None;
        let mut id_vars: Vec<String> = Vec::new();

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid reps({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| rc_err(198, format!("invalid rseed({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["size"]) {
                size_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["strata"]) {
                strata_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["idcluster"]) {
                idcluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["priorpowers"]) {
                prior_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["id"]) {
                id_vars = split_names(&inner);
            } else {
                return Err(rc_err(198, format!("rwgen option is not implemented: {opt}")));
            }
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        let rngstate_str = self.rng_state.borrow().to_state_string();

        let (mask, n_orig) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let n = ds.row_count();
            if n == 0 {
                return Err(rc_err(2000, "no observations"));
            }
            (self.selected_mask(ds, &qualifiers)?, n)
        };
        let eligible: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| if b { Some(i) } else { None })
            .collect();
        if eligible.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let eval_size_for = |ds: &Dataset, grp: &[usize]| -> Result<usize, String> {
            let Some(ref se) = size_expr else {
                return Ok(grp.len());
            };
            let mut env = self.scalar_env();
            env.dataset = Some(ds);
            env.row = grp.first().copied();
            env.group_rows = Some(grp);
            env.group_size = Some(grp.len());
            let v = evaluate(se, &env)?
                .as_number()
                .ok_or_else(|| "rwgen size() must be numeric".to_string())?;
            Ok(v.round().max(0.0) as usize)
        };

        let mut new_cols: Vec<(String, VariableType, Vec<Cell>)> = Vec::with_capacity(reps);
        let mut idcluster_cells: Option<Vec<Cell>> = None;
        let mut n_strata_count: Option<usize> = None;
        let mut n_clust_count: Option<usize> = None;
        let prior_label = prior_raw.clone().unwrap_or_else(|| "-1".to_string());

        {
            let ds = self.dataset.as_ref().unwrap();
            if sub == "bsample" {
                let cluster_groups = if !cluster_vars.is_empty() {
                    let cg = group_rows_by_vars(ds, &eligible, &cluster_vars)?;
                    n_clust_count = Some(cg.len());
                    Some(cg)
                } else {
                    None
                };
                let strata_groups = if !strata_vars.is_empty() {
                    let sg = group_rows_by_vars(ds, &eligible, &strata_vars)?;
                    n_strata_count = Some(sg.len());
                    if cluster_groups.is_none() {
                        Some(sg)
                    } else {
                        None
                    }
                } else {
                    None
                };

                for rep in 1..=reps {
                    let mut weights = vec![0i64; n_orig];
                    if let Some(ref groups) = cluster_groups {
                        let g_cnt = groups.len();
                        let draw_g = if size_expr.is_none() {
                            g_cnt
                        } else {
                            eval_size_for(ds, &eligible)?
                        };
                        if draw_g > g_cnt {
                            return Err(rc_err(
                                498,
                                format!("sample size {draw_g} exceeds number of clusters {g_cnt}"),
                            ));
                        }
                        for _ in 0..draw_g {
                            let g_idx = draw_idx(&self.rng_state, g_cnt);
                            for &r in &groups[g_idx] {
                                weights[r] += 1;
                            }
                        }
                        if rep == 1 && idcluster_var.is_some() {
                            let mut idc = vec![Cell::Missing; n_orig];
                            for (gid, grp) in groups.iter().enumerate() {
                                for &r in grp {
                                    idc[r] = Cell::Number((gid + 1) as f64);
                                }
                            }
                            idcluster_cells = Some(idc);
                        }
                    } else if let Some(ref groups) = strata_groups {
                        for grp in groups {
                            let ng = grp.len();
                            let draw_n = eval_size_for(ds, grp)?;
                            for _ in 0..draw_n {
                                let pick = grp[draw_idx(&self.rng_state, ng)];
                                weights[pick] += 1;
                            }
                        }
                    } else {
                        let draw_n = eval_size_for(ds, &eligible)?;
                        let ne = eligible.len();
                        for _ in 0..draw_n {
                            let pick = eligible[draw_idx(&self.rng_state, ne)];
                            weights[pick] += 1;
                        }
                    }
                    let cells: Vec<Cell> = weights.into_iter().map(|w| Cell::Number(w as f64)).collect();
                    new_cols.push((format!("{stub}{rep}"), VariableType::Long, cells));
                }
            } else {
                // rwgen bayes: Dirichlet(n_k + l_k + 1) over unique groups defined by id()
                // (or all existing variables when id() is omitted). Weights are w_k / n_k so
                // duplicates share w_k evenly and total sum across eligible observations is 1.
                let prior_const: Option<f64> = match &prior_raw {
                    None => Some(-1.0),
                    Some(s) => s.trim().parse::<f64>().ok(),
                };
                let prior_col: Option<usize> = if prior_const.is_none() {
                    let pname = prior_raw.as_deref().unwrap();
                    let ci = ds.column_index(pname)?;
                    let canon = ds.variables[ci].name.to_ascii_lowercase();
                    if id_vars.iter().any(|v| {
                        ds.column_index(v)
                            .map(|ic| ds.variables[ic].name.to_ascii_lowercase() == canon)
                            .unwrap_or_else(|_| v.eq_ignore_ascii_case(&canon))
                    }) {
                        return Err(rc_err(
                            198,
                            format!("priorpowers() variable {pname} may not be specified in id()"),
                        ));
                    }
                    Some(ci)
                } else {
                    None
                };
                let group_vars: Vec<String> = if !id_vars.is_empty() {
                    id_vars.clone()
                } else {
                    ds.variables.iter().map(|v| v.name.clone()).collect()
                };
                let groups = group_rows_by_vars(ds, &eligible, &group_vars)?;
                let mut shapes: Vec<f64> = Vec::with_capacity(groups.len());
                for grp in &groups {
                    let nk = grp.len() as f64;
                    let lk = if let Some(pc) = prior_col {
                        ds.rows[grp[0]][pc]
                            .as_number()
                            .ok_or_else(|| rc_err(459, "priorpowers() variable contains missing values"))?
                    } else {
                        prior_const.unwrap_or(-1.0)
                    };
                    let a = nk + lk + 1.0;
                    if !a.is_finite() || a <= 1e-3 || a >= 1e8 {
                        return Err(rc_err(
                            498,
                            format!("invalid posterior Dirichlet parameter {a}; must satisfy 1e-3 < a < 1e8"),
                        ));
                    }
                    shapes.push(a);
                }
                for rep in 1..=reps {
                    let mut draws = vec![0.0_f64; groups.len()];
                    let mut sum = 0.0_f64;
                    for (k, &a) in shapes.iter().enumerate() {
                        let g = draw_gamma(&self.rng_state, a);
                        draws[k] = g;
                        sum += g;
                    }
                    let denom = sum.max(1e-300);
                    let mut cells = vec![Cell::Number(0.0); n_orig];
                    for (k, grp) in groups.iter().enumerate() {
                        let w_each = (draws[k] / denom) / (grp.len() as f64);
                        for &r in grp {
                            cells[r] = Cell::Number(w_each);
                        }
                    }
                    new_cols.push((format!("{stub}{rep}"), VariableType::Double, cells));
                }
            }
        }

        let ds = self.dataset.as_mut().unwrap();
        let mut rwlist = Vec::with_capacity(reps);
        for (vname, vtype, cells) in new_cols {
            if ds.variable_index(&vname).is_some() {
                let _ = ds.drop_variable(&vname);
            }
            ds.add_variable(vname.clone(), vtype, cells)?;
            rwlist.push(vname);
        }
        let idcluster_saved = idcluster_var.clone();
        if let (Some(idc_name), Some(idc_cells)) = (idcluster_var, idcluster_cells) {
            if ds.variable_index(&idc_name).is_some() {
                let _ = ds.drop_variable(&idc_name);
            }
            ds.add_variable(idc_name, VariableType::Long, idc_cells)?;
        }

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(eligible.len() as f64));
        self.r_results.insert("N_reps".to_string(), Cell::Number(reps as f64));
        self.r_results.insert("method".to_string(), Cell::String(sub.clone()));
        self.r_results.insert("stub".to_string(), Cell::String(stub.clone()));
        self.r_results.insert("rngstate".to_string(), Cell::String(rngstate_str));
        self.r_results.insert("newvarlist".to_string(), Cell::String(rwlist.join(" ")));
        if sub == "bsample" {
            if let Some(ns) = n_strata_count {
                self.r_results.insert("N_strata".to_string(), Cell::Number(ns as f64));
            }
            if let Some(nc) = n_clust_count {
                self.r_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
            }
            if let Some(ref se) = size_expr {
                self.r_results.insert("size".to_string(), Cell::String(se.clone()));
            }
            if !strata_vars.is_empty() {
                self.r_results.insert("strata".to_string(), Cell::String(strata_vars.join(" ")));
            }
            if !cluster_vars.is_empty() {
                self.r_results.insert("cluster".to_string(), Cell::String(cluster_vars.join(" ")));
            }
            if let Some(ref idc) = idcluster_saved {
                self.r_results.insert("idcluster".to_string(), Cell::String(idc.clone()));
            }
        } else {
            if !id_vars.is_empty() {
                self.r_results.insert("id".to_string(), Cell::String(id_vars.join(" ")));
            }
            self.r_results.insert("priorpowers".to_string(), Cell::String(prior_label));
        }
        if !quiet {
            println!("Generated {reps} replicate weight variables: {stub}1-{stub}{reps}");
        }
        Ok(())
    }

    // =========================================================================
    // 5. nestreg — [R] nestreg
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_nestreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("nestreg requires ': command'".to_string());
        };
        let nr_part = rest[..colon_pos].trim();
        let cmd_line = rest[colon_pos + 1..].trim();
        if cmd_line.is_empty() {
            return Err("nestreg requires a command after ':'".to_string());
        }
        let (_, nr_opts) = split_comma(nr_part);
        let mut use_lr = false;
        let mut quietly_opt = false;
        let mut store_stub: Option<String> = None;
        for opt in split_option_tokens(nr_opts) {
            let low = opt.to_ascii_lowercase();
            if low == "lr" || low == "lrtable" {
                use_lr = true;
            } else if low == "wald" || low == "waldtable" {
                use_lr = false;
            } else if low == "quietly" || low == "qui" {
                quietly_opt = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["store"]) {
                store_stub = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("nestreg option is not implemented: {opt}")));
            }
        }

        let (cmd_main, cmd_opts) = split_comma(cmd_line);
        if use_lr {
            for opt in split_option_tokens(cmd_opts) {
                let low = opt.to_ascii_lowercase();
                if low == "robust" || low == "rob" {
                    return Err(rc_err(198, "lrtable is not allowed with vce(robust)"));
                }
                if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                    let vce_tok = inner
                        .split_whitespace()
                        .next()
                        .unwrap_or("")
                        .to_ascii_lowercase();
                    if vce_tok == "r"
                        || vce_tok.starts_with("rob")
                        || vce_tok.starts_with("cl")
                        || vce_tok == "hc2"
                        || vce_tok == "hc3"
                    {
                        return Err(rc_err(198, format!("lrtable is not allowed with vce({inner})")));
                    }
                }
                if parse_paren_option(&opt, &["cluster", "cl"]).is_some() {
                    return Err(rc_err(198, "lrtable is not allowed with vce(cluster)"));
                }
            }
        }
        let (est_cmd, after_cmd) = split_word(cmd_main.trim());
        let (depvar, after_dep) = split_word(after_cmd.trim());
        if depvar.is_empty() {
            return Err("nestreg requires a dependent variable".to_string());
        }
        let (blocks, tail) = parse_model_blocks(after_dep);
        if blocks.is_empty() {
            return Err("nestreg requires at least one predictor block".to_string());
        }

        let orig_ds = self.dataset.clone().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let all_rhs: Vec<String> = blocks.iter().flat_map(|b| b.iter().cloned()).collect();
        let opts_suffix = if cmd_opts.trim().is_empty() {
            String::new()
        } else {
            format!(", {}", cmd_opts.trim())
        };
        let tail_suffix = if tail.is_empty() {
            String::new()
        } else {
            format!(" {tail}")
        };
        let full_cmd = format!("{est_cmd} {depvar} {}{tail_suffix}{opts_suffix}", all_rhs.join(" "));
        self.exec_command(&full_cmd, true)?;
        if use_lr {
            if let Some(ref reg) = self.last_regression {
                if matches!(
                    reg.vce,
                    VceMode::Robust | VceMode::Cluster(_) | VceMode::Hc2 | VceMode::Hc3
                ) {
                    return Err(rc_err(198, "lrtable is not allowed with robust/cluster VCE"));
                }
            }
        }
        let full_mask = self
            .last_regression
            .as_ref()
            .map(|r| r.sample_mask.clone())
            .unwrap_or_else(|| vec![true; orig_ds.row_count()]);
        let est_n = full_mask.iter().filter(|&&b| b).count();

        // Restrict working dataset to common estimation sample
        let mut sub_ds = orig_ds.clone();
        sub_ds.rows = orig_ds
            .rows
            .iter()
            .enumerate()
            .filter_map(|(i, row)| if i < full_mask.len() && full_mask[i] { Some(row.clone()) } else { None })
            .collect();
        self.dataset = Some(sub_ds);

        let mut cum_rhs: Vec<String> = Vec::new();
        let mut prev_names: Vec<String> = Vec::new();
        let mut prev_r2 = 0.0_f64;
        let mut prev_ll = f64::NAN;
        let mut prev_df_m = 0usize;
        let mut wald_rows: Vec<WaldRow> = Vec::new();
        let mut lr_rows: Vec<(usize, f64, f64, usize, f64, f64, f64)> = Vec::new();

        for (bi, blk) in blocks.iter().enumerate() {
            let b_num = bi + 1;
            let blk_label = block_display_label(&orig_ds, blk);
            cum_rhs.extend(blk.iter().cloned());
            let b_cmd = format!("{est_cmd} {depvar} {}{opts_suffix}", cum_rhs.join(" "));
            if !quiet && !quietly_opt {
                println!("Block {b_num}: {blk_label}");
            }
            self.exec_command(&b_cmd, quiet || quietly_opt)?;
            let reg = self
                .last_regression
                .clone()
                .ok_or_else(|| "nestreg: command did not produce estimation results".to_string())?;
            let cur_names = reg.param_names();

            if use_lr {
                let is_ols = matches!(reg.kind, ModelKind::Ols | ModelKind::Areg);
                let (ll, ll_0) = if is_ols && reg.n_obs > 0 && reg.rss > 0.0 {
                    let n_f = reg.n_obs as f64;
                    let gaussian_ll = |ss: f64| {
                        -0.5 * n_f * ((2.0 * std::f64::consts::PI * ss / n_f).ln() + 1.0)
                    };
                    let tss = reg.mss + reg.rss;
                    let ll_v = reg.ll.unwrap_or_else(|| gaussian_ll(reg.rss));
                    let ll0_v = reg.ll_0.unwrap_or_else(|| {
                        if tss > 0.0 {
                            gaussian_ll(tss)
                        } else {
                            f64::NAN
                        }
                    });
                    (ll_v, ll0_v)
                } else {
                    (reg.ll.unwrap_or(f64::NAN), reg.ll_0.unwrap_or(f64::NAN))
                };
                let ll_base = if b_num == 1 { ll_0 } else { prev_ll };
                let lr_stat = (2.0 * (ll - ll_base)).max(0.0);
                let df = if b_num == 1 {
                    reg.df_m
                } else {
                    reg.df_m.saturating_sub(prev_df_m)
                };
                let pr_lr = chi2_sf(lr_stat, df as f64);
                let k_p = (reg.df_m
                    + if reg.noconstant { 0 } else { 1 }
                    + if is_ols { 1 } else { 0 }) as f64;
                let aic = -2.0 * ll + 2.0 * k_p;
                let bic = -2.0 * ll + k_p * (est_n as f64).ln();
                lr_rows.push((b_num, ll, lr_stat, df, pr_lr, aic, bic));
                prev_ll = ll;
                prev_df_m = reg.df_m;
            } else {
                // Wald F test for newly added non-constant, non-omitted coefficients in this block
                let new_indices: Vec<usize> = cur_names
                    .iter()
                    .enumerate()
                    .filter_map(|(j, nm)| {
                        if nm == "_cons" || prev_names.contains(nm) {
                            return None;
                        }
                        if reg.coefs[j] == 0.0 && reg.ses[j] == 0.0 {
                            return None;
                        }
                        Some(j)
                    })
                    .collect();
                let df_b = new_indices.len();
                let mut f_val = f64::NAN;
                let mut pr_f = f64::NAN;
                if df_b > 0 {
                    let p = cur_names.len();
                    let mut rm = vec![vec![0.0; p]; df_b];
                    for (ri, &ci) in new_indices.iter().enumerate() {
                        rm[ri][ci] = 1.0;
                    }
                    if let Ok(chi2) = wald_stat(&reg.coefs, &reg.vcov, &rm, &vec![0.0; df_b]) {
                        if reg.df_r > 0 {
                            f_val = chi2 / (df_b as f64);
                            pr_f = f_sf(f_val, df_b as f64, reg.df_r as f64);
                        } else {
                            f_val = chi2;
                            pr_f = chi2_sf(chi2, df_b as f64);
                        }
                    }
                }
                let chg_r2 = if b_num == 1 { None } else { Some(reg.r2 - prev_r2) };
                wald_rows.push((b_num, f_val, df_b, reg.df_r, pr_f, reg.r2, chg_r2));
                prev_r2 = reg.r2;
            }
            if let Some(ref stub) = store_stub {
                let sname = format!("{stub}{b_num}");
                let snap = StoredEclass {
                    e_results: self.e_results.clone(),
                    e_matrices: self.e_matrices.clone(),
                    b_coefs: self.b_coefs.clone(),
                    se_coefs: self.se_coefs.clone(),
                    regression: self.last_regression.clone(),
                    e_sample: Some(full_mask.clone()),
                    bayes: None,
                    lasso: None,
                    arima: None,
                    capm: None,
                    arch: None,
                    irt: None,
                    fmm: None,
                    choice_model: None,
                    dsge: None,
                    erm: None,
                    me: None,
                    mi_est_cache: None,
                    xt_state: XtEstState::default(),
                    meta_reg: None,
                    meta_me: None,
                    meta_mv: None,
                    svy: None,
                };
                self.stored_estimates.insert(sname.clone(), reg);
                self.stored_eclass.insert(sname, snap);
            }
            prev_names = cur_names;
        }

        // Restore original dataset & update sample_mask on final regression
        self.dataset = Some(orig_ds);
        self.e_sample = Some(full_mask.clone());
        if let Some(reg) = self.last_regression.as_mut() {
            reg.sample_mask = full_mask;
        }

        // Store r(wald) / r(lr)
        self.r_results.clear();
        if use_lr {
            let mut data = Vec::with_capacity(lr_rows.len() * 6);
            let mut rnames = Vec::with_capacity(lr_rows.len());
            for &(b, ll, lr, df, pr, aic, bic) in &lr_rows {
                rnames.push(format!("block{b}"));
                data.extend_from_slice(&[ll, lr, df as f64, pr, aic, bic]);
            }
            self.r_matrices.insert(
                "lr".to_string(),
                StataMatrix {
                    rows: lr_rows.len(),
                    cols: 6,
                    data,
                    row_names: rnames,
                    row_eqs: vec![String::new(); lr_rows.len()],
                    col_names: vec!["ll".into(), "lr".into(), "df".into(), "p".into(), "aic".into(), "bic".into()],
                    col_eqs: vec![String::new(); 6],
                },
            );
            if !quiet {
                println!();
                println!("   Block          LL        LR    df   Pr > LR         AIC         BIC");
                println!("{}", "-".repeat(70));
                for &(b, ll, lr, df, pr, aic, bic) in &lr_rows {
                    println!(
                        "{b:>8} {:>11} {:>9.2} {df:>5} {:>9.4} {:>11} {:>11}",
                        fmt_g(ll, 9),
                        lr,
                        pr,
                        fmt_g(aic, 9),
                        fmt_g(bic, 9)
                    );
                }
                println!("{}", "-".repeat(70));
            }
        } else {
            let is_chi2 = wald_rows.iter().all(|r| r.3 == 0);
            let mut data = Vec::with_capacity(wald_rows.len() * 6);
            let mut rnames = Vec::with_capacity(wald_rows.len());
            for &(b, stat, dfb, dfr, pr, r2, chg) in &wald_rows {
                rnames.push(format!("block{b}"));
                if is_chi2 {
                    data.extend_from_slice(&[stat, dfb as f64, f64::NAN, pr, f64::NAN, f64::NAN]);
                } else {
                    data.extend_from_slice(&[stat, dfb as f64, dfr as f64, pr, r2, chg.unwrap_or(f64::NAN)]);
                }
            }
            self.r_matrices.insert(
                "wald".to_string(),
                StataMatrix {
                    rows: wald_rows.len(),
                    cols: 6,
                    data,
                    row_names: rnames,
                    row_eqs: vec![String::new(); wald_rows.len()],
                    col_names: if is_chi2 {
                        vec!["chi2".into(), "df".into(), "df_r".into(), "p".into(), "R2".into(), "dR2".into()]
                    } else {
                        vec!["F".into(), "df".into(), "df_r".into(), "p".into(), "R2".into(), "dR2".into()]
                    },
                    col_eqs: vec![String::new(); 6],
                },
            );
            if !quiet {
                println!();
                if is_chi2 {
                    println!("                      Block");
                    println!("   Block       chi2      df    Pr > chi2");
                    println!("{}", "-".repeat(42));
                    for &(b, chi2, dfb, _dfr, pr, _r2, _chg) in &wald_rows {
                        println!("{b:>8} {:>10.2} {dfb:>7} {:>12.4}", chi2, pr);
                    }
                    println!("{}", "-".repeat(42));
                } else {
                    println!("                      Block   Residual                         Change");
                    println!("   Block          F      df         df    Pr > F        R2      in R2");
                    println!("{}", "-".repeat(70));
                    for &(b, f, dfb, dfr, pr, r2, chg) in &wald_rows {
                        let chg_s = chg.map(|c| format!("{c:>10.4}")).unwrap_or_default();
                        println!(
                            "{b:>8} {:>10.2} {dfb:>7} {dfr:>10} {:>9.4} {:>9.4} {chg_s}",
                            f, pr, r2
                        );
                    }
                    println!("{}", "-".repeat(70));
                }
            }
        }
        Ok(())
    }

    // =========================================================================
    // 6. stepwise — [R] stepwise
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    fn print_regress_anova_header(fitted: &FittedRegression) {
        let f_str = format!("F({}, {})", fitted.df_m, fitted.df_r);
        let f_val = fitted
            .f_stat
            .map(|f| format!("{:>9.2}", f))
            .unwrap_or_else(|| "        .".to_string());
        let p_val = fitted
            .f_stat
            .map(|f| format!("{:>9.4}", crate::regression::f_sf(f, fitted.df_m as f64, fitted.df_r as f64)))
            .unwrap_or_else(|| "        .".to_string());
        println!(
            "      Source         SS           df       MS      Number of obs   = {:>9}",
            coef_table::fmt_int_commas(fitted.n_obs)
        );
        println!("             ----------------------------------   {f_str:<16}= {f_val}");
        println!(
            "       Model   {:>11} {:>8} {:>11}   Prob > F        = {p_val}",
            coef_table::fmt_g(fitted.mss, 11),
            fitted.df_m,
            coef_table::fmt_g(if fitted.df_m > 0 { fitted.mss / fitted.df_m as f64 } else { 0.0 }, 11),
        );
        println!(
            "    Residual   {:>11} {:>8} {:>11}   R-squared       = {:>9.4}",
            coef_table::fmt_g(fitted.rss, 11),
            fitted.df_r,
            coef_table::fmt_g(if fitted.df_r > 0 { fitted.rss / fitted.df_r as f64 } else { 0.0 }, 11),
            fitted.r2
        );
        println!(
            "             ----------------------------------   Adj R-squared   = {:>9.4}",
            fitted.r2_a
        );
        println!(
            "       Total   {:>11} {:>8} {:>11}   Root MSE        = {:>9}",
            coef_table::fmt_g(fitted.mss + fitted.rss, 11),
            fitted.df_m + fitted.df_r,
            coef_table::fmt_g(if fitted.df_m + fitted.df_r > 0 {
                (fitted.mss + fitted.rss) / (fitted.df_m + fitted.df_r) as f64
            } else {
                0.0
            }, 11),
            coef_table::fmt_g(fitted.rmse, 7)
        );
    }

    pub(super) fn exec_stepwise(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            if let Some(ref reg) = self.last_regression.clone() {
                if !quiet {
                    let cmd = self
                        .e_results
                        .get("cmd")
                        .and_then(|c| if let Cell::String(s) = c { Some(s.clone()) } else { None })
                        .unwrap_or_default()
                        .to_ascii_lowercase();
                    let cmdline = self
                        .e_results
                        .get("cmdline")
                        .and_then(|c| if let Cell::String(s) = c { Some(s.clone()) } else { None })
                        .unwrap_or_default();
                    let (_, cl_opts) = split_comma(&cmdline);
                    let cl_opt_toks = split_option_tokens(cl_opts);
                    let has_or = cl_opt_toks.iter().any(|t| t.eq_ignore_ascii_case("or"));
                    let has_coef = cl_opt_toks.iter().any(|t| t.eq_ignore_ascii_case("coef"));
                    if cmd == "regress" || cmd == "reg" {
                        Self::print_regress_anova_header(reg);
                        coef_table::print_stata_coef_table(
                            reg,
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            if reg.df_r > 0 { Some(reg.df_r as f64) } else { None },
                            None,
                            self.level,
                            &[],
                        );
                    } else if matches!(cmd.as_str(), "logistic" | "logit" | "probit") {
                        let label = if cmd == "probit" {
                            "Probit regression"
                        } else {
                            "Logistic regression"
                        };
                        let obs_s = coef_table::fmt_int_commas(reg.n_obs);
                        let chi2_val = reg.chi2.unwrap_or(0.0);
                        let chi2_p = chi2_sf(chi2_val, reg.df_m as f64);
                        let is_rob = !matches!(reg.vce, VceMode::Oim | VceMode::Ols);
                        println!("{label:<48}Number of obs = {obs_s}");
                        if is_rob {
                            println!("{:<48}Wald chi2({}) = {chi2_val:.2}", "", reg.df_m);
                            println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                            println!(
                                "{:<48}Pseudo R2     = {:.4}",
                                format!("Log pseudolikelihood = {}", coef_table::fmt_g(reg.ll.unwrap_or(0.0), 10)),
                                reg.r2_p.unwrap_or(0.0)
                            );
                        } else {
                            println!("{:<48}LR chi2({})   = {chi2_val:.2}", "", reg.df_m);
                            println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                            println!(
                                "{:<48}Pseudo R2     = {:.4}",
                                format!("Log likelihood = {}", coef_table::fmt_g(reg.ll.unwrap_or(0.0), 10)),
                                reg.r2_p.unwrap_or(0.0)
                            );
                        }
                        let is_or = (cmd == "logistic" && !has_coef) || (cmd == "logit" && has_or);
                        let eform = if is_or { Some("Odds ratio") } else { None };
                        coef_table::print_stata_coef_table_opts(
                            reg,
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            None,
                            eform,
                            is_or,
                            self.level,
                            &[],
                        );
                        if is_or && !reg.noconstant {
                            println!("Note: _cons estimates baseline odds.");
                        }
                    } else {
                        coef_table::print_stata_coef_table(
                            reg,
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            if reg.df_r > 0 { Some(reg.df_r as f64) } else { None },
                            None,
                            self.level,
                            &[],
                        );
                    }
                }
                return Ok(());
            }
            return Err(rc_err(301, "last estimates not found"));
        }
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("stepwise requires ': command'".to_string());
        };
        let sw_part = rest[..colon_pos].trim();
        let cmd_line = rest[colon_pos + 1..].trim();
        let (_, sw_opts) = split_comma(sw_part);
        let mut pr_opt: Option<f64> = None;
        let mut pe_opt: Option<f64> = None;
        let mut forward = false;
        let mut hierarchical = false;
        let mut lockterm1 = false;
        let mut use_lr = false;
        let mut noci = false;
        let mut nopvalues = false;
        let mut cformat_opt: Option<String> = None;
        let mut pformat_opt: Option<String> = None;

        for opt in split_option_tokens(sw_opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["pr"]) {
                pr_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid pr({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["pe"]) {
                pe_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid pe({inner})")))?,
                );
            } else if low == "forward" {
                forward = true;
            } else if low == "hierarchical" || low == "hier" {
                hierarchical = true;
            } else if low == "lockterm1" || low == "lock" {
                lockterm1 = true;
            } else if low == "lr" {
                use_lr = true;
            } else if low == "noci" {
                noci = true;
            } else if low == "nopvalues" || low == "nopv" {
                nopvalues = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["cformat"]) {
                cformat_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["pformat"]) {
                pformat_opt = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["level", "l", "sformat"]).is_some()
                || low == "nolstretch"
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("stepwise option is not implemented: {opt}")));
            }
        }
        if pr_opt.is_none() && pe_opt.is_none() {
            return Err(rc_err(198, "stepwise requires pr(#) and/or pe(#)"));
        }
        if forward && (pr_opt.is_none() || pe_opt.is_none()) {
            return Err(rc_err(198, "forward requires both pr(#) and pe(#)"));
        }

        let (cmd_main, cmd_opts) = split_comma(cmd_line);
        let (est_cmd, after_cmd) = split_word(cmd_main.trim());
        let (depvar, after_dep) = split_word(after_cmd.trim());
        let (raw_terms, tail) = parse_model_blocks(after_dep);
        if raw_terms.is_empty() {
            return Err("stepwise requires at least one candidate term".to_string());
        }
        let orig_ds = self.dataset.clone().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let raw_terms_for_notes = raw_terms.clone();
        // Expand unparenthesized factor variables `i.var` into individual level terms
        // (while keeping parenthesized `(i.var)` grouped as a single term).
        let mut terms: Vec<Vec<String>> = Vec::new();
        let all_rows_idx: Vec<usize> = (0..orig_ds.row_count()).collect();
        for blk in raw_terms {
            let was_parens = blk.len() == 1 && after_dep.contains(&format!("({})", blk[0]));
            if !was_parens && blk.len() == 1 && blk[0].to_ascii_lowercase().starts_with("i.") && !blk[0].contains('#') {
                if let Ok((tnames, _)) = expand_rhs_design(&orig_ds, &blk, &all_rows_idx) {
                    if tnames.len() > 1 {
                        for tn in tnames {
                            terms.push(vec![tn]);
                        }
                        continue;
                    }
                }
            }
            terms.push(blk);
        }
        let n_terms = terms.len();
        let term_labels: Vec<String> = terms.iter().map(|t| block_display_label(&orig_ds, t)).collect();
        let opts_suffix = if cmd_opts.trim().is_empty() {
            String::new()
        } else {
            format!(", {}", cmd_opts.trim())
        };
        let tail_suffix = if tail.is_empty() {
            String::new()
        } else {
            format!(" {tail}")
        };
        let all_rhs: Vec<String> = terms.iter().flat_map(|t| t.iter().cloned()).collect();
        let est_cmd_low = est_cmd.to_ascii_lowercase();
        let is_binary_mle = matches!(est_cmd_low.as_str(), "logit" | "logistic" | "probit");

        // Track terms omitted due to separation or collinearity/estimability.
        let mut omitted_terms = vec![false; n_terms];
        let mut estimability_notes: Vec<String> = Vec::new();
        let mut sep_omitted_obs: usize = 0;

        // Build constant estimation sample mask.
        let full_mask: Vec<bool>;
        let mut full_reg_opt: Option<FittedRegression> = None;

        if is_binary_mle {
            let (tail_no_w, weight_raw) = split_weight_clause(&tail)?;
            let (_, qualifiers) = split_qualifiers(&tail_no_w)?;
            let mut m = self.selected_mask(&orig_ds, &qualifiers)?;
            let dep_col = orig_ds.column_index(depvar)?;
            let w_col = match &weight_raw {
                Some((_, wvar)) => Some(orig_ds.column_index(wvar)?),
                None => None,
            };
            let mut rhs_cols: Vec<usize> = Vec::new();
            for tok in &all_rhs {
                for part in tok.split('#') {
                    let p_clean = part.trim();
                    if p_clean.is_empty() {
                        continue;
                    }
                    let vname = if let Some((_, rest_v)) = p_clean.split_once('.') {
                        rest_v
                    } else {
                        p_clean
                    };
                    if let Ok(ci) = orig_ds.column_index(vname) {
                        if !rhs_cols.contains(&ci) {
                            rhs_cols.push(ci);
                        }
                    }
                }
            }
            for (r, row) in orig_ds.rows.iter().enumerate() {
                if !m[r] {
                    continue;
                }
                if row[dep_col].as_number().is_none() {
                    m[r] = false;
                    continue;
                }
                if let Some(wc) = w_col {
                    match row[wc].as_number() {
                        Some(w) if w > 0.0 => {}
                        _ => {
                            m[r] = false;
                            continue;
                        }
                    }
                }
                if rhs_cols.iter().any(|&ci| row[ci].as_number().is_none()) {
                    m[r] = false;
                }
            }
            // Detect one-way causation / perfect prediction on single-variable binary terms
            // before fitting the full binary MLE model so separation doesn't crash with r(430).
            loop {
                let mut found_sep = false;
                for ti in 0..n_terms {
                    if omitted_terms[ti] || terms[ti].len() != 1 {
                        continue;
                    }
                    let tok = &terms[ti][0];
                    if tok.contains('#') || tok.contains('.') {
                        continue;
                    }
                    let Ok(ci) = orig_ds.column_index(tok) else {
                        continue;
                    };
                    let mut vals: Vec<u64> = Vec::new();
                    let mut distinct: Vec<f64> = Vec::new();
                    for (r, &keep) in m.iter().enumerate() {
                        if !keep {
                            continue;
                        }
                        if let Some(v) = orig_ds.rows[r][ci].as_number() {
                            let norm = if v == 0.0 { 0.0 } else { v };
                            let bits = norm.to_bits();
                            if !vals.contains(&bits) {
                                vals.push(bits);
                                distinct.push(norm);
                                if distinct.len() > 2 {
                                    break;
                                }
                            }
                        }
                    }
                    if distinct.len() != 2 {
                        continue;
                    }
                    for &cand_v in &distinct {
                        let mut cnt_eq = 0usize;
                        let mut pos_eq = 0usize;
                        let mut cnt_ne = 0usize;
                        let mut pos_ne = 0usize;
                        for (r, &keep) in m.iter().enumerate() {
                            if !keep {
                                continue;
                            }
                            let xv = orig_ds.rows[r][ci].as_number().unwrap();
                            let yv = orig_ds.rows[r][dep_col].as_number().unwrap();
                            let is_pos = yv != 0.0;
                            if (xv - cand_v).abs() == 0.0 {
                                cnt_eq += 1;
                                if is_pos {
                                    pos_eq += 1;
                                }
                            } else {
                                cnt_ne += 1;
                                if is_pos {
                                    pos_ne += 1;
                                }
                            }
                        }
                        if cnt_eq > 0
                            && (pos_eq == 0 || pos_eq == cnt_eq)
                            && cnt_ne > 0
                            && pos_ne > 0
                            && pos_ne < cnt_ne
                        {
                            let canon = orig_ds.variables[ci].name.clone();
                            estimability_notes.push(format!(
                                "note: {canon} omitted because of estimability."
                            ));
                            omitted_terms[ti] = true;
                            sep_omitted_obs += cnt_eq;
                            for (r, keep) in m.iter_mut().enumerate() {
                                if *keep {
                                    let xv = orig_ds.rows[r][ci].as_number().unwrap();
                                    if (xv - cand_v).abs() == 0.0 {
                                        *keep = false;
                                    }
                                }
                            }
                            found_sep = true;
                            break;
                        }
                    }
                }
                if !found_sep {
                    break;
                }
            }
            full_mask = m;
        } else {
            let full_cmd = format!("{est_cmd} {depvar} {}{tail_suffix}{opts_suffix}", all_rhs.join(" "));
            self.exec_command(&full_cmd, true)?;
            full_mask = self
                .last_regression
                .as_ref()
                .map(|r| r.sample_mask.clone())
                .unwrap_or_else(|| vec![true; orig_ds.row_count()]);
            full_reg_opt = self.last_regression.clone();
        }

        let mut sub_ds = orig_ds.clone();
        sub_ds.rows = orig_ds
            .rows
            .iter()
            .enumerate()
            .filter_map(|(i, row)| if i < full_mask.len() && full_mask[i] { Some(row.clone()) } else { None })
            .collect();
        let sub_est_rows: Vec<usize> = (0..sub_ds.row_count()).collect();
        self.dataset = Some(sub_ds.clone());

        // For binary MLE, now fit the non-separated full model on sub_ds to detect any
        // remaining collinearity/estimability omissions.
        if is_binary_mle {
            let active_rhs: Vec<String> = terms
                .iter()
                .enumerate()
                .filter(|(ti, _)| !omitted_terms[*ti])
                .flat_map(|(_, t)| t.iter().cloned())
                .collect();
            let fit_cmd = if active_rhs.is_empty() {
                format!("{est_cmd} {depvar}{opts_suffix}")
            } else {
                format!("{est_cmd} {depvar} {}{opts_suffix}", active_rhs.join(" "))
            };
            self.exec_command(&fit_cmd, true)?;
            full_reg_opt = self.last_regression.clone();
        }

        // Collect factor base-level estimability notes (e.g., `0b.foreign`, `1b.a`).
        let mut noted_vars: Vec<String> = Vec::new();
        for blk in &raw_terms_for_notes {
            for tok in blk {
                let low = tok.to_ascii_lowercase();
                if tok.contains('#') || low.starts_with("ibn.") {
                    continue;
                }
                let is_i = low.starts_with("i.");
                let is_ib = low.starts_with("ib") && low.contains('.');
                if !is_i && !is_ib {
                    continue;
                }
                let Some((prefix, var_part)) = tok.split_once('.') else {
                    continue;
                };
                let Ok(ci) = sub_ds.column_index(var_part) else {
                    continue;
                };
                let canon = sub_ds.variables[ci].name.clone();
                let base_val_opt = if is_ib {
                    prefix[2..].parse::<f64>().ok()
                } else {
                    sub_est_rows
                        .iter()
                        .filter_map(|&r| sub_ds.rows[r][ci].as_number())
                        .fold(None::<f64>, |acc, v| Some(acc.map_or(v, |a| a.min(v))))
                };
                if let Some(bv) = base_val_opt {
                    let b_str = if bv.fract() == 0.0 {
                        format!("{:.0}", bv)
                    } else {
                        format!("{bv}")
                    };
                    let lbl = format!("{b_str}b.{canon}");
                    let note = format!("note: {lbl} omitted because of estimability.");
                    if !estimability_notes.contains(&note) {
                        estimability_notes.push(note);
                        noted_vars.push(lbl);
                    }
                }
            }
        }

        // Collect collinearity / estimability notes from the full model fit, and mark
        // any single-variable omitted term as inactive so stepwise does not drop it as p = 1.0.
        if let Some(ref full_reg) = full_reg_opt {
            let pnames = full_reg.param_names();
            for (j, nm) in pnames.iter().enumerate() {
                if nm == "_cons" {
                    continue;
                }
                if full_reg.coefs[j] == 0.0 && full_reg.ses[j] == 0.0 {
                    let note = format!("note: {nm} omitted because of estimability.");
                    if !estimability_notes.contains(&note) {
                        estimability_notes.push(note);
                        noted_vars.push(nm.clone());
                    }
                    for (ti, tvec) in terms.iter().enumerate() {
                        if tvec.len() == 1 {
                            let t_canon = orig_ds
                                .column_index(&tvec[0])
                                .map(|ci| orig_ds.variables[ci].name.clone())
                                .unwrap_or_else(|_| tvec[0].clone());
                            if t_canon.eq_ignore_ascii_case(nm) || tvec[0].eq_ignore_ascii_case(nm) {
                                omitted_terms[ti] = true;
                            }
                        }
                    }
                }
            }
        }
        if sep_omitted_obs > 0 {
            estimability_notes.push(format!(
                "note: {sep_omitted_obs} obs omitted because of estimability."
            ));
        }
        let _ = noted_vars;

        let build_cmd = |active: &[bool]| -> String {
            let mut rhs: Vec<String> = Vec::new();
            for (i, &on) in active.iter().enumerate() {
                if on {
                    rhs.extend(terms[i].iter().cloned());
                }
            }
            if rhs.is_empty() {
                format!("{est_cmd} {depvar}{opts_suffix}")
            } else {
                format!("{est_cmd} {depvar} {}{opts_suffix}", rhs.join(" "))
            }
        };

        // Helper: compute p-value for term `ti` given it IS currently in `active` and `reg` is fitted on `active`
        let term_pval_in_model = |interp: &mut Interpreter, active: &[bool], ti: usize, reg: &FittedRegression| -> Result<f64, String> {
            if use_lr {
                let ll_full = reg.ll.unwrap_or(f64::NAN);
                let mut red = active.to_vec();
                red[ti] = false;
                let r_cmd = build_cmd(&red);
                interp.exec_command(&r_cmd, true)?;
                let red_reg = interp.last_regression.as_ref().unwrap();
                let ll_red = red_reg.ll.unwrap_or(f64::NAN);
                let df = reg.df_m.saturating_sub(red_reg.df_m).max(1);
                let lr = (2.0 * (ll_full - ll_red)).max(0.0);
                return Ok(chi2_sf(lr, df as f64));
            }
            // Wald test: identify params unique to term `ti` by expanding `active` without `ti`
            let mut without_rhs = Vec::new();
            for (i, &on) in active.iter().enumerate() {
                if on && i != ti {
                    without_rhs.extend(terms[i].iter().cloned());
                }
            }
            let keep_names: Vec<String> = if without_rhs.is_empty() {
                Vec::new()
            } else {
                expand_rhs_design(&sub_ds, &without_rhs, &sub_est_rows)
                    .map(|(ns, _)| ns)
                    .unwrap_or_default()
            };
            let pnames = reg.param_names();
            let drop_indices: Vec<usize> = pnames
                .iter()
                .enumerate()
                .filter_map(|(j, nm)| {
                    if nm == "_cons" || keep_names.contains(nm) {
                        return None;
                    }
                    if reg.coefs[j] == 0.0 && reg.ses[j] == 0.0 {
                        return None;
                    }
                    Some(j)
                })
                .collect();
            if drop_indices.is_empty() {
                return Ok(1.0);
            }
            let p = pnames.len();
            let q = drop_indices.len();
            let mut rm = vec![vec![0.0; p]; q];
            for (ri, &ci) in drop_indices.iter().enumerate() {
                rm[ri][ci] = 1.0;
            }
            let chi2 = wald_stat(&reg.coefs, &reg.vcov, &rm, &vec![0.0; q])?;
            if reg.df_r > 0 {
                Ok(f_sf(chi2 / (q as f64), q as f64, reg.df_r as f64))
            } else {
                Ok(chi2_sf(chi2, q as f64))
            }
        };

        let start_forward = pr_opt.is_none() || (pe_opt.is_some() && forward);
        let mut active: Vec<bool> = (0..n_terms)
            .map(|i| !start_forward && !omitted_terms[i])
            .collect();
        if lockterm1 && !omitted_terms[0] {
            active[0] = true;
        }

        if !quiet {
            for note in &estimability_notes {
                println!("{note}");
            }
            let test_lbl = if use_lr { "LR test" } else { "Wald test" };
            let start_lbl = if start_forward {
                "begin with empty model:"
            } else {
                "begin with full model:"
            };
            println!("{test_lbl}, {start_lbl}");
        }

        let try_remove_one = |interp: &mut Interpreter, active: &mut Vec<bool>, pr: f64| -> Result<bool, String> {
            let candidates: Vec<usize> = if hierarchical {
                (0..n_terms)
                    .rev()
                    .find(|&i| active[i] && !(lockterm1 && i == 0))
                    .into_iter()
                    .collect()
            } else {
                (0..n_terms)
                    .filter(|&i| active[i] && !(lockterm1 && i == 0))
                    .collect()
            };
            if candidates.is_empty() {
                return Ok(false);
            }
            let cur_cmd = build_cmd(active);
            interp.exec_command(&cur_cmd, true)?;
            let reg = interp.last_regression.clone().unwrap();
            let mut worst: Option<(usize, f64)> = None;
            for ti in candidates {
                let pv = term_pval_in_model(interp, active, ti, &reg)?;
                if worst.is_none_or(|(_, wp)| pv > wp) {
                    worst = Some((ti, pv));
                }
            }
            if let Some((ti, pv)) = worst {
                if pv >= pr {
                    active[ti] = false;
                    if !quiet {
                        println!("p = {pv:.4} >= {pr:.4}, removing {}", term_labels[ti]);
                    }
                    return Ok(true);
                }
            }
            Ok(false)
        };

        let try_add_one = |interp: &mut Interpreter, active: &mut Vec<bool>, pe: f64| -> Result<bool, String> {
            let candidates: Vec<usize> = if hierarchical {
                (0..n_terms)
                    .find(|&i| !active[i] && !omitted_terms[i])
                    .into_iter()
                    .collect()
            } else {
                (0..n_terms)
                    .filter(|&i| !active[i] && !omitted_terms[i])
                    .collect()
            };
            if candidates.is_empty() {
                return Ok(false);
            }
            let mut best: Option<(usize, f64)> = None;
            for ti in candidates {
                let mut cand = active.clone();
                cand[ti] = true;
                let c_cmd = build_cmd(&cand);
                interp.exec_command(&c_cmd, true)?;
                let reg = interp.last_regression.clone().unwrap();
                let pv = term_pval_in_model(interp, &cand, ti, &reg)?;
                if best.is_none_or(|(_, bp)| pv < bp) {
                    best = Some((ti, pv));
                }
            }
            if let Some((ti, pv)) = best {
                if pv < pe {
                    active[ti] = true;
                    if !quiet {
                        println!("p = {pv:.4} < {pe:.4}, adding {}", term_labels[ti]);
                    }
                    return Ok(true);
                }
            }
            Ok(false)
        };

        match (pr_opt, pe_opt, forward) {
            (Some(pr), None, _) => {
                while try_remove_one(self, &mut active, pr)? {}
            }
            (None, Some(pe), _) => {
                while try_add_one(self, &mut active, pe)? {}
            }
            (Some(pr), Some(pe), false) => {
                let r1 = try_remove_one(self, &mut active, pr)?;
                if r1 {
                    let _ = try_remove_one(self, &mut active, pr)?;
                }
                loop {
                    let a = try_add_one(self, &mut active, pe)?;
                    let r = try_remove_one(self, &mut active, pr)?;
                    if !a && !r {
                        break;
                    }
                }
            }
            (Some(pr), Some(pe), true) => {
                let a1 = try_add_one(self, &mut active, pe)?;
                if a1 {
                    let _ = try_add_one(self, &mut active, pe)?;
                }
                loop {
                    let r = try_remove_one(self, &mut active, pr)?;
                    let a = try_add_one(self, &mut active, pe)?;
                    if !a && !r {
                        break;
                    }
                }
            }
            (None, None, _) => unreachable!(),
        }

        // Fit final selected model on the CONSTANT estimation sample (`sub_ds`),
        // then restore `orig_ds` and remap `sample_mask` / `e(sample)` back to original rows.
        let mut final_rhs: Vec<String> = Vec::new();
        for (i, &on) in active.iter().enumerate() {
            if on {
                final_rhs.extend(terms[i].iter().cloned());
            }
        }
        let final_opts_sfx = if cmd_opts.trim().is_empty() {
            String::new()
        } else {
            format!(", {}", cmd_opts.trim())
        };
        let final_cmd = if final_rhs.is_empty() {
            format!("{est_cmd} {depvar}{final_opts_sfx}")
        } else {
            format!("{est_cmd} {depvar} {}{final_opts_sfx}", final_rhs.join(" "))
        };
        let custom_table = noci || nopvalues || cformat_opt.is_some() || pformat_opt.is_some();
        self.exec_command(&final_cmd, quiet || custom_table)?;
        // Restore original dataset and remap e(sample) back to original row indices.
        self.dataset = Some(orig_ds.clone());
        let orig_indices: Vec<usize> = full_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        if let Some(ref mut fit) = self.last_regression {
            let mut remapped = vec![false; orig_ds.row_count()];
            for (sub_i, &orig_i) in orig_indices.iter().enumerate() {
                if fit.sample_mask.get(sub_i).copied().unwrap_or(false) {
                    remapped[orig_i] = true;
                }
            }
            fit.sample_mask = remapped.clone();
            self.e_sample = Some(remapped);
        }
        if !quiet && custom_table {
            if let Some(ref reg) = self.last_regression.clone() {
                let cmd_opt_toks = split_option_tokens(cmd_opts);
                let is_or = (est_cmd_low == "logistic"
                    && !cmd_opt_toks.iter().any(|t| t.eq_ignore_ascii_case("coef")))
                    || (est_cmd_low == "logit"
                        && cmd_opt_toks.iter().any(|t| t.eq_ignore_ascii_case("or")));
                if est_cmd_low == "regress" || est_cmd_low == "reg" {
                    Self::print_regress_anova_header(reg);
                } else if is_binary_mle {
                    let label = if est_cmd_low == "probit" {
                        "Probit regression"
                    } else {
                        "Logistic regression"
                    };
                    let chi2_val = reg.chi2.unwrap_or(0.0);
                    let chi2_p = chi2_sf(chi2_val, reg.df_m as f64);
                    println!("{label:<48}Number of obs = {}", coef_table::fmt_int_commas(reg.n_obs));
                    println!("{:<48}LR chi2({})   = {chi2_val:.2}", "", reg.df_m);
                    println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                    println!(
                        "{:<48}Pseudo R2     = {:.4}",
                        format!("Log likelihood = {}", coef_table::fmt_g(reg.ll.unwrap_or(0.0), 10)),
                        reg.r2_p.unwrap_or(0.0)
                    );
                }
                let pnames = reg.param_names();
                println!("{}", "-".repeat(78));
                let coef_lbl = if is_or { "Odds ratio" } else { "Coefficient" };
                let mut hdr = format!(
                    "{:>12} {:>12} {:>10} {:>8}",
                    reg.depvar_name,
                    coef_lbl,
                    "Std. err.",
                    if reg.df_r > 0 { "t" } else { "z" }
                );
                if !nopvalues {
                    hdr.push_str(&format!(" {:>8}", if reg.df_r > 0 { "P>|t|" } else { "P>|z|" }));
                }
                if !noci {
                    hdr.push_str(&format!("     [{}% conf. interval]", coef_table::fmt_level(self.level)));
                }
                println!("{hdr}");
                println!("{}", "-".repeat(78));
                let zcrit = if reg.df_r > 0 {
                    crate::regression::t_inv_cdf(0.5 + self.level / 200.0, reg.df_r as f64)
                } else {
                    crate::regression::normal_inv_cdf(0.5 + self.level / 200.0)
                };
                for (j, pname) in pnames.iter().enumerate().take(reg.coefs.len()) {
                    let b = reg.coefs[j];
                    let se = reg.ses[j];
                    let stat = if se > 0.0 { b / se } else { 0.0 };
                    let pv = if reg.df_r > 0 {
                        crate::regression::t_two_sided_p(stat.abs(), reg.df_r as f64)
                    } else {
                        2.0 * (1.0 - crate::regression::normal_cdf(stat.abs()))
                    };
                    let (cb, cse, clo, chi) = if is_or {
                        let eb = b.exp();
                        (eb, eb * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
                    } else {
                        (b, se, b - zcrit * se, b + zcrit * se)
                    };
                    let mut line = format!(
                        "{:>12} {:>12} {:>10} {:>8.2}",
                        pname,
                        format_with_stata_fmt(cb, cformat_opt.as_deref(), false),
                        format_with_stata_fmt(cse, cformat_opt.as_deref(), false),
                        stat
                    );
                    if !nopvalues {
                        line.push_str(&format!(
                            " {:>8}",
                            format_with_stata_fmt(pv, pformat_opt.as_deref(), true)
                        ));
                    }
                    if !noci {
                        line.push_str(&format!(
                            "   {:>10} {:>10}",
                            format_with_stata_fmt(clo, cformat_opt.as_deref(), false),
                            format_with_stata_fmt(chi, cformat_opt.as_deref(), false)
                        ));
                    }
                    println!("{line}");
                }
                println!("{}", "-".repeat(78));
                if is_or && !reg.noconstant {
                    println!("Note: _cons estimates baseline odds.");
                }
            }
        }
        self.e_results.insert("stepwise".to_string(), Cell::String("stepwise".to_string()));
        Ok(())
    }

    // =========================================================================
    // 7. suest — [R] suest
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_suest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut cluster_var: Option<String> = None;
        let mut level = self.level;
        let mut eform_label: Option<String> = None;
        let mut show_dir = false;
        let mut svy_opt = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "svy" {
                svy_opt = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vkind, vrest) = split_word(inner.trim());
                let vk = vkind.to_ascii_lowercase();
                if vk.starts_with("cl") {
                    cluster_var = Some(vrest.trim().to_string());
                } else if vk.starts_with("rob") {
                    cluster_var = None;
                } else {
                    return Err(rc_err(198, format!("suest vce({inner}) is not supported")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["eform"]) {
                eform_label = Some(strip_quotes(inner.trim()).to_string());
            } else if low == "dir" {
                show_dir = true;
            } else if low == "noomitted"
                || low == "omitted"
                || low == "vsquish"
                || low == "noemptycells"
                || low == "baselevels"
                || low == "allbaselevels"
                || low == "nofvlabel"
                || low == "noci"
                || low == "nopvalues"
                || low == "coeflegend"
                || low == "nolstretch"
                || parse_paren_option(&opt, &["fvwrap", "fvwrapon", "cformat", "pformat", "sformat"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("suest option is not implemented: {opt}")));
            }
        }
        let _ = show_dir;

        // Expand namelist (supports `.`, `*`, `all`, prefix wildcard `m*`)
        let raw_names = split_names(main);
        if raw_names.is_empty() {
            // Replay
            if let Some(ref reg) = self.last_regression.clone() {
                if !quiet {
                    let alpha = 1.0 - level / 100.0;
                    let crit = normal_inv_cdf(1.0 - alpha / 2.0);
                    let names_s = match self.e_results.get("names") {
                        Some(Cell::String(s)) if !s.trim().is_empty() => {
                            s.split_whitespace().collect::<Vec<_>>().join(", ")
                        }
                        _ => String::new(),
                    };
                    let title = if names_s.is_empty() {
                        "Simultaneous results".to_string()
                    } else {
                        format!("Simultaneous results for {names_s}")
                    };
                    println!("{title:<48}Number of obs = {:>9}", fmt_int_commas(reg.n_obs));
                    if let (Some(Cell::String(cvar)), Some(Cell::Number(g))) =
                        (self.e_results.get("clustvar"), self.e_results.get("N_clust"))
                    {
                        println!(
                            "                               (Std. err. adjusted for {} clusters in {cvar})",
                            *g as usize
                        );
                    }
                    println!("{}", "-".repeat(78));
                    println!("{:>12}   {:>11} {:>10}", "", "", "Robust");
                    let first_hdr = eform_label.as_deref().unwrap_or("Coefficient");
                    println!(
                        "{:>12}   {first_hdr:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                        "", "std. err.", "z", "P>|z|", fmt_level(level)
                    );
                    println!("{}", "-".repeat(78));
                    let mut last_eq = String::new();
                    for j in 0..reg.coefs.len() {
                        let full_nm = reg.term_names.get(j).map(String::as_str).unwrap_or("");
                        let (eq, vn) = full_nm.split_once(':').unwrap_or(("", full_nm));
                        if !eq.is_empty() && eq != last_eq {
                            println!("{eq}");
                            last_eq = eq.to_string();
                        }
                        let b = reg.coefs[j];
                        let se = reg.ses[j];
                        if b == 0.0 && se == 0.0 {
                            println!("{vn:>12}            0  (omitted)");
                            continue;
                        }
                        let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                        let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                        let (mut lo, mut hi) = (b - crit * se, b + crit * se);
                        let (mut bd, mut sed) = (b, se);
                        if eform_label.is_some() && vn != "_cons" {
                            let eb = b.exp();
                            bd = eb;
                            sed = eb * se;
                            lo = lo.exp();
                            hi = hi.exp();
                        }
                        println!(
                            "{vn:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                            fmt_g(bd, 9),
                            fmt_g(sed, 9),
                            z,
                            p,
                            fmt_g(lo, 9),
                            fmt_g(hi, 9)
                        );
                    }
                    println!("{}", "-".repeat(78));
                }
                return Ok(());
            }
            return Err(rc_err(301, "last estimates not found"));
        }
        let mut model_names: Vec<String> = Vec::new();
        for tok in raw_names {
            if tok == "*" || tok.eq_ignore_ascii_case("all") {
                let mut keys: Vec<String> = self.stored_estimates.keys().cloned().collect();
                keys.sort();
                model_names.extend(keys);
            } else if let Some(prefix) = tok.strip_suffix('*') {
                let mut keys: Vec<String> = self
                    .stored_estimates
                    .keys()
                    .filter(|k| k.starts_with(prefix))
                    .cloned()
                    .collect();
                keys.sort();
                model_names.extend(keys);
            } else {
                model_names.push(tok);
            }
        }
        if model_names.is_empty() {
            return Err("suest: no stored estimation results found".to_string());
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_data = ds.row_count();
        let multi = model_names.len() > 1;

        let mut all_coefs: Vec<f64> = Vec::new();
        let mut all_eqs: Vec<String> = Vec::new();
        let mut all_vars: Vec<String> = Vec::new();
        let mut breads: Vec<Vec<Vec<f64>>> = Vec::new();
        let mut offsets: Vec<usize> = Vec::new();
        let mut stacked_scores: Vec<Vec<f64>> = Vec::new();
        let mut union_mask = vec![false; n_data];
        let mut base_headers: Vec<(usize, String)> = Vec::new();

        struct ModelScores {
            rows: Vec<usize>,
            scores: Vec<Vec<f64>>,
            offset: usize,
            dim: usize,
        }
        let mut per_model_scores: Vec<ModelScores> = Vec::new();
        let mut per_model_eqnames: Vec<String> = Vec::with_capacity(model_names.len());

        for mname in &model_names {
            let reg = if mname == "." {
                self.last_regression
                    .clone()
                    .ok_or_else(|| rc_err(301, "last estimates not found"))?
            } else {
                self.stored_estimates
                    .get(mname)
                    .cloned()
                    .ok_or_else(|| rc_err(111, format!("estimation result {mname} not found")))?
            };
            let svy_w_col = self
                .svy_design
                .as_ref()
                .and_then(|d| d.pweight.as_deref())
                .and_then(|wn| ds.column_index(wn).ok())
                .filter(|_| {
                    svy_opt
                        || self
                            .stored_eclass
                            .get(mname)
                            .and_then(|s| s.e_results.get("prefix"))
                            .is_some_and(|c| matches!(c, Cell::String(p) if p == "svy"))
                });
            let (rows, coefs, eq_labels, bread, scores) =
                compute_suest_model_scores(ds, &reg, svy_w_col)?;
            let offset = all_coefs.len();
            let dim = coefs.len();
            let mut m_eqs: Vec<String> = Vec::new();
            if reg.kind == ModelKind::Mlogit {
                if let Some(bc) = reg.base_outcome {
                    let bs = format!("{}", bc.round() as i64);
                    let bl = lookup_value_label(Some(ds), &reg.depvar_name, &bs).unwrap_or(bs);
                    m_eqs.push(bl.clone());
                    let hdr = if multi { format!("{mname}_{bl}") } else { bl };
                    base_headers.push((offset, hdr));
                }
            }
            for &r in &rows {
                if r < n_data {
                    union_mask[r] = true;
                }
            }
            all_coefs.extend(coefs);
            for (eq, vn) in eq_labels {
                if !m_eqs.contains(&eq) {
                    m_eqs.push(eq.clone());
                }
                let full_eq = if multi {
                    if eq == "/" {
                        format!("/{mname}")
                    } else if let Some(rest) = eq.strip_prefix('/') {
                        format!("/{mname}_{rest}")
                    } else {
                        format!("{mname}_{eq}")
                    }
                } else {
                    eq
                };
                all_eqs.push(full_eq);
                all_vars.push(vn);
            }
            per_model_eqnames.push(m_eqs.join(" "));
            offsets.push(offset);
            breads.push(bread);
            per_model_scores.push(ModelScores { rows, scores, offset, dim });
        }

        let p_total = all_coefs.len();
        let union_rows: Vec<usize> = union_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| if b { Some(i) } else { None })
            .collect();
        let n_union = union_rows.len();
        let mut row_to_u = vec![usize::MAX; n_data];
        for (ui, &r) in union_rows.iter().enumerate() {
            row_to_u[r] = ui;
        }
        stacked_scores.resize_with(n_union, || vec![0.0; p_total]);
        for ms in &per_model_scores {
            for (si, &r) in ms.rows.iter().enumerate() {
                let ui = row_to_u[r];
                if ui == usize::MAX {
                    continue;
                }
                for j in 0..ms.dim {
                    stacked_scores[ui][ms.offset + j] += ms.scores[si][j];
                }
            }
        }

        let auto_svy = model_names.iter().any(|mn| {
            self.stored_eclass
                .get(mn)
                .and_then(|s| s.e_results.get("prefix"))
                .map(|c| matches!(c, Cell::String(p) if p == "svy"))
                .unwrap_or(false)
        });
        let use_svy = (svy_opt || auto_svy) && self.svy_design.is_some();
        let svy_df_r: Option<f64>;
        let (mut vcov, n_clust_opt) = if use_svy {
            let design = self.svy_design.as_ref().unwrap();
            // Build bread-multiplied weighted stacked scores u_i = w_i * B * s_i
            let mut u_scores: Vec<Option<Vec<f64>>> =
                (0..p_total).map(|_| Some(vec![0.0_f64; n_union])).collect();
            let pw_col = design
                .pweight
                .as_deref()
                .and_then(|wn| ds.column_index(wn).ok());
            for (ui, &r) in union_rows.iter().enumerate() {
                let wi = pw_col
                    .and_then(|c| ds.rows[r][c].as_number())
                    .unwrap_or(1.0);
                for (mi, bread) in breads.iter().enumerate() {
                    let off = offsets[mi];
                    let dim = bread.len();
                    for a in 0..dim {
                        let mut s = 0.0_f64;
                        for c in 0..dim {
                            s += bread[a][c] * stacked_scores[ui][off + c];
                        }
                        if let Some(ref mut vec) = u_scores[off + a] {
                            vec[ui] = wi * s;
                        }
                    }
                }
            }
            let stage_cols = crate::svy::variance::StageColumns::extract(
                ds,
                design,
                &union_rows,
                false,
            )?;
            let cov_res = crate::svy::variance::compute_multistage_cov(
                &u_scores,
                &stage_cols,
                None,
                &design.effective_singleunit(),
            );
            let mut v = vec![vec![0.0_f64; p_total]; p_total];
            for a in 0..p_total {
                for b in 0..p_total {
                    v[a][b] = cov_res.cov[a * p_total + b];
                }
            }
            svy_df_r = Some(design.dof.unwrap_or(cov_res.df_r as f64));
            (v, None)
        } else {
            svy_df_r = None;
            let (meat, scale, nc) = if let Some(ref cvar) = cluster_var {
                let ccol = ds.column_index(cvar)?;
                let mut c_map: HashMap<String, Vec<f64>> = HashMap::new();
                for (ui, &r) in union_rows.iter().enumerate() {
                    let key = crate::regression::cell_key_string(&ds.rows[r][ccol]);
                    let entry = c_map.entry(key).or_insert_with(|| vec![0.0; p_total]);
                    for j in 0..p_total {
                        entry[j] += stacked_scores[ui][j];
                    }
                }
                let g = c_map.len();
                if g < 2 {
                    return Err("suest vce(cluster) requires at least 2 clusters".to_string());
                }
                let mut m = vec![vec![0.0; p_total]; p_total];
                for u in c_map.values() {
                    for a in 0..p_total {
                        if u[a] == 0.0 {
                            continue;
                        }
                        for b in a..p_total {
                            m[a][b] += u[a] * u[b];
                        }
                    }
                }
                for a in 0..p_total {
                    for b in 0..a {
                        m[a][b] = m[b][a];
                    }
                }
                (m, (g as f64) / ((g - 1) as f64), Some(g))
            } else {
                let mut m = vec![vec![0.0; p_total]; p_total];
                for s in &stacked_scores {
                    for a in 0..p_total {
                        if s[a] == 0.0 {
                            continue;
                        }
                        for b in a..p_total {
                            m[a][b] += s[a] * s[b];
                        }
                    }
                }
                for a in 0..p_total {
                    for b in 0..a {
                        m[a][b] = m[b][a];
                    }
                }
                (m, (n_union as f64) / ((n_union.saturating_sub(1)).max(1) as f64), None)
            };
            // Block-diagonal bread B * meat * B' * scale
            let mut bm = vec![vec![0.0; p_total]; p_total];
            for (mi, bread) in breads.iter().enumerate() {
                let off = offsets[mi];
                let dim = bread.len();
                for a in 0..dim {
                    for j in 0..p_total {
                        let mut sum = 0.0;
                        for c in 0..dim {
                            sum += bread[a][c] * meat[off + c][j];
                        }
                        bm[off + a][j] = sum;
                    }
                }
            }
            let mut v = vec![vec![0.0; p_total]; p_total];
            for (mj, bread) in breads.iter().enumerate() {
                let off = offsets[mj];
                let dim = bread.len();
                for i in 0..p_total {
                    for b in 0..dim {
                        let mut sum = 0.0;
                        for c in 0..dim {
                            sum += bm[i][off + c] * bread[b][c];
                        }
                        v[i][off + b] = scale * sum;
                    }
                }
            }
            (v, nc)
        };
        for i in 0..p_total {
            for j in 0..i {
                let avg = 0.5 * (vcov[i][j] + vcov[j][i]);
                vcov[i][j] = avg;
                vcov[j][i] = avg;
            }
        }
        let ses: Vec<f64> = (0..p_total).map(|i| vcov[i][i].max(0.0).sqrt()).collect();
        let full_names: Vec<String> = all_eqs
            .iter()
            .zip(all_vars.iter())
            .map(|(e, v)| format!("{e}:{v}"))
            .collect();

        // Post e() results
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String("suest".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(format!("suest {rest}")));
        self.e_results.insert("N".to_string(), Cell::Number(n_union as f64));
        self.e_results.insert("names".to_string(), Cell::String(model_names.join(" ")));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        if use_svy {
            self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
            self.e_results.insert("vce".to_string(), Cell::String("linearized".to_string()));
            self.e_results.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
            if let Some(df) = svy_df_r {
                self.e_results.insert("df_r".to_string(), Cell::Number(df));
            }
        } else if let Some(ref cvar) = cluster_var {
            self.e_results.insert("vce".to_string(), Cell::String("cluster".to_string()));
            self.e_results.insert("clustvar".to_string(), Cell::String(cvar.clone()));
            if let Some(g) = n_clust_opt {
                self.e_results.insert("N_clust".to_string(), Cell::Number(g as f64));
            }
        } else {
            self.e_results.insert("vce".to_string(), Cell::String("robust".to_string()));
        }
        let mut uniq_eqs: Vec<String> = Vec::new();
        for e in &all_eqs {
            if !uniq_eqs.contains(e) {
                uniq_eqs.push(e.clone());
            }
        }
        self.e_results.insert("eqnames".to_string(), Cell::String(uniq_eqs.join(" ")));
        for (mi, eq_s) in per_model_eqnames.iter().enumerate() {
            self.e_results.insert(format!("eqnames{}", mi + 1), Cell::String(eq_s.clone()));
        }
        let rank = (0..p_total).filter(|&i| vcov[i][i] > 0.0).count();
        self.e_results.insert("rank".to_string(), Cell::Number(rank as f64));

        self.e_matrices.insert(
            "b".to_string(),
            StataMatrix {
                rows: 1,
                cols: p_total,
                data: all_coefs.clone(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec![String::new()],
                col_names: all_vars.clone(),
                col_eqs: all_eqs.clone(),
            },
        );
        self.e_matrices.insert(
            "V".to_string(),
            StataMatrix {
                rows: p_total,
                cols: p_total,
                data: vcov.iter().flat_map(|r| r.iter().copied()).collect(),
                row_names: all_vars.clone(),
                row_eqs: all_eqs.clone(),
                col_names: all_vars.clone(),
                col_eqs: all_eqs.clone(),
            },
        );
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for j in 0..p_total {
            b_map.insert(full_names[j].clone(), all_coefs[j]);
            se_map.insert(full_names[j].clone(), ses[j]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(union_mask.clone());

        let synth = FittedRegression {
            kind: ModelKind::Mlogit,
            depvar_col: 0,
            depvar_name: String::new(),
            term_names: full_names.clone(),
            terms: Vec::new(),
            coefs: all_coefs.clone(),
            ses: ses.clone(),
            vcov: vcov.clone(),
            noconstant: true,
            sample_mask: union_mask,
            n_obs: n_union,
            df_m: p_total,
            df_r: svy_df_r.map(|d| d.round() as usize).unwrap_or(0),
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank,
            vce: match cluster_var.clone() {
                Some(c) => VceMode::Cluster(c),
                None => VceMode::Robust,
            },
            n_clust: n_clust_opt,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.r_matrices.insert("table".to_string(), build_r_table(&synth));
        self.last_regression = Some(synth);

        if !quiet {
            let alpha = 1.0 - level / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            let title = format!("Simultaneous results for {}", model_names.join(", "));
            println!("{title:<48}Number of obs = {:>9}", fmt_int_commas(n_union));
            if let (Some(ref cvar), Some(g)) = (&cluster_var, n_clust_opt) {
                println!(
                    "                               (Std. err. adjusted for {g} clusters in {cvar})"
                );
            }
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10}", "", "", "Robust");
            let first_hdr = eform_label.as_deref().unwrap_or("Coefficient");
            println!(
                "{:>12}   {first_hdr:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "", "std. err.", "z", "P>|z|", fmt_level(level)
            );
            println!("{}", "-".repeat(78));
            let mut last_eq = String::new();
            for j in 0..p_total {
                if let Some((_, bh)) = base_headers.iter().find(|(off, _)| *off == j) {
                    println!("{bh}");
                }
                if all_eqs[j] != last_eq {
                    println!("{}", all_eqs[j]);
                    last_eq = all_eqs[j].clone();
                }
                let b = all_coefs[j];
                let se = ses[j];
                if b == 0.0 && se == 0.0 {
                    println!("{:>12}            0  (omitted)", all_vars[j]);
                    continue;
                }
                let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                let (mut lo, mut hi) = (b - crit * se, b + crit * se);
                let (mut bd, mut sed) = (b, se);
                if eform_label.is_some() && all_vars[j] != "_cons" {
                    let eb = b.exp();
                    bd = eb;
                    sed = eb * se;
                    lo = lo.exp();
                    hi = hi.exp();
                }
                println!(
                    "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    all_vars[j],
                    fmt_g(bd, 9),
                    fmt_g(sed, 9),
                    z,
                    p,
                    fmt_g(lo, 9),
                    fmt_g(hi, 9)
                );
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    // =========================================================================
    // 8. predictnl — [R] predictnl
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_predictnl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let Some(eq_pos) = find_top_level_char(main, '=') else {
            return Err("predictnl requires 'newvar = exp'".to_string());
        };
        let lhs = main[..eq_pos].trim();
        let rhs_raw = main[eq_pos + 1..].trim();
        let (rhs_expr, qualifiers) = split_qualifiers(rhs_raw)?;

        // Parse optional storage type
        let lhs_toks: Vec<&str> = lhs.split_whitespace().collect();
        let (storage_type, newvar) = if lhs_toks.len() >= 2 {
            let t = match lhs_toks[0].to_ascii_lowercase().as_str() {
                "double" => VariableType::Double,
                "float" => VariableType::Float,
                "long" => VariableType::Long,
                "int" => VariableType::Int,
                "byte" => VariableType::Byte,
                _ => VariableType::Float,
            };
            (t, lhs_toks[1].to_string())
        } else if let Some(&vn) = lhs_toks.first() {
            (VariableType::Float, vn.to_string())
        } else {
            return Err("predictnl requires a new variable name".to_string());
        };

        let mut se_var: Option<String> = None;
        let mut var_var: Option<String> = None;
        let mut wald_var: Option<String> = None;
        let mut p_var: Option<String> = None;
        let mut ci_vars: Option<(String, String)> = None;
        let mut g_stub: Option<String> = None;
        let mut level = self.level;
        let mut df_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["se"]) {
                se_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["variance", "var"]) {
                var_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["wald"]) {
                wald_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["p"]) {
                p_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ci"]) {
                let parts = split_names(&inner);
                if parts.len() != 2 {
                    return Err("predictnl ci() requires two variable names".to_string());
                }
                ci_vars = Some((parts[0].clone(), parts[1].clone()));
            } else if let Some(inner) = parse_paren_option(&opt, &["g"]) {
                g_stub = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid df({inner})")))?,
                );
            } else if opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["iterate", "iter"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("predictnl option is not implemented: {opt}")));
            }
        }

        let reg = self.active_regression_or_eclass()?;
        let param_names = reg.param_names();
        let p = param_names.len();

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n = ds.row_count();
        let mask = self.selected_mask(ds, &qualifiers)?;

        // Expand predict(...) first (which may emit xb(...)), then expand xb(...)
        let exp1 = replace_fn_calls(rhs_expr.trim(), &["predict"], &|arg| {
            Ok(build_predict_expr(&reg, Some(ds), arg))
        })?;
        let expanded = replace_fn_calls(&exp1, &["xb"], &|arg| {
            Ok(build_xb_expr(&reg, Some(ds), arg))
        })?;

        // Determine which parameters appear in `expanded` so we only differentiate wrt active params
        let active_params: Vec<usize> = (0..p)
            .filter(|&j| expanded.contains(&format!("_b[{}]", param_names[j])))
            .collect();
        let need_deriv = se_var.is_some()
            || var_var.is_some()
            || wald_var.is_some()
            || p_var.is_some()
            || ci_vars.is_some()
            || g_stub.is_some();

        let alpha = 1.0 - level / 100.0;
        let crit = match df_opt {
            Some(d) => t_inv_two_sided(alpha, d),
            None => normal_inv_cdf(1.0 - alpha / 2.0),
        };

        let mut pred_cells = vec![Cell::Missing; n];
        let mut se_cells = vec![Cell::Missing; n];
        let mut var_cells = vec![Cell::Missing; n];
        let mut wald_cells = vec![Cell::Missing; n];
        let mut p_cells = vec![Cell::Missing; n];
        let mut lo_cells = vec![Cell::Missing; n];
        let mut hi_cells = vec![Cell::Missing; n];
        let mut g_cells: Vec<Vec<Cell>> = if g_stub.is_some() {
            vec![vec![Cell::Missing; n]; p]
        } else {
            Vec::new()
        };

        let mut b_map: HashMap<String, f64> = param_names
            .iter()
            .zip(reg.coefs.iter())
            .map(|(nm, &v)| (nm.clone(), v))
            .collect();

        for i in 0..n {
            if !mask[i] {
                continue;
            }
            let val = {
                let mut env = self.scalar_env();
                env.dataset = Some(ds);
                env.row = Some(i);
                env.b_coefs = Some(&b_map);
                evaluate(&expanded, &env)?.as_number()
            };
            let Some(y_i) = val.filter(|v| v.is_finite()) else {
                continue;
            };
            pred_cells[i] = Cell::Number(y_i);

            if need_deriv {
                let mut grad = vec![0.0; p];
                for &j in &active_params {
                    let b0 = reg.coefs[j];
                    let h = 1e-6 * b0.abs().max(1.0);
                    let pnm = &param_names[j];
                    b_map.insert(pnm.clone(), b0 + h);
                    let fp = {
                        let mut env = self.scalar_env();
                        env.dataset = Some(ds);
                        env.row = Some(i);
                        env.b_coefs = Some(&b_map);
                        evaluate(&expanded, &env).ok().and_then(|c| c.as_number()).unwrap_or(f64::NAN)
                    };
                    b_map.insert(pnm.clone(), b0 - h);
                    let fm = {
                        let mut env = self.scalar_env();
                        env.dataset = Some(ds);
                        env.row = Some(i);
                        env.b_coefs = Some(&b_map);
                        evaluate(&expanded, &env).ok().and_then(|c| c.as_number()).unwrap_or(f64::NAN)
                    };
                    b_map.insert(pnm.clone(), b0);
                    grad[j] = (fp - fm) / (2.0 * h);
                }
                if g_stub.is_some() {
                    for j in 0..p {
                        g_cells[j][i] = Cell::Number(grad[j]);
                    }
                }
                let mut vi = 0.0;
                for &a in &active_params {
                    for &b in &active_params {
                        vi += grad[a] * reg.vcov[a][b] * grad[b];
                    }
                }
                let v_clamped = vi.max(0.0);
                let si = v_clamped.sqrt();
                se_cells[i] = Cell::Number(si);
                var_cells[i] = Cell::Number(v_clamped);
                if v_clamped > 0.0 {
                    let w = y_i * y_i / v_clamped;
                    wald_cells[i] = Cell::Number(w);
                    let pv = match df_opt {
                        Some(d) => f_sf(w, 1.0, d),
                        None => chi2_sf(w, 1.0),
                    };
                    p_cells[i] = Cell::Number(pv);
                }
                lo_cells[i] = Cell::Number(y_i - crit * si);
                hi_cells[i] = Cell::Number(y_i + crit * si);
            }
        }

        let n_miss = pred_cells.iter().filter(|c| c.is_missing()).count();
        let has_wald_or_p = wald_var.is_some() || p_var.is_some();
        let has_ci = ci_vars.is_some();

        let ds = self.dataset.as_mut().unwrap();
        let add_col = |ds: &mut Dataset, name: String, st: VariableType, cells: Vec<Cell>| -> Result<(), String> {
            if ds.variable_index(&name).is_some() {
                let _ = ds.drop_variable(&name);
            }
            ds.add_variable(name, st, cells)
        };
        add_col(ds, newvar, storage_type, pred_cells)?;
        if let Some(vn) = se_var {
            add_col(ds, vn, storage_type, se_cells)?;
        }
        if let Some(vn) = var_var {
            add_col(ds, vn, storage_type, var_cells)?;
        }
        if let Some(vn) = wald_var {
            add_col(ds, vn, storage_type, wald_cells)?;
        }
        if let Some(vn) = p_var {
            add_col(ds, vn, storage_type, p_cells)?;
        }
        if let Some((lo_n, hi_n)) = ci_vars {
            add_col(ds, lo_n, storage_type, lo_cells)?;
            add_col(ds, hi_n, storage_type, hi_cells)?;
        }
        if let Some(stub) = g_stub {
            for (j, cells) in g_cells.into_iter().enumerate() {
                add_col(ds, format!("{stub}{}", j + 1), storage_type, cells)?;
            }
        }
        if !quiet {
            if df_opt.is_none() && reg.df_r == 0 {
                if has_wald_or_p {
                    println!("note: p-values are with respect to the chi-squared(1) distribution.");
                }
                if has_ci {
                    println!("note: confidence intervals calculated using Z critical values.");
                }
            }
            if n_miss == 1 {
                println!("(1 missing value generated)");
            } else if n_miss > 1 {
                println!("({n_miss} missing values generated)");
            }
        }
        Ok(())
    }

    // =========================================================================
    // 9. pwcompare — [R] pwcompare
    // =========================================================================
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_pwcompare(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_pwcompare_impl(rest, quiet, false, None, rest)
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_pwcompare_impl(
        &mut self,
        rest: &str,
        quiet: bool,
        is_pwmean: bool,
        pwmean_over: Option<Vec<String>>,
        cmdline_rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut mcompare = MCompareMethod::NoAdjust;
        let mut level = self.level;
        let mut show_cieffects = false;
        let mut show_pveffects = false;
        let mut show_effects = false;
        let mut show_cimargins = false;
        let mut show_groups = false;
        let mut do_sort = false;
        let mut do_post = is_pwmean;
        let mut asobserved = false;
        let mut emptycells_reweight = false;
        let mut show_or = false;
        let mut df_opt: Option<f64> = None;
        let mut nofvlabel = false;
        let mut small_opt = false;
        let mut equation_opt: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["mcompare", "mcomp"]) {
                mcompare = MCompareMethod::parse(&inner)?;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
                equation_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid df({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["emptycells", "emptycell", "empty"]) {
                let ec_low = inner.trim().to_ascii_lowercase();
                if "reweight".starts_with(&ec_low) && !ec_low.is_empty() {
                    emptycells_reweight = true;
                } else if "strict".starts_with(&ec_low) && !ec_low.is_empty() {
                    emptycells_reweight = false;
                } else {
                    return Err(rc_err(198, format!("invalid emptycells({inner})")));
                }
            } else if low == "cieffects" || low == "cieff" {
                show_cieffects = true;
            } else if low == "pveffects" || low == "pveff" {
                show_pveffects = true;
            } else if low == "effects" || low == "eff" {
                show_effects = true;
            } else if low == "cimargins" || low == "cimeans" {
                show_cimargins = true;
            } else if low == "groups" || low == "group" {
                show_groups = true;
            } else if low == "sort" {
                do_sort = true;
            } else if low == "post" {
                do_post = true;
            } else if low == "asobserved" {
                asobserved = true;
            } else if low == "or" {
                show_or = true;
            } else if low == "nofvlabel" {
                nofvlabel = true;
            } else if low == "small" {
                small_opt = true;
            } else if low == "noestimcheck"
                || low == "vsquish"
                || low == "nolstretch"
                || low == "atequations"
                || parse_paren_option(&opt, &["fvwrap", "fvwrapon", "cformat", "pformat", "sformat"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("pwcompare option is not implemented: {opt}")));
            }
        }
        if !show_cieffects && !show_pveffects && !show_effects && !show_cimargins && !show_groups {
            show_cieffects = true;
        }

        let mut reg_orig = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let me_small_model: Option<crate::me::MeFittedModel> = if small_opt {
            if let Some(m) = self.active_me() {
                if m.df_method.is_none() {
                    return Err(rc_err(198, "option small requires dfmethod()"));
                }
                Some(m.clone())
            } else {
                None
            }
        } else {
            None
        };
        if let Some(ref me_m) = me_small_model {
            let v_src = me_m.v_kr.as_ref().unwrap_or(&me_m.vcov);
            let pk = me_m.k_f;
            for i in 0..pk.min(reg_orig.vcov.len()).min(v_src.len()) {
                for j in 0..pk.min(reg_orig.vcov[i].len()).min(v_src[i].len()) {
                    reg_orig.vcov[i][j] = v_src[i][j];
                }
                reg_orig.ses[i] = reg_orig.vcov[i][i].max(0.0).sqrt();
            }
        }
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let raw_term = main.trim();
        if raw_term.is_empty() {
            return Err(rc_err(198, "pwcompare requires a factor variable or interaction"));
        }

        let is_mvreg = matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s.eq_ignore_ascii_case("mvreg"))
            || matches!(reg_orig.extra_e.get("cmd"), Some(Cell::String(s)) if s.eq_ignore_ascii_case("mvreg"));
        let multieq = Self::parse_multieq_layout(ds, &reg_orig);
        let is_eqns_mode = multieq.is_some() && raw_term.eq_ignore_ascii_case("_eqns");
        let (reg, eq_header_opt): (FittedRegression, Option<String>) = if is_eqns_mode {
            let mut r = reg_orig.clone();
            if is_mvreg {
                if let Some(ref eqs) = multieq {
                    r.kind = ModelKind::Ols;
                    r.df_r = r.n_obs.saturating_sub(eqs[0].2);
                }
            }
            (r, None)
        } else if let Some(ref eqs) = multieq {
            let ei = Self::resolve_equation_idx(eqs, equation_opt.as_deref().unwrap_or("#1"))?;
            (Self::slice_equation_reg(&reg_orig, &eqs[ei], is_mvreg), Some(eqs[ei].0.clone()))
        } else {
            (reg_orig, None)
        };

        let est_rows: Vec<usize> = reg
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| if b { Some(i) } else { None })
            .collect();
        if est_rows.is_empty() {
            return Err("pwcompare: estimation sample is empty".to_string());
        }

        let (term_header, k, labels, post_names, f_levels, f_bases, c_mat, margins, margin_err, is_balanced, p) = if is_eqns_mode {
            let eqs = multieq.as_ref().unwrap();
            let k = eqs.len();
            if k < 2 {
                return Err("pwcompare _eqns requires at least 2 equations".to_string());
            }
            let p = reg.coefs.len();
            let labels: Vec<String> = (1..=k).map(|i| format!("{i}")).collect();
            let post_names: Vec<String> = (1..=k).map(|i| format!("{i}._eqns")).collect();
            let mut all_indicator_cols: Vec<usize> = Vec::new();
            for eq in eqs {
                for term in &eq.3 {
                    collect_indicator_cols(term, &mut all_indicator_cols);
                }
            }
            let mut other_grid: Vec<Vec<f64>> = vec![Vec::new()];
            for &oc in &all_indicator_cols {
                let mut lvls: Vec<f64> = Vec::new();
                for &r in &est_rows {
                    if let Some(v) = ds.rows[r][oc].as_number() {
                        if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                            lvls.push(v);
                        }
                    }
                }
                lvls.sort_by(|a, b| a.total_cmp(b));
                let mut next = Vec::new();
                for g in &other_grid {
                    for &lv in &lvls {
                        let mut c = g.clone();
                        c.push(lv);
                        next.push(c);
                    }
                }
                other_grid = next;
            }
            let n_other = other_grid.len();
            let mut cell_counts = vec![0usize; n_other];
            for &r in &est_rows {
                if all_indicator_cols.is_empty() {
                    cell_counts[0] += 1;
                } else {
                    for (oi, olv) in other_grid.iter().enumerate() {
                        if all_indicator_cols.iter().zip(olv.iter()).all(|(&oc, &lv)| {
                            ds.rows[r][oc].as_number().is_some_and(|v| (v - lv).abs() < 1e-12)
                        }) {
                            cell_counts[oi] += 1;
                            break;
                        }
                    }
                }
            }
            let is_balanced = cell_counts.iter().all(|&c| c == cell_counts[0]);
            let mut c_mat = vec![vec![0.0; p]; k];
            let mut margins = vec![0.0; k];
            let mut margin_err = vec![0.0_f64; k];
            for (gi, eq) in eqs.iter().enumerate() {
                let (_, off, len, ref eq_terms, _, eq_nocons) = *eq;
                let has_continuous_cov = eq_terms.iter().any(|t| {
                    matches!(t, crate::regression::DesignTerm::Continuous(_))
                        || matches!(t, crate::regression::DesignTerm::Product(ps) if ps.iter().any(|q| matches!(q, crate::regression::DesignTerm::Continuous(_))))
                });
                if !asobserved && !all_indicator_cols.is_empty() {
                    let mut active_o: Vec<usize> = Vec::new();
                    let mut any_empty = false;
                    for oi in 0..n_other {
                        if cell_counts[oi] > 0 {
                            active_o.push(oi);
                        } else {
                            any_empty = true;
                        }
                    }
                    let chosen: Vec<usize> = if emptycells_reweight {
                        if active_o.is_empty() {
                            margin_err[gi] = 8.0;
                        }
                        active_o
                    } else {
                        if any_empty {
                            margin_err[gi] = 8.0;
                        }
                        (0..n_other).collect()
                    };
                    if !chosen.is_empty() {
                        let w_cell = 1.0 / (chosen.len() as f64);
                        for oi in chosen {
                            let olv = &other_grid[oi];
                            if !has_continuous_cov {
                                let mut row = ds.rows[est_rows[0]].clone();
                                for (&oc, &lv) in all_indicator_cols.iter().zip(olv.iter()) {
                                    row[oc] = Cell::Number(lv);
                                }
                                for (j, t) in eq_terms.iter().enumerate() {
                                    c_mat[gi][off + j] += w_cell * t.eval(&row).unwrap_or(0.0);
                                }
                                if !eq_nocons && eq_terms.len() < len {
                                    c_mat[gi][off + eq_terms.len()] += w_cell;
                                }
                            } else {
                                let scale = w_cell / (est_rows.len() as f64);
                                for &r in &est_rows {
                                    let mut row = ds.rows[r].clone();
                                    for (&oc, &lv) in all_indicator_cols.iter().zip(olv.iter()) {
                                        row[oc] = Cell::Number(lv);
                                    }
                                    for (j, t) in eq_terms.iter().enumerate() {
                                        c_mat[gi][off + j] += scale * t.eval(&row).unwrap_or(0.0);
                                    }
                                    if !eq_nocons && eq_terms.len() < len {
                                        c_mat[gi][off + eq_terms.len()] += scale;
                                    }
                                }
                            }
                        }
                    }
                } else {
                    let n_ev = est_rows.len() as f64;
                    for &r in &est_rows {
                        let row = &ds.rows[r];
                        for (j, t) in eq_terms.iter().enumerate() {
                            c_mat[gi][off + j] += t.eval(row).unwrap_or(0.0) / n_ev;
                        }
                        if !eq_nocons && eq_terms.len() < len {
                            c_mat[gi][off + eq_terms.len()] += 1.0 / n_ev;
                        }
                    }
                }
                margins[gi] = c_mat[gi].iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
            }
            let f_levels = vec![(1..=k).map(|i| i as f64).collect::<Vec<f64>>()];
            let f_bases = vec![None];
            ("_eqns".to_string(), k, labels, post_names, f_levels, f_bases, c_mat, margins, margin_err, is_balanced, p)
        } else {
        struct PwTermPart {
            name: String,
            base: Option<f64>,
            subset: Option<Vec<f64>>,
            is_continuous: bool,
        }

        // Parse factor/continuous term parts (handles `i.`, `b#.`, `ib#.`, `i(<numlist>).`, `c.`)
        let mut term_parts: Vec<PwTermPart> = Vec::new();
        for part in raw_term.split('#') {
            let pt = part.trim();
            if let Some((pfx, vname)) = pt.split_once('.') {
                let pl = pfx.trim().to_ascii_lowercase();
                let mut is_continuous = false;
                let mut base: Option<f64> = None;
                let mut subset: Option<Vec<f64>> = None;
                if pl == "c" {
                    is_continuous = true;
                } else if let Some(open_idx) = pl.find('(') {
                    if let Some(close_rel) = pl[open_idx + 1..].find(')') {
                        let inner = pl[open_idx + 1..open_idx + 1 + close_rel].trim();
                        if !inner.is_empty() {
                            let expanded = parse_numlist(inner)?;
                            let mut vals = Vec::with_capacity(expanded.len());
                            for s in expanded {
                                let v = s
                                    .parse::<f64>()
                                    .map_err(|_| rc_err(198, format!("invalid level selector: {pt}")))?;
                                vals.push(v);
                            }
                            subset = Some(vals);
                        }
                        let before = &pl[..open_idx];
                        let after = &pl[open_idx + 1 + close_rel + 1..];
                        for seg in [before, after] {
                            if let Some(b_s) = seg.strip_prefix("ib").or_else(|| seg.strip_prefix('b')) {
                                if let Ok(bv) = b_s.parse::<f64>() {
                                    base = Some(bv);
                                }
                            }
                        }
                    }
                } else if let Some(b_s) = pl.strip_prefix("ib").or_else(|| pl.strip_prefix('b')) {
                    base = b_s.parse::<f64>().ok();
                }
                term_parts.push(PwTermPart {
                    name: vname.trim().to_string(),
                    base,
                    subset,
                    is_continuous,
                });
            } else {
                term_parts.push(PwTermPart {
                    name: pt.to_string(),
                    base: None,
                    subset: None,
                    is_continuous: false,
                });
            }
        }

        // Separate discrete factor parts and continuous slope parts (`c.<var>`)
        let mut f_cols: Vec<usize> = Vec::new();
        let mut f_names: Vec<String> = Vec::new();
        let mut f_levels: Vec<Vec<f64>> = Vec::new();
        let mut f_bases: Vec<Option<f64>> = Vec::new();
        let mut cont_cols: Vec<usize> = Vec::new();
        let mut header_parts: Vec<String> = Vec::new();

        for tp in &term_parts {
            let col = ds.column_index(&tp.name)?;
            let canonical = ds.variables[col].name.clone();
            if tp.is_continuous {
                cont_cols.push(col);
                header_parts.push(format!("c.{canonical}"));
                continue;
            }
            header_parts.push(canonical.clone());
            let mut lvls: Vec<f64> = Vec::new();
            for &r in &est_rows {
                if let Some(v) = ds.rows[r][col].as_number() {
                    if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                        lvls.push(v);
                    }
                }
            }
            lvls.sort_by(|a, b| a.total_cmp(b));
            if let Some(ref sub) = tp.subset {
                lvls.retain(|lv| sub.iter().any(|sv| (lv - sv).abs() < 1e-9));
            }
            f_cols.push(col);
            f_names.push(canonical);
            f_levels.push(lvls);
            f_bases.push(tp.base);
        }
        if f_cols.is_empty() {
            return Err(rc_err(198, "pwcompare requires at least one factor variable"));
        }

        // Cartesian product of factor levels
        let mut grid: Vec<Vec<f64>> = vec![Vec::new()];
        for lvls in &f_levels {
            let mut next = Vec::new();
            for g in &grid {
                for &lv in lvls {
                    let mut c = g.clone();
                    c.push(lv);
                    next.push(c);
                }
            }
            grid = next;
        }
        let k = grid.len();
        if k < 2 {
            return Err("pwcompare requires at least 2 levels".to_string());
        }

        // Build labels and posted e(b) column names
        let term_header = header_parts.join("#");
        let mut labels: Vec<String> = Vec::with_capacity(k);
        let mut post_names: Vec<String> = Vec::with_capacity(k);
        for lv_vec in &grid {
            let lbl_parts: Vec<String> = f_names
                .iter()
                .zip(lv_vec.iter())
                .map(|(vn, &lv)| {
                    let code_s = if (lv - lv.round()).abs() < 1e-9 {
                        format!("{}", lv.round() as i64)
                    } else {
                        format!("{lv}")
                    };
                    if nofvlabel {
                        code_s
                    } else {
                        lookup_value_label(Some(ds), vn, &code_s).unwrap_or(code_s)
                    }
                })
                .collect();
            labels.push(lbl_parts.join("#"));

            let p_parts: Vec<String> = f_names
                .iter()
                .zip(lv_vec.iter())
                .map(|(vn, &lv)| {
                    let code_s = if (lv - lv.round()).abs() < 1e-9 {
                        format!("{}", lv.round() as i64)
                    } else {
                        format!("{lv}")
                    };
                    format!("{code_s}.{vn}")
                })
                .collect();
            post_names.push(p_parts.join("#"));
        }

        // Identify other factor variables in the fitted model (for asbalanced / emptycells)
        let mut all_indicator_cols: Vec<usize> = Vec::new();
        for term in &reg.terms {
            collect_indicator_cols(term, &mut all_indicator_cols);
        }
        let other_factor_cols: Vec<usize> = all_indicator_cols
            .into_iter()
            .filter(|c| !f_cols.contains(c) && !cont_cols.contains(c))
            .collect();
        let mut other_grid: Vec<Vec<f64>> = vec![Vec::new()];
        for &oc in &other_factor_cols {
            let mut lvls: Vec<f64> = Vec::new();
            for &r in &est_rows {
                if let Some(v) = ds.rows[r][oc].as_number() {
                    if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                        lvls.push(v);
                    }
                }
            }
            lvls.sort_by(|a, b| a.total_cmp(b));
            let mut next = Vec::new();
            for g in &other_grid {
                for &lv in &lvls {
                    let mut c = g.clone();
                    c.push(lv);
                    next.push(c);
                }
            }
            other_grid = next;
        }

        // Check cell counts & balance across target (and other) factor variables
        let n_other = other_grid.len();
        let mut cell_counts = vec![vec![0usize; n_other]; k];
        let mut level_counts = vec![0usize; k];
        for &r in &est_rows {
            for (gi, lv_vec) in grid.iter().enumerate() {
                if f_cols.iter().zip(lv_vec.iter()).all(|(&col, &lv)| {
                    ds.rows[r][col].as_number().is_some_and(|v| (v - lv).abs() < 1e-12)
                }) {
                    level_counts[gi] += 1;
                    if other_factor_cols.is_empty() {
                        cell_counts[gi][0] += 1;
                    } else {
                        for (oi, olv) in other_grid.iter().enumerate() {
                            if other_factor_cols.iter().zip(olv.iter()).all(|(&oc, &lv)| {
                                ds.rows[r][oc].as_number().is_some_and(|v| (v - lv).abs() < 1e-12)
                            }) {
                                cell_counts[gi][oi] += 1;
                                break;
                            }
                        }
                    }
                    break;
                }
            }
        }
        let is_balanced = if !other_factor_cols.is_empty() {
            let first = cell_counts[0][0];
            cell_counts.iter().all(|row| row.iter().all(|&c| c == first))
        } else {
            let first = level_counts[0];
            level_counts.iter().all(|&c| c == first)
        };

        // Helper: evaluate a single row's design vector (or mixed partial wrt cont_cols via +/-0.5)
        let p = reg.coefs.len();
        let eval_design_row = |base_row: &[Cell], out: &mut [f64]| {
            if cont_cols.is_empty() {
                for (j, term) in reg.terms.iter().enumerate() {
                    if j < p {
                        out[j] += term.eval(base_row).unwrap_or(0.0);
                    }
                }
                if !reg.noconstant && reg.terms.len() < p {
                    out[reg.terms.len()] += 1.0;
                }
            } else {
                // Exact central difference with step 0.5 for linear/quadratic/interaction terms
                let nc = cont_cols.len();
                let n_combos = 1usize << nc;
                let mut row_tmp = base_row.to_vec();
                for mask in 0..n_combos {
                    let mut sign = 1.0_f64;
                    for (ci, &cc) in cont_cols.iter().enumerate() {
                        let x0 = base_row[cc].as_number().unwrap_or(0.0);
                        if (mask & (1 << ci)) != 0 {
                            row_tmp[cc] = Cell::Number(x0 + 0.5);
                        } else {
                            row_tmp[cc] = Cell::Number(x0 - 0.5);
                            sign = -sign;
                        }
                    }
                    for (j, term) in reg.terms.iter().enumerate() {
                        if j < p {
                            out[j] += sign * term.eval(&row_tmp).unwrap_or(0.0);
                        }
                    }
                }
            }
        };

        // Construct linear contrast matrix C (k x p) mapping beta -> marginal linear predictions (or slopes)
        let mut c_mat = vec![vec![0.0; p]; k];
        let mut margins = vec![0.0; k];
        let mut margin_err = vec![0.0_f64; k];
        let has_continuous_cov = reg.terms.iter().any(|t| {
            matches!(t, crate::regression::DesignTerm::Continuous(_))
                || matches!(t, crate::regression::DesignTerm::Product(ps) if ps.iter().any(|q| matches!(q, crate::regression::DesignTerm::Continuous(_))))
        });

        for (gi, lv_vec) in grid.iter().enumerate() {
            if !asobserved && !other_factor_cols.is_empty() {
                let mut active_o: Vec<usize> = Vec::new();
                let mut any_empty = false;
                for oi in 0..n_other {
                    if cell_counts[gi][oi] > 0 {
                        active_o.push(oi);
                    } else {
                        any_empty = true;
                    }
                }
                let chosen: Vec<usize> = if emptycells_reweight {
                    if active_o.is_empty() {
                        margin_err[gi] = 8.0;
                    }
                    active_o
                } else {
                    if any_empty {
                        margin_err[gi] = 8.0;
                    }
                    (0..n_other).collect()
                };
                if !chosen.is_empty() {
                    let w_cell = 1.0 / (chosen.len() as f64);
                    let mut acc = vec![0.0; p];
                    for oi in chosen {
                        let olv = &other_grid[oi];
                        if !has_continuous_cov {
                            let mut row = ds.rows[est_rows[0]].clone();
                            for (&col, &lv) in f_cols.iter().zip(lv_vec.iter()) {
                                row[col] = Cell::Number(lv);
                            }
                            for (&oc, &lv) in other_factor_cols.iter().zip(olv.iter()) {
                                row[oc] = Cell::Number(lv);
                            }
                            let mut cell_x = vec![0.0; p];
                            eval_design_row(&row, &mut cell_x);
                            for j in 0..p {
                                acc[j] += w_cell * cell_x[j];
                            }
                        } else {
                            let mut cell_x = vec![0.0; p];
                            for &r in &est_rows {
                                let mut row = ds.rows[r].clone();
                                for (&col, &lv) in f_cols.iter().zip(lv_vec.iter()) {
                                    row[col] = Cell::Number(lv);
                                }
                                for (&oc, &lv) in other_factor_cols.iter().zip(olv.iter()) {
                                    row[oc] = Cell::Number(lv);
                                }
                                eval_design_row(&row, &mut cell_x);
                            }
                            let scale = w_cell / (est_rows.len() as f64);
                            for j in 0..p {
                                acc[j] += scale * cell_x[j];
                            }
                        }
                    }
                    c_mat[gi] = acc;
                }
            } else {
                let n_ev = est_rows.len() as f64;
                let mut avg_x = vec![0.0; p];
                for &r in &est_rows {
                    let mut row = ds.rows[r].clone();
                    for (&col, &lv) in f_cols.iter().zip(lv_vec.iter()) {
                        row[col] = Cell::Number(lv);
                    }
                    eval_design_row(&row, &mut avg_x);
                }
                for j in 0..p {
                    c_mat[gi][j] = avg_x[j] / n_ev;
                }
            }
            margins[gi] = c_mat[gi].iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
        }
            (term_header, k, labels, post_names, f_levels, f_bases, c_mat, margins, margin_err, is_balanced, p)
        };

        // V_m = C * V * C'
        let mut cv = vec![vec![0.0; p]; k];
        for i in 0..k {
            for j in 0..p {
                let mut s = 0.0;
                for m in 0..p {
                    s += c_mat[i][m] * reg.vcov[m][j];
                }
                cv[i][j] = s;
            }
        }
        let mut v_m = vec![vec![0.0; k]; k];
        for i in 0..k {
            for j in 0..k {
                let mut s = 0.0;
                for m in 0..p {
                    s += cv[i][m] * c_mat[j][m];
                }
                v_m[i][j] = s;
            }
        }
        let se_m: Vec<f64> = (0..k).map(|i| v_m[i][i].max(0.0).sqrt()).collect();

        let df = df_opt.or(if reg.df_r > 0 { Some(reg.df_r as f64) } else { None });
        let alpha = 1.0 - level / 100.0;
        let crit_unadj = match df {
            Some(d) => t_inv_two_sided(alpha, d),
            None => normal_inv_cdf(1.0 - alpha / 2.0),
        };

        // Rank order (ascending margins) for SNK / Duncan and groups CLD
        let mut asc_order: Vec<usize> = (0..k).collect();
        asc_order.sort_by(|&a, &b| margins[a].total_cmp(&margins[b]));
        let mut rank_pos = vec![0usize; k];
        for (rp, &idx) in asc_order.iter().enumerate() {
            rank_pos[idx] = rp;
        }

        // Pairwise contrasts (a vs b for 0 <= b < a < k, or vs base for Dunnett)
        let ref_idx = f_bases[0]
            .and_then(|bval| f_levels[0].iter().position(|&v| (v - bval).abs() < 1e-9))
            .unwrap_or(0);
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        if mcompare == MCompareMethod::Dunnett {
            for a in 0..k {
                if a != ref_idx {
                    pairs.push((a, ref_idx));
                }
            }
        } else {
            for b in 0..k {
                for a in (b + 1)..k {
                    pairs.push((a, b));
                }
            }
        }
        let m_comp = pairs.len();

        struct PairRow {
            a: usize,
            b: usize,
            diff: f64,
            se: f64,
            ddf: Option<f64>,
            t: f64,
            p: f64,
            lo: f64,
            hi: f64,
            crit: f64,
        }
        let mut pair_rows: Vec<PairRow> = Vec::with_capacity(m_comp);
        let mut vs_names: Vec<String> = Vec::with_capacity(m_comp);
        let mut b_vs: Vec<f64> = Vec::with_capacity(m_comp);
        let mut error_vs: Vec<f64> = Vec::with_capacity(m_comp);

        for &(a, b) in &pairs {
            let diff = margins[a] - margins[b];
            let var_d = (v_m[a][a] + v_m[b][b] - 2.0 * v_m[a][b]).max(0.0);
            let se = var_d.sqrt();
            let t = if se > 0.0 { diff / se } else { f64::NAN };
            let span = rank_pos[a].abs_diff(rank_pos[b]) + 1;
            let pair_ddf = if let Some(ref me_m) = me_small_model {
                let c_diff: Vec<f64> = (0..p).map(|j| c_mat[a][j] - c_mat[b][j]).collect();
                if c_diff.len() >= me_m.k_f && c_diff[me_m.k_f..].iter().all(|&v| v == 0.0) {
                    let c_fe = c_diff[..me_m.k_f].to_vec();
                    crate::me::mixed::compute_linear_contrast_df(me_m, &[c_fe], None)
                        .map(|(d, _)| d)
                } else {
                    df
                }
            } else {
                df
            };
            let (p_adj, crit) = mcompare_p_and_crit(mcompare, t.abs(), k, m_comp, pair_ddf, alpha, span);
            let lo = diff - crit * se;
            let hi = diff + crit * se;
            vs_names.push(format!("{} vs {}", labels[a], labels[b]));
            b_vs.push(diff);
            error_vs.push(if margin_err[a] != 0.0 || margin_err[b] != 0.0 { 8.0 } else { 0.0 });
            pair_rows.push(PairRow { a, b, diff, se, ddf: pair_ddf, t, p: p_adj, lo, hi, crit });
        }

        // V_vs = C_vs * V_m * C_vs'
        let mut v_vs = vec![vec![0.0; m_comp]; m_comp];
        for i in 0..m_comp {
            for j in 0..m_comp {
                let (a1, b1) = pairs[i];
                let (a2, b2) = pairs[j];
                v_vs[i][j] = v_m[a1][a2] - v_m[a1][b2] - v_m[b1][a2] + v_m[b1][b2];
            }
        }

        // Compute groups CLD in ascending order of means
        let mut non_sig = vec![vec![true; k]; k];
        for pr in &pair_rows {
            let ra = rank_pos[pr.a];
            let rb = rank_pos[pr.b];
            let ns = pr.p >= alpha;
            non_sig[ra][rb] = ns;
            non_sig[rb][ra] = ns;
        }
        let (cld_sorted, k_groups) = compute_cld_groups(&non_sig);
        let mut group_labels = vec![String::new(); k];
        for (rp, &orig_idx) in asc_order.iter().enumerate() {
            group_labels[orig_idx] = cld_sorted[rp].clone();
        }

        // Build M (k x p), L (m_comp x p), r(table) (9 x k), and r(table_vs) (9 x m_comp)
        let param_names = reg.param_names();
        let mut m_mat = StataMatrix::filled(k, p, 0.0);
        for i in 0..k {
            for j in 0..p {
                m_mat.data[i * p + j] = c_mat[i][j];
            }
        }
        m_mat.row_names = post_names.clone();
        m_mat.col_names = param_names.clone();

        let mut l_mat = StataMatrix::filled(m_comp, p, 0.0);
        for i in 0..m_comp {
            let (a, b) = pairs[i];
            for j in 0..p {
                l_mat.data[i * p + j] = c_mat[a][j] - c_mat[b][j];
            }
        }
        l_mat.row_names = vs_names.clone();
        l_mat.col_names = param_names;

        let stat_row_name = if df.is_some() { "t" } else { "z" };
        let df_val = df.unwrap_or(f64::NAN);
        let mut r_table = StataMatrix::filled(9, k, f64::NAN);
        for j in 0..k {
            let bj = margins[j];
            let sej = se_m[j];
            let tj = if sej > 0.0 { bj / sej } else { f64::NAN };
            let pj = if tj.is_finite() {
                match df {
                    Some(d) => t_two_sided_p(tj.abs(), d),
                    None => 2.0 * (1.0 - normal_cdf(tj.abs())),
                }
            } else {
                f64::NAN
            };
            r_table.data[j] = bj;
            r_table.data[k + j] = sej;
            r_table.data[2 * k + j] = tj;
            r_table.data[3 * k + j] = pj;
            r_table.data[4 * k + j] = bj - crit_unadj * sej;
            r_table.data[5 * k + j] = bj + crit_unadj * sej;
            r_table.data[6 * k + j] = df_val;
            r_table.data[7 * k + j] = crit_unadj;
            r_table.data[8 * k + j] = 0.0;
        }
        r_table.row_names = ["b", "se", stat_row_name, "pvalue", "ll", "ul", "df", "crit", "eform"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        r_table.row_eqs = vec!["_".to_string(); 9];
        r_table.col_names = post_names.clone();

        let mut r_table_vs = StataMatrix::filled(9, m_comp, f64::NAN);
        for j in 0..m_comp {
            let pr = &pair_rows[j];
            let (bj, sej, llj, ulj, ef) = if show_or {
                let eb = pr.diff.exp();
                (eb, eb * pr.se, pr.lo.exp(), pr.hi.exp(), 1.0)
            } else {
                (pr.diff, pr.se, pr.lo, pr.hi, 0.0)
            };
            r_table_vs.data[j] = bj;
            r_table_vs.data[m_comp + j] = sej;
            r_table_vs.data[2 * m_comp + j] = pr.t;
            r_table_vs.data[3 * m_comp + j] = pr.p;
            r_table_vs.data[4 * m_comp + j] = llj;
            r_table_vs.data[5 * m_comp + j] = ulj;
            r_table_vs.data[6 * m_comp + j] = pr.ddf.unwrap_or(df_val);
            r_table_vs.data[7 * m_comp + j] = pr.crit;
            r_table_vs.data[8 * m_comp + j] = ef;
        }
        r_table_vs.row_names = ["b", "se", stat_row_name, "pvalue", "ll", "ul", "df", "crit", "eform"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        r_table_vs.row_eqs = vec!["_".to_string(); 9];
        r_table_vs.col_names = vs_names.clone();

        // Capture metadata from original estimation results before clearing/posting
        let orig_est_cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => Some(s.clone()),
            _ => None,
        };
        let orig_est_cmdline = match self.e_results.get("cmdline") {
            Some(Cell::String(s)) => Some(s.clone()),
            _ => None,
        };
        let orig_vce = match self.e_results.get("vce") {
            Some(Cell::String(s)) => Some(s.clone()),
            _ => None,
        };
        let cmd_name = if is_pwmean { "pwmean" } else { "pwcompare" };
        let full_cmdline = if cmdline_rest.trim().is_empty() {
            cmd_name.to_string()
        } else {
            format!("{cmd_name} {}", cmdline_rest.trim())
        };
        let title_str = if is_pwmean {
            "Pairwise comparisons of means with equal variances"
        } else {
            "Pairwise comparisons of marginal linear predictions"
        };
        let margin_method = if asobserved { "asobserved" } else { "asbalanced" };
        let emptycells_str = if emptycells_reweight { "reweight" } else { "strict" };

        // Store r() scalars, macros, and matrices
        self.r_results.clear();
        self.r_matrices.clear();
        if let Some(d) = df {
            self.r_results.insert("df_r".to_string(), Cell::Number(d));
        }
        self.r_results.insert("k_terms".to_string(), Cell::Number(1.0));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("balanced".to_string(), Cell::Number(if is_balanced { 1.0 } else { 0.0 }));
        self.r_results.insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        self.r_results.insert("cmdline".to_string(), Cell::String(full_cmdline.clone()));
        if let Some(ref ec) = orig_est_cmd {
            self.r_results.insert("est_cmd".to_string(), Cell::String(ec.clone()));
        }
        if let Some(ref ecl) = orig_est_cmdline {
            self.r_results.insert("est_cmdline".to_string(), Cell::String(ecl.clone()));
        }
        self.r_results.insert("title".to_string(), Cell::String(title_str.to_string()));
        self.r_results.insert("emptycells".to_string(), Cell::String(emptycells_str.to_string()));
        self.r_results.insert("margin_method".to_string(), Cell::String(margin_method.to_string()));
        self.r_results.insert("mcmethod_vs".to_string(), Cell::String(mcompare.key().to_string()));
        self.r_results.insert("mctitle_vs".to_string(), Cell::String(mcompare.title().to_string()));
        if let Some(ref vce) = orig_vce {
            self.r_results.insert("vce".to_string(), Cell::String(vce.clone()));
        }
        for (i, gl) in group_labels.iter().enumerate() {
            self.r_results.insert(format!("groups{}", i + 1), Cell::String(gl.clone()));
        }
        let err_mat = vec_to_row_matrix(&margin_err, &post_names);
        let err_vs_mat = vec_to_row_matrix(&error_vs, &vs_names);
        self.r_matrices.insert("b".to_string(), vec_to_row_matrix(&margins, &post_names));
        self.r_matrices.insert("V".to_string(), sq_to_matrix(&v_m, &post_names));
        self.r_matrices.insert("error".to_string(), err_mat.clone());
        self.r_matrices.insert("table".to_string(), r_table);
        self.r_matrices.insert("M".to_string(), m_mat.clone());
        self.r_matrices.insert("b_vs".to_string(), vec_to_row_matrix(&b_vs, &vs_names));
        self.r_matrices.insert("V_vs".to_string(), sq_to_matrix(&v_vs, &vs_names));
        self.r_matrices.insert("error_vs".to_string(), err_vs_mat.clone());
        self.r_matrices.insert("table_vs".to_string(), r_table_vs);
        self.r_matrices.insert("L".to_string(), l_mat.clone());
        self.r_matrices.insert(
            "k_groups".to_string(),
            vec_to_row_matrix(&[k_groups as f64], std::slice::from_ref(&term_header)),
        );

        // Post e(b) and e(V) if requested (always for pwmean)
        if do_post {
            self.e_results.clear();
            self.e_matrices.clear();
            self.e_results.insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
            self.e_results.insert("cmdline".to_string(), Cell::String(full_cmdline));
            self.e_results.insert("depvar".to_string(), Cell::String(reg.depvar_name.clone()));
            self.e_results.insert("N".to_string(), Cell::Number(reg.n_obs as f64));
            if let Some(d) = df {
                self.e_results.insert("df_r".to_string(), Cell::Number(d));
            }
            self.e_results.insert("k_terms".to_string(), Cell::Number(1.0));
            self.e_results.insert("balanced".to_string(), Cell::Number(if is_balanced { 1.0 } else { 0.0 }));
            self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
            if let Some(ref ec) = orig_est_cmd {
                self.e_results.insert("est_cmd".to_string(), Cell::String(ec.clone()));
            }
            if let Some(ref ecl) = orig_est_cmdline {
                self.e_results.insert("est_cmdline".to_string(), Cell::String(ecl.clone()));
            }
            self.e_results.insert("title".to_string(), Cell::String(title_str.to_string()));
            self.e_results.insert("emptycells".to_string(), Cell::String(emptycells_str.to_string()));
            self.e_results.insert("margin_method".to_string(), Cell::String(margin_method.to_string()));
            if let Some(ref vce) = orig_vce {
                self.e_results.insert("vce".to_string(), Cell::String(vce.clone()));
            }
            if let Some(ov) = pwmean_over.as_ref() {
                self.e_results.insert("over".to_string(), Cell::String(ov.join(" ")));
            }
            self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&margins, &post_names));
            self.e_matrices.insert("V".to_string(), sq_to_matrix(&v_m, &post_names));
            self.e_matrices.insert("error".to_string(), err_mat);
            self.e_matrices.insert("M".to_string(), m_mat);
            self.e_matrices.insert("b_vs".to_string(), vec_to_row_matrix(&b_vs, &vs_names));
            self.e_matrices.insert("V_vs".to_string(), sq_to_matrix(&v_vs, &vs_names));
            self.e_matrices.insert("error_vs".to_string(), err_vs_mat);
            self.e_matrices.insert("L".to_string(), l_mat);
            let mut bm = HashMap::new();
            let mut sm = HashMap::new();
            for j in 0..k {
                bm.insert(post_names[j].clone(), margins[j]);
                sm.insert(post_names[j].clone(), se_m[j]);
            }
            self.b_coefs = Some(bm);
            self.se_coefs = Some(sm);
            // Clear last_regression so active_regression_or_eclass() reads posted e(b)/e(V)
            self.last_regression = None;
        }

        if !quiet {
            if is_pwmean {
                println!("Pairwise comparisons of means with equal variances");
                if let Some(ref ov) = pwmean_over {
                    println!("Over: {}", ov.join(" "));
                }
            } else {
                println!("Pairwise comparisons of marginal linear predictions");
                println!("Margins: {}", if asobserved { "asobserved" } else { "asbalanced" });
                if emptycells_reweight {
                    println!("Empty cells: reweight");
                }
            }
            let stat_lbl = if df.is_some() { "t" } else { "z" };
            let p_lbl = format!("P>|{stat_lbl}|");
            let mc_title = mcompare.title();
            let ci_hdr = format!("[{}% conf. interval]", fmt_level(level));
            let est_col_hdr = if show_or { "Odds ratio" } else { "Contrast" };

            if mcompare != MCompareMethod::NoAdjust
                && (show_cieffects || show_pveffects || show_effects || show_groups)
            {
                let nc_w = term_header.len().max(18);
                println!("{}", "-".repeat(nc_w + 15));
                println!("{:>nc_w$}     Number of", "");
                println!("{:>nc_w$}   comparisons", "");
                println!("{}", "-".repeat(nc_w + 15));
                if let Some(ref eq_hdr) = eq_header_opt {
                    println!("{eq_hdr}");
                }
                println!("{term_header:>nc_w$}   {m_comp:>11}");
                println!("{}", "-".repeat(nc_w + 15));
            }

            let margin_order: Vec<usize> = if do_sort {
                asc_order.clone()
            } else {
                (0..k).collect()
            };

            if show_cimargins {
                let col_hdr = if is_pwmean { "Mean" } else { "Margin" };
                println!("{}", "-".repeat(78));
                println!("{:>22}   {:>11} {:>10}       Unadjusted", "", "", "");
                println!("{:>22}   {col_hdr:>11} {:>10}       {ci_hdr}", "", "Std. err.");
                println!("{}", "-".repeat(78));
                println!("{term_header}");
                for &idx in &margin_order {
                    let lo = margins[idx] - crit_unadj * se_m[idx];
                    let hi = margins[idx] + crit_unadj * se_m[idx];
                    println!(
                        "{:>22}   {:>11} {:>10} {:>11} {:>11}",
                        labels[idx],
                        fmt_g(margins[idx], 9),
                        fmt_g(se_m[idx], 9),
                        fmt_g(lo, 9),
                        fmt_g(hi, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }

            if show_groups {
                let col_hdr = if is_pwmean { "Mean" } else { "Margin" };
                println!("{}", "-".repeat(66));
                println!("{:>22}   {:>11} {:>10}   {mc_title} groups", "", "", "");
                println!("{:>22}   {col_hdr:>11} {:>10}       groups", reg.depvar_name, "Std. err.");
                println!("{}", "-".repeat(66));
                println!("{term_header}");
                for &idx in &margin_order {
                    println!(
                        "{:>22}   {:>11} {:>10}   {}",
                        labels[idx],
                        fmt_g(margins[idx], 9),
                        fmt_g(se_m[idx], 9),
                        group_labels[idx]
                    );
                }
                println!("{}", "-".repeat(66));
                println!(
                    "Note: {} sharing a letter in the group label are not significantly different at the {}% level.",
                    if is_pwmean { "Means" } else { "Margins" },
                    fmt_level(100.0 - level)
                );
            }

            if show_cieffects || show_pveffects || show_effects {
                let mut order: Vec<usize> = (0..m_comp).collect();
                if do_sort {
                    order.sort_by(|&i, &j| pair_rows[i].diff.total_cmp(&pair_rows[j].diff));
                }
                let lbl_w = vs_names.iter().map(|s| s.len()).max().unwrap_or(18).max(18);
                println!("{}", "-".repeat(lbl_w + 58));
                if show_effects {
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10} {:>7} {:>8}     {mc_title} {ci_hdr}",
                        reg.depvar_name, est_col_hdr, "Std. err.", stat_lbl, p_lbl
                    );
                } else if show_pveffects {
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10} {:>7} {:>8}",
                        reg.depvar_name, est_col_hdr, "Std. err.", stat_lbl, p_lbl
                    );
                } else if me_small_model.is_some() {
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10} {:>6}     {mc_title} {ci_hdr}",
                        reg.depvar_name, est_col_hdr, "Std. err.", "df"
                    );
                } else {
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10}     {mc_title} {ci_hdr}",
                        reg.depvar_name, est_col_hdr, "Std. err."
                    );
                }
                println!("{}", "-".repeat(lbl_w + 58));
                if let Some(ref eq_hdr) = eq_header_opt {
                    println!("{eq_hdr}");
                }
                println!("{term_header}");
                for &idx in &order {
                    let pr = &pair_rows[idx];
                    let vlbl = &vs_names[idx];
                    let (est_v, se_v, lo_v, hi_v) = if show_or {
                        let eb = pr.diff.exp();
                        (eb, eb * pr.se, pr.lo.exp(), pr.hi.exp())
                    } else {
                        (pr.diff, pr.se, pr.lo, pr.hi)
                    };
                    if show_effects {
                        println!(
                            "{vlbl:>lbl_w$}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                            fmt_g(est_v, 9),
                            fmt_g(se_v, 9),
                            pr.t,
                            pr.p,
                            fmt_g(lo_v, 9),
                            fmt_g(hi_v, 9)
                        );
                    } else if show_pveffects {
                        println!(
                            "{vlbl:>lbl_w$}   {:>11} {:>10} {:>7.2} {:>8.3}",
                            fmt_g(est_v, 9),
                            fmt_g(se_v, 9),
                            pr.t,
                            pr.p
                        );
                    } else if me_small_model.is_some() {
                        println!(
                            "{vlbl:>lbl_w$}   {:>11} {:>10} {:>6.1} {:>11} {:>11}",
                            fmt_g(est_v, 9),
                            fmt_g(se_v, 9),
                            pr.ddf.unwrap_or(f64::NAN),
                            fmt_g(lo_v, 9),
                            fmt_g(hi_v, 9)
                        );
                    } else {
                        println!(
                            "{vlbl:>lbl_w$}   {:>11} {:>10} {:>11} {:>11}",
                            fmt_g(est_v, 9),
                            fmt_g(se_v, 9),
                            fmt_g(lo_v, 9),
                            fmt_g(hi_v, 9)
                        );
                    }
                }
                println!("{}", "-".repeat(lbl_w + 58));
            }
        }
        Ok(())
    }

    // =========================================================================
    // 10. pwmean — [R] pwmean
    // =========================================================================
    pub(super) fn exec_pwmean(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let depvar = split_word(var_part.trim()).0.to_string();
        if depvar.is_empty() {
            return Err(rc_err(198, "pwmean requires a variable name"));
        }

        let mut over_vars: Vec<String> = Vec::new();
        let mut pass_opts: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                over_vars = split_names(&inner);
            } else {
                pass_opts.push(opt);
            }
        }
        if over_vars.is_empty() {
            return Err(rc_err(198, "pwmean requires option over(varlist)"));
        }

        // Build fully factorial term for `regress`
        let factor_rhs: Vec<String> = over_vars
            .iter()
            .map(|v| {
                if v.contains('.') {
                    v.clone()
                } else {
                    format!("i.{v}")
                }
            })
            .collect();
        let rhs_str = factor_rhs.join("#");
        let mut reg_cmd = format!("{depvar} {rhs_str}");
        if let Some(ref cond) = qualifiers.condition {
            reg_cmd.push_str(&format!(" if {cond}"));
        }
        if let Some(ref in_r) = qualifiers.in_range {
            reg_cmd.push_str(&format!(" in {in_r}"));
        }
        self.exec_regress(&reg_cmd, true)?;

        let pw_rest = if pass_opts.is_empty() {
            rhs_str
        } else {
            format!("{rhs_str}, {}", pass_opts.join(" "))
        };
        let clean_over: Vec<String> = over_vars
            .iter()
            .map(|v| v.rsplit_once('.').map(|(_, nm)| nm).unwrap_or(v).to_string())
            .collect();
        self.exec_pwcompare_impl(&pw_rest, quiet, true, Some(clean_over), rest)
    }
}
