//! `[R] ml` — maximum likelihood estimation (ado `d0`/`d1`/`d1debug`/`d2`/`d2debug`/`lf`/`lf0`/`lf1`/`lf2`
//! evaluators and Mata `lf`/`lf0`/`lf1`/`lf2`/`d0`/`d1`/`d2` evaluators bridged via `$ML_M`).
//! Also includes `_get_mldiopts` and `[R] constraint` (`define`/`free`/`drop`/`list`/`dir`).

use std::cell::RefCell;
use std::rc::Rc;

use super::*;
use crate::output::print;
use crate::mata::{
    ascent_direction, is_miss, sym_neg_inv_constrained, Mat, MoptEq, MoptState, Value, MISSING,
};

type AdoMlEval = (f64, Option<Vec<f64>>, Option<Vec<f64>>);
type ObsScoreResult = Result<Option<(Vec<usize>, Vec<f64>)>, String>;

#[derive(Debug, Clone)]
pub(super) struct MlEq {
    pub name: String,
    pub depvars: Vec<String>,
    pub indepvars: Vec<String>,
    pub noconst: bool,
    pub offset: Option<String>,
    pub freeparm: bool,
}

#[derive(Debug, Clone)]
pub(super) struct MlModelState {
    pub method: String,
    pub evaluator: String,
    pub is_mata: bool,
    pub mata_handle_name: Option<String>,
    pub equations: Vec<MlEq>,
    pub col_names: Vec<String>,
    pub col_eqs: Vec<String>,
    pub b0: Vec<f64>,
    pub sample_mask: Vec<bool>,
    pub sample_var: Option<String>,
    pub weight_type: Option<String>,
    pub weight_exp: Option<String>,
    pub weight_values: Option<Vec<f64>>,
    pub vce_type: String,
    pub cluster_var: Option<String>,
    pub cluster_ids: Option<Vec<i64>>,
    pub constraints: Vec<(usize, f64)>,
    pub title: String,
    pub obs_override: Option<usize>,
    pub default_maxiter: usize,
    pub default_nolog: bool,
    pub eval_count: usize,
    pub lf0: Option<(usize, f64)>,
    pub crittype_override: Option<String>,
    pub subpop_var: Option<String>,
    pub svy_n_total: Option<usize>,
    pub svy_n_sub: Option<usize>,
    pub svy_n_strata: Option<usize>,
    pub svy_n_psu: Option<usize>,
    pub svy_pop_size: Option<f64>,
    pub svy_subpop_size: Option<f64>,
    pub svy_full_mask: Option<Vec<bool>>,
    pub svy_all_strata_psu: Option<Vec<(String, String)>>,
    pub svy_row_keys: Option<Vec<Option<(String, String)>>>,
}

#[derive(Debug, Clone, Default)]
struct MlDisplayOpts {
    coeflegend: bool,
    eform: Option<String>,
    first: bool,
    cformat: Option<String>,
}

impl MlModelState {
    fn k(&self) -> usize {
        self.col_names.len()
    }

    fn fixed_mask(&self) -> Vec<bool> {
        let mut f = vec![false; self.k()];
        for &(idx, _) in &self.constraints {
            if idx < f.len() {
                f[idx] = true;
            }
        }
        f
    }

    fn sample_indices(&self) -> Vec<usize> {
        self.sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &ok)| if ok { Some(i) } else { None })
            .collect()
    }

    fn param_index(&self, eq: &str, var: &str) -> Option<usize> {
        let var_l = var.trim();
        let eq_l = eq.trim();
        if !eq_l.is_empty() {
            for (i, (e, c)) in self.col_eqs.iter().zip(&self.col_names).enumerate() {
                if e == eq_l && c == var_l {
                    return Some(i);
                }
            }
        }
        for (i, c) in self.col_names.iter().enumerate() {
            if c == var_l {
                return Some(i);
            }
        }
        None
    }
}

/// Split top-level equation specs `(eq: ...)`, `/eq`, and trailing `[if ...] [in ...] [weight]`.
/// Returns `(eq_tokens, remainder_after_eqs)`.
fn split_ml_equations_and_tail(main: &str) -> Result<(Vec<String>, String), String> {
    let bytes = main.as_bytes();
    let n = bytes.len();
    let mut i = 0;
    let mut eqs = Vec::new();
    let mut bare_tokens = Vec::new();

    while i < n {
        while i < n && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= n {
            break;
        }
        // Stop at `if`, `in`, or `[` weight clause once we've seen at least one eq or bare token.
        let rest = &main[i..];
        if (!eqs.is_empty() || !bare_tokens.is_empty())
            && (rest.starts_with('[')
                || strip_prefix_word(rest, "if").is_some()
                || strip_prefix_word(rest, "in").is_some())
        {
            return finalize_ml_eqs(eqs, bare_tokens, rest.trim().to_string());
        }
        if bytes[i] == b'(' {
            let start = i;
            let mut depth = 0usize;
            let mut in_quote = false;
            while i < n {
                let c = bytes[i];
                if c == b'"' {
                    in_quote = !in_quote;
                } else if !in_quote {
                    if c == b'(' {
                        depth += 1;
                    } else if c == b')' {
                        depth -= 1;
                        if depth == 0 {
                            i += 1;
                            break;
                        }
                    }
                }
                i += 1;
            }
            if depth != 0 {
                return Err(rc_err(198, "unmatched '(' in ml model equation specification"));
            }
            eqs.push(main[start..i].to_string());
        } else {
            let start = i;
            while i < n && !bytes[i].is_ascii_whitespace() && bytes[i] != b'(' && bytes[i] != b'[' {
                i += 1;
            }
            let tok = &main[start..i];
            if tok.starts_with('/') && tok.len() > 1 {
                eqs.push(tok.to_string());
            } else {
                bare_tokens.push(tok.to_string());
            }
        }
    }
    finalize_ml_eqs(eqs, bare_tokens, String::new())
}

fn finalize_ml_eqs(
    mut eqs: Vec<String>,
    bare_tokens: Vec<String>,
    tail: String,
) -> Result<(Vec<String>, String), String> {
    if !bare_tokens.is_empty() {
        // Bare syntax `y x1 x2` becomes a single unnamed equation (if no parenthesized eqs given)
        // or appends to a single equation list.
        if eqs.is_empty() {
            let y = bare_tokens[0].clone();
            let xs = bare_tokens[1..].join(" ");
            eqs.push(format!("({y}: {y} = {xs})"));
        } else {
            // Treat bare tokens as trailing eq vars if they look like stray dep/indep specs.
            eqs.push(format!("({})", bare_tokens.join(" ")));
        }
    }
    if eqs.is_empty() {
        return Err(rc_err(198, "ml model: at least one equation is required"));
    }
    Ok((eqs, tail))
}

/// Evaluate a plain variable name, `c.var`, or factor indicator `#.<var>` at row `r`.
fn ml_eval_term(ds: &Dataset, r: usize, term: &str) -> Option<f64> {
    if let Ok(c) = ds.column_index(term) {
        return match ds.rows[r][c] {
            Cell::Number(x) if x.is_finite() => Some(x),
            _ => None,
        };
    }
    if let Some((op, base)) = term.split_once('.') {
        let ol = op.to_ascii_lowercase();
        let c = ds.column_index(base).ok()?;
        let xv = match ds.rows[r][c] {
            Cell::Number(x) if x.is_finite() => x,
            _ => return None,
        };
        if ol == "c" {
            return Some(xv);
        }
        if ol == "o" || ol.ends_with('o') || (ol.ends_with('b') && !ol.ends_with("bn")) {
            return Some(0.0);
        }
        let num_part = ol.strip_suffix("bn").unwrap_or(ol.as_str());
        if let Ok(lvl) = num_part.parse::<f64>() {
            return Some(if (xv - lvl).abs() == 0.0 { 1.0 } else { 0.0 });
        }
    }
    None
}

fn ml_base_var_col(ds: &Dataset, term: &str) -> Option<usize> {
    if let Ok(c) = ds.column_index(term) {
        return Some(c);
    }
    if let Some((_, base)) = term.split_once('.') {
        return ds.column_index(base).ok();
    }
    None
}

fn is_ml_base_or_omitted(term: &str) -> bool {
    if let Some((op, _)) = term.split_once('.') {
        let ol = op.to_ascii_lowercase();
        return ol == "o" || ol.ends_with('o') || (ol.ends_with('b') && !ol.ends_with("bn"));
    }
    false
}

fn parse_single_ml_eq(raw: &str, idx: usize, ds: Option<&Dataset>) -> Result<MlEq, String> {
    let s = raw.trim();
    if let Some(name) = s.strip_prefix('/') {
        let eqname = name.trim();
        if eqname.is_empty() {
            return Err(rc_err(198, "ml model: empty equation name after '/'"));
        }
        return Ok(MlEq {
            name: eqname.to_string(),
            depvars: Vec::new(),
            indepvars: Vec::new(),
            noconst: false,
            offset: None,
            freeparm: true,
        });
    }
    let inner = s
        .strip_prefix('(')
        .and_then(|t| t.strip_suffix(')'))
        .unwrap_or(s)
        .trim();
    let (body, opts_str) = split_comma(inner);
    let (eq_name, rhs_raw) = if let Some((lhs, rhs)) = body.split_once(':') {
        (lhs.trim().to_string(), rhs.trim())
    } else {
        (format!("eq{}", idx + 1), body.trim())
    };
    let (dep_part, indep_part) = if let Some((d, x)) = rhs_raw.split_once('=') {
        (d.trim(), x.trim())
    } else {
        ("", rhs_raw)
    };
    let expand_vars = |part: &str| -> Result<Vec<String>, String> {
        let toks: Vec<&str> = part.split_whitespace().collect();
        if toks.is_empty() {
            return Ok(Vec::new());
        }
        if let Some(d) = ds {
            let mut out = Vec::new();
            for t in toks {
                let tl = t.to_ascii_lowercase();
                if let Some(base) = tl.strip_prefix("i.") {
                    let orig_base = &t[2..];
                    if let Ok(col) = d.column_index(base) {
                        let mut lvls: Vec<f64> = Vec::new();
                        for row in &d.rows {
                            if let Cell::Number(x) = row[col] {
                                if x.is_finite() && !lvls.iter().any(|&l| (l - x).abs() == 0.0) {
                                    lvls.push(x);
                                }
                            }
                        }
                        lvls.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        // Skip first (base) level so the equation is full-rank.
                        for &lvl in lvls.iter().skip(1) {
                            let ls = if lvl.fract() == 0.0 {
                                format!("{}", lvl as i64)
                            } else {
                                format!("{lvl}")
                            };
                            out.push(format!("{ls}.{orig_base}"));
                        }
                        continue;
                    }
                }
                if let Some((op, base)) = t.split_once('.') {
                    let ol = op.to_ascii_lowercase();
                    if (ol.strip_suffix("bn").unwrap_or(ol.as_str()).parse::<f64>().is_ok()
                        || ol == "c")
                        && d.column_index(base).is_ok()
                    {
                        out.push(t.to_string());
                        continue;
                    }
                }
                if let Ok(cols) = expand_varlist_columns(d, t) {
                    for c in cols {
                        out.push(d.variables[c].name.clone());
                    }
                } else {
                    out.push(t.to_string());
                }
            }
            Ok(out)
        } else {
            Ok(toks.into_iter().map(|s| s.to_string()).collect())
        }
    };
    let depvars = expand_vars(dep_part)?;
    let indepvars = expand_vars(indep_part)?;
    let eq_name = if eq_name.is_empty() {
        depvars
            .first()
            .cloned()
            .unwrap_or_else(|| format!("eq{}", idx + 1))
    } else {
        eq_name
    };
    let mut noconst = false;
    let mut offset = None;
    for tok in split_option_tokens(opts_str) {
        let low = tok.to_ascii_lowercase();
        if matches!(
            low.as_str(),
            "noconstant" | "noconstan" | "noconsta" | "noconst" | "nocons" | "nocon" | "noco" | "noc"
        ) {
            noconst = true;
        } else if let Some(v) = parse_paren_option(&tok, &["offset", "offse", "offs", "off"]) {
            offset = Some(v.trim().to_string());
        } else if let Some(v) = parse_paren_option(&tok, &["exposure", "exposur", "exposu", "expos", "expo", "exp"]) {
            offset = Some(format!("ln({})", v.trim()));
        } else if !low.is_empty() {
            return Err(rc_err(198, format!("option {tok} not allowed in ml equation")));
        }
    }
    Ok(MlEq {
        name: eq_name,
        depvars,
        indepvars,
        noconst,
        offset,
        freeparm: false,
    })
}

/// Parse simple fixed-value linear constraints like `[eq]name = #` or `[eq]_cons = #` or `name = #`.
fn parse_fixed_constraint(spec: &str, state: &MlModelState) -> Option<(usize, f64)> {
    let s = spec.trim();
    let (lhs, val) = if let Some((l, r)) = s.split_once('=') {
        let v: f64 = r.trim().parse().ok()?;
        (l.trim(), v)
    } else {
        // Stata shorthand: `constraint 1 [xi]_cons` means `[xi]_cons = 0`.
        (s, 0.0)
    };
    let (eq, var) = if let Some(rest) = lhs.strip_prefix('[') {
        if let Some((e, v)) = rest.split_once(']') {
            (e.trim(), v.trim())
        } else {
            ("", lhs)
        }
    } else {
        ("", lhs)
    };
    let idx = state.param_index(eq, var)?;
    Some((idx, val))
}

impl Interpreter {
    /// Upgrade plain `"`mac'"` tokens to compound-quoted `` `"`mac'"' `` inside an `if`
    /// condition fallback (matching Stata behavior on legacy ado files like `mvmeta_lmata.ado`).
    pub(super) fn upgrade_quoted_macros_in_cond(cond: &str) -> String {
        let bytes = cond.as_bytes();
        let mut out = String::with_capacity(cond.len() + 8);
        let mut i = 0;
        while i < bytes.len() {
            if bytes[i] == b'"'
                && (i == 0 || bytes[i - 1] != b'`')
                && i + 1 < bytes.len()
                && bytes[i + 1] == b'`'
            {
                if let Some(rel_end) = cond[i + 2..].find("'\"") {
                    let name = &cond[i + 2..i + 2 + rel_end];
                    if !name.is_empty()
                        && name
                            .bytes()
                            .all(|b| b.is_ascii_alphanumeric() || b == b'_')
                    {
                        out.push_str("`\"`");
                        out.push_str(name);
                        out.push_str("'\"'");
                        i = i + 2 + rel_end + 2;
                        continue;
                    }
                }
            }
            let ch = cond[i..].chars().next().unwrap();
            out.push(ch);
            i += ch.len_utf8();
        }
        out
    }

    fn ml_emit(&self, text: &str) {
        if !self.options.quiet {
            print!("{text}");
        }
    }

    fn ml_fresh_name(&mut self, prefix: &str) -> String {
        self.temp_counter += 1;
        format!("{prefix}{}", self.temp_counter)
    }

    fn ml_eval_row_expr(&self, ds: &Dataset, row: usize, expr: &str) -> Result<Cell, String> {
        let env = self.row_env(ds, row);
        evaluate(expr, &env)
    }

    /// `[P] _get_mldiopts, <options>`: separate ML display options from remaining options.
    pub(super) fn exec_get_mldiopts(&mut self, rest: &str) -> Result<(), String> {
        let (_, opts) = split_comma(rest.trim());
        let flags = [
            "noheader", "nofootnote", "nocnsreport", "cnsreport", "notable", "nofvlabel",
            "vsquish", "nopvalues", "noomitted", "omitted", "allbaselevels", "baselevels",
            "noemptycells", "emptycells", "plus", "noskip", "showeqns", "coeflegend", "full",
            "noci", "nopv",
        ];
        let parens = [
            "level", "neq", "cformat", "pformat", "sformat", "diparm", "fvwrap", "fvwrapon",
            "lstretch", "eform", "display",
        ];
        let mut di_out = Vec::new();
        let mut rest_out = Vec::new();
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if flags.iter().any(|f| low == *f) || parse_paren_option(&tok, &parens).is_some() {
                di_out.push(tok);
            } else {
                rest_out.push(tok);
            }
        }
        self.s_results.clear();
        self.s_results
            .insert("diopts".to_string(), Cell::String(di_out.join(" ")));
        self.s_results
            .insert("options".to_string(), Cell::String(rest_out.join(" ")));
        Ok(())
    }

    /// `[R] constraint {define|get|free|drop|list|dir} ...`
    pub(super) fn exec_constraint(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, tail) = split_word(trimmed);
        let low = first.to_ascii_lowercase();
        if low == "get" {
            let num_tok = tail.trim();
            let n: usize = num_tok
                .parse()
                .map_err(|_| rc_err(198, format!("constraint: invalid constraint number '{num_tok}'")))?;
            self.r_results.clear();
            if let Some(def) = self.constraints.get(&n) {
                self.r_results.insert("defined".to_string(), Cell::Number(1.0));
                self.r_results.insert("contents".to_string(), Cell::String(def.clone()));
            } else {
                self.r_results.insert("defined".to_string(), Cell::Number(0.0));
            }
            return Ok(());
        }
        if low == "free" {
            let mut n = 1usize;
            while self.constraints.contains_key(&n) {
                n += 1;
            }
            self.r_results.clear();
            self.r_results.insert("free".to_string(), Cell::Number(n as f64));
            return Ok(());
        }
        if low == "drop" {
            let arg = tail.trim();
            if arg.eq_ignore_ascii_case("_all") || arg.eq_ignore_ascii_case("all") {
                self.constraints.clear();
            } else {
                let normalized = arg.replace(',', " ");
                for tok in normalized.split_whitespace() {
                    if let Some((a, b)) = tok.split_once('-').or_else(|| tok.split_once('/')) {
                        if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                            let (start, end) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                            for n in start..=end {
                                self.constraints.remove(&n);
                            }
                            continue;
                        }
                    }
                    if let Ok(n) = tok.parse::<usize>() {
                        self.constraints.remove(&n);
                    }
                }
            }
            return Ok(());
        }
        if low == "list" || low == "dir" || low.is_empty() {
            if !quiet {
                let mut keys: Vec<usize> = self.constraints.keys().copied().collect();
                keys.sort_unstable();
                for k in keys {
                    if let Some(def) = self.constraints.get(&k) {
                        self.ml_emit(&format!(" {k:3}:  {def}\n"));
                    }
                }
            }
            return Ok(());
        }
        let (num_tok, def_str) = if low == "define" || low == "def" || low == "de" {
            split_word(tail.trim())
        } else {
            (first, tail)
        };
        let n: usize = num_tok
            .parse()
            .map_err(|_| rc_err(198, format!("constraint: invalid constraint number '{num_tok}'")))?;
        if def_str.trim().is_empty() {
            self.constraints.remove(&n);
        } else {
            self.constraints.insert(n, def_str.trim().to_string());
        }
        Ok(())
    }

    /// `[R] ml` helper: `mleval newvar = b [, eq(#) scalar]`
    pub(super) fn exec_mleval(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let (lhs, rhs) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "mleval: '=' required"))?;
        let target = lhs.trim();
        let b_name = rhs.trim();
        let mut eq1 = 1usize;
        let mut is_scalar = false;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if low == "scalar" || low == "sca" || low == "sc" {
                is_scalar = true;
            } else if let Some(es) = parse_paren_option(&tok, &["eq"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(es.trim(), &env)? {
                    eq1 = v.max(1.0) as usize;
                }
            }
        }
        let b_mat = resolve_matrix(
            b_name,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| rc_err(111, format!("matrix {b_name} not found")))?;
        let st = self
            .ml_state
            .as_ref()
            .ok_or_else(|| rc_err(119, "ml model not defined"))?
            .clone();
        if eq1 == 0 || eq1 > st.equations.len() {
            return Err(rc_err(303, format!("equation {eq1} not found")));
        }
        let mut col_off = 0usize;
        for eq in &st.equations[..eq1 - 1] {
            col_off += eq.indepvars.len() + usize::from(!eq.noconst);
        }
        let eq = &st.equations[eq1 - 1];
        if is_scalar {
            let val = b_mat.data.get(col_off).copied().unwrap_or(0.0);
            self.scalars.insert(target.to_string(), Cell::Number(val));
            return Ok(());
        }
        let sample_idx = st.sample_indices();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let n_all = ds.row_count();
        let mut cells = vec![Cell::Missing; n_all];
        for &r in &sample_idx {
            let mut val = 0.0;
            for (j, v) in eq.indepvars.iter().enumerate() {
                if let Some(xv) = ml_eval_term(ds, r, v) {
                    val += xv * b_mat.data.get(col_off + j).copied().unwrap_or(0.0);
                }
            }
            if !eq.noconst {
                val += b_mat
                    .data
                    .get(col_off + eq.indepvars.len())
                    .copied()
                    .unwrap_or(0.0);
            }
            if let Some(off_expr) = &eq.offset {
                if let Cell::Number(ov) = self.ml_eval_row_expr(ds, r, off_expr)? {
                    val += ov;
                }
            }
            cells[r] = Cell::Number(val);
        }
        let ds_mut = self.dataset.as_mut().unwrap();
        let _ = ds_mut.drop_variable(target);
        ds_mut.add_variable(target.to_string(), VariableType::Double, cells)?;
        Ok(())
    }

    fn ml_eq_offset_and_len(st: &MlModelState, eq1: usize) -> Result<(usize, usize), String> {
        if eq1 == 0 || eq1 > st.equations.len() {
            return Err(rc_err(303, format!("equation {eq1} not found")));
        }
        let mut off = 0usize;
        for eq in &st.equations[..eq1 - 1] {
            off += eq.indepvars.len() + usize::from(!eq.noconst);
        }
        let eq = &st.equations[eq1 - 1];
        let len = eq.indepvars.len() + usize::from(!eq.noconst);
        Ok((off, len))
    }

    fn ml_helper_sample_indices(
        &self,
        ds: &Dataset,
        quals: &Qualifiers,
    ) -> Result<(Vec<usize>, Option<Vec<f64>>), String> {
        let n_all = ds.row_count();
        let mut mask = self.selected_mask(ds, quals)?;
        let weight_values = if let Some(st) = self.ml_state.as_ref() {
            if st.sample_mask.len() == n_all {
                for (r, m) in mask.iter_mut().enumerate() {
                    *m = *m && st.sample_mask[r];
                }
            } else if let Some(sv) = self.globals.get("ML_samp") {
                if let Ok(col) = ds.column_index(sv) {
                    for (r, m) in mask.iter_mut().enumerate() {
                        if *m {
                            *m = matches!(
                                ds.rows[r][col],
                                Cell::Number(x) if x != 0.0 && x.is_finite()
                            );
                        }
                    }
                }
            }
            st.weight_values.clone()
        } else {
            if let Some(sv) = self.globals.get("ML_samp") {
                if let Ok(col) = ds.column_index(sv) {
                    for (r, m) in mask.iter_mut().enumerate() {
                        if *m {
                            *m = matches!(
                                ds.rows[r][col],
                                Cell::Number(x) if x != 0.0 && x.is_finite()
                            );
                        }
                    }
                }
            }
            None
        };
        let idx: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &ok)| if ok { Some(i) } else { None })
            .collect();
        Ok((idx, weight_values))
    }

    /// `[R] ml` helper: `mlsum scalarnamelnf = exp [if] [in] [, noweight eq(#)]`
    pub(super) fn exec_mlsum(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let (lhs, rhs) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "mlsum: '=' required"))?;
        let scalar_name = lhs.trim();
        if scalar_name.is_empty() {
            return Err(rc_err(198, "mlsum: scalar name required"));
        }
        let (expr_str, quals) = split_qualifiers(rhs.trim())?;
        if expr_str.trim().is_empty() {
            return Err(rc_err(198, "mlsum: expression required"));
        }
        let mut noweight = false;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if matches!(
                low.as_str(),
                "noweight" | "noweigh" | "noweig" | "nowei" | "nowe" | "now"
            ) {
                noweight = true;
            } else if parse_paren_option(&tok, &["eq"]).is_some() {
                // accepted optional eq() qualifier
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("mlsum: option {tok} not allowed")));
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (sample_idx, weight_values) = self.ml_helper_sample_indices(ds, &quals)?;
        let mut total = 0.0;
        let mut has_missing = false;
        for &r in &sample_idx {
            let w = if noweight {
                1.0
            } else {
                weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0)
            };
            match self.ml_eval_row_expr(ds, r, &expr_str)? {
                Cell::Number(x) if x.is_finite() => total += w * x,
                _ => {
                    has_missing = true;
                    break;
                }
            }
        }
        let result = if has_missing || !total.is_finite() {
            Cell::Missing
        } else {
            Cell::Number(total)
        };
        self.scalars.insert(scalar_name.to_string(), result);
        Ok(())
    }

    /// `[R] ml` helper: `mlvecsum scalarnamelnf rowvecname = exp [if] [in] [, eq(#)]`
    pub(super) fn exec_mlvecsum(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let (lhs, rhs) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "mlvecsum: '=' required"))?;
        let lhs_toks: Vec<&str> = lhs.split_whitespace().collect();
        if lhs_toks.len() < 2 {
            return Err(rc_err(
                198,
                "mlvecsum: scalar name and row vector name required",
            ));
        }
        let lnf_name = lhs_toks[0];
        let vec_name = lhs_toks[1];
        let (expr_str, quals) = split_qualifiers(rhs.trim())?;
        if expr_str.trim().is_empty() {
            return Err(rc_err(198, "mlvecsum: expression required"));
        }
        let mut eq1 = 1usize;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if let Some(es) = parse_paren_option(&tok, &["eq"]) {
                let env = self.scalar_env();
                match evaluate(es.trim(), &env)? {
                    Cell::Number(v) if v.is_finite() && v >= 1.0 => eq1 = v.round() as usize,
                    _ => return Err(rc_err(198, format!("mlvecsum: invalid eq({es})"))),
                }
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("mlvecsum: option {tok} not allowed")));
            }
        }
        let st = self
            .ml_state
            .as_ref()
            .ok_or_else(|| rc_err(119, "ml model not defined"))?
            .clone();
        let (col_off, k_eq) = Self::ml_eq_offset_and_len(&st, eq1)?;
        let eq = &st.equations[eq1 - 1];
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (sample_idx, weight_values) = self.ml_helper_sample_indices(ds, &quals)?;
        let mut g = vec![0.0; k_eq];
        let mut has_missing = false;
        for &r in &sample_idx {
            let w = weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
            match self.ml_eval_row_expr(ds, r, &expr_str)? {
                Cell::Number(e) if e.is_finite() => {
                    let we = w * e;
                    for (j, v) in eq.indepvars.iter().enumerate() {
                        if let Some(xv) = ml_eval_term(ds, r, v) {
                            g[j] += we * xv;
                        }
                    }
                    if !eq.noconst {
                        g[eq.indepvars.len()] += we;
                    }
                }
                _ => {
                    has_missing = true;
                    break;
                }
            }
        }
        if has_missing {
            self.scalars.insert(lnf_name.to_string(), Cell::Missing);
            g.fill(MISSING);
        }
        let mat = StataMatrix {
            rows: 1,
            cols: k_eq,
            data: g,
            row_names: vec!["y1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: st.col_names[col_off..col_off + k_eq].to_vec(),
            col_eqs: st.col_eqs[col_off..col_off + k_eq].to_vec(),
        };
        self.matrices.insert(vec_name.to_string(), mat);
        Ok(())
    }

    /// `[R] ml` helper: `mlmatsum scalarnamelnf matrixname = exp [if] [in] [, eq(#i[, #j])]`
    pub(super) fn exec_mlmatsum(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let (lhs, rhs) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "mlmatsum: '=' required"))?;
        let lhs_toks: Vec<&str> = lhs.split_whitespace().collect();
        if lhs_toks.len() < 2 {
            return Err(rc_err(
                198,
                "mlmatsum: scalar name and matrix name required",
            ));
        }
        let lnf_name = lhs_toks[0];
        let mat_name = lhs_toks[1];
        let (expr_str, quals) = split_qualifiers(rhs.trim())?;
        if expr_str.trim().is_empty() {
            return Err(rc_err(198, "mlmatsum: expression required"));
        }
        let mut eq1 = 1usize;
        let mut eq2 = 1usize;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if let Some(es) = parse_paren_option(&tok, &["eq"]) {
                let parts: Vec<&str> = es.split(',').map(str::trim).collect();
                let env = self.scalar_env();
                let parse_eq = |s: &str| -> Result<usize, String> {
                    match evaluate(s, &env)? {
                        Cell::Number(v) if v.is_finite() && v >= 1.0 => Ok(v.round() as usize),
                        _ => Err(rc_err(198, format!("mlmatsum: invalid eq({es})"))),
                    }
                };
                match parts.as_slice() {
                    [a] => {
                        let i = parse_eq(a)?;
                        eq1 = i;
                        eq2 = i;
                    }
                    [a, b] => {
                        eq1 = parse_eq(a)?;
                        eq2 = parse_eq(b)?;
                    }
                    _ => return Err(rc_err(198, format!("mlmatsum: invalid eq({es})"))),
                }
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("mlmatsum: option {tok} not allowed")));
            }
        }
        let st = self
            .ml_state
            .as_ref()
            .ok_or_else(|| rc_err(119, "ml model not defined"))?
            .clone();
        let (off1, k1) = Self::ml_eq_offset_and_len(&st, eq1)?;
        let (off2, k2) = Self::ml_eq_offset_and_len(&st, eq2)?;
        let e1 = &st.equations[eq1 - 1];
        let e2 = &st.equations[eq2 - 1];
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (sample_idx, weight_values) = self.ml_helper_sample_indices(ds, &quals)?;
        let mut h = vec![0.0; k1 * k2];
        let mut x1 = vec![0.0; k1];
        let mut x2 = vec![0.0; k2];
        let mut has_missing = false;
        for &r in &sample_idx {
            let w = weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
            match self.ml_eval_row_expr(ds, r, &expr_str)? {
                Cell::Number(e) if e.is_finite() => {
                    let we = w * e;
                    for (a, v) in e1.indepvars.iter().enumerate() {
                        x1[a] = ml_eval_term(ds, r, v).unwrap_or(0.0);
                    }
                    if !e1.noconst {
                        x1[e1.indepvars.len()] = 1.0;
                    }
                    for (b, v) in e2.indepvars.iter().enumerate() {
                        x2[b] = ml_eval_term(ds, r, v).unwrap_or(0.0);
                    }
                    if !e2.noconst {
                        x2[e2.indepvars.len()] = 1.0;
                    }
                    for a in 0..k1 {
                        let wex1 = we * x1[a];
                        for b in 0..k2 {
                            h[a * k2 + b] += wex1 * x2[b];
                        }
                    }
                }
                _ => {
                    has_missing = true;
                    break;
                }
            }
        }
        if has_missing {
            self.scalars.insert(lnf_name.to_string(), Cell::Missing);
            h.fill(MISSING);
        } else if eq1 == eq2 {
            for a in 0..k1 {
                for b in (a + 1)..k1 {
                    let avg = 0.5 * (h[a * k1 + b] + h[b * k1 + a]);
                    h[a * k1 + b] = avg;
                    h[b * k1 + a] = avg;
                }
            }
        }
        let mat = StataMatrix {
            rows: k1,
            cols: k2,
            data: h,
            row_names: st.col_names[off1..off1 + k1].to_vec(),
            row_eqs: st.col_eqs[off1..off1 + k1].to_vec(),
            col_names: st.col_names[off2..off2 + k2].to_vec(),
            col_eqs: st.col_eqs[off2..off2 + k2].to_vec(),
        };
        self.matrices.insert(mat_name.to_string(), mat);
        Ok(())
    }

    pub(super) fn exec_ml(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_token, after_sub) = split_word(trimmed);
        let (sub_raw, tail) = if let Some(stripped) = sub_token.strip_suffix(',') {
            (stripped, format!(", {after_sub}"))
        } else {
            (sub_token, after_sub.to_string())
        };
        let tail = tail.as_str();
        let sub = sub_raw.to_ascii_lowercase();
        match sub.as_str() {
            "mod" | "mode" | "model" => self.exec_ml_model(tail, quiet),
            "ini" | "init" => self.exec_ml_init(tail),
            "max" | "maxi" | "maxim" | "maximi" | "maximiz" | "maximize" => {
                self.exec_ml_maximize(tail, quiet)
            }
            "di" | "dis" | "disp" | "displ" | "displa" | "display" => {
                self.exec_ml_display(tail, quiet)
            }
            "q" | "qu" | "que" | "quer" | "query" => self.exec_ml_query(quiet),
            "cl" | "cle" | "clea" | "clear" => {
                self.clear_ml_state();
                Ok(())
            }
            "che" | "chec" | "check" => self.exec_ml_check(quiet),
            "cou" | "coun" | "count" => {
                let is_clear = tail.trim().eq_ignore_ascii_case("clear");
                if let Some(count) = self.ml_state.as_ref().map(|s| s.eval_count) {
                    if !quiet {
                        self.ml_emit(&format!("  {count} evaluations\n"));
                    }
                    if is_clear {
                        if let Some(st) = self.ml_state.as_mut() {
                            st.eval_count = 0;
                        }
                    }
                }
                Ok(())
            }
            "se" | "sea" | "sear" | "searc" | "search" => Ok(()),
            "rep" | "repo" | "repor" | "report" => self.exec_ml_report(quiet),
            "foo" | "foot" | "footn" | "footno" | "footnot" | "footnote" => {
                self.exec_ml_footnote(quiet)
            }
            "sc" | "sco" | "scor" | "score" => self.exec_ml_score(tail, quiet),
            other => Err(subcommand_err("ml", other)),
        }
    }

    fn clear_ml_state(&mut self) {
        if let Some(st) = self.ml_state.take() {
            if let Some(name) = st.mata_handle_name {
                if let Some(mata) = self.mata.as_mut() {
                    mata.remove_global(&name);
                }
            }
            if let Some(sv) = st.sample_var {
                if let Some(ds) = self.dataset.as_mut() {
                    let _ = ds.drop_variable(&sv);
                }
            }
        }
        self.globals.remove("ML_M");
        self.globals.remove("ML_samp");
        for i in 1..=16 {
            self.globals.remove(&format!("ML_y{i}"));
        }
    }

    fn exec_ml_model(&mut self, tail: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(tail.trim());
        let (method_raw, after_method) = split_word(main.trim());
        let method = method_raw.to_ascii_lowercase();
        if !matches!(
            method.as_str(),
            "lf" | "lf0" | "lf1" | "lf2" | "d0" | "d1" | "d1debug" | "d2" | "d2debug"
        ) {
            return Err(rc_err(
                198,
                format!("ml model: evaluator type '{method_raw}' is not supported"),
            ));
        }
        let (eval_raw, after_eval) = split_word(after_method.trim());
        if eval_raw.is_empty() {
            return Err(rc_err(198, "ml model: evaluator program or Mata function required"));
        }
        let is_mata = eval_raw.ends_with("()");
        let evaluator = eval_raw.strip_suffix("()").unwrap_or(eval_raw).to_string();
        let (eq_raws, eq_tail) = split_ml_equations_and_tail(after_eval)?;
        let (eq_tail_no_w, weight_spec) = split_weight_clause(&eq_tail)?;
        let (_, quals) = split_qualifiers(&eq_tail_no_w)?;

        let equations: Vec<MlEq> = eq_raws
            .iter()
            .enumerate()
            .map(|(i, raw)| parse_single_ml_eq(raw, i, self.dataset.as_ref()))
            .collect::<Result<Vec<_>, _>>()?;

        // Parse options
        let mut missing_ok = false;
        let mut vce_type = "oim".to_string();
        let mut vce_specified = false;
        let mut cluster_var: Option<String> = None;
        let mut title = String::new();
        let mut obs_override: Option<usize> = None;
        let mut init_opt: Option<String> = None;
        let mut do_maximize = false;
        let mut nooutput = false;
        let mut nolog = false;
        let mut noclear = false;
        let mut maxiter = 16000usize;
        let mut constraint_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;
        let mut lf0: Option<(usize, f64)> = None;
        let mut continue_opt = false;
        let mut crittype_opt: Option<String> = None;
        let mut svy_opt = false;
        let mut subpop_var: Option<String> = None;

        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if low == "missing" || low == "missin" || low == "missi" {
                missing_ok = true;
            } else if low == "maximize" || low == "maximiz" || low == "maximi" || low == "maxim" || low == "max" {
                do_maximize = true;
            } else if low == "nooutput" || low == "nooutpu" || low == "nooutp" || low == "noout" {
                nooutput = true;
            } else if low == "nolog" || low == "nolo" || low == "nol" {
                nolog = true;
            } else if low == "log" {
                nolog = false;
            } else if low == "noclear" {
                noclear = true;
            } else if low == "svy" {
                svy_opt = true;
            } else if let Some(sp) = parse_paren_option(&tok, &["subpop", "sub"]) {
                let sv = sp.trim().to_string();
                if sv.is_empty() {
                    return Err(rc_err(198, "ml model: subpop() requires a variable name"));
                }
                subpop_var = Some(sv);
            } else if matches!(low.as_str(), "r" | "ro" | "rob" | "robu" | "robus" | "robust") {
                vce_type = "robust".to_string();
                vce_specified = true;
            } else if let Some(cl) = parse_paren_option(&tok, &["cluster", "cl", "clu", "clus", "clust", "cluste"]) {
                let cv = cl.trim().to_string();
                if !cv.is_empty() {
                    vce_type = "cluster".to_string();
                    cluster_var = Some(cv);
                    vce_specified = true;
                }
            } else if let Some(vc) = parse_paren_option(&tok, &["vce"]) {
                let (vt, va) = split_word(vc.trim());
                let vtl = vt.to_ascii_lowercase();
                vce_specified = true;
                if matches!(vtl.as_str(), "r" | "ro" | "rob" | "robu" | "robus" | "robust") {
                    vce_type = "robust".to_string();
                } else if matches!(vtl.as_str(), "cl" | "clu" | "clus" | "clust" | "cluste" | "cluster") {
                    vce_type = "cluster".to_string();
                    cluster_var = Some(va.trim().to_string());
                } else if !vtl.is_empty() {
                    vce_type = vtl;
                }
            } else if let Some(t) = parse_paren_option(&tok, &["title", "titl", "tit", "ti"]) {
                title = strip_quotes(t.trim()).to_string();
            } else if let Some(o) = parse_paren_option(&tok, &["obs"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(o.trim(), &env)? {
                    obs_override = Some(v.round() as usize);
                }
            } else if let Some(in_s) = parse_paren_option(&tok, &["init", "from"]) {
                init_opt = Some(in_s.trim().to_string());
            } else if let Some(it_s) = parse_paren_option(&tok, &["iterate", "iterat", "itera", "iter"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(it_s.trim(), &env)? {
                    maxiter = v.max(0.0) as usize;
                }
            } else if let Some(c_s) = parse_paren_option(&tok, &["constraints", "constrain", "constr", "const", "cons"]) {
                let c_trim = c_s.trim();
                if !c_trim.is_empty() {
                    constraint_opt = Some(c_trim.to_string());
                }
            } else if let Some(lv) = parse_paren_option(&tok, &["level", "lev"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(lv.trim(), &env)? {
                    level_opt = Some(v);
                }
            } else if matches!(low.as_str(), "continue" | "cont" | "conti" | "contin" | "continu") {
                continue_opt = true;
            } else if let Some(lf0_s) = parse_paren_option(&tok, &["lf0"]) {
                let toks: Vec<&str> = lf0_s.split_whitespace().collect();
                if toks.len() != 2 {
                    return Err(rc_err(198, "ml model: lf0() requires #k #ll"));
                }
                let env = self.scalar_env();
                let k0 = match evaluate(toks[0], &env)? {
                    Cell::Number(v) if v.is_finite() && v >= 0.0 => v.round() as usize,
                    _ => return Err(rc_err(198, "ml model: invalid #k in lf0()")),
                };
                let ll0 = match evaluate(toks[1], &env)? {
                    Cell::Number(v) if v.is_finite() => v,
                    _ => return Err(rc_err(198, "ml model: invalid #ll in lf0()")),
                };
                lf0 = Some((k0, ll0));
            } else if let Some(ct) = parse_paren_option(&tok, &["crittype", "crittyp", "critty", "critt", "crit"]) {
                let s = strip_quotes(ct.trim()).trim().to_string();
                if !s.is_empty() {
                    crittype_opt = Some(s);
                }
            } else if matches!(
                low.as_str(),
                "collinear" | "nopreserve" | "nocnsnotes" | "nocnsnote" | "difficult" | "diff"
                    | "trace" | "gradient" | "grad" | "showstep" | "hessian" | "hess"
                    | "shownrtolerance" | "shownrtol" | "nonrtolerance" | "nonrtol"
                    | "qtolerance" | "qtol" | "nodots" | "dots" | "waldtest"
                    | "constraints()" | "init()" | "vce()" | "title()"
                    | "negh" | "lrtest" | "nolrtest"
                    | "nofootnote" | "noheader" | "nocnsreport" | "cnsreport"
            ) || parse_paren_option(
                &tok,
                &[
                    "technique", "tech", "tolerance", "tol", "ltolerance", "ltol",
                    "nrtolerance", "nrtol", "gtolerance", "gtol", "search", "repeat",
                    "waldtest", "wald", "diparm", "neq",
                    "p", "deriv", "score", "scores", "moptobj", "cformat", "pformat", "sformat",
                ],
            )
            .is_some()
            {
                // accepted standard ml bookkeeping / display options
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("ml model: option {tok} not allowed")));
            }
        }

        if subpop_var.is_some() && !svy_opt {
            return Err(rc_err(198, "subpop() requires the svy option"));
        }
        let svy_design_opt = if svy_opt {
            if weight_spec.is_some() {
                return Err(rc_err(198, "weights not allowed with svy"));
            }
            if vce_specified {
                return Err(rc_err(198, "vce() not allowed with svy"));
            }
            if matches!(method.as_str(), "d0" | "d1" | "d2" | "d1debug" | "d2debug") {
                return Err(rc_err(
                    198,
                    format!("svy is not allowed with method {method}"),
                ));
            }
            let d = self
                .svy_design
                .clone()
                .ok_or_else(|| rc_err(119, "data not set up for svy, use svyset"))?;
            vce_type = "linearized".to_string();
            Some(d)
        } else {
            None
        };

        if method == "d0" && (vce_type == "robust" || vce_type == "cluster") {
            return Err(rc_err(
                198,
                format!("vce({vce_type}) is not allowed with method d0"),
            ));
        }

        if continue_opt {
            let ll0 = self
                .e_results
                .get("ll")
                .and_then(Cell::as_number)
                .filter(|v| v.is_finite())
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let k0 = self
                .e_results
                .get("rank")
                .or_else(|| self.e_results.get("k"))
                .and_then(Cell::as_number)
                .map(|v| v.round().max(0.0) as usize)
                .unwrap_or(0);
            lf0 = Some((k0, ll0));
        }

        // Clear any previous ml state
        self.clear_ml_state();

        // Build sample mask from dataset
        let ds_ref = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let n_all = ds_ref.row_count();
        let mut mask = self.selected_mask(ds_ref, &quals)?;
        let mut weight_values: Option<Vec<f64>> = None;
        let mut weight_type: Option<String> = None;
        let mut weight_exp: Option<String> = None;
        if let Some((wk, wexpr)) = weight_spec {
            let wt = match wk {
                WeightKind::FWeight => "fweight",
                WeightKind::AWeight => "aweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            weight_type = Some(wt.to_string());
            weight_exp = Some(format!("={wexpr}"));
            let mut wvals = vec![0.0; n_all];
            for r in 0..n_all {
                if !mask[r] {
                    continue;
                }
                match self.ml_eval_row_expr(ds_ref, r, &wexpr)? {
                    Cell::Number(x) if x.is_finite() && x >= 0.0 => wvals[r] = x,
                    _ => mask[r] = false,
                }
            }
            weight_values = Some(wvals);
        }
        let mut svy_n_total: Option<usize> = None;
        let mut svy_n_sub: Option<usize> = None;
        let mut svy_n_strata: Option<usize> = None;
        let mut svy_n_psu: Option<usize> = None;
        let mut svy_pop_size: Option<f64> = None;
        let mut svy_subpop_size: Option<f64> = None;
        let mut svy_full_mask: Option<Vec<bool>> = None;
        let mut svy_all_strata_psu: Option<Vec<(String, String)>> = None;
        let mut svy_row_keys: Option<Vec<Option<(String, String)>>> = None;

        if let Some(ref design) = svy_design_opt {
            let psu_col = match design.psu.as_deref() {
                Some(v) if v != "_n" => Some(ds_ref.column_index(v)?),
                _ => None,
            };
            let strata_col = match design.strata.as_deref() {
                Some(v) => Some(ds_ref.column_index(v)?),
                None => None,
            };
            let stage_weights: Vec<String> = {
                let sw: Vec<String> = design
                    .stages
                    .iter()
                    .filter_map(|st| st.weight.clone())
                    .collect();
                if !sw.is_empty() {
                    sw
                } else if let Some(ref pw) = design.pweight {
                    vec![pw.clone()]
                } else {
                    Vec::new()
                }
            };
            let mut pw_cols = Vec::with_capacity(stage_weights.len());
            for wn in &stage_weights {
                pw_cols.push(ds_ref.column_index(wn)?);
            }
            let sub_col = match &subpop_var {
                Some(v) => Some(ds_ref.column_index(v)?),
                None => None,
            };

            let mut wvals = vec![1.0; n_all];
            if !stage_weights.is_empty() {
                weight_type = Some("pweight".to_string());
                weight_exp = Some(format!("={}", stage_weights.join("*")));
            }
            for (r, m) in mask.iter_mut().enumerate().take(n_all) {
                if !*m {
                    continue;
                }
                let mut bad_w = false;
                for &wc in &pw_cols {
                    match ds_ref.rows[r][wc].as_number() {
                        Some(x) if x.is_finite() && x > 0.0 => wvals[r] *= x,
                        _ => {
                            bad_w = true;
                            break;
                        }
                    }
                }
                if bad_w {
                    *m = false;
                    continue;
                }
                if let Some(sc) = strata_col {
                    if ds_ref.rows[r][sc].is_missing() {
                        *m = false;
                        continue;
                    }
                }
                if let Some(pc) = psu_col {
                    if ds_ref.rows[r][pc].is_missing() {
                        *m = false;
                        continue;
                    }
                }
                if let Some(sbc) = sub_col {
                    if ds_ref.rows[r][sbc].is_missing() {
                        *m = false;
                        continue;
                    }
                }
            }
            weight_values = Some(wvals.clone());

            let mut full_mask = mask.clone();
            let mut est_mask = mask.clone();
            if let Some(sbc) = sub_col {
                for (r, flag) in est_mask.iter_mut().enumerate() {
                    if *flag {
                        let in_sub = matches!(ds_ref.rows[r][sbc].as_number(), Some(v) if v != 0.0);
                        if !in_sub {
                            *flag = false;
                        }
                    }
                }
            }
            if !missing_ok {
                for eq in &equations {
                    for v in eq.depvars.iter().chain(eq.indepvars.iter()) {
                        let col = ml_base_var_col(ds_ref, v)
                            .ok_or_else(|| rc_err(111, format!("variable {v} not found")))?;
                        for r in 0..n_all {
                            if est_mask[r]
                                && !matches!(ds_ref.rows[r][col], Cell::Number(x) if x.is_finite())
                            {
                                est_mask[r] = false;
                                full_mask[r] = false;
                            }
                        }
                    }
                    if let Some(off) = &eq.offset {
                        for r in 0..n_all {
                            if est_mask[r]
                                && !matches!(self.ml_eval_row_expr(ds_ref, r, off)?, Cell::Number(x) if x.is_finite())
                            {
                                est_mask[r] = false;
                                full_mask[r] = false;
                            }
                        }
                    }
                }
            }

            let svy_key = |c: &Cell| -> String {
                match c {
                    Cell::Number(x) => {
                        let v = if *x == 0.0 { 0.0 } else { *x };
                        format!("n:{}", v.to_bits())
                    }
                    Cell::String(s) => format!("s:{s}"),
                    _ => "m".to_string(),
                }
            };
            let mut all_pairs: Vec<(String, String)> = Vec::new();
            let mut row_keys: Vec<Option<(String, String)>> = vec![None; n_all];
            let mut strata_set: std::collections::HashSet<String> =
                std::collections::HashSet::new();
            let mut psu_set: std::collections::HashSet<(String, String)> =
                std::collections::HashSet::new();
            let mut pop = 0.0;
            let mut sub_pop = 0.0;
            let mut n_tot = 0usize;
            let mut n_sub = 0usize;
            for r in 0..n_all {
                if !full_mask[r] {
                    continue;
                }
                let sk = strata_col
                    .map(|c| svy_key(&ds_ref.rows[r][c]))
                    .unwrap_or_else(|| "1".to_string());
                let pk = psu_col
                    .map(|c| svy_key(&ds_ref.rows[r][c]))
                    .unwrap_or_else(|| r.to_string());
                strata_set.insert(sk.clone());
                psu_set.insert((sk.clone(), pk.clone()));
                all_pairs.push((sk.clone(), pk.clone()));
                row_keys[r] = Some((sk, pk));
                pop += wvals[r];
                n_tot += 1;
                if est_mask[r] {
                    sub_pop += wvals[r];
                    n_sub += 1;
                }
            }
            mask = est_mask;
            svy_n_total = Some(n_tot);
            if sub_col.is_some() {
                svy_n_sub = Some(n_sub);
                svy_subpop_size = Some(sub_pop);
            }
            svy_n_strata = Some(strata_set.len());
            svy_n_psu = Some(psu_set.len());
            svy_pop_size = Some(pop);
            svy_full_mask = Some(full_mask);
            svy_all_strata_psu = Some(all_pairs);
            svy_row_keys = Some(row_keys);
        } else if !missing_ok {
            for eq in &equations {
                for v in eq.depvars.iter().chain(eq.indepvars.iter()) {
                    let col = ml_base_var_col(ds_ref, v)
                        .ok_or_else(|| rc_err(111, format!("variable {v} not found")))?;
                    for (r, m) in mask.iter_mut().enumerate().take(n_all) {
                        if *m && !matches!(ds_ref.rows[r][col], Cell::Number(x) if x.is_finite()) {
                            *m = false;
                        }
                    }
                }
                if let Some(off) = &eq.offset {
                    for (r, m) in mask.iter_mut().enumerate().take(n_all) {
                        if *m && !matches!(self.ml_eval_row_expr(ds_ref, r, off)?, Cell::Number(x) if x.is_finite()) {
                            *m = false;
                        }
                    }
                }
            }
        }
        if let Some(cv) = &cluster_var {
            let col = ds_ref.column_index(cv)?;
            for (r, m) in mask.iter_mut().enumerate().take(n_all) {
                if *m && ds_ref.rows[r][col].is_missing() {
                    *m = false;
                }
            }
        }
        let sample_idx: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &ok)| if ok { Some(i) } else { None })
            .collect();
        if sample_idx.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        // Cluster ids over sample rows
        let cluster_ids: Option<Vec<i64>> = if let Some(cv) = &cluster_var {
            let col = ds_ref.column_index(cv)?;
            let mut map: std::collections::HashMap<String, i64> = std::collections::HashMap::new();
            let mut next_id = 1i64;
            let mut ids = Vec::with_capacity(sample_idx.len());
            for &r in &sample_idx {
                let key = match &ds_ref.rows[r][col] {
                    Cell::Number(x) => format!("n:{x}"),
                    Cell::String(s) => format!("s:{s}"),
                    _ => "m".to_string(),
                };
                let id = *map.entry(key).or_insert_with(|| {
                    let v = next_id;
                    next_id += 1;
                    v
                });
                ids.push(id);
            }
            Some(ids)
        } else {
            None
        };

        // Build parameter stripe names
        let mut col_names = Vec::new();
        let mut col_eqs = Vec::new();
        for eq in &equations {
            for x in &eq.indepvars {
                col_eqs.push(eq.name.clone());
                col_names.push(x.clone());
            }
            if !eq.noconst {
                col_eqs.push(eq.name.clone());
                col_names.push("_cons".to_string());
            }
        }
        let k = col_names.len();
        if k == 0 {
            return Err(rc_err(198, "ml model: no parameters to estimate"));
        }

        // Create `$ML_samp` marker variable in the dataset
        let samp_name = self.ml_fresh_name("__ml_samp");
        let samp_cells: Vec<Cell> = mask
            .iter()
            .map(|&ok| Cell::Number(if ok { 1.0 } else { 0.0 }))
            .collect();
        if let Some(ds_mut) = self.dataset.as_mut() {
            ds_mut.add_variable(samp_name.clone(), VariableType::Byte, samp_cells)?;
        }
        self.globals.insert("ML_samp".to_string(), samp_name.clone());

        // Set `$ML_y1`, `$ML_y2`, ... globals (one per depvar across all equations)
        let mut y_idx = 1usize;
        for eq in &equations {
            for dv in &eq.depvars {
                self.globals.insert(format!("ML_y{y_idx}"), dv.clone());
                y_idx += 1;
            }
        }

        let mut ml_st = MlModelState {
            method: method.clone(),
            evaluator: evaluator.clone(),
            is_mata,
            mata_handle_name: None,
            equations,
            col_names,
            col_eqs,
            b0: vec![0.0; k],
            sample_mask: mask,
            sample_var: Some(samp_name),
            weight_type,
            weight_exp,
            weight_values,
            vce_type,
            cluster_var,
            cluster_ids,
            constraints: Vec::new(),
            title,
            obs_override,
            default_maxiter: maxiter,
            default_nolog: nolog,
            eval_count: 0,
            lf0,
            crittype_override: crittype_opt,
            subpop_var,
            svy_n_total,
            svy_n_sub,
            svy_n_strata,
            svy_n_psu,
            svy_pop_size,
            svy_subpop_size,
            svy_full_mask,
            svy_all_strata_psu,
            svy_row_keys,
        };

        // Parse constraints if given
        if let Some(cs) = constraint_opt {
            for tok in cs.split_whitespace() {
                if let Ok(cid) = tok.parse::<usize>() {
                    if let Some(def) = self.constraints.get(&cid) {
                        if let Some((idx, val)) = parse_fixed_constraint(def, &ml_st) {
                            ml_st.constraints.push((idx, val));
                            ml_st.b0[idx] = val;
                        }
                    }
                }
            }
        }

        // If Mata evaluator, create MoptState handle and bind `$ML_M`
        if is_mata {
            let ns = sample_idx.len();
            let ds = self.dataset.as_ref().unwrap();
            let mut m_eqs = Vec::with_capacity(ml_st.equations.len());
            for eq in &ml_st.equations {
                let depvar = if eq.depvars.is_empty() {
                    Some(Mat::filled(ns, 0, 0.0))
                } else {
                    let cols: Vec<usize> = eq
                        .depvars
                        .iter()
                        .map(|v| ds.column_index(v))
                        .collect::<Result<_, _>>()?;
                    let mut d = Vec::with_capacity(ns * cols.len());
                    for &r in &sample_idx {
                        for &c in &cols {
                            d.push(match ds.rows[r][c] {
                                Cell::Number(x) => x,
                                _ => MISSING,
                            });
                        }
                    }
                    Some(Mat { r: ns, c: cols.len(), d })
                };
                let indep = if eq.indepvars.is_empty() {
                    Some(Mat::filled(ns, 0, 0.0))
                } else {
                    let mut d = Vec::with_capacity(ns * eq.indepvars.len());
                    for &r in &sample_idx {
                        for v in &eq.indepvars {
                            d.push(ml_eval_term(ds, r, v).unwrap_or(MISSING));
                        }
                    }
                    Some(Mat { r: ns, c: eq.indepvars.len(), d })
                };
                let offset = if let Some(off_expr) = &eq.offset {
                    let mut od = Vec::with_capacity(ns);
                    for &r in &sample_idx {
                        od.push(match self.ml_eval_row_expr(ds, r, off_expr)? {
                            Cell::Number(x) => x,
                            _ => MISSING,
                        });
                    }
                    Some(Mat::col(od))
                } else {
                    None
                };
                m_eqs.push(MoptEq {
                    name: eq.name.clone(),
                    depvar,
                    indep,
                    noconst: eq.noconst,
                    offset,
                    b0: None,
                });
            }
            let weight = ml_st.weight_values.as_ref().map(|wv| {
                Mat::col(sample_idx.iter().map(|&r| wv[r]).collect())
            });
            let handle = Rc::new(RefCell::new(MoptState {
                evaluator: Some(evaluator),
                etype: method,
                eqs: m_eqs,
                n_obs: ns,
                weight,
                weight_type: ml_st.weight_type.clone().unwrap_or_default(),
                vce_type: ml_st.vce_type.clone(),
                cluster_ids: ml_st.cluster_ids.clone(),
                constraints: ml_st.constraints.clone(),
                maxiter,
                ptol: 1e-6,
                vtol: 1e-7,
                nrtol: 1e-5,
                ..Default::default()
            }));
            let hname = self.ml_fresh_name("ML_M_");
            let mata = self.mata.get_or_insert_with(crate::mata::Mata::new);
            mata.set_global(&hname, Value::Opt(handle));
            self.globals.insert("ML_M".to_string(), hname.clone());
            ml_st.mata_handle_name = Some(hname);
        }

        self.ml_state = Some(ml_st);

        if let Some(init_s) = init_opt {
            self.exec_ml_init(&init_s)?;
        }
        if do_maximize {
            let mut max_opts = Vec::new();
            if nooutput {
                max_opts.push("nooutput".to_string());
            }
            if nolog {
                max_opts.push("nolog".to_string());
            }
            if noclear {
                max_opts.push("noclear".to_string());
            }
            if let Some(lv) = level_opt {
                max_opts.push(format!("level({lv})"));
            }
            let max_cmd = if max_opts.is_empty() {
                String::new()
            } else {
                format!(", {}", max_opts.join(" "))
            };
            self.exec_ml_maximize(&max_cmd, quiet)?;
        }
        Ok(())
    }

    fn exec_ml_init(&mut self, tail: &str) -> Result<(), String> {
        let (main, opts) = split_comma(tail.trim());
        let mut copy = false;
        let mut skip = false;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if low == "copy" || low == "cop" || low == "co" {
                copy = true;
            } else if low == "skip" || low == "ski" || low == "sk" {
                skip = true;
            }
        }
        let main = main.trim();
        let st = self
            .ml_state
            .as_mut()
            .ok_or_else(|| rc_err(119, "ml model not defined"))?;
        if main.is_empty() {
            return Ok(());
        }
        // Check if `main` contains `=` assignments (e.g. `x=1 /sigma=0.5`)
        if main.contains('=') {
            for tok in main.split_whitespace() {
                if let Some((lhs, rhs)) = tok.split_once('=') {
                    let val: f64 = rhs
                        .trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("ml init: invalid value '{rhs}'")))?;
                    let lhs = lhs.trim();
                    let (eq, var) = if let Some(rest) = lhs.strip_prefix('[') {
                        rest.split_once(']').unwrap_or(("", rest))
                    } else if let Some(rest) = lhs.strip_prefix('/') {
                        (rest, "_cons")
                    } else if let Some((e, v)) = lhs.split_once(':') {
                        (e, v)
                    } else {
                        ("", lhs)
                    };
                    if let Some(idx) = st.param_index(eq, var) {
                        st.b0[idx] = val;
                    } else if !skip {
                        return Err(rc_err(111, format!("parameter {lhs} not found")));
                    }
                }
            }
        } else {
            let toks: Vec<&str> = main.split_whitespace().collect();
            let parsed_nums: Option<Vec<f64>> = if !toks.is_empty() {
                toks.iter()
                    .map(|t| t.parse::<f64>().ok().filter(|v| v.is_finite()))
                    .collect()
            } else {
                None
            };
            if let Some(nums) = parsed_nums {
                if nums.len() != st.k() && !skip {
                    return Err(rc_err(
                        503,
                        format!(
                            "ml init: initial value vector has {} elements, expected {}",
                            nums.len(),
                            st.k()
                        ),
                    ));
                }
                for (i, v) in nums.into_iter().take(st.k()).enumerate() {
                    st.b0[i] = v;
                }
            } else {
                // Matrix name
                let mname = toks.first().copied().unwrap_or("");
                let mat = resolve_matrix(
                    mname,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
                .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
                if copy {
                    if mat.data.len() != st.k() {
                        return Err(rc_err(
                            503,
                            format!(
                                "ml init: initial value vector has {} elements, expected {}",
                                mat.data.len(),
                                st.k()
                            ),
                        ));
                    }
                    st.b0 = mat.data.clone();
                } else {
                    for j in 0..mat.data.len() {
                        let eq = mat.col_eqs.get(j).map(|s| s.as_str()).unwrap_or("");
                        let eq = if eq == "_" { "" } else { eq };
                        let cn = mat.col_names.get(j).map(|s| s.as_str()).unwrap_or("");
                        if let Some(idx) = st.param_index(eq, cn) {
                            st.b0[idx] = mat.data[j];
                        } else if !skip && !is_ml_base_or_omitted(cn) && j < st.k() {
                            return Err(rc_err(111, format!("parameter {eq}:{cn} not found")));
                        }
                    }
                }
            }
        }
        // Re-enforce fixed constraints
        for &(idx, val) in &st.constraints {
            if idx < st.b0.len() {
                st.b0[idx] = val;
            }
        }
        Ok(())
    }

    fn exec_ml_query(&mut self, quiet: bool) -> Result<(), String> {
        let Some(st) = &self.ml_state else {
            return Err(rc_err(119, "ml model not defined"));
        };
        if !quiet {
            self.ml_emit(&format!("Method:     {}\n", st.method));
            self.ml_emit(&format!("Program:    {}\n", st.evaluator));
            for (i, eq) in st.equations.iter().enumerate() {
                self.ml_emit(&format!(
                    "eq{}:        {}: {} {}\n",
                    i + 1,
                    eq.name,
                    eq.depvars.join(" "),
                    eq.indepvars.join(" ")
                ));
            }
        }
        Ok(())
    }

    fn exec_ml_check(&mut self, quiet: bool) -> Result<(), String> {
        let Some(st) = self.ml_state.clone() else {
            return Err(rc_err(119, "ml model not defined"));
        };
        if !st.is_mata {
            let (lnf, _, _) = self.eval_ado_ml(&st, &st.b0, 0)?;
            if !quiet {
                self.ml_emit(&format!("Test evaluation: lnf = {lnf}\n"));
            }
        }
        Ok(())
    }

    fn exec_ml_report(&mut self, quiet: bool) -> Result<(), String> {
        let Some(st) = self.ml_state.clone() else {
            return Err(rc_err(119, "ml model not defined"));
        };
        if quiet {
            return Ok(());
        }
        self.ml_emit(&format!(
            "\nml model report\n  Method:     {}\n  Program:    {}\n  Equations:  {}\n  Parameters: {}\n",
            st.method,
            st.evaluator,
            st.equations.len(),
            st.k()
        ));
        if !st.title.is_empty() {
            self.ml_emit(&format!("  Title:      {}\n", st.title));
        }
        if !st.is_mata {
            let fixed = st.fixed_mask();
            if let Ok((lnf, g, _)) = self.eval_ado_ml_full(&st, &st.b0, &fixed) {
                if !is_miss(lnf) && lnf.is_finite() {
                    self.ml_emit(&format!("  f(b) =      {lnf:.6}\n"));
                    self.ml_emit("  Parameter       Value     Gradient\n");
                    for j in 0..st.k() {
                        let label = if st.equations.len() > 1 {
                            format!("{}:{}", st.col_eqs[j], st.col_names[j])
                        } else {
                            st.col_names[j].clone()
                        };
                        let gv = g.get(j).copied().unwrap_or(f64::NAN);
                        self.ml_emit(&format!("  {label:<12} {:>10.5} {:>12.5}\n", st.b0[j], gv));
                    }
                } else {
                    self.ml_emit("  f(b) =      . (not feasible)\n");
                }
            }
        }
        Ok(())
    }

    fn exec_ml_footnote(&mut self, quiet: bool) -> Result<(), String> {
        if !self.e_matrices.contains_key("b")
            && !self.e_results.contains_key("cmd")
            && self.ml_state.is_none()
        {
            return Err(rc_err(301, "last estimates not found"));
        }
        if quiet {
            return Ok(());
        }
        if let Some(Cell::Number(0.0)) = self.e_results.get("converged") {
            self.ml_emit("Warning: convergence not achieved\n");
        }
        if let Some(Cell::Number(rc)) = self.e_results.get("rc") {
            if rc.is_finite() && *rc != 0.0 {
                self.ml_emit(&format!("Note: return code = {}\n", rc.round() as i64));
            }
        }
        if let (Some(Cell::Number(ng)), Some(Cell::String(cv))) =
            (self.e_results.get("N_clust"), self.e_results.get("clustvar"))
        {
            self.ml_emit(&format!(
                "(Std. err. adjusted for {} clusters in {cv})\n",
                ng.round() as i64
            ));
        }
        if let Some(cns) = self.e_matrices.get("Cns") {
            self.ml_emit(&format!("({} constraint(s) imposed)\n", cns.rows));
        }
        Ok(())
    }

    fn exec_ml_display(&mut self, tail: &str, quiet: bool) -> Result<(), String> {
        if quiet {
            return Ok(());
        }
        let (_, opts) = split_comma(tail.trim());
        let mut level = self.level;
        let mut noheader = false;
        let mut notable = false;
        let mut diopts = MlDisplayOpts::default();
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if let Some(lv) = parse_paren_option(&tok, &["level", "lev"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(lv.trim(), &env)? {
                    level = v;
                }
            } else if low == "noheader" || low == "nohead" {
                noheader = true;
            } else if low == "notable" || low == "notab" {
                notable = true;
            } else if low == "coeflegend" || low == "coefleg" || low == "coefle" || low == "coefl" {
                diopts.coeflegend = true;
            } else if low == "eform" || low == "efor" || low == "efo" || low == "ef" {
                diopts.eform = Some("exp(b)".to_string());
            } else if let Some(ef) = parse_paren_option(&tok, &["eform", "efor", "efo", "ef"]) {
                let s = strip_quotes(ef.trim()).trim().to_string();
                diopts.eform = Some(if s.is_empty() {
                    "exp(b)".to_string()
                } else {
                    s
                });
            } else if low == "first" || low == "firs" || low == "fir" {
                diopts.first = true;
            } else if let Some(cf) =
                parse_paren_option(&tok, &["cformat", "cform", "cfor", "cfo", "cf"])
            {
                diopts.cformat = Some(cf.trim().to_string());
            }
        }
        if !self.e_matrices.contains_key("b") {
            if self.e_results.contains_key("cmd") {
                return Ok(());
            }
            return Err(rc_err(301, "last estimates not found"));
        }
        if !noheader {
            self.emit_ml_header();
        }
        if !notable {
            let freeparm_eqs: Vec<String> = self
                .ml_state
                .as_ref()
                .map(|st| {
                    st.equations
                        .iter()
                        .filter(|e| e.freeparm)
                        .map(|e| e.name.clone())
                        .collect()
                })
                .unwrap_or_default();
            self.emit_ml_coef_table(level, &freeparm_eqs, &diopts)?;
        }
        Ok(())
    }

    fn emit_ml_header(&self) {
        let title = match self.e_results.get("title") {
            Some(Cell::String(s)) => s.as_str(),
            _ => "",
        };
        if !title.is_empty() {
            self.ml_emit(&format!("\n{title}\n"));
        }
        let n_obs = self
            .e_results
            .get("N")
            .and_then(Cell::as_number)
            .map(|v| v.round() as i64);
        let lnf = self.e_results.get("ll").and_then(Cell::as_number);
        let chi2 = self.e_results.get("chi2").and_then(Cell::as_number);
        let pv = self.e_results.get("p").and_then(Cell::as_number);
        let crit_label = match self.e_results.get("crittype") {
            Some(Cell::String(s)) if s.eq_ignore_ascii_case("log pseudolikelihood") => {
                "Log pseudolikelihood"
            }
            Some(Cell::String(s)) if !s.is_empty() && !s.eq_ignore_ascii_case("log likelihood") => {
                s.as_str()
            }
            _ => "Log likelihood",
        };
        let chi2type = match self.e_results.get("chi2type") {
            Some(Cell::String(s)) if !s.is_empty() => s.as_str(),
            _ => "Wald",
        };
        let df_w: Option<usize> = if chi2type.eq_ignore_ascii_case("LR") {
            self.e_results
                .get("df_m")
                .and_then(Cell::as_number)
                .map(|v| v.round().max(0.0) as usize)
        } else {
            self.e_matrices
                .get("b")
                .map(|bm| {
                    (0..bm.cols)
                        .filter(|&j| bm.col_names.get(j).map(|s| s != "_cons").unwrap_or(true))
                        .count()
                })
                .or_else(|| {
                    self.e_results
                        .get("df_m")
                        .and_then(Cell::as_number)
                        .map(|v| v.round().max(0.0) as usize)
                })
        };
        if let (Some(n), Some(ll), Some(w), Some(p), Some(df)) = (n_obs, lnf, chi2, pv, df_w) {
            let crit_lhs = format!("{crit_label} = {ll:.6}");
            let chi2_lhs = format!("{chi2type} chi2({df})");
            self.ml_emit(&format!(
                "{:<48}Number of obs = {:>10}\n{:<48}{chi2_lhs:<13} = {:>10.2}\n{crit_lhs:<48}Prob > chi2   = {:>10.4}\n\n",
                "", n, "", w, p
            ));
        } else if let (Some(n), Some(ll)) = (n_obs, lnf) {
            self.ml_emit(&format!(
                "Number of obs = {n:>10}\n{crit_label} = {ll:>12.6}\n\n"
            ));
        }
    }

    fn emit_ml_coef_table(
        &mut self,
        level: f64,
        freeparm_eqs: &[String],
        diopts: &MlDisplayOpts,
    ) -> Result<(), String> {
        let is_robust = matches!(
            self.e_results.get("vcetype"),
            Some(Cell::String(s)) if s == "Robust"
        );
        let is_opg = matches!(
            self.e_results.get("vcetype"),
            Some(Cell::String(s)) if s == "OPG"
        );
        let use_custom = is_robust
            || is_opg
            || !freeparm_eqs.is_empty()
            || diopts.coeflegend
            || diopts.eform.is_some()
            || diopts.first
            || diopts.cformat.is_some();
        if !use_custom {
            let saved_level = self.level;
            self.level = level;
            let res = self.exec_coef_table(&format!(", level({level})"), false);
            self.level = saved_level;
            return res;
        }
        // Populate r(table) via exec_coef_table quietly, then emit with custom styling.
        let saved_level = self.level;
        self.level = level;
        let res = self.exec_coef_table(&format!(", level({level})"), true);
        self.level = saved_level;
        res?;
        if self.options.quiet {
            return Ok(());
        }
        let Some(table) = self.r_matrices.get("table").cloned() else {
            return Ok(());
        };
        let depvar = self
            .e_results
            .get("depvar")
            .map(format_cell_for_display)
            .unwrap_or_default();
        let df_exists = self.e_results.get("df_r").and_then(Cell::as_number).is_some();
        let stat = if df_exists { "t" } else { "z" };
        let k = table.cols;
        let dash = "-".repeat(78);
        let ci_head = format!("[{}% conf. interval]", coef_table::fmt_level(level));
        let pcol = format!("P>|{stat}|");
        let coef_hdr = diopts.eform.as_deref().unwrap_or("Coefficient");
        let mut out = String::new();
        out.push_str(&format!("{dash}\n"));
        if diopts.coeflegend {
            out.push_str(&format!("{depvar:>12} | {coef_hdr:>11}  Legend\n"));
        } else if is_robust {
            out.push_str(&format!("{:>12} |               Robust\n", ""));
            out.push_str(&format!(
                "{depvar:>12} | {coef_hdr:>11}  std. err.      {stat}    {pcol}     {ci_head}\n"
            ));
        } else if is_opg {
            out.push_str(&format!("{:>12} |               OPG\n", ""));
            out.push_str(&format!(
                "{depvar:>12} | {coef_hdr:>11}  std. err.      {stat}    {pcol}     {ci_head}\n"
            ));
        } else {
            out.push_str(&format!(
                "{depvar:>12} | {coef_hdr:>11}  Std. err.      {stat}    {pcol}     {ci_head}\n"
            ));
        }
        out.push_str(&format!("{}+{}\n", "-".repeat(13), "-".repeat(64)));
        let first_eq = table.col_eqs.first().map(|s| s.as_str()).unwrap_or("");
        let multi_eq = {
            let mut eqs: Vec<&str> = table
                .col_eqs
                .iter()
                .map(|s| if s == "_" { "" } else { s.as_str() })
                .filter(|s| !s.is_empty())
                .collect();
            eqs.sort_unstable();
            eqs.dedup();
            eqs.len() > 1
        };
        let mut last_eq = String::new();
        let exp_f = |x: f64| if x.is_finite() { x.exp() } else { x };
        for j in 0..k {
            let eq = table.col_eqs.get(j).map(|s| s.as_str()).unwrap_or("");
            if diopts.first && eq != first_eq {
                continue;
            }
            let name = table.col_names.get(j).map(|s| s.as_str()).unwrap_or("");
            let eq_label = if eq == "_" { "" } else { eq };
            let is_fp = !eq_label.is_empty()
                && name == "_cons"
                && freeparm_eqs.iter().any(|fp| fp == eq_label);
            let nm: String = if is_fp {
                format!("/{eq_label}").chars().take(12).collect()
            } else {
                if !eq_label.is_empty() && eq_label != last_eq {
                    out.push_str(&format!("{eq_label:<12} |\n"));
                    last_eq = eq_label.to_string();
                }
                name.chars().take(12).collect()
            };
            let bj = table.data[j];
            let se = table.data[k + j];
            let zj = table.data[2 * k + j];
            let p = table.data[3 * k + j];
            let ll = table.data[4 * k + j];
            let ul = table.data[5 * k + j];
            let (bj_d, se_d, ll_d, ul_d) = if diopts.eform.is_some() {
                let eb = exp_f(bj);
                let se_e = if se.is_finite() && eb.is_finite() {
                    se * eb
                } else {
                    se
                };
                (eb, se_e, exp_f(ll), exp_f(ul))
            } else {
                (bj, se, ll, ul)
            };
            if diopts.coeflegend {
                let legend = if is_fp {
                    format!("_b[/{eq_label}]")
                } else if multi_eq && !eq_label.is_empty() {
                    format!("_b[{eq_label}:{name}]")
                } else {
                    format!("_b[{name}]")
                };
                out.push_str(&format!(
                    "{nm:>12} |{:>11}  {legend}\n",
                    coef_table::fmt_with_cformat(bj_d, 9, diopts.cformat.as_deref()),
                ));
            } else {
                let zs = if zj.is_finite() {
                    format!("{zj:.2}")
                } else {
                    ".".to_string()
                };
                let ps = if p.is_finite() {
                    format!("{p:.3}")
                } else {
                    ".".to_string()
                };
                out.push_str(&format!(
                    "{nm:>12} |{:>11}{:>11}{zs:>9}{ps:>8}{:>13}{:>12}\n",
                    coef_table::fmt_with_cformat(bj_d, 9, diopts.cformat.as_deref()),
                    coef_table::fmt_with_cformat(se_d, 9, diopts.cformat.as_deref()),
                    coef_table::fmt_with_cformat(ll_d, 9, diopts.cformat.as_deref()),
                    coef_table::fmt_with_cformat(ul_d, 9, diopts.cformat.as_deref()),
                ));
            }
        }
        out.push_str(&format!("{dash}\n"));
        self.ml_emit(&out);
        Ok(())
    }

    /// Compute observation-level equation scores `d ln L_i / d (xb_m)` over `sample_idx`
    /// for each requested equation index in `eq_indices`.
    /// Works for ado `lf`/`lf0` (via central finite differences on `xb_m`, 2 calls per eq)
    /// and ado `lf1`/`lf2` (analytic equation score variables, 1 call total).
    fn eval_ado_ml_eq_scores(
        &mut self,
        st: &MlModelState,
        b: &[f64],
        sample_idx: &[usize],
        eq_indices: &[usize],
    ) -> Result<Vec<Vec<f64>>, String> {
        let ns = sample_idx.len();
        if ns == 0 || eq_indices.is_empty() {
            return Ok(vec![Vec::new(); eq_indices.len()]);
        }
        if let Some(cur) = self.ml_state.as_mut() {
            cur.eval_count += 1;
        }
        if st.method == "lf" || st.method == "lf0" {
            let lnf_var = self.ml_fresh_name("__ml_lnf");
            let n_all = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(2000, "no observations"))?
                .row_count();
            let mut added_vars = Vec::with_capacity(1 + st.equations.len());
            {
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(
                    lnf_var.clone(),
                    VariableType::Double,
                    vec![Cell::Missing; n_all],
                )?;
            }
            added_vars.push(lnf_var.clone());

            let mut xb_vars = Vec::with_capacity(st.equations.len());
            let mut xb_vals: Vec<Vec<f64>> = Vec::with_capacity(st.equations.len());
            let mut col_off = 0usize;
            for (ei, eq) in st.equations.iter().enumerate() {
                let xb_var = self.ml_fresh_name(&format!("__ml_xb{}_", ei + 1));
                let mut cells = vec![Cell::Missing; n_all];
                let mut base = Vec::with_capacity(ns);
                let ds = self.dataset.as_ref().unwrap();
                for &r in sample_idx {
                    let mut val = 0.0;
                    for (j, v) in eq.indepvars.iter().enumerate() {
                        if let Some(xv) = ml_eval_term(ds, r, v) {
                            val += xv * b[col_off + j];
                        }
                    }
                    if !eq.noconst {
                        val += b[col_off + eq.indepvars.len()];
                    }
                    if let Some(off_expr) = &eq.offset {
                        if let Cell::Number(ov) = self.ml_eval_row_expr(ds, r, off_expr)? {
                            val += ov;
                        }
                    }
                    cells[r] = Cell::Number(val);
                    base.push(val);
                }
                col_off += eq.indepvars.len() + usize::from(!eq.noconst);
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(xb_var.clone(), VariableType::Double, cells)?;
                xb_vars.push(xb_var.clone());
                xb_vals.push(base);
                added_vars.push(xb_var);
            }

            let cmd = format!("{} {} {}", st.evaluator, lnf_var, xb_vars.join(" "));
            let saved_r = std::mem::take(&mut self.r_results);
            let saved_rm = std::mem::take(&mut self.r_matrices);
            let mut out = Vec::with_capacity(eq_indices.len());
            let mut eval_err: Option<String> = None;

            for &ei in eq_indices {
                let xb_name = &xb_vars[ei];
                let base = &xb_vals[ei];
                let eps: Vec<f64> = base.iter().map(|&v| 1e-6 * v.abs().max(1.0)).collect();

                // Forward perturbation: xb_ei + eps
                {
                    let ds_mut = self.dataset.as_mut().unwrap();
                    let xb_col = ds_mut.column_index(xb_name).unwrap();
                    let lnf_col = ds_mut.column_index(&lnf_var).unwrap();
                    for (pos, &r) in sample_idx.iter().enumerate() {
                        ds_mut.rows[r][xb_col] = Cell::Number(base[pos] + eps[pos]);
                        ds_mut.rows[r][lnf_col] = Cell::Missing;
                    }
                }
                if let Err(e) = self.exec_command_line(&cmd, true) {
                    eval_err = Some(e);
                    break;
                }
                let lp: Vec<f64> = {
                    let ds = self.dataset.as_ref().unwrap();
                    match ds.column_index(&lnf_var) {
                        Ok(col) => sample_idx
                            .iter()
                            .map(|&r| match ds.rows[r][col] {
                                Cell::Number(x) if x.is_finite() => x,
                                _ => f64::NAN,
                            })
                            .collect(),
                        Err(_) => vec![f64::NAN; ns],
                    }
                };

                // Backward perturbation: xb_ei - eps
                {
                    let ds_mut = self.dataset.as_mut().unwrap();
                    let xb_col = ds_mut.column_index(xb_name).unwrap();
                    let lnf_col = ds_mut.column_index(&lnf_var).unwrap();
                    for (pos, &r) in sample_idx.iter().enumerate() {
                        ds_mut.rows[r][xb_col] = Cell::Number(base[pos] - eps[pos]);
                        ds_mut.rows[r][lnf_col] = Cell::Missing;
                    }
                }
                if let Err(e) = self.exec_command_line(&cmd, true) {
                    eval_err = Some(e);
                    break;
                }
                let lm: Vec<f64> = {
                    let ds = self.dataset.as_ref().unwrap();
                    match ds.column_index(&lnf_var) {
                        Ok(col) => sample_idx
                            .iter()
                            .map(|&r| match ds.rows[r][col] {
                                Cell::Number(x) if x.is_finite() => x,
                                _ => f64::NAN,
                            })
                            .collect(),
                        Err(_) => vec![f64::NAN; ns],
                    }
                };

                // Restore xb_ei to baseline
                {
                    let ds_mut = self.dataset.as_mut().unwrap();
                    let xb_col = ds_mut.column_index(xb_name).unwrap();
                    for (pos, &r) in sample_idx.iter().enumerate() {
                        ds_mut.rows[r][xb_col] = Cell::Number(base[pos]);
                    }
                }

                let mut g = Vec::with_capacity(ns);
                for pos in 0..ns {
                    let val = if lp[pos].is_finite() && lm[pos].is_finite() {
                        (lp[pos] - lm[pos]) / (2.0 * eps[pos])
                    } else {
                        f64::NAN
                    };
                    g.push(val);
                }
                out.push(g);
            }

            self.r_results = saved_r;
            self.r_matrices = saved_rm;
            if let Some(ds_mut) = self.dataset.as_mut() {
                for vn in added_vars.iter().rev() {
                    let _ = ds_mut.drop_variable(vn);
                }
            }
            if let Some(e) = eval_err {
                return Err(e);
            }
            Ok(out)
        } else if st.method == "lf1" || st.method == "lf2" {
            let k = st.k();
            let b_name = self.ml_fresh_name("__ml_b");
            let lnf_var = self.ml_fresh_name("__ml_lnf");
            let h_name = self.ml_fresh_name("__ml_H");
            let m_eq = st.equations.len();
            let n_all = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(2000, "no observations"))?
                .row_count();
            let b_mat = StataMatrix {
                rows: 1,
                cols: k,
                data: b.to_vec(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: st.col_names.clone(),
                col_eqs: st.col_eqs.clone(),
            };
            self.matrices.insert(b_name.clone(), b_mat);
            let mut added_vars = Vec::with_capacity(1 + m_eq);
            {
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(
                    lnf_var.clone(),
                    VariableType::Double,
                    vec![Cell::Missing; n_all],
                )?;
            }
            added_vars.push(lnf_var.clone());
            let mut g_vars = Vec::with_capacity(m_eq);
            for ei in 0..m_eq {
                let gv = self.ml_fresh_name(&format!("__ml_g{}_", ei + 1));
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(
                    gv.clone(),
                    VariableType::Double,
                    vec![Cell::Missing; n_all],
                )?;
                g_vars.push(gv.clone());
                added_vars.push(gv);
            }
            let cmd = if st.method == "lf2" {
                format!(
                    "{} 1 {} {} {} {}",
                    st.evaluator,
                    b_name,
                    lnf_var,
                    g_vars.join(" "),
                    h_name
                )
            } else {
                format!(
                    "{} 1 {} {} {}",
                    st.evaluator,
                    b_name,
                    lnf_var,
                    g_vars.join(" ")
                )
            };
            let saved_r = std::mem::take(&mut self.r_results);
            let saved_rm = std::mem::take(&mut self.r_matrices);
            let run_res = self.exec_command_line(&cmd, true);
            self.r_results = saved_r;
            self.r_matrices = saved_rm;
            let mut out = Vec::with_capacity(eq_indices.len());
            if run_res.is_ok() {
                let ds = self.dataset.as_ref().unwrap();
                for &ei in eq_indices {
                    let g = match ds.column_index(&g_vars[ei]) {
                        Ok(col) => sample_idx
                            .iter()
                            .map(|&r| match ds.rows[r][col] {
                                Cell::Number(x) if x.is_finite() => x,
                                _ => f64::NAN,
                            })
                            .collect(),
                        Err(_) => vec![f64::NAN; ns],
                    };
                    out.push(g);
                }
            }
            self.matrices.remove(&h_name);
            self.matrices.remove(&b_name);
            if let Some(ds_mut) = self.dataset.as_mut() {
                for vn in added_vars.iter().rev() {
                    let _ = ds_mut.drop_variable(vn);
                }
            }
            run_res?;
            Ok(out)
        } else {
            Err(rc_err(
                198,
                format!("ml score: observation-level scores not supported for method {}", st.method),
            ))
        }
    }

    /// Reconstruct an `MlModelState` from active `e()` results (used by `ml score`
    /// after `ml maximize` cleared `ml_state`).
    fn reconstruct_ml_state_from_e(&self) -> Option<(MlModelState, Vec<f64>)> {
        match self.e_results.get("cmd") {
            Some(Cell::String(s)) if s == "ml" => {}
            _ => return None,
        }
        let method = match self.e_results.get("ml_method") {
            Some(Cell::String(s)) => s.clone(),
            _ => return None,
        };
        let evaluator = match self.e_results.get("user") {
            Some(Cell::String(s)) => s.clone(),
            _ => return None,
        };
        let b_mat = self.e_matrices.get("b")?;
        let n_all = self.dataset.as_ref()?.row_count();
        let mut equations: Vec<MlEq> = Vec::new();
        for j in 0..b_mat.cols {
            let eq_name = b_mat
                .col_eqs
                .get(j)
                .cloned()
                .unwrap_or_else(|| "eq1".to_string());
            let cn = b_mat.col_names.get(j).cloned().unwrap_or_default();
            if equations.last().map(|e| e.name.as_str()) != Some(eq_name.as_str()) {
                equations.push(MlEq {
                    name: eq_name,
                    depvars: Vec::new(),
                    indepvars: Vec::new(),
                    noconst: true,
                    offset: None,
                    freeparm: false,
                });
            }
            let eq = equations.last_mut().unwrap();
            if cn == "_cons" {
                eq.noconst = false;
            } else {
                eq.indepvars.push(cn);
            }
        }
        if equations.is_empty() {
            return None;
        }
        if let Some(Cell::String(dv)) = self.e_results.get("depvar") {
            equations[0].depvars = dv.split_whitespace().map(|s| s.to_string()).collect();
        }
        let sample_mask = match self.e_sample.as_ref() {
            Some(es) if es.len() == n_all => es.clone(),
            _ => vec![true; n_all],
        };
        let st = MlModelState {
            method,
            evaluator,
            is_mata: false,
            mata_handle_name: None,
            equations,
            col_names: b_mat.col_names.clone(),
            col_eqs: b_mat.col_eqs.clone(),
            b0: b_mat.data.clone(),
            sample_mask,
            sample_var: None,
            weight_type: None,
            weight_exp: None,
            weight_values: None,
            vce_type: "oim".to_string(),
            cluster_var: None,
            cluster_ids: None,
            constraints: Vec::new(),
            title: String::new(),
            obs_override: None,
            default_maxiter: 0,
            default_nolog: true,
            eval_count: 0,
            lf0: None,
            crittype_override: None,
            subpop_var: None,
            svy_n_total: None,
            svy_n_sub: None,
            svy_n_strata: None,
            svy_n_psu: None,
            svy_pop_size: None,
            svy_subpop_size: None,
            svy_full_mask: None,
            svy_all_strata_psu: None,
            svy_row_keys: None,
        };
        Some((st, b_mat.data.clone()))
    }

    /// `[R] ml score newvar [if] [in] [, equation(eq) missing]`
    fn exec_ml_score(&mut self, tail: &str, quiet: bool) -> Result<(), String> {
        let _ = quiet;
        let (main, opts) = split_comma(tail.trim());
        let (main_no_q, quals) = split_qualifiers(main.trim())?;
        let mut tokens: Vec<&str> = main_no_q.split_whitespace().collect();
        if tokens.is_empty() {
            return Err(rc_err(198, "ml score: new variable name required"));
        }
        let mut var_type = VariableType::Double;
        if tokens.len() >= 2 {
            match tokens[0].to_ascii_lowercase().as_str() {
                "byte" => { var_type = VariableType::Byte; tokens.remove(0); }
                "int" => { var_type = VariableType::Int; tokens.remove(0); }
                "long" => { var_type = VariableType::Long; tokens.remove(0); }
                "float" => { var_type = VariableType::Float; tokens.remove(0); }
                "double" => { var_type = VariableType::Double; tokens.remove(0); }
                _ => {}
            }
        }
        let newvar = tokens[0].to_string();
        let mut eq_spec: Option<String> = None;
        let mut missing_ok = false;
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if let Some(ev) = parse_paren_option(
                &tok,
                &["equation", "equatio", "equati", "equat", "equa", "equ", "eq"],
            ) {
                eq_spec = Some(ev.trim().to_string());
            } else if low == "missing" || low == "missin" || low == "missi" {
                missing_ok = true;
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("ml score: option {tok} not allowed")));
            }
        }

        let (st, b_vec, restored_globals) = if let Some(cur) = self.ml_state.clone() {
            let b_vec = match (self.e_results.get("cmd"), self.e_matrices.get("b")) {
                (Some(Cell::String(cmd)), Some(bm)) if cmd == "ml" && bm.cols == cur.k() => {
                    bm.data.clone()
                }
                _ => cur.b0.clone(),
            };
            (cur, b_vec, false)
        } else if let Some((rec_st, b_vec)) = self.reconstruct_ml_state_from_e() {
            (rec_st, b_vec, true)
        } else {
            return Err(rc_err(119, "ml model not defined"));
        };

        if st.is_mata {
            return Err(rc_err(
                198,
                "ml score: Mata evaluators are not supported by ml score",
            ));
        }

        let eq_idx = if let Some(spec) = eq_spec {
            let stripped = spec.strip_prefix('#').unwrap_or(spec.as_str());
            if let Ok(n) = stripped.parse::<usize>() {
                if n == 0 || n > st.equations.len() {
                    return Err(rc_err(303, format!("equation {spec} not found")));
                }
                n - 1
            } else if let Some(pos) = st.equations.iter().position(|e| e.name == spec) {
                pos
            } else {
                return Err(rc_err(303, format!("equation {spec} not found")));
            }
        } else {
            0
        };

        let (n_all, sample_idx) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(2000, "no observations"))?;
            if ds.column_index(&newvar).is_ok() {
                return Err(rc_err(110, format!("variable {newvar} already defined")));
            }
            let n_all = ds.row_count();
            let mut qmask = self.selected_mask(ds, &quals)?;
            if !missing_ok && st.sample_mask.len() == n_all {
                for (r, m) in qmask.iter_mut().enumerate() {
                    *m = *m && st.sample_mask[r];
                }
            }
            let idx: Vec<usize> = qmask
                .iter()
                .enumerate()
                .filter_map(|(i, &ok)| if ok { Some(i) } else { None })
                .collect();
            (n_all, idx)
        };

        // Temporarily bind `$ML_y*` and `$ML_samp` if reconstructed from `e()`.
        let mut saved_globals: Vec<(String, Option<String>)> = Vec::new();
        let mut temp_samp_var: Option<String> = None;
        if restored_globals {
            let mut y_idx = 1usize;
            for eq in &st.equations {
                for dv in &eq.depvars {
                    let key = format!("ML_y{y_idx}");
                    saved_globals.push((key.clone(), self.globals.insert(key, dv.clone())));
                    y_idx += 1;
                }
            }
            let samp_name = self.ml_fresh_name("__ml_samp");
            let samp_cells: Vec<Cell> = (0..n_all)
                .map(|r| {
                    let ok = st.sample_mask.get(r).copied().unwrap_or(false);
                    Cell::Number(if ok { 1.0 } else { 0.0 })
                })
                .collect();
            if let Some(ds_mut) = self.dataset.as_mut() {
                ds_mut.add_variable(samp_name.clone(), VariableType::Byte, samp_cells)?;
            }
            saved_globals.push((
                "ML_samp".to_string(),
                self.globals.insert("ML_samp".to_string(), samp_name.clone()),
            ));
            temp_samp_var = Some(samp_name);
        }

        let scores_res = self.eval_ado_ml_eq_scores(&st, &b_vec, &sample_idx, &[eq_idx]);

        if let Some(sv) = temp_samp_var {
            if let Some(ds_mut) = self.dataset.as_mut() {
                let _ = ds_mut.drop_variable(&sv);
            }
        }
        for (key, prev) in saved_globals {
            if let Some(v) = prev {
                self.globals.insert(key, v);
            } else {
                self.globals.remove(&key);
            }
        }

        let g_vec = scores_res?.into_iter().next().unwrap_or_default();
        let mut cells = vec![Cell::Missing; n_all];
        for (pos, &r) in sample_idx.iter().enumerate() {
            if let Some(&v) = g_vec.get(pos) {
                if v.is_finite() {
                    cells[r] = Cell::Number(v);
                }
            }
        }
        let ds_mut = self.dataset.as_mut().unwrap();
        ds_mut.add_variable(newvar, var_type, cells)?;
        Ok(())
    }

    /// Compute observation-level parameter score vectors (`ns x k`, row-major) over `sample_mask`.
    fn compute_ado_obs_scores(
        &mut self,
        st: &MlModelState,
        b: &[f64],
    ) -> ObsScoreResult {
        if !matches!(st.method.as_str(), "lf" | "lf0" | "lf1" | "lf2") {
            return Ok(None);
        }
        let k = st.k();
        let sample_idx = st.sample_indices();
        let ns = sample_idx.len();
        if ns == 0 {
            return Ok(None);
        }
        let eq_indices: Vec<usize> = (0..st.equations.len()).collect();
        let eq_scores = self.eval_ado_ml_eq_scores(st, b, &sample_idx, &eq_indices)?;

        // Expand equation scores to observation-level k-vector parameter scores s_i
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let mut obs_scores = vec![0.0; ns * k];
        for pos in 0..ns {
            let r = sample_idx[pos];
            let mut col_off = 0usize;
            for (ei, eq) in st.equations.iter().enumerate() {
                let gi = eq_scores[ei][pos];
                if gi.is_finite() {
                    for (j, v) in eq.indepvars.iter().enumerate() {
                        if let Some(xv) = ml_eval_term(ds, r, v) {
                            obs_scores[pos * k + col_off + j] = gi * xv;
                        }
                    }
                    if !eq.noconst {
                        obs_scores[pos * k + col_off + eq.indepvars.len()] = gi;
                    }
                }
                col_off += eq.indepvars.len() + usize::from(!eq.noconst);
            }
        }
        Ok(Some((sample_idx, obs_scores)))
    }

    /// Compute OPG variance matrix `V_opg = (G'G)^{-1}` (respecting fixed constraints).
    fn compute_ado_opg_vce(
        &mut self,
        st: &MlModelState,
        b: &[f64],
        fixed: &[bool],
    ) -> Result<Option<Mat>, String> {
        let Some((sample_idx, obs_scores)) = self.compute_ado_obs_scores(st, b)? else {
            return Ok(None);
        };
        let k = st.k();
        let ns = sample_idx.len();
        let mut neg_opg = vec![0.0; k * k];
        for pos in 0..ns {
            let r = sample_idx[pos];
            let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
            for a in 0..k {
                let sa = obs_scores[pos * k + a];
                for c in 0..k {
                    neg_opg[a * k + c] -= wi * sa * obs_scores[pos * k + c];
                }
            }
        }
        let v_opg = sym_neg_inv_constrained(&Mat { r: k, c: k, d: neg_opg }, fixed)?;
        Ok(Some(v_opg))
    }

    /// Compute sandwich VCE `V_rob = B * M * B` where `B = (-H)^{-1}` and `M` is the
    /// outer product of observation (or cluster-summed) parameter score vectors.
    fn compute_ado_sandwich_vce(
        &mut self,
        st: &MlModelState,
        b: &[f64],
        v_mb: &Mat,
    ) -> Result<Option<Mat>, String> {
        let Some((sample_idx, obs_scores)) = self.compute_ado_obs_scores(st, b)? else {
            return Ok(None);
        };
        let k = st.k();
        let ns = sample_idx.len();

        let mut meat = vec![0.0; k * k];
        if st.vce_type == "linearized" {
            if let (Some(ref design), Some(ref ds)) = (self.svy_design.as_ref(), self.dataset.as_ref()) {
                let mut wscores: Vec<Option<Vec<f64>>> =
                    (0..k).map(|_| Some(vec![0.0_f64; ns])).collect();
                for pos in 0..ns {
                    let r = sample_idx[pos];
                    let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
                    for j in 0..k {
                        if let Some(ref mut v) = wscores[j] {
                            v[pos] = wi * obs_scores[pos * k + j];
                        }
                    }
                }
                if let Ok(stage_cols) =
                    crate::svy::variance::StageColumns::extract(ds, design, &sample_idx, false)
                {
                    let res = crate::svy::variance::compute_multistage_cov(
                        &wscores,
                        &stage_cols,
                        None,
                        &design.effective_singleunit(),
                    );
                    meat = res.cov;
                }
            } else {
                let mut strata_psus: std::collections::BTreeMap<
                    String,
                    std::collections::BTreeMap<String, Vec<f64>>,
                > = std::collections::BTreeMap::new();
                if let Some(pairs) = &st.svy_all_strata_psu {
                    for (sk, pk) in pairs {
                        strata_psus
                            .entry(sk.clone())
                            .or_default()
                            .entry(pk.clone())
                            .or_insert_with(|| vec![0.0; k]);
                    }
                }
                if let Some(row_keys) = &st.svy_row_keys {
                    for pos in 0..ns {
                        let r = sample_idx[pos];
                        let Some((sk, pk)) = row_keys.get(r).and_then(|o| o.as_ref()) else {
                            continue;
                        };
                        let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
                        let entry = strata_psus
                            .entry(sk.clone())
                            .or_default()
                            .entry(pk.clone())
                            .or_insert_with(|| vec![0.0; k]);
                        for j in 0..k {
                            entry[j] += wi * obs_scores[pos * k + j];
                        }
                    }
                }
                for psu_map in strata_psus.values() {
                    let n_h = psu_map.len();
                    if n_h < 2 {
                        continue;
                    }
                    let mut u_bar = vec![0.0; k];
                    for u_hi in psu_map.values() {
                        for j in 0..k {
                            u_bar[j] += u_hi[j];
                        }
                    }
                    for v in &mut u_bar {
                        *v /= n_h as f64;
                    }
                    let mult = n_h as f64 / (n_h - 1) as f64;
                    for u_hi in psu_map.values() {
                        for a in 0..k {
                            let da = u_hi[a] - u_bar[a];
                            for c in 0..k {
                                meat[a * k + c] += mult * da * (u_hi[c] - u_bar[c]);
                            }
                        }
                    }
                }
            }
        } else if st.vce_type == "cluster" {
            if let Some(cids) = &st.cluster_ids {
                let mut by_c: std::collections::BTreeMap<i64, Vec<f64>> =
                    std::collections::BTreeMap::new();
                for pos in 0..ns.min(cids.len()) {
                    let r = sample_idx[pos];
                    let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
                    let entry = by_c.entry(cids[pos]).or_insert_with(|| vec![0.0; k]);
                    for j in 0..k {
                        entry[j] += wi * obs_scores[pos * k + j];
                    }
                }
                let nc = by_c.len() as f64;
                let mult = if nc > 1.0 { nc / (nc - 1.0) } else { 1.0 };
                for sv in by_c.values() {
                    for a in 0..k {
                        for c in 0..k {
                            meat[a * k + c] += mult * sv[a] * sv[c];
                        }
                    }
                }
            }
        } else {
            let mult = if ns > 1 {
                ns as f64 / (ns - 1) as f64
            } else {
                1.0
            };
            for pos in 0..ns {
                let r = sample_idx[pos];
                let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
                let w2 = mult * wi * wi;
                for a in 0..k {
                    let sa = obs_scores[pos * k + a];
                    for c in 0..k {
                        meat[a * k + c] += w2 * sa * obs_scores[pos * k + c];
                    }
                }
            }
        }

        // V_rob = B * meat * B
        let mut tmp = vec![0.0; k * k];
        for i in 0..k {
            for j in 0..k {
                let mut s = 0.0;
                for l in 0..k {
                    s += v_mb.at(i, l) * meat[l * k + j];
                }
                tmp[i * k + j] = s;
            }
        }
        let mut v_rob = vec![0.0; k * k];
        for i in 0..k {
            for j in 0..k {
                let mut s = 0.0;
                for l in 0..k {
                    s += tmp[i * k + l] * v_mb.at(l, j);
                }
                v_rob[i * k + j] = s;
            }
        }
        for i in 0..k {
            for j in (i + 1)..k {
                let avg = 0.5 * (v_rob[i * k + j] + v_rob[j * k + i]);
                v_rob[i * k + j] = avg;
                v_rob[j * k + i] = avg;
            }
        }
        Ok(Some(Mat { r: k, c: k, d: v_rob }))
    }

    /// Evaluate an ado `d0`/`d1`/`d2`/`lf` evaluator at `b`.
    /// Returns `(lnf, optional gradient 1xk, optional Hessian kxk)`.
    fn eval_ado_ml(
        &mut self,
        st: &MlModelState,
        b: &[f64],
        todo: i32,
    ) -> Result<AdoMlEval, String> {
        if let Some(cur) = self.ml_state.as_mut() {
            cur.eval_count += 1;
        }
        let k = st.k();
        if st.method == "lf" || st.method == "lf0" {
            let lnf_var = self.ml_fresh_name("__ml_lnf");
            let mut xb_vars = Vec::with_capacity(st.equations.len());
            let sample_idx = st.sample_indices();
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no observations"))?;
            let n_all = ds.row_count();
            let mut added_vars = Vec::new();
            // Create lnf tempvar initialized to missing
            {
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(
                    lnf_var.clone(),
                    VariableType::Double,
                    vec![Cell::Missing; n_all],
                )?;
            }
            added_vars.push(lnf_var.clone());
            // Build xb tempvars per equation
            let mut col_off = 0usize;
            for (ei, eq) in st.equations.iter().enumerate() {
                let xb_var = self.ml_fresh_name(&format!("__ml_xb{}_", ei + 1));
                let mut cells = vec![Cell::Missing; n_all];
                let ds = self.dataset.as_ref().unwrap();
                for &r in &sample_idx {
                    let mut val = 0.0;
                    for (j, v) in eq.indepvars.iter().enumerate() {
                        if let Some(xv) = ml_eval_term(ds, r, v) {
                            val += xv * b[col_off + j];
                        }
                    }
                    if !eq.noconst {
                        val += b[col_off + eq.indepvars.len()];
                    }
                    if let Some(off_expr) = &eq.offset {
                        if let Cell::Number(ov) = self.ml_eval_row_expr(ds, r, off_expr)? {
                            val += ov;
                        }
                    }
                    cells[r] = Cell::Number(val);
                }
                col_off += eq.indepvars.len() + usize::from(!eq.noconst);
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(xb_var.clone(), VariableType::Double, cells)?;
                xb_vars.push(xb_var.clone());
                added_vars.push(xb_var);
            }
            let cmd = format!("{} {} {}", st.evaluator, lnf_var, xb_vars.join(" "));
            let run_res = self.exec_command_line(&cmd, true);
            let mut lnf = 0.0;
            let mut bad = false;
            if run_res.is_ok() {
                let ds = self.dataset.as_ref().unwrap();
                if let Ok(col) = ds.column_index(&lnf_var) {
                    for &r in &sample_idx {
                        let wi = st
                            .weight_values
                            .as_ref()
                            .map(|wv| wv[r])
                            .unwrap_or(1.0);
                        match ds.rows[r][col] {
                            Cell::Number(x) if x.is_finite() => lnf += wi * x,
                            _ => {
                                bad = true;
                                break;
                            }
                        }
                    }
                } else {
                    bad = true;
                }
            }
            if let Some(ds_mut) = self.dataset.as_mut() {
                for vn in added_vars.iter().rev() {
                    let _ = ds_mut.drop_variable(vn);
                }
            }
            run_res?;
            Ok((if bad { MISSING } else { lnf }, None, None))
        } else if st.method == "lf1" || st.method == "lf2" {
            // Ado `lf1`/`lf2` evaluator: `<prog> todo b lnf g1 [g2 ...] H`
            let b_name = self.ml_fresh_name("__ml_b");
            let lnf_var = self.ml_fresh_name("__ml_lnf");
            let h_name = self.ml_fresh_name("__ml_H");
            let m_eq = st.equations.len();
            let sample_idx = st.sample_indices();
            let n_all = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(2000, "no observations"))?
                .row_count();
            let b_mat = StataMatrix {
                rows: 1,
                cols: k,
                data: b.to_vec(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: st.col_names.clone(),
                col_eqs: st.col_eqs.clone(),
            };
            self.matrices.insert(b_name.clone(), b_mat);
            let mut added_vars = Vec::with_capacity(1 + m_eq);
            {
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(
                    lnf_var.clone(),
                    VariableType::Double,
                    vec![Cell::Missing; n_all],
                )?;
            }
            added_vars.push(lnf_var.clone());
            let mut g_vars = Vec::with_capacity(m_eq);
            for ei in 0..m_eq {
                let gv = self.ml_fresh_name(&format!("__ml_g{}_", ei + 1));
                let ds_mut = self.dataset.as_mut().unwrap();
                ds_mut.add_variable(
                    gv.clone(),
                    VariableType::Double,
                    vec![Cell::Missing; n_all],
                )?;
                g_vars.push(gv.clone());
                added_vars.push(gv);
            }
            let cmd = if st.method == "lf2" {
                format!(
                    "{} {} {} {} {} {}",
                    st.evaluator,
                    todo,
                    b_name,
                    lnf_var,
                    g_vars.join(" "),
                    h_name
                )
            } else {
                format!(
                    "{} {} {} {} {}",
                    st.evaluator,
                    todo,
                    b_name,
                    lnf_var,
                    g_vars.join(" ")
                )
            };
            let saved_r = std::mem::take(&mut self.r_results);
            let saved_rm = std::mem::take(&mut self.r_matrices);
            let run_res = self.exec_command_line(&cmd, true);
            self.r_results = saved_r;
            self.r_matrices = saved_rm;
            let mut lnf = 0.0;
            let mut bad = false;
            let mut g_out: Option<Vec<f64>> = None;
            if run_res.is_ok() {
                let ds = self.dataset.as_ref().unwrap();
                if let Ok(col) = ds.column_index(&lnf_var) {
                    for &r in &sample_idx {
                        let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
                        match ds.rows[r][col] {
                            Cell::Number(x) if x.is_finite() => lnf += wi * x,
                            _ => {
                                bad = true;
                                break;
                            }
                        }
                    }
                } else {
                    bad = true;
                }
                if !bad && todo >= 1 {
                    let mut gv = vec![0.0; k];
                    let mut col_off = 0usize;
                    let mut g_ok = true;
                    for (ei, eq) in st.equations.iter().enumerate() {
                        let gcol = match ds.column_index(&g_vars[ei]) {
                            Ok(c) => c,
                            Err(_) => {
                                g_ok = false;
                                break;
                            }
                        };
                        for &r in &sample_idx {
                            let wi = st.weight_values.as_ref().map(|wv| wv[r]).unwrap_or(1.0);
                            let gi = match ds.rows[r][gcol] {
                                Cell::Number(x) if x.is_finite() => x,
                                _ => {
                                    g_ok = false;
                                    break;
                                }
                            };
                            let wgi = wi * gi;
                            for (j, v) in eq.indepvars.iter().enumerate() {
                                if let Some(xv) = ml_eval_term(ds, r, v) {
                                    gv[col_off + j] += wgi * xv;
                                }
                            }
                            if !eq.noconst {
                                gv[col_off + eq.indepvars.len()] += wgi;
                            }
                        }
                        if !g_ok {
                            break;
                        }
                        col_off += eq.indepvars.len() + usize::from(!eq.noconst);
                    }
                    if g_ok {
                        g_out = Some(gv);
                    }
                }
            }
            let h_out = if todo == 2 && st.method == "lf2" {
                self.matrices.remove(&h_name).map(|m| m.data)
            } else {
                self.matrices.remove(&h_name);
                None
            };
            self.matrices.remove(&b_name);
            if let Some(ds_mut) = self.dataset.as_mut() {
                for vn in added_vars.iter().rev() {
                    let _ = ds_mut.drop_variable(vn);
                }
            }
            run_res?;
            Ok((if bad { MISSING } else { lnf }, g_out, h_out))
        } else {
            // `d0` / `d1` / `d1debug` / `d2` / `d2debug` evaluator: `<prog> todo b lnf [g [H]]`
            let b_name = self.ml_fresh_name("__ml_b");
            let lnf_name = self.ml_fresh_name("__ml_lnf");
            let g_name = self.ml_fresh_name("__ml_g");
            let h_name = self.ml_fresh_name("__ml_H");
            let b_mat = StataMatrix {
                rows: 1,
                cols: k,
                data: b.to_vec(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: st.col_names.clone(),
                col_eqs: st.col_eqs.clone(),
            };
            self.matrices.insert(b_name.clone(), b_mat);
            self.scalars.insert(lnf_name.clone(), Cell::Missing);
            let cmd = match st.method.as_str() {
                "d0" => format!("{} {} {} {}", st.evaluator, todo, b_name, lnf_name),
                "d1" | "d1debug" => {
                    format!("{} {} {} {} {}", st.evaluator, todo, b_name, lnf_name, g_name)
                }
                _ => format!(
                    "{} {} {} {} {} {}",
                    st.evaluator, todo, b_name, lnf_name, g_name, h_name
                ),
            };
            let saved_r = std::mem::take(&mut self.r_results);
            let saved_rm = std::mem::take(&mut self.r_matrices);
            let run_res = self.exec_command_line(&cmd, true);
            self.r_results = saved_r;
            self.r_matrices = saved_rm;
            let lnf = match self.scalars.remove(&lnf_name) {
                Some(Cell::Number(x)) if x.is_finite() => x,
                _ => MISSING,
            };
            let g_out = if todo >= 1 {
                self.matrices.remove(&g_name).map(|m| m.data)
            } else {
                self.matrices.remove(&g_name);
                None
            };
            let h_out = if todo == 2 {
                self.matrices.remove(&h_name).map(|m| m.data)
            } else {
                self.matrices.remove(&h_name);
                None
            };
            self.matrices.remove(&b_name);
            run_res?;
            Ok((lnf, g_out, h_out))
        }
    }

    fn eval_ado_ml_full(
        &mut self,
        st: &MlModelState,
        b: &[f64],
        fixed: &[bool],
    ) -> Result<(f64, Vec<f64>, Mat), String> {
        let k = st.k();
        let (lnf, g_opt, h_opt) = self.eval_ado_ml(
            st,
            b,
            if matches!(st.method.as_str(), "d2" | "d2debug" | "lf2") {
                2
            } else if matches!(st.method.as_str(), "d1" | "d1debug" | "lf1") {
                1
            } else {
                0
            },
        )?;
        if is_miss(lnf) || !lnf.is_finite() {
            return Ok((MISSING, vec![MISSING; k], Mat::filled(k, k, MISSING)));
        }
        let g = match g_opt {
            Some(gv) if gv.len() == k => gv,
            _ => {
                let mut gv = vec![0.0; k];
                for j in 0..k {
                    if fixed[j] {
                        continue;
                    }
                    let eps = 1e-6 * b[j].abs().max(1.0);
                    let mut bp = b.to_vec();
                    let mut bm = b.to_vec();
                    bp[j] += eps;
                    bm[j] -= eps;
                    let (fp, _, _) = self.eval_ado_ml(st, &bp, 0)?;
                    let (fm, _, _) = self.eval_ado_ml(st, &bm, 0)?;
                    gv[j] = (fp - fm) / (2.0 * eps);
                }
                gv
            }
        };
        let hh = match h_opt {
            Some(hv) if hv.len() == k * k => Mat { r: k, c: k, d: hv },
            _ => {
                let mut hd = vec![0.0; k * k];
                let free: Vec<usize> = (0..k).filter(|&i| !fixed[i]).collect();
                if matches!(st.method.as_str(), "d1" | "d1debug" | "lf1") {
                    for &j in &free {
                        let eps = 1e-6 * b[j].abs().max(1.0);
                        let mut bp = b.to_vec();
                        let mut bm = b.to_vec();
                        bp[j] += eps;
                        bm[j] -= eps;
                        let (_, gp, _) = self.eval_ado_ml(st, &bp, 1)?;
                        let (_, gm, _) = self.eval_ado_ml(st, &bm, 1)?;
                        if let (Some(gp), Some(gm)) = (gp, gm) {
                            for &i in &free {
                                hd[i * k + j] = (gp[i] - gm[i]) / (2.0 * eps);
                            }
                        }
                    }
                    for i in 0..k {
                        for j in (i + 1)..k {
                            let avg = 0.5 * (hd[i * k + j] + hd[j * k + i]);
                            hd[i * k + j] = avg;
                            hd[j * k + i] = avg;
                        }
                    }
                } else {
                    for (ii, &i) in free.iter().enumerate() {
                        let hi = 1e-4 * b[i].abs().max(1e-3);
                        for &j in &free[ii..] {
                            let hj = 1e-4 * b[j].abs().max(1e-3);
                            if i == j {
                                let mut bp = b.to_vec();
                                let mut bm = b.to_vec();
                                bp[i] += hi;
                                bm[i] -= hi;
                                let (fp, _, _) = self.eval_ado_ml(st, &bp, 0)?;
                                let (fm, _, _) = self.eval_ado_ml(st, &bm, 0)?;
                                hd[i * k + i] = (fp - 2.0 * lnf + fm) / (hi * hi);
                            } else {
                                let mut bpp = b.to_vec();
                                let mut bpm = b.to_vec();
                                let mut bmp = b.to_vec();
                                let mut bmm = b.to_vec();
                                bpp[i] += hi; bpp[j] += hj;
                                bpm[i] += hi; bpm[j] -= hj;
                                bmp[i] -= hi; bmp[j] += hj;
                                bmm[i] -= hi; bmm[j] -= hj;
                                let (fpp, _, _) = self.eval_ado_ml(st, &bpp, 0)?;
                                let (fpm, _, _) = self.eval_ado_ml(st, &bpm, 0)?;
                                let (fmp, _, _) = self.eval_ado_ml(st, &bmp, 0)?;
                                let (fmm, _, _) = self.eval_ado_ml(st, &bmm, 0)?;
                                let val = (fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                                hd[i * k + j] = val;
                                hd[j * k + i] = val;
                            }
                        }
                    }
                }
                Mat { r: k, c: k, d: hd }
            }
        };
        Ok((lnf, g, hh))
    }

    /// Print a concise derivative check summary for `d1debug` / `d2debug` evaluators.
    fn debug_check_ado_derivatives(
        &mut self,
        st: &MlModelState,
        b: &[f64],
        fixed: &[bool],
    ) -> Result<(), String> {
        let k = st.k();
        let is_d2 = st.method == "d2debug";
        let todo = if is_d2 { 2 } else { 1 };
        let (lnf, g_opt, h_opt) = self.eval_ado_ml(st, b, todo)?;
        let dash = "-".repeat(78);
        self.ml_emit(&format!(
            "\n{dash}\nTest: Derivative check (method {})\n",
            st.method
        ));
        if is_miss(lnf) || !lnf.is_finite() {
            self.ml_emit("  f(b) is missing/non-finite; derivative check skipped\n");
            self.ml_emit(&format!("{dash}\n"));
            return Ok(());
        }
        self.ml_emit(&format!("  f(b) = {lnf:.6}\n"));
        // Numeric gradient via central differences on f(b)
        let mut g_num = vec![0.0; k];
        for j in 0..k {
            if fixed[j] {
                continue;
            }
            let eps = 1e-6 * b[j].abs().max(1.0);
            let mut bp = b.to_vec();
            let mut bm = b.to_vec();
            bp[j] += eps;
            bm[j] -= eps;
            let (fp, _, _) = self.eval_ado_ml(st, &bp, 0)?;
            let (fm, _, _) = self.eval_ado_ml(st, &bm, 0)?;
            g_num[j] = (fp - fm) / (2.0 * eps);
        }
        if let Some(ref g_ana) = g_opt {
            if g_ana.len() == k {
                let mut max_abs = 0.0f64;
                let mut max_rel = 0.0f64;
                for j in 0..k {
                    if fixed[j] {
                        continue;
                    }
                    let diff = (g_ana[j] - g_num[j]).abs();
                    let rel = diff / g_num[j].abs().max(1.0);
                    if !diff.is_finite() {
                        max_abs = f64::NAN;
                        max_rel = f64::NAN;
                        break;
                    }
                    max_abs = max_abs.max(diff);
                    max_rel = max_rel.max(rel);
                }
                self.ml_emit(&format!(
                    "  Gradient check: max abs diff = {max_abs:.3e}, max rel diff = {max_rel:.3e}\n"
                ));
            } else {
                self.ml_emit(&format!(
                    "  Gradient check: FAILED (expected length {k}, got {})\n",
                    g_ana.len()
                ));
            }
        } else {
            self.ml_emit("  Gradient check: FAILED (gradient matrix not returned)\n");
        }
        if is_d2 {
            let free: Vec<usize> = (0..k).filter(|&i| !fixed[i]).collect();
            let mut h_num = vec![0.0; k * k];
            for &j in &free {
                let eps = 1e-6 * b[j].abs().max(1.0);
                let mut bp = b.to_vec();
                let mut bm = b.to_vec();
                bp[j] += eps;
                bm[j] -= eps;
                let (_, gp, _) = self.eval_ado_ml(st, &bp, 1)?;
                let (_, gm, _) = self.eval_ado_ml(st, &bm, 1)?;
                if let (Some(gp), Some(gm)) = (gp, gm) {
                    if gp.len() == k && gm.len() == k {
                        for &i in &free {
                            h_num[i * k + j] = (gp[i] - gm[i]) / (2.0 * eps);
                        }
                    }
                }
            }
            if let Some(ref h_ana) = h_opt {
                if h_ana.len() == k * k {
                    let mut max_abs = 0.0f64;
                    let mut max_rel = 0.0f64;
                    'hess_chk: for &i in &free {
                        for &j in &free {
                            let diff = (h_ana[i * k + j] - h_num[i * k + j]).abs();
                            let rel = diff / h_num[i * k + j].abs().max(1.0);
                            if !diff.is_finite() {
                                max_abs = f64::NAN;
                                max_rel = f64::NAN;
                                break 'hess_chk;
                            }
                            max_abs = max_abs.max(diff);
                            max_rel = max_rel.max(rel);
                        }
                    }
                    self.ml_emit(&format!(
                        "  Hessian check:  max abs diff = {max_abs:.3e}, max rel diff = {max_rel:.3e}\n"
                    ));
                } else {
                    self.ml_emit(&format!(
                        "  Hessian check:  FAILED (expected {} elements, got {})\n",
                        k * k,
                        h_ana.len()
                    ));
                }
            } else {
                self.ml_emit("  Hessian check:  FAILED (Hessian matrix not returned)\n");
            }
        }
        self.ml_emit(&format!("{dash}\n"));
        Ok(())
    }

    fn exec_ml_maximize(&mut self, tail: &str, quiet: bool) -> Result<(), String> {
        let (_, opts) = split_comma(tail.trim());
        let st = self
            .ml_state
            .clone()
            .ok_or_else(|| rc_err(119, "ml model not defined"))?;
        let mut maxiter = st.default_maxiter;
        let mut nolog = st.default_nolog;
        let mut nooutput = false;
        let mut noclear = false;
        let mut level = self.level;

        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            if low == "nolog" || low == "nolo" || low == "nol" {
                nolog = true;
            } else if low == "log" {
                nolog = false;
            } else if low == "nooutput" || low == "nooutpu" || low == "nooutp" || low == "noout" {
                nooutput = true;
            } else if low == "noclear" {
                noclear = true;
            } else if let Some(it_s) = parse_paren_option(&tok, &["iterate", "iterat", "itera", "iter"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(it_s.trim(), &env)? {
                    maxiter = v.max(0.0) as usize;
                }
            } else if let Some(lv) = parse_paren_option(&tok, &["level", "lev"]) {
                let env = self.scalar_env();
                if let Cell::Number(v) = evaluate(lv.trim(), &env)? {
                    level = v;
                }
            } else if matches!(
                low.as_str(),
                "difficult" | "diff" | "trace" | "gradient" | "grad" | "showstep"
                    | "hessian" | "hess" | "shownrtolerance" | "shownrtol"
                    | "nonrtolerance" | "nonrtol" | "qtolerance" | "qtol" | "nodots" | "dots"
                    | "nocnsnotes" | "nocnsnote"
            ) || parse_paren_option(
                &tok,
                &[
                    "technique", "tech", "tolerance", "tol", "ltolerance", "ltol",
                    "nrtolerance", "nrtol", "gtolerance", "gtol", "search", "repeat",
                    "diparm", "neq",
                ],
            )
            .is_some()
            {
                // accepted optimization / display knobs
            }
        }

        let k = st.k();
        let fixed = st.fixed_mask();
        let (b_hat, v_mat, v_modelbased_opt, lnf, converged, iters, grad_final, ilog_vals) = if st.is_mata {
            let hname = st
                .mata_handle_name
                .clone()
                .ok_or_else(|| rc_err(119, "ml Mata handle missing"))?;
            let opt_rc = {
                let mata = self.mata.as_ref().ok_or_else(|| rc_err(119, "Mata engine unavailable"))?;
                match mata.get_global(&hname) {
                    Some(Value::Opt(rc)) => rc.clone(),
                    _ => return Err(rc_err(119, "ml Mata handle was cleared")),
                }
            };
            {
                let mut ms = opt_rc.borrow_mut();
                ms.b0 = Some(Mat::row(st.b0.clone()));
                ms.maxiter = maxiter;
                ms.vce_type = st.vce_type.clone();
                ms.cluster_ids = st.cluster_ids.clone();
                ms.constraints = st.constraints.clone();
            }
            let mut mata = self.mata.take().unwrap();
            let run_res = {
                let mut host = mata_host::MataHost { interp: self, quiet };
                mata.moptimize_run_handle(&opt_rc, &mut host)
            };
            self.mata = Some(mata);
            run_res?;
            let ms = opt_rc.borrow();
            let v_mb_opt = if st.vce_type == "robust"
                || st.vce_type == "cluster"
                || st.vce_type == "linearized"
            {
                ms.hessian
                    .as_ref()
                    .and_then(|h| sym_neg_inv_constrained(h, &fixed).ok())
            } else {
                None
            };
            let grad_final = ms
                .gradient
                .clone()
                .map(|m| m.d)
                .unwrap_or_else(|| vec![0.0; k]);
            let ilog_vals = vec![ms.value];
            (
                ms.coefs.clone().unwrap_or_else(|| Mat::filled(1, k, 0.0)).d,
                ms.v.clone().unwrap_or_else(|| Mat::filled(k, k, 0.0)),
                v_mb_opt,
                ms.value,
                ms.converged,
                ms.iterations,
                grad_final,
                ilog_vals,
            )
        } else {
            let mut b = st.b0.clone();
            let (mut lnf, mut g, mut hess) = self.eval_ado_ml_full(&st, &b, &fixed)?;
            if is_miss(lnf) || !lnf.is_finite() {
                // Automatic feasible initial-value search (analogous to Stata `ml search`).
                let eq0_cons_idx = st.col_names.iter().zip(st.col_eqs.iter()).position(|(cn, eq)| {
                    cn == "_cons" && eq == st.equations.first().map(|e| e.name.as_str()).unwrap_or("")
                });
                let y_mean = st
                    .equations
                    .first()
                    .and_then(|e| e.depvars.first())
                    .and_then(|yn| {
                        let ds = self.dataset.as_ref()?;
                        let ci = ds.column_index(yn).ok()?;
                        let mut sum = 0.0_f64;
                        let mut cnt = 0.0_f64;
                        for (ri, row) in ds.rows.iter().enumerate() {
                            if !st.sample_mask.get(ri).copied().unwrap_or(false) {
                                continue;
                            }
                            if let Some(v) = row[ci].as_number() {
                                if v.is_finite() {
                                    sum += v;
                                    cnt += 1.0;
                                }
                            }
                        }
                        if cnt > 0.0 { Some(sum / cnt) } else { None }
                    });
                let anc_idxs: Vec<usize> = (0..k)
                    .filter(|&j| {
                        !fixed[j]
                            && st
                                .col_eqs
                                .get(j)
                                .map(|eq| {
                                    let low = eq.to_ascii_lowercase();
                                    low.starts_with("ln")
                                        || st
                                            .equations
                                            .iter()
                                            .any(|e| &e.name == eq && e.freeparm)
                                })
                                .unwrap_or(false)
                    })
                    .collect();
                let mut mu_cands = vec![0.0_f64];
                if let Some(ym) = y_mean {
                    if ym != 0.0 && ym.is_finite() {
                        mu_cands.push(ym);
                    }
                }
                let anc_cands = [0.0_f64, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
                let mut found = false;
                'search: for &av in &anc_cands {
                    for &mv in &mu_cands {
                        let mut cand = st.b0.clone();
                        if let Some(ci) = eq0_cons_idx {
                            if !fixed[ci] {
                                cand[ci] = mv;
                            }
                        }
                        for &ai in &anc_idxs {
                            cand[ai] = av;
                        }
                        if let Ok((cf, cg, ch)) = self.eval_ado_ml_full(&st, &cand, &fixed) {
                            if !is_miss(cf) && cf.is_finite() {
                                b = cand;
                                lnf = cf;
                                g = cg;
                                hess = ch;
                                found = true;
                                break 'search;
                            }
                        }
                    }
                }
                if !found {
                    return Err(rc_err(430, "initial values not feasible"));
                }
            }
            if !quiet && matches!(st.method.as_str(), "d1debug" | "d2debug") {
                self.debug_check_ado_derivatives(&st, &b, &fixed)?;
            }
            let mut ilog_vals = vec![lnf];
            let crit_iter_label = if let Some(ref ct) = st.crittype_override {
                ct.as_str()
            } else if st.vce_type == "robust"
                || st.vce_type == "cluster"
                || st.vce_type == "linearized"
            {
                "log pseudolikelihood"
            } else {
                "log likelihood"
            };
            if !quiet && !nolog {
                self.ml_emit(&format!("Iteration 0:   {crit_iter_label} = {lnf:>12.5}\n"));
            }
            let mut converged = false;
            let mut iters = 0usize;
            for it in 0..maxiter.min(500) {
                let dir = ascent_direction(&g, &hess, &fixed);
                let nr: f64 = dir.iter().zip(&g).map(|(d, gv)| d * gv).sum();
                let gnorm: f64 = g
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| !fixed[*i])
                    .map(|(_, gv)| gv * gv)
                    .sum::<f64>()
                    .sqrt();
                if (nr.is_finite() && nr.abs() < 1e-10) || gnorm < 1e-8 {
                    converged = true;
                    break;
                }
                let mut step = 1.0;
                let mut accepted = false;
                for _ in 0..60 {
                    let cand: Vec<f64> = (0..k)
                        .map(|j| if fixed[j] { b[j] } else { b[j] + step * dir[j] })
                        .collect();
                    let (l2, _, _) = self.eval_ado_ml(&st, &cand, 0)?;
                    if !is_miss(l2) && l2.is_finite() && l2 >= lnf - 1e-12 * lnf.abs().max(1.0) {
                        let (l3, g3, h3) = self.eval_ado_ml_full(&st, &cand, &fixed)?;
                        if !is_miss(l3) && l3.is_finite() {
                            let dnorm = cand
                                .iter()
                                .zip(&b)
                                .map(|(a, c)| (a - c).abs() / c.abs().max(1.0))
                                .fold(0.0f64, f64::max);
                            let vdiff = (l3 - lnf).abs() / lnf.abs().max(1.0);
                            b = cand;
                            lnf = l3;
                            g = g3;
                            hess = h3;
                            accepted = true;
                            iters = it + 1;
                            if ilog_vals.len() < 20 {
                                ilog_vals.push(lnf);
                            }
                            if !quiet && !nolog {
                                self.ml_emit(&format!(
                                    "Iteration {iters}:   {crit_iter_label} = {lnf:>12.5}\n"
                                ));
                            }
                            if dnorm < 1e-10 && vdiff < 1e-12 && nr.abs() < 1e-6 {
                                converged = true;
                            }
                            break;
                        }
                    }
                    step *= 0.5;
                }
                if converged {
                    break;
                }
                if !accepted {
                    if nr.abs() < 1e-6 || gnorm < 1e-5 {
                        converged = true;
                    }
                    break;
                }
            }
            if maxiter == 0 {
                converged = true;
            }
            let v_mb = sym_neg_inv_constrained(&hess, &fixed)?;
            let (v_mat, v_mb_opt) = if st.vce_type == "robust"
                || st.vce_type == "cluster"
                || st.vce_type == "linearized"
            {
                if let Some(v_rob) = self.compute_ado_sandwich_vce(&st, &b, &v_mb)? {
                    (v_rob, Some(v_mb))
                } else {
                    (v_mb, None)
                }
            } else if st.vce_type == "opg" {
                if let Some(v_opg) = self.compute_ado_opg_vce(&st, &b, &fixed)? {
                    (v_opg, None)
                } else {
                    (v_mb, None)
                }
            } else {
                (v_mb, None)
            };
            (b, v_mat, v_mb_opt, lnf, converged, iters, g, ilog_vals)
        };

        // Post e() results
        let n_obs = st
            .obs_override
            .or(st.svy_n_total)
            .unwrap_or_else(|| st.sample_indices().len());
        let rank = fixed.iter().filter(|&&f| !f).count();
        let k_eq = st.equations.len();
        let depvars: Vec<String> = st
            .equations
            .iter()
            .flat_map(|e| e.depvars.clone())
            .collect();

        let b_mat = StataMatrix {
            rows: 1,
            cols: k,
            data: b_hat.clone(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: st.col_names.clone(),
            col_eqs: st.col_eqs.clone(),
        };
        let v_sm = StataMatrix {
            rows: k,
            cols: k,
            data: v_mat.d.clone(),
            row_names: st.col_names.clone(),
            row_eqs: st.col_eqs.clone(),
            col_names: st.col_names.clone(),
            col_eqs: st.col_eqs.clone(),
        };

        self.e_results.clear();
        self.e_matrices.clear();
        self.last_regression = None;
        self.e_sample = Some(
            st.svy_full_mask
                .clone()
                .unwrap_or_else(|| st.sample_mask.clone()),
        );

        let mut bc = HashMap::new();
        let mut sc = HashMap::new();
        for (j, &bh) in b_hat.iter().enumerate().take(k) {
            let vv = v_mat.at(j, j);
            let se = if vv >= 0.0 { vv.sqrt() } else { f64::NAN };
            bc.insert(format!("{}:{}", st.col_eqs[j], st.col_names[j]), bh);
            sc.insert(format!("{}:{}", st.col_eqs[j], st.col_names[j]), se);
            bc.entry(st.col_names[j].clone()).or_insert(bh);
            sc.entry(st.col_names[j].clone()).or_insert(se);
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);

        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_sm);
        if let Some(v_mb) = v_modelbased_opt {
            self.e_matrices.insert(
                "V_modelbased".to_string(),
                StataMatrix {
                    rows: k,
                    cols: k,
                    data: v_mb.d,
                    row_names: st.col_names.clone(),
                    row_eqs: st.col_eqs.clone(),
                    col_names: st.col_names.clone(),
                    col_eqs: st.col_eqs.clone(),
                },
            );
        }
        self.e_matrices.insert(
            "gradient".to_string(),
            StataMatrix {
                rows: 1,
                cols: k,
                data: grad_final,
                row_names: vec!["y1".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: st.col_names.clone(),
                col_eqs: st.col_eqs.clone(),
            },
        );
        let ilog_data = if ilog_vals.is_empty() {
            vec![lnf]
        } else {
            ilog_vals
        };
        let ilog_len = ilog_data.len();
        self.e_matrices.insert(
            "ilog".to_string(),
            StataMatrix {
                rows: 1,
                cols: ilog_len,
                data: ilog_data,
                row_names: vec!["r1".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: (1..=ilog_len).map(|i| format!("c{i}")).collect(),
                col_eqs: vec!["_".to_string(); ilog_len],
            },
        );
        if !st.constraints.is_empty() {
            let nc = st.constraints.len();
            let mut cdata = vec![0.0; nc * (k + 1)];
            for (ci, &(idx, val)) in st.constraints.iter().enumerate() {
                if idx < k {
                    cdata[ci * (k + 1) + idx] = 1.0;
                }
                cdata[ci * (k + 1) + k] = val;
            }
            let mut cnames = st.col_names.clone();
            cnames.push("_r".to_string());
            let mut ceqs = st.col_eqs.clone();
            ceqs.push("_".to_string());
            self.e_matrices.insert(
                "Cns".to_string(),
                StataMatrix {
                    rows: nc,
                    cols: k + 1,
                    data: cdata,
                    row_names: (1..=nc).map(|i| format!("c{i}")).collect(),
                    row_eqs: vec!["_".to_string(); nc],
                    col_names: cnames,
                    col_eqs: ceqs,
                },
            );
        }

        self.e_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(lnf));
        self.e_results.insert("k".to_string(), Cell::Number(k as f64));
        self.e_results.insert("k_eq".to_string(), Cell::Number(k_eq as f64));
        self.e_results.insert("k_eq_model".to_string(), Cell::Number(k_eq as f64));
        self.e_results.insert("k_aux".to_string(), Cell::Number(0.0));
        self.e_results.insert("k_dv".to_string(), Cell::Number(depvars.len() as f64));
        self.e_results.insert("df_m".to_string(), Cell::Number(rank.saturating_sub(k_eq) as f64));
        self.e_results.insert("rank".to_string(), Cell::Number(rank as f64));
        self.e_results.insert("converged".to_string(), Cell::Number(if converged { 1.0 } else { 0.0 }));
        self.e_results.insert("rc".to_string(), Cell::Number(if converged { 0.0 } else { 430.0 }));
        self.e_results.insert("ic".to_string(), Cell::Number(iters as f64));
        self.e_results.insert("cmd".to_string(), Cell::String("ml".to_string()));
        self.e_results.insert("ml_method".to_string(), Cell::String(st.method.clone()));
        self.e_results.insert("user".to_string(), Cell::String(st.evaluator.clone()));
        self.e_results.insert("title".to_string(), Cell::String(st.title.clone()));
        self.e_results.insert("depvar".to_string(), Cell::String(depvars.join(" ")));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("vce".to_string(), Cell::String(st.vce_type.clone()));
        self.e_results.insert("opt".to_string(), Cell::String("moptimize".to_string()));
        self.e_results.insert("which".to_string(), Cell::String("max".to_string()));
        self.e_results.insert("deriv_useminbound".to_string(), Cell::String("off".to_string()));
        let crittype = if let Some(ref ct) = st.crittype_override {
            ct.as_str()
        } else if st.vce_type == "robust"
            || st.vce_type == "cluster"
            || st.vce_type == "linearized"
        {
            "Log pseudolikelihood"
        } else {
            "log likelihood"
        };
        self.e_results.insert("crittype".to_string(), Cell::String(crittype.to_string()));
        if st.vce_type == "robust" {
            self.e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        } else if st.vce_type == "opg" {
            self.e_results.insert("vcetype".to_string(), Cell::String("OPG".to_string()));
        } else if st.vce_type == "linearized" {
            self.e_results.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
            self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
            if let Some(n_sub) = st.svy_n_sub {
                self.e_results.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
            }
            if let Some(ref sp) = st.subpop_var {
                self.e_results.insert("subpop".to_string(), Cell::String(sp.clone()));
            }
            if let Some(ns) = st.svy_n_strata {
                self.e_results.insert("N_strata".to_string(), Cell::Number(ns as f64));
            }
            if let Some(np) = st.svy_n_psu {
                self.e_results.insert("N_psu".to_string(), Cell::Number(np as f64));
            }
            if let (Some(ns), Some(np)) = (st.svy_n_strata, st.svy_n_psu) {
                self.e_results.insert(
                    "df_r".to_string(),
                    Cell::Number(np.saturating_sub(ns).max(1) as f64),
                );
            }
            if let Some(pop) = st.svy_pop_size {
                self.e_results.insert("N_pop".to_string(), Cell::Number(pop));
            }
            if let Some(spop) = st.svy_subpop_size {
                self.e_results.insert("N_subpop".to_string(), Cell::Number(spop));
            }
        } else if st.vce_type == "cluster" {
            self.e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            if let Some(cv) = &st.cluster_var {
                self.e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
                if let Some(cids) = &st.cluster_ids {
                    let mut uniq = cids.clone();
                    uniq.sort_unstable();
                    uniq.dedup();
                    self.e_results.insert("N_clust".to_string(), Cell::Number(uniq.len() as f64));
                }
            }
        }
        for (ei, eq) in st.equations.iter().enumerate() {
            if let Some(ref off) = eq.offset {
                self.e_results
                    .insert(format!("offset{}", ei + 1), Cell::String(off.clone()));
                if ei == 0 {
                    self.e_results
                        .insert("offset".to_string(), Cell::String(off.clone()));
                }
            }
        }
        if let (Some(wt), Some(we)) = (&st.weight_type, &st.weight_exp) {
            self.e_results.insert("wtype".to_string(), Cell::String(wt.clone()));
            self.e_results.insert("wexp".to_string(), Cell::String(we.clone()));
        }

        // Compute model LR chi2 when lf0() / continue was specified, else Wald chi2.
        if let Some((k0, ll0)) = st.lf0 {
            let df_lr = rank.saturating_sub(k0);
            let lr_chi2 = (2.0 * (lnf - ll0)).max(0.0);
            self.e_results
                .insert("ll_0".to_string(), Cell::Number(ll0));
            self.e_results
                .insert("df_m".to_string(), Cell::Number(df_lr as f64));
            self.e_results
                .insert("chi2type".to_string(), Cell::String("LR".to_string()));
            self.e_results
                .insert("chi2".to_string(), Cell::Number(lr_chi2));
            if df_lr > 0 {
                let pv = crate::regression::chi2_sf(lr_chi2, df_lr as f64);
                self.e_results.insert("p".to_string(), Cell::Number(pv));
            }
        } else if let (Some(bm), Some(vm)) = (self.e_matrices.get("b"), self.e_matrices.get("V")) {
            let slope_idxs: Vec<usize> = (0..bm.cols)
                .filter(|&j| bm.col_names.get(j).map(|s| s != "_cons").unwrap_or(true))
                .collect();
            let df_w = slope_idxs.len();
            if df_w > 0 {
                let bs: Vec<f64> = slope_idxs.iter().map(|&j| bm.data[j]).collect();
                let vs: Vec<Vec<f64>> = slope_idxs
                    .iter()
                    .map(|&a| slope_idxs.iter().map(|&b| vm.data[a * vm.cols + b]).collect())
                    .collect();
                if let Ok(sol) = crate::regression::solve_linear_system(&vs, &bs) {
                    let w: f64 = bs.iter().zip(&sol).map(|(a, b)| a * b).sum::<f64>().max(0.0);
                    let pv = crate::regression::chi2_sf(w, df_w as f64);
                    self.e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
                    self.e_results.insert("chi2".to_string(), Cell::Number(w));
                    self.e_results.insert("p".to_string(), Cell::Number(pv));
                }
            }
        }

        // Print output table
        if !quiet && !nooutput {
            self.emit_ml_header();
            let freeparm_eqs: Vec<String> = st
                .equations
                .iter()
                .filter(|e| e.freeparm)
                .map(|e| e.name.clone())
                .collect();
            let _ = self.emit_ml_coef_table(level, &freeparm_eqs, &MlDisplayOpts::default());
        }

        if !noclear {
            self.clear_ml_state();
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run_do(src: &str) -> Result<Interpreter, String> {
        let mut interp = Interpreter::new(RunOptions {
            workdir: std::env::temp_dir(),
            ignore_cd: false,
            username: "test".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 100_000,
            max_loop_iters: 100_000,
            timeout_secs: None,
            adopath: Vec::new(),
            no_profile: false,
        });
        let lines = prepare_lines(src);
        let mut idx = 0;
        let stmts = parse_statements(&lines, &mut idx, false, 0)?;
        interp.exec_block(&stmts)?;
        Ok(interp)
    }

    #[test]
    fn ml_subcommands_and_error_codes() {
        let res = run_do("ml maximize");
        assert!(res.is_err());
        assert_eq!(error_to_rc(&res.err().unwrap()), 119);

        let res = run_do("ml model badmethod foo (y = x)");
        assert!(res.is_err());
        assert_eq!(error_to_rc(&res.err().unwrap()), 198);

        let interp = run_do(
            r#"
            clear
            set obs 20
            gen x = _n / 10
            gen y = 2 + 3 * x
            program define quad_lf
                args lnf mu
                quietly replace `lnf' = -($ML_y1 - `mu')^2
            end
            constraint free
            assert r(free) == 1
            constraint 1 [mu]x = 3
            ml model lf quad_lf (mu: y = x), constraints(1)
            ml init mu:_cons=1.5
            ml query
            ml check
            ml maximize, nolog noclear
            ml count
            ml clear
            assert abs(_b[mu:x] - 3) < 1e-12
            assert abs(_b[mu:_cons] - 2) < 1e-6
            assert abs([mu]_b[_cons] - 2) < 1e-6
            assert abs([mu]_cons - 2) < 1e-6
            "#,
        )
        .expect("constrained ml should succeed");
        assert_eq!(interp.e_results.get("converged"), Some(&Cell::Number(1.0)));
    }

    #[test]
    fn upgrade_quoted_macros_handles_embedded_quotes() {
        assert_eq!(
            Interpreter::upgrade_quoted_macros_in_cond(r#""`mulist'"!="""#),
            r#"`"`mulist'"'!="""#
        );
        // Already compound-quoted stays untouched.
        assert_eq!(
            Interpreter::upgrade_quoted_macros_in_cond(r#"`"`mulist'"'!="""#),
            r#"`"`mulist'"'!="""#
        );
    }
}
