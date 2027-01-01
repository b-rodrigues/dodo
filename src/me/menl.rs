//! Nonlinear mixed-effects (`menl`) engine using Lindstrom–Bates (1990)
//! alternating PNLS/LME linearization.

use std::collections::{BTreeMap, HashMap, HashSet};

use crate::dataset::{Cell, Dataset};
use crate::erm::cholesky_lower_mat;
use crate::errors::rc_err;
use crate::regression::{chi2_sf, invert_matrix, normal_inv_cdf};

use super::{
    IntMethod, MeCommand, MeFamily, MeFittedModel, MeGroupSummary, MeLink, MeResidualResult,
    MeVce, ReCovResult, ReCovType, ResidualCovSpec,
};

// ---------------------------------------------------------------------------
// Public state retained on `MeFittedModel` for `menl` postestimation
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum MenlResType {
    Identity,
    PowerYhat { noconstant: bool },
    Ar1 { t_var: String, group_var: Option<String> },
    Ctar1 { t_var: String, group_var: Option<String> },
    Exchangeable { group_var: String },
}

#[derive(Debug, Clone)]
pub struct MenlCovBlock {
    pub lvl_idx: usize,
    pub path_label: String,
    pub re_names: Vec<String>,
    pub cov_type: ReCovType,
    pub theta_offset: usize,
    pub n_params: usize,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct MenlDefine {
    pub name: String,
    pub expr: Expr,
    pub is_lincomb: bool,
    pub lincomb_terms: Vec<String>,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct MenlState {
    pub depvar_name: String,
    pub depvar_col: usize,
    pub main_expr: Expr,
    pub defines: Vec<MenlDefine>,
    pub define_map: HashMap<String, usize>,
    pub tsinit: HashMap<String, Expr>,
    pub tsorder_var: Option<String>,
    pub tsorder_col: Option<usize>,
    pub tsmissing: bool,
    pub res_type: MenlResType,
    pub res_t_col: Option<usize>,
    pub res_group_col: Option<usize>,
    /// Unique hierarchy paths ordered top-down, e.g. `[["wafer"], ["wafer", "site"]]`
    pub level_paths: Vec<Vec<String>>,
    pub level_cols: Vec<Vec<usize>>,
    /// All unique RE symbols in declaration order
    pub re_names: Vec<String>,
    pub re_paths: Vec<Vec<String>>,
    pub re_lvl_idx: Vec<usize>,
    pub cov_blocks: Vec<MenlCovBlock>,
    /// Fixed parameter names (`eq:name`, with eq `/` for scalars)
    pub param_eqs: Vec<String>,
    pub param_names: Vec<String>,
    pub param_map: HashMap<String, usize>,
    /// Estimated fixed parameters `beta`
    pub beta_hat: Vec<f64>,
    /// Estimated RE covariance matrices (one per `cov_block`)
    pub g_blocks: Vec<Vec<Vec<f64>>>,
    /// Estimated residual variance parameters (`sigma2`, plus `delta`/`const`/`rho`)
    pub sigma2: f64,
    pub res_delta: f64,
    pub res_const: f64,
    pub res_rho: f64,
    /// Cluster structure: per top-level cluster, dataset row indices (sorted by `tsorder` if set)
    pub cluster_rows: Vec<Vec<usize>>,
    pub cluster_keys: Vec<String>,
    /// Group key -> sg_id mapping per unique level path (`level_paths.len()`)
    pub level_group_maps: Vec<HashMap<String, usize>>,
    pub level_group_counts: Vec<usize>,
    /// Estimated BLUPs: `u_hat[re_idx][sg_id]`
    pub u_hat: Vec<Vec<f64>>,
    /// Map from dataset row -> `(cluster_idx, pos_in_cluster)`
    pub row_to_cluster_pos: HashMap<usize, (usize, usize)>,
    /// Map from dataset row -> `sg_id` per level (`level_paths.len()`)
    pub row_sg_ids: HashMap<usize, Vec<usize>>,
    /// Active covariate variable column names cache
    pub var_cols: HashMap<String, usize>,
    /// Cached residual-power `|yhat|` from final fit
    pub last_yhat_by_row: HashMap<usize, f64>,
}

// ---------------------------------------------------------------------------
// Expression AST
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
    And,
    Or,
}

#[derive(Debug, Clone)]
pub enum Expr {
    Num(f64),
    Var(String),
    /// Indicator `level.var == level`
    FactorInd { var: String, level: f64 },
    /// Free parameter index into `beta`
    Param(usize),
    /// Named expression reference `{phi1:}`
    Ref(String),
    /// Lagged named expression reference `L.{conc:}`
    LagRef(String),
    /// Time difference `D.var`
    DiffVar(String),
    /// Random effect index into `re_names`
    Re(usize),
    Neg(Box<Expr>),
    Not(Box<Expr>),
    Bin(BinOp, Box<Expr>, Box<Expr>),
    Call(String, Vec<Expr>),
}

// ---------------------------------------------------------------------------
// Helpers: matrix ops & parsing
// ---------------------------------------------------------------------------

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter().map(|r| dot(r, x)).collect()
}

fn symmetrize(a: &mut [Vec<f64>]) {
    let n = a.len();
    for i in 0..n {
        for j in (i + 1)..n {
            let v = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = v;
            a[j][i] = v;
        }
    }
}

fn chol_logdet(a: &[Vec<f64>]) -> Option<(Vec<Vec<f64>>, f64)> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    let mut ld = 0.0;
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 1e-18 || !s.is_finite() {
                    return None;
                }
                let d = s.sqrt();
                l[i][j] = d;
                ld += 2.0 * d.ln();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some((l, ld))
}

fn solve_lower(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut x = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i {
            s -= l[i][j] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

fn solve_upper_from_lower(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= l[j][i] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

fn solve_chol(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let y = solve_lower(l, b);
    solve_upper_from_lower(l, &y)
}

fn invert_chol(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut inv = vec![vec![0.0; n]; n];
    for j in 0..n {
        let mut e = vec![0.0; n];
        e[j] = 1.0;
        let col = solve_chol(l, &e);
        for i in 0..n {
            inv[i][j] = col[i];
        }
    }
    inv
}

fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

fn pinv_symmetric(a: &[Vec<f64>], tol_rel: f64) -> Vec<Vec<f64>> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(a);
    let max_ev = evals.iter().copied().fold(0.0_f64, f64::max);
    let thresh = max_ev * tol_rel;
    let mut out = vec![vec![0.0; n]; n];
    for k in 0..n {
        if evals[k] > thresh && evals[k] > 1e-18 {
            let w = 1.0 / evals[k];
            for i in 0..n {
                for j in 0..n {
                    out[i][j] += w * evecs[i][k] * evecs[j][k];
                }
            }
        }
    }
    out
}

fn cell_key(c: &Cell) -> String {
    match c {
        Cell::Number(v) => {
            if (*v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
                format!("{}", v.round() as i64)
            } else {
                format!("{v}")
            }
        }
        Cell::String(s) => s.clone(),
        Cell::Missing | Cell::ExtendedMissing(_) => ".".to_string(),
    }
}

fn split_top_level_comma(s: &str) -> (&str, &str) {
    let mut paren = 0i32;
    let mut brace = 0i32;
    let mut bracket = 0i32;
    let mut in_quote = false;
    for (i, ch) in s.char_indices() {
        if ch == '"' {
            in_quote = !in_quote;
            continue;
        }
        if in_quote {
            continue;
        }
        match ch {
            '(' => paren += 1,
            ')' => paren -= 1,
            '{' => brace += 1,
            '}' => brace -= 1,
            '[' => bracket += 1,
            ']' => bracket -= 1,
            ',' if paren == 0 && brace == 0 && bracket == 0 => {
                return (&s[..i], &s[i + 1..]);
            }
            _ => {}
        }
    }
    (s, "")
}

/// Split option tokens at top level (respecting nested parens, braces, quotes).
fn split_menl_opts(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut paren = 0i32;
    let mut brace = 0i32;
    let mut bracket = 0i32;
    let mut in_quote = false;
    for ch in s.chars() {
        if ch == '"' {
            in_quote = !in_quote;
            cur.push(ch);
            continue;
        }
        if !in_quote {
            match ch {
                '(' => paren += 1,
                ')' => paren -= 1,
                '{' => brace += 1,
                '}' => brace -= 1,
                '[' => bracket += 1,
                ']' => bracket -= 1,
                _ => {}
            }
            if ch.is_whitespace() && paren == 0 && brace == 0 && bracket == 0 {
                let t = cur.trim().to_string();
                if !t.is_empty() {
                    out.push(t);
                }
                cur.clear();
                continue;
            }
        }
        cur.push(ch);
    }
    let t = cur.trim().to_string();
    if !t.is_empty() {
        out.push(t);
    }
    out
}

fn parse_menl_paren_opt(opt: &str, names: &[&str]) -> Option<String> {
    let open = opt.find('(')?;
    if !opt.ends_with(')') {
        return None;
    }
    let kw = opt[..open].trim().to_ascii_lowercase();
    if names.iter().any(|&n| n == kw) {
        Some(opt[open + 1..opt.len() - 1].to_string())
    } else {
        None
    }
}

fn glob_match(pattern: &str, text: &str) -> bool {
    let p = pattern.as_bytes();
    let t = text.as_bytes();
    let (mut pi, mut ti) = (0usize, 0usize);
    let mut star: Option<usize> = None;
    let mut match_t = 0usize;
    while ti < t.len() {
        if pi < p.len() && (p[pi] == b'?' || p[pi].eq_ignore_ascii_case(&t[ti])) {
            pi += 1;
            ti += 1;
        } else if pi < p.len() && p[pi] == b'*' {
            star = Some(pi);
            match_t = ti;
            pi += 1;
        } else if let Some(sp) = star {
            pi = sp + 1;
            match_t += 1;
            ti = match_t;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == b'*' {
        pi += 1;
    }
    pi == p.len()
}

// ---------------------------------------------------------------------------
// Command parser
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ParsedMenl {
    pub is_replay: bool,
    pub depvar: String,
    pub rhs_expr: String,
    pub if_cond: Option<String>,
    pub in_range: Option<String>,
    pub defines: Vec<(String, String)>,
    pub cov_specs: Vec<(Vec<String>, ReCovType)>,
    pub res_type: MenlResType,
    pub init_map: HashMap<String, f64>,
    pub init_fixed: bool,
    pub tsinit: Vec<(String, String)>,
    pub tsorder_var: Option<String>,
    pub tsmissing: bool,
    pub reml: bool,
    pub show_variance: bool,
    pub show_variance_explicit: Option<bool>,
    pub noheader: bool,
    pub nogroup: bool,
    pub notable: bool,
    pub nofetable: bool,
    pub noretable: bool,
    pub coeflegend: bool,
    pub estmetric: bool,
    pub nolog: bool,
    pub noci: bool,
    pub nopvalues: bool,
    pub iterate: Option<usize>,
    pub level: f64,
}

fn parse_menl_cov_type(s: &str) -> Result<ReCovType, String> {
    let low = s.trim().to_ascii_lowercase();
    if "unstructured".starts_with(&low) && low.len() >= 2 {
        Ok(ReCovType::Unstructured)
    } else if "exchangeable".starts_with(&low) && low.len() >= 2 {
        Ok(ReCovType::Exchangeable)
    } else if "identity".starts_with(&low) && low.len() >= 2 {
        Ok(ReCovType::Identity)
    } else if "independent".starts_with(&low) && low.len() >= 3 {
        Ok(ReCovType::Independent)
    } else {
        Err(rc_err(198, format!("invalid covariance type '{s}'")))
    }
}

fn strip_if_in(s: &str) -> (String, Option<String>, Option<String>) {
    let mut paren = 0i32;
    let mut brace = 0i32;
    let mut in_quote = false;
    let mut if_pos = None;
    let mut in_pos = None;
    let bytes = s.as_bytes();
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_quote = !in_quote,
            '(' if !in_quote => paren += 1,
            ')' if !in_quote => paren -= 1,
            '{' if !in_quote => brace += 1,
            '}' if !in_quote => brace -= 1,
            _ => {}
        }
        if !in_quote && paren == 0 && brace == 0 {
            let prev_ws = i == 0 || bytes[i - 1].is_ascii_whitespace();
            let rest = &s[i..];
            let is_if = rest.starts_with("if ")
                || rest.starts_with("if\t")
                || rest.starts_with("if(");
            let is_in = rest.starts_with("in ") || rest.starts_with("in\t");
            if prev_ws && is_if && if_pos.is_none() {
                if_pos = Some(i);
            } else if prev_ws && is_in && in_pos.is_none() {
                in_pos = Some(i);
            }
        }
    }
    let cut = [if_pos, in_pos].into_iter().flatten().min().unwrap_or(s.len());
    let main = s[..cut].trim().to_string();
    let if_c = if_pos.map(|p| {
        let end = in_pos.filter(|&q| q > p).unwrap_or(s.len());
        s[p + 2..end].trim().to_string()
    });
    let in_c = in_pos.map(|p| {
        let end = if_pos.filter(|&q| q > p).unwrap_or(s.len());
        s[p + 2..end].trim().to_string()
    });
    (main, if_c, in_c)
}

pub fn parse_menl_command(rest: &str, default_level: f64) -> Result<ParsedMenl, String> {
    let trimmed = rest.trim();
    let (main_raw, opts_raw) = split_top_level_comma(trimmed);
    let main_trimmed = main_raw.trim();

    let mut out = ParsedMenl {
        is_replay: main_trimmed.is_empty(),
        depvar: String::new(),
        rhs_expr: String::new(),
        if_cond: None,
        in_range: None,
        defines: Vec::new(),
        cov_specs: Vec::new(),
        res_type: MenlResType::Identity,
        init_map: HashMap::new(),
        init_fixed: false,
        tsinit: Vec::new(),
        tsorder_var: None,
        tsmissing: false,
        reml: false,
        show_variance: true,
        show_variance_explicit: None,
        noheader: false,
        nogroup: false,
        notable: false,
        nofetable: false,
        noretable: false,
        coeflegend: false,
        estmetric: false,
        nolog: false,
        noci: false,
        nopvalues: false,
        iterate: None,
        level: default_level,
    };

    if !out.is_replay {
        let (main_no_qual, if_c, in_c) = strip_if_in(main_trimmed);
        out.if_cond = if_c;
        out.in_range = in_c;
        let Some((lhs, rhs)) = main_no_qual.split_once('=') else {
            return Err(rc_err(198, "menl syntax: menl depvar = <expr> [, options]"));
        };
        out.depvar = lhs.trim().to_string();
        out.rhs_expr = rhs.trim().to_string();
    }

    let mut has_resvar = false;
    let mut has_rescorr = false;
    let mut has_rescov = false;
    for opt in split_menl_opts(opts_raw) {
        let low = opt.trim().to_ascii_lowercase();
        if low.is_empty() {
            continue;
        }
        if let Some(inner) = parse_menl_paren_opt(&opt, &["define", "def"]) {
            let Some((nm, body)) = inner.split_once(':') else {
                return Err(rc_err(198, format!("invalid define() option '{inner}'")));
            };
            out.defines.push((nm.trim().to_string(), body.trim().to_string()));
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["covariance", "cov"]) {
            let (re_part, cov_part) = split_top_level_comma(&inner);
            let names: Vec<String> = re_part.split_whitespace().map(String::from).collect();
            let ctype = parse_menl_cov_type(cov_part)?;
            out.cov_specs.push((names, ctype));
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["resvariance", "resvar"]) {
            if has_resvar || has_rescorr || has_rescov {
                return Err(rc_err(198, "may not combine multiple residual covariance options"));
            }
            has_resvar = true;
            let (head, subopts) = split_top_level_comma(&inner);
            let mut h_toks = head.split_whitespace();
            let h_low = h_toks.next().unwrap_or("").to_ascii_lowercase();
            let h_arg = h_toks.next().map(|s| s.to_ascii_lowercase());
            if h_toks.next().is_some() {
                return Err(rc_err(198, format!("invalid resvariance({inner})")));
            }
            if h_low.starts_with("power") {
                match h_arg.as_deref() {
                    Some("_yhat") | None => {}
                    Some(other) => {
                        return Err(rc_err(
                            198,
                            format!("resvariance(power {other}) not supported; only power _yhat is implemented"),
                        ));
                    }
                }
                let mut nocons = false;
                for tok in split_menl_opts(subopts) {
                    let tl = tok.trim().to_ascii_lowercase();
                    if tl.is_empty() {
                        continue;
                    } else if "noconstant".starts_with(&tl) && tl.len() >= 5 {
                        nocons = true;
                    } else {
                        return Err(rc_err(198, format!("option {tok} not allowed in resvariance()")));
                    }
                }
                out.res_type = MenlResType::PowerYhat { noconstant: nocons };
            } else if h_low.starts_with("ident") && h_arg.is_none() && subopts.trim().is_empty() {
                out.res_type = MenlResType::Identity;
            } else {
                return Err(rc_err(198, format!("resvariance({inner}) not supported")));
            }
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["rescorrelation", "rescorr"]) {
            if has_resvar || has_rescorr || has_rescov {
                return Err(rc_err(198, "may not combine multiple residual covariance options"));
            }
            has_rescorr = true;
            let (head, subopts) = split_top_level_comma(&inner);
            let mut h_toks = head.split_whitespace();
            let h_low = h_toks.next().unwrap_or("").to_ascii_lowercase();
            let h_ord = h_toks.next();
            if h_toks.next().is_some() {
                return Err(rc_err(198, format!("invalid rescorrelation({inner})")));
            }
            let mut t_var: Option<String> = None;
            let mut g_var: Option<String> = None;
            for tok in split_menl_opts(subopts) {
                let tl = tok.trim().to_ascii_lowercase();
                if tl.is_empty() {
                    continue;
                } else if let Some(tv) = parse_menl_paren_opt(&tok, &["t", "time"]) {
                    t_var = Some(tv.trim().to_string());
                } else if let Some(gv) = parse_menl_paren_opt(&tok, &["group", "grp"]) {
                    g_var = Some(gv.trim().to_string());
                } else {
                    return Err(rc_err(198, format!("option {tok} not allowed in rescorrelation()")));
                }
            }
            if h_low == "ctar1" || (h_low == "ctar" && matches!(h_ord, None | Some("1"))) {
                let tv = t_var
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| rc_err(198, "rescorrelation(ctar1) requires t(varname)"))?;
                out.res_type = MenlResType::Ctar1 { t_var: tv, group_var: g_var };
            } else if h_low == "ar1" || (h_low == "ar" && matches!(h_ord, None | Some("1"))) {
                let tv = t_var
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| rc_err(198, "rescorrelation(ar 1) requires t(varname)"))?;
                out.res_type = MenlResType::Ar1 { t_var: tv, group_var: g_var };
            } else {
                return Err(rc_err(198, format!("rescorrelation({inner}) not supported")));
            }
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["rescovariance", "rescov"]) {
            if has_resvar || has_rescorr || has_rescov {
                return Err(rc_err(198, "may not combine multiple residual covariance options"));
            }
            has_rescov = true;
            let (head, subopts) = split_top_level_comma(&inner);
            let h_low = head.trim().to_ascii_lowercase();
            if h_low.starts_with("exch") {
                let mut g_var = String::new();
                for tok in split_menl_opts(subopts) {
                    let tl = tok.trim().to_ascii_lowercase();
                    if tl.is_empty() {
                        continue;
                    } else if let Some(gv) = parse_menl_paren_opt(&tok, &["group", "grp"]) {
                        g_var = gv.trim().to_string();
                    } else {
                        return Err(rc_err(198, format!("option {tok} not allowed in rescovariance()")));
                    }
                }
                out.res_type = MenlResType::Exchangeable { group_var: g_var };
            } else if h_low.starts_with("ident") && subopts.trim().is_empty() {
                out.res_type = MenlResType::Identity;
            } else {
                return Err(rc_err(198, format!("rescovariance({inner}) not supported")));
            }
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["initial", "init"]) {
            let (body, subopts) = split_top_level_comma(&inner);
            for so in subopts.split_whitespace() {
                let sl = so.trim().to_ascii_lowercase();
                if sl == "fixed" {
                    out.init_fixed = true;
                } else if sl == "skip" {
                    // accepted
                } else if !sl.is_empty() {
                    return Err(rc_err(198, format!("invalid initial() suboption '{so}'")));
                }
            }
            // Depth-aware tokenizer preserving `{...}` and `var(...)`/`corr(...)` intact
            let mut toks: Vec<String> = Vec::new();
            let mut cur = String::new();
            let mut paren = 0i32;
            let mut brace = 0i32;
            for ch in body.chars() {
                match ch {
                    '(' => { paren += 1; cur.push(ch); }
                    ')' => { paren -= 1; cur.push(ch); }
                    '{' => { brace += 1; cur.push(ch); }
                    '}' => { brace -= 1; cur.push(ch); }
                    c if (c.is_whitespace() || c == '=') && paren == 0 && brace == 0 => {
                        let t = cur.trim();
                        if !t.is_empty() {
                            toks.push(t.to_string());
                        }
                        cur.clear();
                    }
                    c => cur.push(c),
                }
            }
            if !cur.trim().is_empty() {
                toks.push(cur.trim().to_string());
            }
            if toks.len() % 2 != 0 {
                return Err(rc_err(198, format!("invalid initial({inner}) specification")));
            }
            for pair in toks.chunks_exact(2) {
                let raw_name = pair[0].trim();
                let name = raw_name
                    .strip_prefix('{')
                    .and_then(|s| s.strip_suffix('}'))
                    .map(|s| s.trim())
                    .unwrap_or(raw_name);
                let val: f64 = pair[1]
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid initial() value '{}'", pair[1])))?;
                if !val.is_finite() {
                    return Err(rc_err(198, format!("invalid initial() value '{}'", pair[1])));
                }
                out.init_map.insert(name.to_string(), val);
                if let Some(bare) = name.strip_prefix('/') {
                    out.init_map.insert(bare.to_string(), val);
                }
            }
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["tsinit"]) {
            let Some((lhs, rhs)) = inner.split_once('=') else {
                return Err(rc_err(198, format!("invalid tsinit() option '{inner}'")));
            };
            let nm = lhs
                .trim()
                .trim_start_matches('{')
                .trim_end_matches('}')
                .trim_end_matches(':')
                .trim()
                .to_string();
            out.tsinit.push((nm, rhs.trim().to_string()));
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["tsorder"]) {
            out.tsorder_var = Some(inner.trim().to_string());
        } else if low == "tsmissing" || low == "tsmiss" {
            out.tsmissing = true;
        } else if low == "reml" {
            out.reml = true;
        } else if low == "mle" || low == "ml" {
            out.reml = false;
        } else if "stddeviations".starts_with(&low) && low.len() >= 3 {
            out.show_variance = false;
            out.show_variance_explicit = Some(false);
        } else if "variance".starts_with(&low) && low.len() >= 3 {
            out.show_variance = true;
            out.show_variance_explicit = Some(true);
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["iterate", "iter"]) {
            let n = inner
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?;
            out.iterate = Some(n);
        } else if let Some(inner) = parse_menl_paren_opt(&opt, &["level", "l"]) {
            let v = inner
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            if !v.is_finite() || !(10.0..=99.99).contains(&v) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            out.level = v;
        } else if low == "noheader" || low == "nohead" {
            out.noheader = true;
        } else if low == "nogroup" || low == "nogr" {
            out.nogroup = true;
        } else if low == "notable" || low == "notab" {
            out.notable = true;
        } else if low == "nofetable" {
            out.nofetable = true;
        } else if low == "noretable" {
            out.noretable = true;
        } else if low == "coeflegend" || low == "coefl" {
            out.coeflegend = true;
        } else if low == "estmetric" || low == "estm" {
            out.estmetric = true;
        } else if low == "nolog" {
            out.nolog = true;
        } else if low == "noci" {
            out.noci = true;
        } else if low == "nopvalues" || low == "nopval" {
            out.nopvalues = true;
        } else if low == "log"
            || low == "nolstretch"
            || low == "nostderr"
            || low == "noomitted"
            || low == "vsquish"
            || low == "baselevels"
            || low == "allbaselevels"
            || low == "noemptycells"
            || parse_menl_paren_opt(&opt, &["tolerance", "tol", "ltolerance", "ltol", "nrtolerance", "nrtol", "cformat", "pformat", "sformat"]).is_some()
        {
            // accepted display/tolerance options
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }

    Ok(out)
}

// ---------------------------------------------------------------------------
// Substitutable expression compiler
// ---------------------------------------------------------------------------

struct MenlCompiler<'a> {
    ds: &'a Dataset,
    sample_rows: &'a [usize],
    param_eqs: Vec<String>,
    param_names: Vec<String>,
    param_map: HashMap<String, usize>,
    re_names: Vec<String>,
    re_paths: Vec<Vec<String>>,
    re_map: HashMap<String, usize>,
    level_paths: Vec<Vec<String>>,
    level_path_map: HashMap<String, usize>,
    define_names: HashSet<String>,
    defines: Vec<MenlDefine>,
    define_map: HashMap<String, usize>,
    var_cols: HashMap<String, usize>,
}

impl<'a> MenlCompiler<'a> {
    fn new(ds: &'a Dataset, sample_rows: &'a [usize], define_names: HashSet<String>) -> Self {
        Self {
            ds,
            sample_rows,
            param_eqs: Vec::new(),
            param_names: Vec::new(),
            param_map: HashMap::new(),
            re_names: Vec::new(),
            re_paths: Vec::new(),
            re_map: HashMap::new(),
            level_paths: Vec::new(),
            level_path_map: HashMap::new(),
            define_names,
            defines: Vec::new(),
            define_map: HashMap::new(),
            var_cols: HashMap::new(),
        }
    }

    fn ensure_var(&mut self, name: &str) -> Result<String, String> {
        let col = self.ds.column_index(name)?;
        let canon = self.ds.variables[col].name.clone();
        self.var_cols.insert(canon.clone(), col);
        Ok(canon)
    }

    fn ensure_param(&mut self, eq: &str, name: &str) -> usize {
        let key = if eq == "/" {
            format!("/{name}")
        } else {
            format!("{eq}:{name}")
        };
        if let Some(&id) = self.param_map.get(&key) {
            return id;
        }
        let id = self.param_names.len();
        self.param_eqs.push(eq.to_string());
        self.param_names.push(name.to_string());
        self.param_map.insert(key, id);
        id
    }

    fn ensure_level_path(&mut self, path: &[String]) -> usize {
        let key = path.join(">").to_ascii_lowercase();
        if let Some(&idx) = self.level_path_map.get(&key) {
            return idx;
        }
        let idx = self.level_paths.len();
        self.level_paths.push(path.to_vec());
        self.level_path_map.insert(key, idx);
        idx
    }

    fn ensure_re(&mut self, name: &str, path: Vec<String>) -> usize {
        if let Some(&id) = self.re_map.get(name) {
            return id;
        }
        self.ensure_level_path(&path);
        let id = self.re_names.len();
        self.re_names.push(name.to_string());
        self.re_paths.push(path);
        self.re_map.insert(name.to_string(), id);
        id
    }

    fn unique_levels(&mut self, var: &str) -> Result<Vec<f64>, String> {
        let col = self.ds.column_index(var)?;
        let mut vals = Vec::new();
        for &r in self.sample_rows {
            if let Some(v) = self.ds.rows[r][col].as_number() {
                if !vals.iter().any(|&u: &f64| (u - v).abs() < 1e-12) {
                    vals.push(v);
                }
            }
        }
        vals.sort_by(|a, b| a.total_cmp(b));
        Ok(vals)
    }

    fn is_lincomb_spec(rhs: &str) -> bool {
        let (body, subopts) = split_top_level_comma(rhs);
        if subopts.to_ascii_lowercase().contains("xb")
            || subopts.to_ascii_lowercase().contains("nocons")
        {
            return true;
        }
        let b = body.trim();
        let has_gt_outside_brackets = {
            let mut depth = 0i32;
            b.chars().any(|ch| {
                if ch == '[' {
                    depth += 1;
                    false
                } else if ch == ']' {
                    depth = (depth - 1).max(0);
                    false
                } else {
                    depth == 0 && ch == '>'
                }
            })
        };
        if b.contains('{')
            || b.contains('+')
            || b.contains('*')
            || b.contains('/')
            || b.contains('^')
            || b.contains('-')
            || b.contains('=')
            || b.contains('<')
            || has_gt_outside_brackets
            || b.contains('!')
            || b.contains('&')
            || b.contains('|')
            || b.contains('~')
            || b == "_pi"
            || b.parse::<f64>().is_ok()
        {
            return false;
        }
        // Check for function calls like `exp(...)`, `cond(...)`, `sin(...)`
        let bytes = b.as_bytes();
        for (i, ch) in b.char_indices() {
            if ch == '(' && i > 0 && (bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_')
            {
                return false;
            }
        }
        // A bare single token without `, xb`, RE brackets `[...]`, or factor prefix/interaction
        // (e.g. `define(a: x)`) is a scalar expression, not a linear combination with `_cons`.
        if !b.chars().any(|c| c.is_whitespace())
            && !b.contains('[')
            && !b.contains('#')
            && !b.contains('.')
            && !b.eq_ignore_ascii_case("_cons")
        {
            return false;
        }
        true
    }

    fn parse_lincomb_tokens(s: &str) -> Vec<String> {
        let mut out = Vec::new();
        let mut cur = String::new();
        let mut paren = 0i32;
        let mut bracket = 0i32;
        for ch in s.chars() {
            match ch {
                '(' => paren += 1,
                ')' => paren -= 1,
                '[' => bracket += 1,
                ']' => bracket -= 1,
                _ => {}
            }
            if ch.is_whitespace() && paren == 0 && bracket == 0 {
                let t = cur.trim().to_string();
                if !t.is_empty() {
                    out.push(t);
                }
                cur.clear();
            } else {
                cur.push(ch);
            }
        }
        let t = cur.trim().to_string();
        if !t.is_empty() {
            out.push(t);
        }
        out
    }

    fn split_hash_top(s: &str) -> Vec<String> {
        let mut out = Vec::new();
        let mut cur = String::new();
        let mut paren = 0i32;
        let mut bracket = 0i32;
        let chars: Vec<char> = s.chars().collect();
        let mut i = 0;
        while i < chars.len() {
            let ch = chars[i];
            match ch {
                '(' => paren += 1,
                ')' => paren -= 1,
                '[' => bracket += 1,
                ']' => bracket -= 1,
                '#' if paren == 0 && bracket == 0 => {
                    out.push(cur.trim().to_string());
                    cur.clear();
                    i += 1;
                    continue;
                }
                _ => {}
            }
            cur.push(ch);
            i += 1;
        }
        if !cur.trim().is_empty() {
            out.push(cur.trim().to_string());
        }
        out
    }

    fn parse_re_token(tok: &str) -> Option<(String, Vec<String>)> {
        let t = tok.trim();
        let open = t.find('[')?;
        if !t.ends_with(']') {
            return None;
        }
        let name = t[..open].trim().to_string();
        let path_str = &t[open + 1..t.len() - 1];
        let path: Vec<String> = path_str
            .split('>')
            .map(|p| p.trim().to_string())
            .filter(|p| !p.is_empty())
            .collect();
        if name.is_empty() || path.is_empty() {
            None
        } else {
            Some((name, path))
        }
    }

    /// Expand one linear-combination covariate term (like `i.female`, `ib1.creatinine`,
    /// `i.year##i.variety`, `c.voltage#c.voltage`, `voltage`, `1.fapgar`) into `(term_name, Expr)` pairs.
    fn expand_cov_term(&mut self, term: &str) -> Result<Vec<(String, Expr)>, String> {
        let t = term.trim();
        if t == "_cons" {
            return Ok(vec![("_cons".to_string(), Expr::Num(1.0))]);
        }
        // Handle `##` full factorial interaction (any order: 2-way, 3-way, ...)
        if t.contains("##") {
            let parts: Vec<&str> = t.split("##").collect();
            let mut sub_lists: Vec<Vec<(String, Expr)>> = Vec::with_capacity(parts.len());
            for p in &parts {
                sub_lists.push(self.expand_cov_term(p)?);
            }
            let n = sub_lists.len();
            let mut out = Vec::new();
            for order in 1..=n {
                for mask in 1usize..(1usize << n) {
                    if mask.count_ones() as usize != order {
                        continue;
                    }
                    let mut acc: Vec<(String, Expr)> = vec![(String::new(), Expr::Num(1.0))];
                    for (bit, sl) in sub_lists.iter().enumerate() {
                        if (mask & (1usize << bit)) == 0 {
                            continue;
                        }
                        let mut next = Vec::with_capacity(acc.len() * sl.len());
                        for (an, ae) in &acc {
                            for (bn, be) in sl {
                                let nm = if an.is_empty() {
                                    bn.clone()
                                } else {
                                    format!("{an}#{bn}")
                                };
                                let ex = if an.is_empty() {
                                    be.clone()
                                } else {
                                    Expr::Bin(
                                        BinOp::Mul,
                                        Box::new(ae.clone()),
                                        Box::new(be.clone()),
                                    )
                                };
                                next.push((nm, ex));
                            }
                        }
                        acc = next;
                    }
                    out.extend(acc);
                }
            }
            return Ok(out);
        }
        // Handle `#` interaction
        if t.contains('#') {
            let parts: Vec<&str> = t.split('#').collect();
            let mut acc: Vec<(String, Expr)> = vec![(String::new(), Expr::Num(1.0))];
            for p in parts {
                let ps = self.expand_cov_term(p)?;
                let mut next = Vec::new();
                for (na, ea) in &acc {
                    for (np, ep) in &ps {
                        let nm = if na.is_empty() { np.clone() } else { format!("{na}#{np}") };
                        let ex = if matches!(ea, Expr::Num(1.0)) {
                            ep.clone()
                        } else {
                            Expr::Bin(BinOp::Mul, Box::new(ea.clone()), Box::new(ep.clone()))
                        };
                        next.push((nm, ex));
                    }
                }
                acc = next;
            }
            return Ok(acc);
        }
        // Factor prefixes: `ib<k>.var`, `i.var`, `c.var`, `<num>.var`
        if let Some((pref, var)) = t.split_once('.') {
            let pl = pref.to_ascii_lowercase();
            if pl == "c" {
                let cv = self.ensure_var(var)?;
                return Ok(vec![(format!("c.{cv}"), Expr::Var(cv))]);
            } else if pl == "i" || pl.starts_with("ib") {
                let cv = self.ensure_var(var)?;
                let levels = self.unique_levels(&cv)?;
                let base_opt = if let Some(b_str) = pl.strip_prefix("ib") {
                    b_str.parse::<f64>().ok()
                } else {
                    levels.first().copied()
                };
                let mut out = Vec::new();
                for lvl in levels {
                    if base_opt.is_some_and(|b| (lvl - b).abs() < 1e-12) {
                        continue;
                    }
                    let ls = if (lvl - lvl.round()).abs() < 1e-9 {
                        format!("{}", lvl.round() as i64)
                    } else {
                        format!("{lvl}")
                    };
                    out.push((
                        format!("{ls}.{cv}"),
                        Expr::FactorInd { var: cv.clone(), level: lvl },
                    ));
                }
                return Ok(out);
            } else if let Ok(lvl) = pref.parse::<f64>() {
                let cv = self.ensure_var(var)?;
                return Ok(vec![(
                    format!("{pref}.{cv}"),
                    Expr::FactorInd { var: cv, level: lvl },
                )]);
            }
        }
        // Plain continuous variable
        let cv = self.ensure_var(t)?;
        Ok(vec![(cv.clone(), Expr::Var(cv))])
    }

    fn compile_lincomb(&mut self, eq_name: &str, rhs: &str) -> Result<(Expr, Vec<String>), String> {
        let (body, subopts) = split_top_level_comma(rhs);
        let nocons = subopts.to_ascii_lowercase().contains("nocons");
        let tokens = Self::parse_lincomb_tokens(body);

        let mut terms: Vec<Expr> = Vec::new();
        let mut fe_names: Vec<String> = Vec::new();
        let mut explicit_cons = false;

        for tok in tokens {
            if tok == "_cons" {
                explicit_cons = true;
                continue;
            }
            if tok.contains('#') && tok.contains('[') {
                // e.g. `c.cupcake#U1[id]` or `c.voltage#(W1[wafer] S1[wafer>site])`
                let parts = Self::split_hash_top(&tok);
                let last = parts.last().unwrap().clone();
                let cov_part = parts[..parts.len() - 1].join("#");
                let cov_items = self.expand_cov_term(&cov_part)?;
                let cov_expr = cov_items
                    .first()
                    .map(|(_, e)| e.clone())
                    .unwrap_or(Expr::Num(1.0));
                let re_inner = if last.starts_with('(') && last.ends_with(')') {
                    &last[1..last.len() - 1]
                } else {
                    last.as_str()
                };
                for rt in re_inner.split_whitespace() {
                    if let Some((rn, path)) = Self::parse_re_token(rt) {
                        let rid = self.ensure_re(&rn, path);
                        terms.push(Expr::Bin(
                            BinOp::Mul,
                            Box::new(cov_expr.clone()),
                            Box::new(Expr::Re(rid)),
                        ));
                    }
                }
            } else if let Some((rn, path)) = Self::parse_re_token(&tok) {
                let rid = self.ensure_re(&rn, path);
                terms.push(Expr::Re(rid));
            } else {
                let expanded = self.expand_cov_term(&tok)?;
                for (nm, ex) in expanded {
                    let pid = self.ensure_param(eq_name, &nm);
                    fe_names.push(nm);
                    terms.push(Expr::Bin(
                        BinOp::Mul,
                        Box::new(Expr::Param(pid)),
                        Box::new(ex),
                    ));
                }
            }
        }

        if !nocons || explicit_cons {
            let pid = self.ensure_param(eq_name, "_cons");
            fe_names.push("_cons".to_string());
            terms.push(Expr::Param(pid));
        }

        let mut acc = terms.into_iter();
        let first = acc.next().unwrap_or(Expr::Num(0.0));
        let expr = acc.fold(first, |a, b| Expr::Bin(BinOp::Add, Box::new(a), Box::new(b)));
        Ok((expr, fe_names))
    }

    fn compile_define(&mut self, name: &str, rhs: &str) -> Result<MenlDefine, String> {
        if Self::is_lincomb_spec(rhs) {
            let (expr, lincomb_terms) = self.compile_lincomb(name, rhs)?;
            Ok(MenlDefine {
                name: name.to_string(),
                expr,
                is_lincomb: true,
                lincomb_terms,
            })
        } else {
            let expr = self.parse_expr(rhs)?;
            Ok(MenlDefine {
                name: name.to_string(),
                expr,
                is_lincomb: false,
                lincomb_terms: Vec::new(),
            })
        }
    }

    fn parse_expr(&mut self, src: &str) -> Result<Expr, String> {
        let mut p = ExprParser {
            src: src.as_bytes(),
            pos: 0,
            comp: self,
        };
        let e = p.parse_or()?;
        p.skip_ws();
        if p.pos < p.src.len() {
            return Err(rc_err(
                198,
                format!("unexpected trailing text '{}' in menl expression", &src[p.pos..]),
            ));
        }
        Ok(e)
    }
}

struct ExprParser<'a, 'b> {
    src: &'a [u8],
    pos: usize,
    comp: &'a mut MenlCompiler<'b>,
}

impl<'a, 'b> ExprParser<'a, 'b> {
    fn skip_ws(&mut self) {
        while self.pos < self.src.len() && self.src[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.src.get(self.pos).copied()
    }

    fn parse_or(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_and()?;
        while matches!(self.peek(), Some(b'|')) {
            self.pos += 1;
            if self.src.get(self.pos) == Some(&b'|') {
                self.pos += 1;
            }
            let right = self.parse_and()?;
            left = Expr::Bin(BinOp::Or, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_and(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_cmp()?;
        while matches!(self.peek(), Some(b'&')) {
            self.pos += 1;
            if self.src.get(self.pos) == Some(&b'&') {
                self.pos += 1;
            }
            let right = self.parse_cmp()?;
            left = Expr::Bin(BinOp::And, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_cmp(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_add()?;
        loop {
            self.skip_ws();
            let rest = &self.src[self.pos..];
            let (op, len) = if rest.starts_with(b"==") {
                (BinOp::Eq, 2)
            } else if rest.starts_with(b"!=") || rest.starts_with(b"~=") {
                (BinOp::Ne, 2)
            } else if rest.starts_with(b"<=") {
                (BinOp::Le, 2)
            } else if rest.starts_with(b">=") {
                (BinOp::Ge, 2)
            } else if rest.starts_with(b"<") {
                (BinOp::Lt, 1)
            } else if rest.starts_with(b">") {
                (BinOp::Gt, 1)
            } else {
                break;
            };
            self.pos += len;
            let right = self.parse_add()?;
            left = Expr::Bin(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_add(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_mul()?;
        loop {
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    let right = self.parse_mul()?;
                    left = Expr::Bin(BinOp::Add, Box::new(left), Box::new(right));
                }
                Some(b'-') => {
                    self.pos += 1;
                    let right = self.parse_mul()?;
                    left = Expr::Bin(BinOp::Sub, Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_mul(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_unary()?;
        loop {
            match self.peek() {
                Some(b'*') => {
                    self.pos += 1;
                    let right = self.parse_unary()?;
                    left = Expr::Bin(BinOp::Mul, Box::new(left), Box::new(right));
                }
                Some(b'/') => {
                    self.pos += 1;
                    let right = self.parse_unary()?;
                    left = Expr::Bin(BinOp::Div, Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_unary(&mut self) -> Result<Expr, String> {
        match self.peek() {
            Some(b'-') => {
                self.pos += 1;
                Ok(Expr::Neg(Box::new(self.parse_unary()?)))
            }
            Some(b'+') => {
                self.pos += 1;
                self.parse_unary()
            }
            Some(b'!') | Some(b'~') => {
                self.pos += 1;
                Ok(Expr::Not(Box::new(self.parse_unary()?)))
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<Expr, String> {
        let base = self.parse_primary()?;
        if matches!(self.peek(), Some(b'^')) {
            self.pos += 1;
            let exp = self.parse_unary()?;
            Ok(Expr::Bin(BinOp::Pow, Box::new(base), Box::new(exp)))
        } else {
            Ok(base)
        }
    }

    fn read_until(&mut self, delim: u8) -> String {
        let start = self.pos;
        while self.pos < self.src.len() && self.src[self.pos] != delim {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.src[start..self.pos])
            .unwrap_or("")
            .to_string();
        if self.pos < self.src.len() {
            self.pos += 1;
        }
        s
    }

    fn parse_primary(&mut self) -> Result<Expr, String> {
        self.skip_ws();
        let Some(&ch) = self.src.get(self.pos) else {
            return Err(rc_err(198, "unexpected end of menl expression"));
        };
        if ch == b'(' {
            self.pos += 1;
            let e = self.parse_or()?;
            if !matches!(self.peek(), Some(b')')) {
                return Err(rc_err(198, "expected ')' in menl expression"));
            }
            self.pos += 1;
            return Ok(e);
        }
        if ch == b'{' {
            self.pos += 1;
            let inner = self.read_until(b'}');
            let inner = inner.trim();
            // Case 1: random effect `{U0[id]}` or `{UU1[subject>guar]}`
            if let Some((rn, path)) = MenlCompiler::parse_re_token(inner) {
                let rid = self.comp.ensure_re(&rn, path);
                return Ok(Expr::Re(rid));
            }
            // Case 2: `{name:}` or `{name: lincomb}` or `{eq:param}`
            if let Some((eq, rest)) = inner.split_once(':') {
                let eq = eq.trim();
                let rest = rest.trim();
                if rest.is_empty() {
                    return Ok(Expr::Ref(eq.to_string()));
                }
                // Check if inline lincomb (has `, xb`, `, nocons`, spaces, factor prefix, or RE bracket)
                if rest.contains(',') || rest.contains(' ') || rest.contains('[') || rest.contains('.') {
                    let (expr, lc_terms) = self.comp.compile_lincomb(eq, rest)?;
                    let idx = self.comp.defines.len();
                    self.comp.defines.push(MenlDefine {
                        name: eq.to_string(),
                        expr,
                        is_lincomb: true,
                        lincomb_terms: lc_terms,
                    });
                    self.comp.define_map.insert(eq.to_string(), idx);
                    self.comp.define_names.insert(eq.to_string());
                    return Ok(Expr::Ref(eq.to_string()));
                }
                // Inline equation parameter `{cl:weight}` -> parameter `cl:weight`
                let pid = self.comp.ensure_param(eq, rest);
                return Ok(Expr::Param(pid));
            }
            // Case 3: `{phi1}` — if it matches a `define(phi1: ...)`, treat as Ref; else scalar param
            if self.comp.define_names.contains(inner) {
                return Ok(Expr::Ref(inner.to_string()));
            }
            let pid = self.comp.ensure_param("/", inner);
            return Ok(Expr::Param(pid));
        }
        // Numeric literal
        if ch.is_ascii_digit() || ch == b'.' {
            let start = self.pos;
            while self.pos < self.src.len()
                && (self.src[self.pos].is_ascii_digit() || self.src[self.pos] == b'.')
            {
                self.pos += 1;
            }
            // Check for `1.fapgar` indicator literal
            let mut txt = std::str::from_utf8(&self.src[start..self.pos])
                .unwrap_or("")
                .to_string();
            if let Some(dot_pos) = txt.find('.') {
                let is_sci_e = self.pos + 1 < self.src.len()
                    && matches!(self.src[self.pos], b'e' | b'E')
                    && (self.src[self.pos + 1].is_ascii_digit()
                        || ((self.src[self.pos + 1] == b'+' || self.src[self.pos + 1] == b'-')
                            && self.pos + 2 < self.src.len()
                            && self.src[self.pos + 2].is_ascii_digit()));
                if dot_pos > 0
                    && dot_pos + 1 == txt.len()
                    && !is_sci_e
                    && self.pos < self.src.len()
                    && (self.src[self.pos].is_ascii_alphabetic() || self.src[self.pos] == b'_')
                {
                    let vstart = self.pos;
                    while self.pos < self.src.len()
                        && (self.src[self.pos].is_ascii_alphanumeric()
                            || self.src[self.pos] == b'_')
                    {
                        self.pos += 1;
                    }
                    let var = std::str::from_utf8(&self.src[vstart..self.pos]).unwrap_or("");
                    let lvl: f64 = txt[..dot_pos].parse().unwrap_or(0.0);
                    let cv = self.comp.ensure_var(var)?;
                    return Ok(Expr::FactorInd { var: cv, level: lvl });
                }
            }
            // Scientific notation
            if self.pos < self.src.len() && (self.src[self.pos] == b'e' || self.src[self.pos] == b'E') {
                let save = self.pos;
                self.pos += 1;
                if self.pos < self.src.len() && (self.src[self.pos] == b'+' || self.src[self.pos] == b'-') {
                    self.pos += 1;
                }
                let dstart = self.pos;
                while self.pos < self.src.len() && self.src[self.pos].is_ascii_digit() {
                    self.pos += 1;
                }
                if self.pos > dstart {
                    txt = std::str::from_utf8(&self.src[start..self.pos])
                        .unwrap_or("")
                        .to_string();
                } else {
                    self.pos = save;
                }
            }
            let v: f64 = txt
                .parse()
                .map_err(|_| rc_err(198, format!("invalid number '{txt}' in menl expression")))?;
            return Ok(Expr::Num(v));
        }
        // Identifier, function call, `L.{name:}`, `D.var`, `c.var#c.var...`
        let start = self.pos;
        while self.pos < self.src.len()
            && (self.src[self.pos].is_ascii_alphanumeric()
                || self.src[self.pos] == b'_'
                || self.src[self.pos] == b'.'
                || self.src[self.pos] == b'#')
        {
            self.pos += 1;
        }
        let ident = std::str::from_utf8(&self.src[start..self.pos])
            .unwrap_or("")
            .to_string();
        if ident.is_empty() {
            return Err(rc_err(
                198,
                format!("unexpected character '{}' in menl expression", ch as char),
            ));
        }
        // `L.{conc:}`
        if (ident == "L." || ident == "l.") && matches!(self.src.get(self.pos), Some(b'{')) {
            self.pos += 1;
            let inner = self.read_until(b'}');
            let nm = inner.trim().trim_end_matches(':').trim().to_string();
            return Ok(Expr::LagRef(nm));
        }
        // `D.time`
        if let Some(var) = ident.strip_prefix("D.").or_else(|| ident.strip_prefix("d.")) {
            let cv = self.comp.ensure_var(var)?;
            return Ok(Expr::DiffVar(cv));
        }
        // `c.distance#c.distance` or `c.time#c.time#c.time`
        if ident.contains('#') || ident.starts_with("c.") || ident.starts_with("C.") {
            let items = self.comp.expand_cov_term(&ident)?;
            if let Some((_, e)) = items.into_iter().next() {
                return Ok(e);
            }
        }
        // `_pi`
        if ident == "_pi" {
            return Ok(Expr::Num(std::f64::consts::PI));
        }
        // Function call
        if matches!(self.peek(), Some(b'(')) {
            self.pos += 1;
            let mut args = Vec::new();
            if !matches!(self.peek(), Some(b')')) {
                loop {
                    args.push(self.parse_or()?);
                    if matches!(self.peek(), Some(b',')) {
                        self.pos += 1;
                    } else {
                        break;
                    }
                }
            }
            if !matches!(self.peek(), Some(b')')) {
                return Err(rc_err(198, format!("expected ')' after {ident}(...)")));
            }
            self.pos += 1;
            let fn_low = ident.to_ascii_lowercase();
            match fn_low.as_str() {
                "exp" | "ln" | "log" | "log10" | "sqrt" | "sin" | "cos" | "abs" => {
                    if args.len() != 1 {
                        return Err(rc_err(
                            198,
                            format!("{fn_low}() expects 1 argument, got {}", args.len()),
                        ));
                    }
                }
                "cond" => {
                    if args.len() != 3 {
                        return Err(rc_err(
                            198,
                            format!("cond() expects 3 arguments, got {}", args.len()),
                        ));
                    }
                }
                _ => {
                    return Err(rc_err(133, format!("unknown function {ident}()")));
                }
            }
            return Ok(Expr::Call(fn_low, args));
        }
        // Plain variable
        let cv = self.comp.ensure_var(&ident)?;
        Ok(Expr::Var(cv))
    }
}

// ---------------------------------------------------------------------------
// Evaluator (supports recursive `L.{name:}` and `D.var` inside a cluster)
// ---------------------------------------------------------------------------

struct EvalCtx<'a> {
    st: &'a MenlState,
    ds: &'a Dataset,
    live_var_cols: &'a HashMap<String, usize>,
    live_depvar_col: Option<usize>,
    beta: &'a [f64],
    /// Cluster-local RE vector: indexed by `re_idx` -> slice for this row's `sg_id`
    row_u: &'a [f64],
    row_idx: usize,
    prev_row_idx: Option<usize>,
    cur_refs: &'a HashMap<String, f64>,
    prev_refs: &'a HashMap<String, f64>,
    depvar_override: Option<f64>,
    /// Optional column overrides `(col_idx, value)` used by `margins` / counterfactual evaluation.
    overrides: &'a [(usize, f64)],
    /// Optional additive shift `(col_idx, delta)` applied to each row's value for AME derivatives.
    col_shift: Option<(usize, f64)>,
}

fn validate_expr_refs(
    expr: &Expr,
    define_map: &HashMap<String, usize>,
    tsinit_map: &HashMap<String, Expr>,
    depvar_name: &str,
    out_edges: &mut Vec<String>,
) -> Result<(), String> {
    match expr {
        Expr::Ref(name) => {
            if !define_map.contains_key(name) {
                return Err(rc_err(111, format!("named expression '{{{name}:}}' not found")));
            }
            out_edges.push(name.clone());
        }
        Expr::LagRef(name) => {
            if !define_map.contains_key(name)
                && !tsinit_map.contains_key(name)
                && name != depvar_name
            {
                return Err(rc_err(111, format!("named expression '{{{name}:}}' not found")));
            }
        }
        Expr::Neg(a) | Expr::Not(a) => {
            validate_expr_refs(a, define_map, tsinit_map, depvar_name, out_edges)?;
        }
        Expr::Bin(_, a, b) => {
            validate_expr_refs(a, define_map, tsinit_map, depvar_name, out_edges)?;
            validate_expr_refs(b, define_map, tsinit_map, depvar_name, out_edges)?;
        }
        Expr::Call(_, args) => {
            for a in args {
                validate_expr_refs(a, define_map, tsinit_map, depvar_name, out_edges)?;
            }
        }
        _ => {}
    }
    Ok(())
}

fn expr_uses_ts(expr: &Expr) -> bool {
    match expr {
        Expr::LagRef(_) | Expr::DiffVar(_) => true,
        Expr::Neg(a) | Expr::Not(a) => expr_uses_ts(a),
        Expr::Bin(_, a, b) => expr_uses_ts(a) || expr_uses_ts(b),
        Expr::Call(_, args) => args.iter().any(expr_uses_ts),
        _ => false,
    }
}

fn resolve_live_var_cols(st: &MenlState, ds: &Dataset) -> HashMap<String, usize> {
    st.var_cols
        .keys()
        .filter_map(|nm| ds.column_index(nm).ok().map(|c| (nm.clone(), c)))
        .collect()
}

fn eval_expr(expr: &Expr, ctx: &EvalCtx<'_>) -> f64 {
    match expr {
        Expr::Num(v) => *v,
        Expr::Var(name) => {
            if let Some(&c) = ctx.live_var_cols.get(name) {
                let mut v = if let Some(&(_, ov)) = ctx.overrides.iter().find(|&&(col, _)| col == c) {
                    ov
                } else {
                    ctx.ds.rows[ctx.row_idx][c].as_number().unwrap_or(f64::NAN)
                };
                if let Some((sc, delta)) = ctx.col_shift {
                    if sc == c {
                        v += delta;
                    }
                }
                v
            } else {
                f64::NAN
            }
        }
        Expr::FactorInd { var, level } => {
            if let Some(&c) = ctx.live_var_cols.get(var) {
                let mut val_opt = ctx
                    .overrides
                    .iter()
                    .find(|&&(col, _)| col == c)
                    .map(|&(_, ov)| ov)
                    .or_else(|| ctx.ds.rows[ctx.row_idx][c].as_number());
                if let Some((sc, delta)) = ctx.col_shift {
                    if sc == c {
                        val_opt = val_opt.map(|v| v + delta);
                    }
                }
                match val_opt {
                    Some(v) => if (v - level).abs() < 1e-12 { 1.0 } else { 0.0 },
                    None => f64::NAN,
                }
            } else {
                f64::NAN
            }
        }
        Expr::Param(pid) => ctx.beta.get(*pid).copied().unwrap_or(f64::NAN),
        Expr::Re(rid) => ctx.row_u.get(*rid).copied().unwrap_or(0.0),
        Expr::Ref(name) => {
            if let Some(&v) = ctx.cur_refs.get(name) {
                return v;
            }
            if let Some(&di) = ctx.st.define_map.get(name) {
                return eval_expr(&ctx.st.defines[di].expr, ctx);
            }
            f64::NAN
        }
        Expr::LagRef(name) => {
            if let Some(&v) = ctx.prev_refs.get(name) {
                v
            } else if *name == ctx.st.depvar_name {
                if let Some(ov) = ctx.depvar_override {
                    ov
                } else if let (Some(pr), Some(dc)) = (ctx.prev_row_idx, ctx.live_depvar_col) {
                    ctx.ds.rows[pr][dc]
                        .as_number()
                        .unwrap_or(0.0)
                } else {
                    0.0
                }
            } else {
                0.0
            }
        }
        Expr::DiffVar(name) => {
            let Some(pr) = ctx.prev_row_idx else {
                return 0.0;
            };
            if let Some(&c) = ctx.live_var_cols.get(name) {
                let cur = ctx.ds.rows[ctx.row_idx][c].as_number().unwrap_or(0.0);
                let prev = ctx.ds.rows[pr][c].as_number().unwrap_or(0.0);
                cur - prev
            } else {
                0.0
            }
        }
        Expr::Neg(a) => -eval_expr(a, ctx),
        Expr::Not(a) => {
            let v = eval_expr(a, ctx);
            if v == 0.0 || !v.is_finite() { 1.0 } else { 0.0 }
        }
        Expr::Bin(op, a, b) => {
            let x = eval_expr(a, ctx);
            let y = eval_expr(b, ctx);
            match op {
                BinOp::Add => x + y,
                BinOp::Sub => x - y,
                BinOp::Mul => x * y,
                BinOp::Div => x / y,
                BinOp::Pow => x.powf(y),
                BinOp::Eq => if (x - y).abs() < 1e-12 { 1.0 } else { 0.0 },
                BinOp::Ne => if (x - y).abs() >= 1e-12 { 1.0 } else { 0.0 },
                BinOp::Lt => if x < y { 1.0 } else { 0.0 },
                BinOp::Le => if x <= y { 1.0 } else { 0.0 },
                BinOp::Gt => if x > y { 1.0 } else { 0.0 },
                BinOp::Ge => if x >= y { 1.0 } else { 0.0 },
                BinOp::And => {
                    if x != 0.0 && x.is_finite() && y != 0.0 && y.is_finite() {
                        1.0
                    } else {
                        0.0
                    }
                }
                BinOp::Or => {
                    if (x != 0.0 && x.is_finite()) || (y != 0.0 && y.is_finite()) {
                        1.0
                    } else {
                        0.0
                    }
                }
            }
        }
        Expr::Call(fn_name, args) => match fn_name.as_str() {
            "exp" => eval_expr(&args[0], ctx).clamp(-700.0, 700.0).exp(),
            "ln" | "log" => eval_expr(&args[0], ctx).ln(),
            "log10" => eval_expr(&args[0], ctx).log10(),
            "sqrt" => eval_expr(&args[0], ctx).sqrt(),
            "sin" => eval_expr(&args[0], ctx).sin(),
            "cos" => eval_expr(&args[0], ctx).cos(),
            "abs" => eval_expr(&args[0], ctx).abs(),
            "cond" if args.len() >= 3 => {
                let c = eval_expr(&args[0], ctx);
                if c != 0.0 && c.is_finite() {
                    eval_expr(&args[1], ctx)
                } else {
                    eval_expr(&args[2], ctx)
                }
            }
            _ => f64::NAN,
        },
    }
}

/// Evaluate all rows of one top-level cluster in order, returning `(yhat_vec, cur_refs_last)`.
/// `u_cluster` maps `re_idx` -> `sg_id` -> `u_val` (or flat cluster-local RE vector).
fn eval_cluster(
    st: &MenlState,
    ds: &Dataset,
    ci: usize,
    beta: &[f64],
    u_all: &[Vec<f64>],
    max_lvl_opt: Option<usize>,
    target_ref: Option<&str>,
) -> Vec<f64> {
    eval_cluster_rows(
        st,
        ds,
        &st.cluster_rows[ci],
        &st.row_sg_ids,
        beta,
        u_all,
        max_lvl_opt,
        target_ref,
    )
}

fn eval_cluster_rows(
    st: &MenlState,
    ds: &Dataset,
    rows: &[usize],
    row_sg_ids: &HashMap<usize, Vec<usize>>,
    beta: &[f64],
    u_all: &[Vec<f64>],
    max_lvl_opt: Option<usize>,
    target_ref: Option<&str>,
) -> Vec<f64> {
    eval_cluster_rows_ov(
        st,
        ds,
        rows,
        row_sg_ids,
        beta,
        u_all,
        max_lvl_opt,
        target_ref,
        &[],
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn eval_cluster_rows_ov(
    st: &MenlState,
    ds: &Dataset,
    rows: &[usize],
    row_sg_ids: &HashMap<usize, Vec<usize>>,
    beta: &[f64],
    u_all: &[Vec<f64>],
    max_lvl_opt: Option<usize>,
    target_ref: Option<&str>,
    overrides: &[(usize, f64)],
    col_shift: Option<(usize, f64)>,
) -> Vec<f64> {
    let n_re = st.re_names.len();
    let mut out = Vec::with_capacity(rows.len());
    let mut prev_refs: HashMap<String, f64> = HashMap::new();
    let mut row_u = vec![0.0; n_re];
    let is_ts = !st.tsinit.is_empty() || st.tsorder_var.is_some();
    let live_var_cols = resolve_live_var_cols(st, ds);
    let live_depvar_col = ds.column_index(&st.depvar_name).ok();

    for (pos, &r) in rows.iter().enumerate() {
        let sg_ids = &row_sg_ids[&r];
        for ri in 0..n_re {
            let li = st.re_lvl_idx[ri];
            if max_lvl_opt.is_none_or(|ml| li <= ml) {
                let sg = sg_ids[li];
                row_u[ri] = u_all[ri].get(sg).copied().unwrap_or(0.0);
            } else {
                row_u[ri] = 0.0;
            }
        }
        let prev_row = if pos > 0 { Some(rows[pos - 1]) } else { None };
        let mut cur_refs: HashMap<String, f64> = HashMap::new();

        if is_ts && pos == 0 {
            // Fixed-point passes over `tsinit` and `defines` so both:
            // - `tsinit()` depending on `define()` and
            // - `define()` depending on `tsinit()`
            // converge to consistent finite values at `pos == 0`.
            for _pass in 0..3 {
                for (nm, ex) in &st.tsinit {
                    let ctx = EvalCtx {
                        st,
                        ds,
                        live_var_cols: &live_var_cols,
                        live_depvar_col,
                        beta,
                        row_u: &row_u,
                        row_idx: r,
                        prev_row_idx: None,
                        cur_refs: &cur_refs,
                        prev_refs: &prev_refs,
                        depvar_override: None,
                        overrides,
                        col_shift,
                    };
                    let v = eval_expr(ex, &ctx);
                    if v.is_finite() {
                        cur_refs.insert(nm.clone(), v);
                    }
                }
                for def in st.defines.iter().rev() {
                    if st.tsinit.contains_key(&def.name) {
                        continue;
                    }
                    let ctx = EvalCtx {
                        st,
                        ds,
                        live_var_cols: &live_var_cols,
                        live_depvar_col,
                        beta,
                        row_u: &row_u,
                        row_idx: r,
                        prev_row_idx: None,
                        cur_refs: &cur_refs,
                        prev_refs: &prev_refs,
                        depvar_override: None,
                        overrides,
                        col_shift,
                    };
                    let v = eval_expr(&def.expr, &ctx);
                    if v.is_finite() {
                        cur_refs.insert(def.name.clone(), v);
                    }
                }
                for (nm, ex) in &st.tsinit {
                    let ctx = EvalCtx {
                        st,
                        ds,
                        live_var_cols: &live_var_cols,
                        live_depvar_col,
                        beta,
                        row_u: &row_u,
                        row_idx: r,
                        prev_row_idx: None,
                        cur_refs: &cur_refs,
                        prev_refs: &prev_refs,
                        depvar_override: None,
                        overrides,
                        col_shift,
                    };
                    let v = eval_expr(ex, &ctx);
                    if v.is_finite() {
                        cur_refs.insert(nm.clone(), v);
                    }
                }
            }
            let yhat = if let Some(&v) = cur_refs.get(&st.depvar_name) {
                v
            } else {
                let ctx = EvalCtx {
                    st,
                    ds,
                    live_var_cols: &live_var_cols,
                    live_depvar_col,
                    beta,
                    row_u: &row_u,
                    row_idx: r,
                    prev_row_idx: None,
                    cur_refs: &cur_refs,
                    prev_refs: &prev_refs,
                    depvar_override: None,
                    overrides,
                    col_shift,
                };
                eval_expr(&st.main_expr, &ctx)
            };
            cur_refs.entry(st.depvar_name.clone()).or_insert(yhat);
            if let Some(tr) = target_ref {
                out.push(cur_refs.get(tr).copied().unwrap_or(f64::NAN));
            } else {
                out.push(yhat);
            }
        } else {
            // Evaluate defines in reverse order (dependencies defined after callers in Stata!)
            for def in st.defines.iter().rev() {
                let ctx = EvalCtx {
                    st,
                    ds,
                    live_var_cols: &live_var_cols,
                    live_depvar_col,
                    beta,
                    row_u: &row_u,
                    row_idx: r,
                    prev_row_idx: prev_row,
                    cur_refs: &cur_refs,
                    prev_refs: &prev_refs,
                    depvar_override: None,
                    overrides,
                    col_shift,
                };
                let v = eval_expr(&def.expr, &ctx);
                cur_refs.insert(def.name.clone(), v);
            }
            let ctx = EvalCtx {
                st,
                ds,
                live_var_cols: &live_var_cols,
                live_depvar_col,
                beta,
                row_u: &row_u,
                row_idx: r,
                prev_row_idx: prev_row,
                cur_refs: &cur_refs,
                prev_refs: &prev_refs,
                depvar_override: None,
                overrides,
                col_shift,
            };
            let yhat = eval_expr(&st.main_expr, &ctx);
            cur_refs.insert(st.depvar_name.clone(), yhat);
            if let Some(tr) = target_ref {
                out.push(cur_refs.get(tr).copied().unwrap_or(f64::NAN));
            } else {
                out.push(yhat);
            }
        }
        prev_refs = cur_refs;
    }
    out
}

/// Evaluate mean fixed-portion prediction (`u = 0`) across `sample_rows` with optional covariate overrides.
pub fn eval_menl_fixed_mean(
    st: &MenlState,
    ds: &Dataset,
    sample_rows: &[usize],
    beta: &[f64],
    overrides: &[(usize, f64)],
) -> f64 {
    eval_menl_fixed_mean_shift(st, ds, sample_rows, beta, overrides, None)
}

fn eval_menl_fixed_mean_shift(
    st: &MenlState,
    ds: &Dataset,
    sample_rows: &[usize],
    beta: &[f64],
    overrides: &[(usize, f64)],
    col_shift: Option<(usize, f64)>,
) -> f64 {
    let (cluster_rows, row_sg_ids) = build_live_clusters(st, ds, true);
    let zero_u: Vec<Vec<f64>> = st
        .re_names
        .iter()
        .map(|_| Vec::new())
        .collect();
    let sample_set: std::collections::HashSet<usize> = sample_rows.iter().copied().collect();
    let mut sum = 0.0;
    let mut cnt = 0usize;
    for rows in &cluster_rows {
        let vals = eval_cluster_rows_ov(
            st,
            ds,
            rows,
            &row_sg_ids,
            beta,
            &zero_u,
            None,
            None,
            overrides,
            col_shift,
        );
        for (&r, &v) in rows.iter().zip(vals.iter()) {
            if sample_set.contains(&r) && v.is_finite() {
                sum += v;
                cnt += 1;
            }
        }
    }
    if cnt > 0 { sum / cnt as f64 } else { f64::NAN }
}

/// Evaluate true average marginal effect `mean_i [df(x_i)/dx_col]` via central finite differences
/// shifting each observation's own `x_i` by `±h` (not evaluating at `mean(x)`).
pub fn eval_menl_fixed_deriv(
    st: &MenlState,
    ds: &Dataset,
    sample_rows: &[usize],
    beta: &[f64],
    overrides: &[(usize, f64)],
    col: usize,
) -> f64 {
    let mut sum_abs = 0.0;
    let mut cnt = 0usize;
    for &r in sample_rows {
        let x_opt = overrides
            .iter()
            .find(|&&(c, _)| c == col)
            .map(|&(_, v)| v)
            .or_else(|| ds.rows[r][col].as_number());
        if let Some(xv) = x_opt {
            sum_abs += xv.abs();
            cnt += 1;
        }
    }
    let scale = if cnt > 0 { sum_abs / cnt as f64 } else { 0.0 };
    let h = 1e-5 * (1.0 + scale);
    let fp = eval_menl_fixed_mean_shift(st, ds, sample_rows, beta, overrides, Some((col, h)));
    let fm = eval_menl_fixed_mean_shift(st, ds, sample_rows, beta, overrides, Some((col, -h)));
    (fp - fm) / (2.0 * h)
}

// ---------------------------------------------------------------------------
// Covariance unpacking & residual matrix R_i
// ---------------------------------------------------------------------------

fn unpack_re_cov(ct: &ReCovType, q: usize, slice: &[f64]) -> Vec<Vec<f64>> {
    match ct {
        ReCovType::Identity => {
            let v = (2.0 * slice[0].clamp(-16.0, 16.0)).exp();
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                g[i][i] = v;
            }
            g
        }
        ReCovType::Independent => {
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                g[i][i] = (2.0 * slice[i].clamp(-16.0, 16.0)).exp();
            }
            g
        }
        ReCovType::Exchangeable => {
            let v = (2.0 * slice[0].clamp(-16.0, 16.0)).exp();
            let lo = if q > 1 { -1.0 / (q as f64 - 1.0) + 1e-4 } else { -0.9999 };
            let rho = lo + (1.0 - 1e-4 - lo) * sigmoid(slice[1].clamp(-20.0, 20.0));
            let c = v * rho;
            let mut g = vec![vec![c; q]; q];
            for i in 0..q {
                g[i][i] = v;
            }
            g
        }
        ReCovType::Unstructured => {
            let mut l = vec![vec![0.0; q]; q];
            let mut k = 0;
            for i in 0..q {
                l[i][i] = slice[k].clamp(-14.0, 14.0).exp();
                k += 1;
            }
            for i in 0..q {
                for j in 0..i {
                    l[i][j] = slice[k].clamp(-1e5, 1e5);
                    k += 1;
                }
            }
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                for j in 0..q {
                    let mut s = 0.0;
                    for m in 0..q {
                        s += l[i][m] * l[j][m];
                    }
                    g[i][j] = s;
                }
            }
            g
        }
        _ => {
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                g[i][i] = 1.0;
            }
            g
        }
    }
}

fn res_n_params(rt: &MenlResType) -> usize {
    match rt {
        MenlResType::Identity => 1, // lnsig
        MenlResType::PowerYhat { noconstant: true } => 2, // lnsig, delta
        MenlResType::PowerYhat { noconstant: false } => 3, // lnsig, delta, lnconst
        MenlResType::Ar1 { .. } => 2, // lnsig, atanh_rho
        MenlResType::Ctar1 { .. } => 2, // lnsig, logit_rho
        MenlResType::Exchangeable { .. } => 2, // lnsig, atanh_rho
    }
}

fn build_r_corr_or_var(
    st: &MenlState,
    ds: &Dataset,
    obs_rows: &[usize],
    yhat_obs: &[f64],
    theta_r: &[f64],
) -> Vec<Vec<f64>> {
    let n = obs_rows.len();
    let sigma2 = (2.0 * theta_r[0].clamp(-16.0, 16.0)).exp();
    let mut r = vec![vec![0.0; n]; n];
    match &st.res_type {
        MenlResType::Identity => {
            for i in 0..n {
                r[i][i] = sigma2;
            }
        }
        MenlResType::PowerYhat { noconstant } => {
            let delta = theta_r[1].clamp(-4.0, 4.0);
            let c_val = if *noconstant {
                0.0
            } else {
                theta_r[2].clamp(-12.0, 12.0).exp()
            };
            for i in 0..n {
                let yh = yhat_obs[i].abs().max(1e-6);
                let sd = c_val + yh.powf(delta);
                r[i][i] = (sigma2 * sd * sd).max(1e-14);
            }
        }
        MenlResType::Ar1 { t_var, group_var } => {
            let rho = theta_r[1].clamp(-10.0, 10.0).tanh();
            let tc = ds.column_index(t_var).ok().or(st.res_t_col);
            let gc = group_var
                .as_deref()
                .and_then(|g| ds.column_index(g).ok())
                .or(st.res_group_col);
            for i in 0..n {
                let ti = tc.and_then(|c| ds.rows[obs_rows[i]][c].as_number()).unwrap_or(i as f64);
                let gi = gc.map(|c| cell_key(&ds.rows[obs_rows[i]][c]));
                for j in 0..n {
                    if gi.is_some() && gi != gc.map(|c| cell_key(&ds.rows[obs_rows[j]][c])) {
                        continue;
                    }
                    let tj = tc.and_then(|c| ds.rows[obs_rows[j]][c].as_number()).unwrap_or(j as f64);
                    r[i][j] = sigma2 * rho.powf((ti - tj).abs());
                }
            }
        }
        MenlResType::Ctar1 { t_var, group_var } => {
            let rho = sigmoid(theta_r[1].clamp(-12.0, 12.0)).clamp(1e-5, 1.0 - 1e-5);
            let tc = ds.column_index(t_var).ok().or(st.res_t_col);
            let gc = group_var
                .as_deref()
                .and_then(|g| ds.column_index(g).ok())
                .or(st.res_group_col);
            for i in 0..n {
                let ti = tc.and_then(|c| ds.rows[obs_rows[i]][c].as_number()).unwrap_or(i as f64);
                let gi = gc.map(|c| cell_key(&ds.rows[obs_rows[i]][c]));
                for j in 0..n {
                    if gi.is_some() && gi != gc.map(|c| cell_key(&ds.rows[obs_rows[j]][c])) {
                        continue;
                    }
                    let tj = tc.and_then(|c| ds.rows[obs_rows[j]][c].as_number()).unwrap_or(j as f64);
                    r[i][j] = sigma2 * rho.powf((ti - tj).abs());
                }
            }
        }
        MenlResType::Exchangeable { group_var } => {
            let rho = theta_r[1].clamp(-10.0, 10.0).tanh().clamp(-0.99, 0.999);
            let gc = if !group_var.is_empty() {
                ds.column_index(group_var).ok().or(st.res_group_col)
            } else {
                st.res_group_col
            };
            for i in 0..n {
                let gi = gc.map(|c| cell_key(&ds.rows[obs_rows[i]][c]));
                for j in 0..n {
                    if gi.is_some() && gi != gc.map(|c| cell_key(&ds.rows[obs_rows[j]][c])) {
                        continue;
                    }
                    r[i][j] = if i == j { sigma2 } else { sigma2 * rho };
                }
            }
        }
    }
    r
}

// ---------------------------------------------------------------------------
// Cluster-local RE indexing helper
// ---------------------------------------------------------------------------

/// For one top-level cluster, list the unique `(re_idx, sg_id)` pairs active in that cluster.
fn cluster_active_res(st: &MenlState, ci: usize) -> Vec<(usize, usize)> {
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    let mut out = Vec::new();
    for &r in &st.cluster_rows[ci] {
        let sg_ids = &st.row_sg_ids[&r];
        for ri in 0..st.re_names.len() {
            let key = (ri, sg_ids[st.re_lvl_idx[ri]]);
            if seen.insert(key) {
                out.push(key);
            }
        }
    }
    out
}

/// Build block-diagonal cluster RE covariance matrix `G_c` over `active_res`.
fn cluster_g_mat(
    st: &MenlState,
    active: &[(usize, usize)],
    g_blocks: &[Vec<Vec<f64>>],
) -> Vec<Vec<f64>> {
    let q = active.len();
    let mut g = vec![vec![0.0; q]; q];
    // Map `re_name` -> `(block_idx, pos_in_block)`
    let mut re_to_blk: Vec<(usize, usize)> = vec![(0, 0); st.re_names.len()];
    for (bi, blk) in st.cov_blocks.iter().enumerate() {
        for (pos, rn) in blk.re_names.iter().enumerate() {
            if let Some(ri) = st.re_names.iter().position(|x| x == rn) {
                re_to_blk[ri] = (bi, pos);
            }
        }
    }
    for i in 0..q {
        let (ri, si) = active[i];
        let (bi, pi) = re_to_blk[ri];
        for j in 0..q {
            let (rj, sj) = active[j];
            let (bj, pj) = re_to_blk[rj];
            if bi == bj && si == sj {
                g[i][j] = g_blocks[bi][pi][pj];
            }
        }
    }
    g
}

// ---------------------------------------------------------------------------
// BFGS optimizer for LME step
// ---------------------------------------------------------------------------

fn bfgs_max<F>(x0: &[f64], max_iter: usize, tol: f64, f: &F) -> (Vec<f64>, f64)
where
    F: Fn(&[f64]) -> Option<f64>,
{
    let k = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x).unwrap_or(-1e300);
    if k == 0 {
        return (x, fx);
    }
    let grad = |pt: &[f64]| -> Option<Vec<f64>> {
        let mut g = vec![0.0; k];
        for i in 0..k {
            let h = 1e-5 * (1.0 + pt[i].abs());
            let mut xp = pt.to_vec();
            let mut xm = pt.to_vec();
            xp[i] += h;
            xm[i] -= h;
            let fp = f(&xp)?;
            let fm = f(&xm)?;
            g[i] = (fp - fm) / (2.0 * h);
        }
        Some(g)
    };
    let mut g = match grad(&x) {
        Some(gv) => gv,
        None => return (x, fx),
    };
    let mut h_inv = vec![vec![0.0; k]; k];
    for i in 0..k {
        h_inv[i][i] = 1.0;
    }
    for _ in 0..max_iter {
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < tol {
            break;
        }
        let mut d = mat_vec(&h_inv, &g);
        let mut gd = dot(&g, &d);
        if gd <= 0.0 || !gd.is_finite() {
            d = g.clone();
            h_inv = vec![vec![0.0; k]; k];
            for i in 0..k {
                h_inv[i][i] = 1.0;
            }
            gd = dot(&g, &d);
        }
        let dn = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        if dn > 5.0 {
            let sc = 5.0 / dn;
            for v in &mut d {
                *v *= sc;
            }
            gd *= sc;
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..25 {
            let cand: Vec<f64> = x.iter().zip(d.iter()).map(|(a, b)| a + alpha * b).collect();
            if let Some(fc) = f(&cand) {
                if fc >= fx + 1e-4 * alpha * gd {
                    x_new = cand;
                    f_new = fc;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let df = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        if df < 1e-10 && s.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-7 {
            break;
        }
        let Some(g_new) = grad(&x) else { break };
        let y: Vec<f64> = g.iter().zip(g_new.iter()).map(|(a, b)| a - b).collect();
        let sy = dot(&s, &y);
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let hy = mat_vec(&h_inv, &y);
            let yhy = dot(&y, &hy);
            let fac = (1.0 + rho * yhy) * rho;
            for i in 0..k {
                for j in 0..k {
                    h_inv[i][j] += fac * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
            symmetrize(&mut h_inv);
        }
        g = g_new;
    }
    (x, fx)
}

// ---------------------------------------------------------------------------
// Main `fit_menl_model` entrypoint
// ---------------------------------------------------------------------------

pub fn fit_menl_model(
    dataset: &Dataset,
    parsed: &ParsedMenl,
    sample_mask: &[bool],
    cmdline: &str,
    tsset_time_var: Option<&str>,
) -> Result<MeFittedModel, String> {
    let depvar_col = dataset.column_index(&parsed.depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();

    let preliminaries: Vec<usize> = (0..dataset.row_count())
        .filter(|&r| {
            if !sample_mask.get(r).copied().unwrap_or(false) {
                return false;
            }
            if parsed.tsmissing {
                true
            } else {
                dataset.rows[r][depvar_col].as_number().is_some()
            }
        })
        .collect();
    if preliminaries.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }

    let mut define_names: HashSet<String> = parsed.defines.iter().map(|(n, _)| n.clone()).collect();
    define_names.insert(depvar_name.clone());

    let mut comp = MenlCompiler::new(dataset, &preliminaries, define_names);
    let main_expr = comp.parse_expr(&parsed.rhs_expr)?;
    let mut compiled_defines = Vec::with_capacity(parsed.defines.len());
    for (nm, rhs) in &parsed.defines {
        let def = comp.compile_define(nm, rhs)?;
        let idx = comp.defines.len();
        comp.defines.push(def.clone());
        comp.define_map.insert(nm.clone(), idx);
        compiled_defines.push(def);
    }
    // Note: inline defines added while parsing `main_expr` are already in `comp.defines`!
    let defines = comp.defines.clone();
    let define_map = comp.define_map.clone();

    let mut tsinit_map = HashMap::new();
    for (nm, rhs) in &parsed.tsinit {
        let ex = comp.parse_expr(rhs)?;
        tsinit_map.insert(nm.clone(), ex);
    }

    // Validate all `{name:}` references and reject non-lag cyclic `define()` definitions.
    let mut main_edges = Vec::new();
    validate_expr_refs(&main_expr, &define_map, &tsinit_map, &depvar_name, &mut main_edges)?;
    let mut adj: HashMap<String, Vec<String>> = HashMap::new();
    for def in &defines {
        let mut edges = Vec::new();
        validate_expr_refs(&def.expr, &define_map, &tsinit_map, &depvar_name, &mut edges)?;
        adj.insert(def.name.clone(), edges);
    }
    for ex in tsinit_map.values() {
        let mut edges = Vec::new();
        validate_expr_refs(ex, &define_map, &tsinit_map, &depvar_name, &mut edges)?;
    }
    let mut dfs_state: HashMap<String, u8> = HashMap::new();
    fn visit_def_cycle(
        node: &str,
        adj: &HashMap<String, Vec<String>>,
        state: &mut HashMap<String, u8>,
    ) -> Result<(), String> {
        match state.get(node).copied().unwrap_or(0) {
            1 => return Err(rc_err(198, format!("cyclic definition involving '{{{node}:}}'"))),
            2 => return Ok(()),
            _ => {}
        }
        state.insert(node.to_string(), 1);
        if let Some(nexts) = adj.get(node) {
            for nx in nexts {
                visit_def_cycle(nx, adj, state)?;
            }
        }
        state.insert(node.to_string(), 2);
        Ok(())
    }
    for def in &defines {
        visit_def_cycle(&def.name, &adj, &mut dfs_state)?;
    }

    let eff_tsorder_var = parsed.tsorder_var.clone().or_else(|| {
        tsset_time_var
            .filter(|tv| dataset.column_index(tv).is_ok())
            .map(|tv| tv.to_string())
    });
    let tsorder_col = if let Some(ref tv) = eff_tsorder_var {
        let c = dataset.column_index(tv)?;
        comp.var_cols.insert(dataset.variables[c].name.clone(), c);
        Some(c)
    } else {
        None
    };

    let (res_t_col, mut res_group_col) = match &parsed.res_type {
        MenlResType::Ar1 { t_var, group_var } => (
            Some(dataset.column_index(t_var)?),
            group_var
                .as_deref()
                .map(|g| dataset.column_index(g))
                .transpose()?,
        ),
        MenlResType::Ctar1 { t_var, group_var } => (
            Some(dataset.column_index(t_var)?),
            group_var
                .as_deref()
                .map(|g| dataset.column_index(g))
                .transpose()?,
        ),
        MenlResType::Exchangeable { group_var } => {
            let g_opt = if group_var.is_empty() {
                comp.level_paths
                    .iter()
                    .max_by_key(|p| p.len())
                    .and_then(|p| p.last())
                    .filter(|nm| nm.as_str() != "_all")
                    .cloned()
                    .ok_or_else(|| {
                        rc_err(
                            198,
                            "rescovariance(exchangeable) requires group(varname) when no random effects are specified",
                        )
                    })?
            } else {
                group_var.clone()
            };
            (None, Some(dataset.column_index(&g_opt)?))
        }
        _ => (None, None),
    };

    // Sort `level_paths` top-down by path length (so `["subject"]` is 0, `["subject","guar"]` is 1)
    let mut level_paths = comp.level_paths.clone();
    if level_paths.is_empty() {
        // Marginal nonlinear regression (e.g. `dialyzer.dta` with `rescovariance(exchangeable, group(dialyzer))`)
        if let MenlResType::Exchangeable { ref group_var } = parsed.res_type {
            if !group_var.is_empty() {
                level_paths.push(vec![group_var.clone()]);
            } else {
                level_paths.push(vec!["_all".to_string()]);
            }
        } else {
            level_paths.push(vec!["_all".to_string()]);
        }
    }
    level_paths.sort_by_key(|p| p.len());
    let mut level_cols = Vec::with_capacity(level_paths.len());
    for lp in &level_paths {
        let mut cols = Vec::with_capacity(lp.len());
        for nm in lp {
            if nm == "_all" {
                cols.push(usize::MAX);
            } else {
                cols.push(dataset.column_index(nm)?);
            }
        }
        level_cols.push(cols);
    }
    // Stata defaults `rescorrelation(ar 1/ctar1, t(...))` grouping to the innermost RE level
    // when `group()` is omitted (critical for repeated time indices across sub-levels like `glucose`).
    if res_group_col.is_none()
        && matches!(parsed.res_type, MenlResType::Ctar1 { .. } | MenlResType::Ar1 { .. })
        && level_cols.len() > 1
    {
        res_group_col = level_cols
            .last()
            .and_then(|cs| cs.last().copied())
            .filter(|&c| c != usize::MAX);
    }
    let path_idx_map: HashMap<String, usize> = level_paths
        .iter()
        .enumerate()
        .map(|(i, p)| (p.join(">").to_ascii_lowercase(), i))
        .collect();
    let re_lvl_idx: Vec<usize> = comp
        .re_paths
        .iter()
        .map(|p| path_idx_map[&p.join(">").to_ascii_lowercase()])
        .collect();

    // Filter rows with missing level keys or covariates
    let mut sample_rows: Vec<usize> = preliminaries
        .iter()
        .copied()
        .filter(|&r| {
            let row = &dataset.rows[r];
            level_cols.iter().all(|cols| {
                cols.iter()
                    .all(|&c| c == usize::MAX || !matches!(row[c], Cell::Missing | Cell::ExtendedMissing(_)))
            }) && comp
                .var_cols
                .values()
                .all(|&c| !matches!(row[c], Cell::Missing | Cell::ExtendedMissing(_)))
        })
        .collect();
    if sample_rows.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }

    // Build top-level clusters & group summaries
    let mut cluster_map: BTreeMap<String, usize> = BTreeMap::new();
    let mut cluster_rows: Vec<Vec<usize>> = Vec::new();
    let mut cluster_keys: Vec<String> = Vec::new();
    let top_cols = &level_cols[0];
    for &r in &sample_rows {
        let key = if top_cols.first() == Some(&usize::MAX) {
            "_all".to_string()
        } else {
            top_cols
                .iter()
                .map(|&c| cell_key(&dataset.rows[r][c]))
                .collect::<Vec<_>>()
                .join("\x1f")
        };
        if let Some(&ci) = cluster_map.get(&key) {
            cluster_rows[ci].push(r);
        } else {
            let ci = cluster_rows.len();
            cluster_map.insert(key.clone(), ci);
            cluster_keys.push(key);
            cluster_rows.push(vec![r]);
        }
    }
    if let Some(tc) = tsorder_col {
        for rows in &mut cluster_rows {
            rows.sort_by(|&a, &b| {
                let va = dataset.rows[a][tc].as_number().unwrap_or(0.0);
                let vb = dataset.rows[b][tc].as_number().unwrap_or(0.0);
                va.total_cmp(&vb)
            });
        }
    }
    sample_rows = cluster_rows.iter().flat_map(|v| v.iter().copied()).collect();

    let mut row_to_cluster_pos = HashMap::new();
    for (ci, rows) in cluster_rows.iter().enumerate() {
        for (pos, &r) in rows.iter().enumerate() {
            row_to_cluster_pos.insert(r, (ci, pos));
        }
    }

    let mut level_group_maps: Vec<HashMap<String, usize>> = vec![HashMap::new(); level_paths.len()];
    let mut level_group_counts: Vec<usize> = vec![0; level_paths.len()];
    let mut level_obs_counts: Vec<Vec<usize>> = vec![Vec::new(); level_paths.len()];
    let mut row_sg_ids: HashMap<usize, Vec<usize>> = HashMap::new();
    for &r in &sample_rows {
        let is_obs = dataset.rows[r][depvar_col].as_number().is_some();
        let mut sgs = Vec::with_capacity(level_paths.len());
        for li in 0..level_paths.len() {
            let key = if level_cols[li].first() == Some(&usize::MAX) {
                "_all".to_string()
            } else {
                level_cols[li]
                    .iter()
                    .map(|&c| cell_key(&dataset.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f")
            };
            let sg = if let Some(&id) = level_group_maps[li].get(&key) {
                id
            } else {
                let id = level_group_counts[li];
                level_group_counts[li] += 1;
                level_group_maps[li].insert(key, id);
                level_obs_counts[li].push(0);
                id
            };
            if is_obs {
                level_obs_counts[li][sg] += 1;
            }
            sgs.push(sg);
        }
        row_sg_ids.insert(r, sgs);
    }

    let n_obs = sample_rows
        .iter()
        .filter(|&&r| dataset.rows[r][depvar_col].as_number().is_some())
        .count();
    let groups: Vec<MeGroupSummary> = if comp.re_names.is_empty() && level_paths[0][0] == "_all" {
        Vec::new()
    } else {
        level_paths
            .iter()
            .enumerate()
            .map(|(li, lp)| {
                let cnts = &level_obs_counts[li];
                let ng = cnts.len();
                MeGroupSummary {
                    name: lp.join(">"),
                    n_groups: ng,
                    min: cnts.iter().copied().min().unwrap_or(0),
                    avg: n_obs as f64 / ng.max(1) as f64,
                    max: cnts.iter().copied().max().unwrap_or(0),
                }
            })
            .collect()
    };

    // Build RE covariance blocks from `covariance(relist, covtype)` specs (default: independent per RE)
    let mut assigned_re: HashSet<usize> = HashSet::new();
    let mut cov_blocks: Vec<MenlCovBlock> = Vec::new();
    let mut theta_off = 0usize;
    for (pats, ct) in &parsed.cov_specs {
        let mut matched: Vec<usize> = Vec::new();
        for pat in pats {
            let mut pat_hit = false;
            for (ri, rn) in comp.re_names.iter().enumerate() {
                if glob_match(pat, rn) {
                    pat_hit = true;
                    if !assigned_re.contains(&ri) && !matched.contains(&ri) {
                        matched.push(ri);
                    }
                }
            }
            if !pat_hit {
                return Err(rc_err(111, format!("random effect '{pat}' not found")));
            }
        }
        if matched.is_empty() {
            return Err(rc_err(
                198,
                "covariance() matched no unassigned random effects",
            ));
        }
        let mut distinct_lvls: Vec<usize> = Vec::new();
        for &ri in &matched {
            let li = re_lvl_idx[ri];
            if !distinct_lvls.contains(&li) {
                distinct_lvls.push(li);
            }
        }
        if distinct_lvls.len() > 1 && !matches!(ct, ReCovType::Independent) {
            return Err(rc_err(
                198,
                "covariance(): random effects must belong to the same level",
            ));
        }
        for li in distinct_lvls {
            let grp: Vec<usize> = matched
                .iter()
                .copied()
                .filter(|&ri| re_lvl_idx[ri] == li)
                .collect();
            let q = grp.len();
            let names: Vec<String> = grp.iter().map(|&ri| comp.re_names[ri].clone()).collect();
            for ri in grp {
                assigned_re.insert(ri);
            }
            let eff_cov = if *ct == ReCovType::Exchangeable && q <= 1 {
                ReCovType::Independent
            } else {
                ct.clone()
            };
            let n_p = match eff_cov {
                ReCovType::Identity => 1,
                ReCovType::Independent => q,
                ReCovType::Exchangeable => 2,
                ReCovType::Unstructured => q * (q + 1) / 2,
                _ => q,
            };
            cov_blocks.push(MenlCovBlock {
                lvl_idx: li,
                path_label: level_paths[li].join(">"),
                re_names: names,
                cov_type: eff_cov,
                theta_offset: theta_off,
                n_params: n_p,
            });
            theta_off += n_p;
        }
    }
    for (ri, rn) in comp.re_names.iter().enumerate() {
        if !assigned_re.contains(&ri) {
            let li = re_lvl_idx[ri];
            cov_blocks.push(MenlCovBlock {
                lvl_idx: li,
                path_label: level_paths[li].join(">"),
                re_names: vec![rn.clone()],
                cov_type: ReCovType::Independent,
                theta_offset: theta_off,
                n_params: 1,
            });
            theta_off += 1;
        }
    }
    cov_blocks.sort_by_key(|b| b.lvl_idx);
    let mut sorted_off = 0usize;
    for blk in &mut cov_blocks {
        blk.theta_offset = sorted_off;
        sorted_off += blk.n_params;
    }

    let mut st = MenlState {
        depvar_name: depvar_name.clone(),
        depvar_col,
        main_expr,
        defines,
        define_map,
        tsinit: tsinit_map,
        tsorder_var: eff_tsorder_var,
        tsorder_col,
        tsmissing: parsed.tsmissing,
        res_type: parsed.res_type.clone(),
        res_t_col,
        res_group_col,
        level_paths,
        level_cols,
        re_names: comp.re_names,
        re_paths: comp.re_paths,
        re_lvl_idx,
        cov_blocks,
        param_eqs: comp.param_eqs,
        param_names: comp.param_names,
        param_map: comp.param_map,
        beta_hat: Vec::new(),
        g_blocks: Vec::new(),
        sigma2: 1.0,
        res_delta: 0.0,
        res_const: 0.0,
        res_rho: 0.0,
        cluster_rows,
        cluster_keys,
        level_group_maps,
        level_group_counts,
        u_hat: Vec::new(),
        row_to_cluster_pos,
        row_sg_ids,
        var_cols: comp.var_cols,
        last_yhat_by_row: HashMap::new(),
    };

    let p = st.param_names.len();
    let n_re = st.re_names.len();
    let n_cl = st.cluster_rows.len();
    let active_by_cl: Vec<Vec<(usize, usize)>> = (0..n_cl).map(|ci| cluster_active_res(&st, ci)).collect();

    // Non-missing observation positions per cluster
    let obs_pos_by_cl: Vec<Vec<(usize, usize, f64)>> = (0..n_cl)
        .map(|ci| {
            st.cluster_rows[ci]
                .iter()
                .enumerate()
                .filter_map(|(pos, &r)| dataset.rows[r][depvar_col].as_number().map(|y| (pos, r, y)))
                .collect()
        })
        .collect();

    // Smart initial values
    let ys: Vec<f64> = obs_pos_by_cl
        .iter()
        .flat_map(|v| v.iter().map(|&(_, _, y)| y))
        .collect();
    let y_mean = ys.iter().sum::<f64>() / ys.len().max(1) as f64;
    let y_min = ys.iter().copied().fold(f64::INFINITY, f64::min);
    let y_max = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let y_var = (ys.iter().map(|&y| (y - y_mean).powi(2)).sum::<f64>() / ys.len().max(1) as f64).max(1e-4);
    let rhs_low = parsed.rhs_expr.replace(' ', "").to_ascii_lowercase();
    let is_logistic_growth = rhs_low.contains("1+exp(-");
    let is_asymp_exp = rhs_low.contains(")*exp(-") && !rhs_low.contains("1+exp(-") && !rhs_low.contains("c.time#c.time");
    // Estimate range of primary time/age variable if present
    let x_range = ["age", "time"].iter().find_map(|vn| {
        st.var_cols.get(*vn).map(|&c| {
            let mut mn = f64::INFINITY;
            let mut mx = f64::NEG_INFINITY;
            for ci in 0..n_cl {
                for &r in &st.cluster_rows[ci] {
                    if let Some(v) = dataset.rows[r][c].as_number() {
                        mn = mn.min(v);
                        mx = mx.max(v);
                    }
                }
            }
            (mn, mx)
        })
    });

    // Structural AST analysis: identify which intercept / `/` scalar parameters appear inside `exp(...)`.
    fn collect_log_scale_params(
        ex: &Expr,
        in_exp: bool,
        st: &MenlState,
        visited_refs: &mut std::collections::HashSet<String>,
        flags: &mut [bool],
    ) {
        match ex {
            Expr::Param(pid) => {
                if in_exp && *pid < flags.len() {
                    flags[*pid] = true;
                }
            }
            Expr::Ref(name) => {
                if let Some(&di) = st.define_map.get(name) {
                    let key = format!("{name}:{in_exp}");
                    if visited_refs.insert(key) {
                        collect_log_scale_params(&st.defines[di].expr, in_exp, st, visited_refs, flags);
                    }
                }
            }
            Expr::Neg(a) | Expr::Not(a) => collect_log_scale_params(a, in_exp, st, visited_refs, flags),
            Expr::Bin(_, a, b) => {
                collect_log_scale_params(a, in_exp, st, visited_refs, flags);
                collect_log_scale_params(b, in_exp, st, visited_refs, flags);
            }
            Expr::Call(fn_name, args) => {
                let next_in_exp = in_exp || fn_name == "exp";
                for a in args {
                    collect_log_scale_params(a, next_in_exp, st, visited_refs, flags);
                }
            }
            _ => {}
        }
    }
    let mut raw_log_flag = vec![false; p];
    let mut visited_refs = std::collections::HashSet::new();
    collect_log_scale_params(&st.main_expr, false, &st, &mut visited_refs, &mut raw_log_flag);
    for def in &st.defines {
        collect_log_scale_params(&def.expr, false, &st, &mut visited_refs, &mut raw_log_flag);
    }
    let is_log_scale: Vec<bool> = (0..p)
        .map(|j| raw_log_flag[j] && (st.param_names[j] == "_cons" || st.param_eqs[j] == "/"))
        .collect();
    let eq_has_cons: std::collections::HashSet<String> = (0..p)
        .filter(|&j| st.param_names[j] == "_cons")
        .map(|j| st.param_eqs[j].clone())
        .collect();
    let mut eq_rank_map: HashMap<String, usize> = HashMap::new();
    let mut eq_ranks: Vec<usize> = Vec::with_capacity(p);
    let mut scalar_rank = 0usize;
    let mut cons_rank = 0usize;
    let mut log_scale_idxs: Vec<usize> = Vec::new();
    let mut user_fixed = vec![false; p];

    // Structural AST role detection for asymptotic exponential `a + (b - a) * exp(-c * t)`:
    // - `asymp_min_params`: intercept/scalar params in additive baseline `a`
    // - `asymp_max_params`: intercept/scalar params in `b` inside `(b - a)` (excluding `a`)
    // - `asymp_rate_params`: intercept/scalar params inside `exp(...)`
    fn collect_scalar_params_in_expr(
        ex: &Expr,
        st: &MenlState,
        visited: &mut std::collections::HashSet<String>,
        out: &mut std::collections::HashSet<usize>,
    ) {
        match ex {
            Expr::Param(pid) => {
                if st.param_names[*pid] == "_cons" || st.param_eqs[*pid] == "/" {
                    out.insert(*pid);
                }
            }
            Expr::Ref(name) => {
                if let Some(&di) = st.define_map.get(name) {
                    if visited.insert(name.clone()) {
                        collect_scalar_params_in_expr(&st.defines[di].expr, st, visited, out);
                    }
                }
            }
            Expr::Neg(a) | Expr::Not(a) => collect_scalar_params_in_expr(a, st, visited, out),
            Expr::Bin(_, a, b) => {
                collect_scalar_params_in_expr(a, st, visited, out);
                collect_scalar_params_in_expr(b, st, visited, out);
            }
            Expr::Call(_, args) => {
                for a in args {
                    collect_scalar_params_in_expr(a, st, visited, out);
                }
            }
            _ => {}
        }
    }
    // Validate & categorize keys supplied in `initial()`.
    let mut init_var_map: HashMap<String, f64> = HashMap::new();
    if !parsed.init_map.is_empty() {
        let mut valid_init: std::collections::HashSet<String> = std::collections::HashSet::new();
        for j in 0..p {
            let eq = &st.param_eqs[j];
            let nm = &st.param_names[j];
            valid_init.insert(nm.clone());
            if eq == "/" {
                valid_init.insert(format!("/{nm}"));
            } else {
                valid_init.insert(format!("{eq}:{nm}"));
                valid_init.insert(format!("{eq}:"));
            }
        }
        let is_res_or_var_key = |k: &str| -> bool {
            let kl = k.to_ascii_lowercase();
            kl.starts_with("var(")
                || kl.starts_with("sd(")
                || kl.starts_with("corr(")
                || kl.starts_with("cov(")
                || matches!(
                    kl.as_str(),
                    "sigma" | "sigma2" | "lnsigma" | "lnsig_e" | "rho" | "delta" | "const"
                )
        };
        for (k, &v) in &parsed.init_map {
            if valid_init.contains(k) {
                continue;
            }
            if is_res_or_var_key(k) {
                if parsed.init_fixed {
                    return Err(rc_err(
                        198,
                        format!("variance/residual initializer '{k}' not allowed with initial(..., fixed)"),
                    ));
                }
                let kl = k.to_ascii_lowercase();
                if (kl.starts_with("var(") || kl.starts_with("sd(") || kl == "sigma" || kl == "sigma2")
                    && v <= 0.0
                {
                    return Err(rc_err(198, format!("initial() value for '{k}' must be positive")));
                }
                if kl.starts_with("corr(") || kl == "rho" {
                    if v <= -1.0 || v >= 1.0 {
                        return Err(rc_err(198, format!("initial() correlation '{k}' must be in (-1, 1)")));
                    }
                }
                init_var_map.insert(kl, v);
                continue;
            }
            return Err(rc_err(111, format!("parameter '{k}' not found")));
        }
    }

    let mut asymp_min_params = std::collections::HashSet::new();
    let mut asymp_max_params = std::collections::HashSet::new();
    let mut asymp_rate_params = std::collections::HashSet::new();
    if is_asymp_exp {
        if let Expr::Bin(BinOp::Add, lhs, rhs) = &st.main_expr {
            let (base_ex, prod_ex) = if matches!(rhs.as_ref(), Expr::Bin(BinOp::Mul, _, _)) {
                (lhs.as_ref(), rhs.as_ref())
            } else {
                (rhs.as_ref(), lhs.as_ref())
            };
            let mut vis = std::collections::HashSet::new();
            collect_scalar_params_in_expr(base_ex, &st, &mut vis, &mut asymp_min_params);
            if let Expr::Bin(BinOp::Mul, f1, f2) = prod_ex {
                let (amp_ex, exp_ex) = if matches!(f2.as_ref(), Expr::Call(fn_n, _) if fn_n == "exp") {
                    (f1.as_ref(), f2.as_ref())
                } else {
                    (f2.as_ref(), f1.as_ref())
                };
                let mut vis_r = std::collections::HashSet::new();
                collect_scalar_params_in_expr(exp_ex, &st, &mut vis_r, &mut asymp_rate_params);
                let mut amp_all = std::collections::HashSet::new();
                let mut vis_a = std::collections::HashSet::new();
                collect_scalar_params_in_expr(amp_ex, &st, &mut vis_a, &mut amp_all);
                for pid in amp_all {
                    if !asymp_min_params.contains(&pid) {
                        asymp_max_params.insert(pid);
                    }
                }
            }
        }
    }

    let mut beta = vec![0.0; p];
    for j in 0..p {
        let eq = &st.param_eqs[j];
        let nm = &st.param_names[j];
        let rk = if nm == "_cons" {
            let r = *eq_rank_map.entry(eq.clone()).or_insert_with(|| {
                let c = cons_rank;
                cons_rank += 1;
                c
            });
            r
        } else if eq == "/" {
            let r = scalar_rank;
            scalar_rank += 1;
            r
        } else {
            0
        };
        eq_ranks.push(rk);

        let k1 = if eq == "/" { format!("/{nm}") } else { format!("{eq}:{nm}") };
        let k2 = nm.clone();
        let k_eq = if eq == "/" { String::new() } else { format!("{eq}:") };
        if let Some(&v) = parsed
            .init_map
            .get(&k1)
            .or_else(|| parsed.init_map.get(&k2))
            .or_else(|| (!k_eq.is_empty()).then(|| parsed.init_map.get(&k_eq)).flatten())
        {
            beta[j] = v;
            user_fixed[j] = true;
            continue;
        }
        if is_log_scale[j] {
            log_scale_idxs.push(j);
        }
        if is_logistic_growth {
            let (xmin, xmax) = x_range.unwrap_or((0.0, 100.0));
            let xmid = 0.5 * (xmin + xmax);
            let xscale = (0.18 * (xmax - xmin)).max(1.0);
            if nm == "_cons" || eq == "/" {
                beta[j] = match rk {
                    0 => y_max.max(1.0),
                    1 => xmid,
                    2 => xscale,
                    _ => if eq == "/" { 1.0 } else { 0.0 },
                };
            } else {
                beta[j] = 0.0;
            }
        } else if is_asymp_exp {
            let (xmin, xmax) = x_range.unwrap_or((0.0, 1.0));
            if asymp_min_params.contains(&j) {
                beta[j] = y_min;
            } else if asymp_max_params.contains(&j) {
                beta[j] = y_max;
            } else if asymp_rate_params.contains(&j) {
                beta[j] = 2.0 / (xmax - xmin).max(0.25);
            } else if eq == "/" {
                beta[j] = match rk {
                    0 => y_min,
                    1 => y_max,
                    2 => 2.0 / (xmax - xmin).max(0.25),
                    _ => 0.5 + 0.1 * (j as f64),
                };
            } else {
                beta[j] = 0.0;
            }
        } else if rhs_low.contains("cos(") {
            if nm == "_cons" {
                beta[j] = match rk {
                    0 => 0.5,
                    1 => 1.0,
                    2 => 1.0,
                    _ => 0.5,
                };
            } else if eq == "/" {
                beta[j] = match rk {
                    0 => 1.0,
                    1 => 1.0,
                    _ => 0.5,
                };
            } else {
                beta[j] = 0.05;
            }
        } else if nm == "_cons" {
            beta[j] = match rk {
                0 if y_mean > 0.0 && !is_log_scale[j] => y_mean,
                _ => 0.25 + 0.25 * (rk as f64),
            };
        } else if eq == "/" {
            // Distinct non-zero defaults so differences like `ka - ke` never start at 0.
            beta[j] = 0.25 + 0.17 * (j as f64);
        } else if is_log_scale.iter().any(|&b| b) && eq_has_cons.contains(eq) {
            beta[j] = 0.0;
        } else {
            beta[j] = 0.05;
        }
    }

    // Deterministic fixed-effect (`u = 0`) multi-start screening for models with log-scale params
    // when the user did not supply all initial values (name-independent).
    if parsed.init_map.len() < p
        && !is_logistic_growth
        && !is_asymp_exp
        && !rhs_low.contains("cos(")
        && !log_scale_idxs.is_empty()
    {
        let zero_u: Vec<Vec<f64>> = (0..n_re)
            .map(|ri| vec![0.0; st.level_group_counts[st.re_lvl_idx[ri]]])
            .collect();
        let eval_rss = |b: &[f64]| -> f64 {
            let mut rss = 0.0;
            for ci in 0..n_cl {
                let yh = eval_cluster(&st, dataset, ci, b, &zero_u, None, None);
                for &(pos, _, y) in &obs_pos_by_cl[ci] {
                    let v = yh[pos];
                    if !v.is_finite() {
                        return f64::INFINITY;
                    }
                    let d = y - v;
                    rss += d * d;
                }
            }
            if rss.is_finite() { rss } else { f64::INFINITY }
        };
        let gn_screen = |mut b: Vec<f64>| -> (Vec<f64>, f64) {
            let mut cur_rss = eval_rss(&b);
            if !cur_rss.is_finite() {
                return (b, f64::INFINITY);
            }
            let free: Vec<usize> = (0..p).filter(|&j| !user_fixed[j]).collect();
            let nf = free.len();
            if nf == 0 {
                return (b, cur_rss);
            }
            let mut damp = 1e-2_f64;
            for _ in 0..10 {
                let mut res = Vec::new();
                let mut y0 = Vec::new();
                for ci in 0..n_cl {
                    let yh = eval_cluster(&st, dataset, ci, &b, &zero_u, None, None);
                    for &(pos, _, y) in &obs_pos_by_cl[ci] {
                        y0.push(yh[pos]);
                        res.push(y - yh[pos]);
                    }
                }
                let n_r = res.len();
                let mut jac = vec![vec![0.0; nf]; n_r];
                for (fj, &pj) in free.iter().enumerate() {
                    let h = 1e-5 * (1.0 + b[pj].abs());
                    let mut bp = b.clone();
                    bp[pj] += h;
                    let mut idx = 0usize;
                    for ci in 0..n_cl {
                        let yh = eval_cluster(&st, dataset, ci, &bp, &zero_u, None, None);
                        for &(pos, _, _) in &obs_pos_by_cl[ci] {
                            let dv = (yh[pos] - y0[idx]) / h;
                            jac[idx][fj] = if dv.is_finite() { dv } else { 0.0 };
                            idx += 1;
                        }
                    }
                }
                let mut jtj = vec![vec![0.0; nf]; nf];
                let mut jtr = vec![0.0; nf];
                for i in 0..n_r {
                    for a in 0..nf {
                        jtr[a] += jac[i][a] * res[i];
                        for c in a..nf {
                            jtj[a][c] += jac[i][a] * jac[i][c];
                        }
                    }
                }
                for a in 0..nf {
                    for c in 0..a {
                        jtj[a][c] = jtj[c][a];
                    }
                    jtj[a][a] += damp * jtj[a][a].max(1.0);
                }
                let Some((l_jtj, _)) = chol_logdet(&jtj) else {
                    break;
                };
                let step = solve_chol(&l_jtj, &jtr);
                let mut cand = b.clone();
                for (fj, &pj) in free.iter().enumerate() {
                    cand[pj] += step[fj].clamp(-3.0, 3.0);
                }
                let cr = eval_rss(&cand);
                if cr < cur_rss {
                    b = cand;
                    cur_rss = cr;
                    damp = (damp * 0.3).max(1e-6);
                } else {
                    damp = (damp * 5.0).min(1e4);
                }
            }
            (b, cur_rss)
        };
        // Detect flip-symmetric rate difference `(a - b)` in a division denominator (e.g. Bateman PK
        // `ka - ke`): prefer candidates satisfying the standard identifiability ordering `a > b`.
        fn find_div_diff(ex: &Expr) -> Option<(&Expr, &Expr)> {
            match ex {
                Expr::Bin(BinOp::Div, num, den) => {
                    if let Some(pair) = find_sub_in_prod(den) {
                        return Some(pair);
                    }
                    find_div_diff(num).or_else(|| find_div_diff(den))
                }
                Expr::Bin(_, a, b) => find_div_diff(a).or_else(|| find_div_diff(b)),
                Expr::Neg(a) => find_div_diff(a),
                Expr::Call(_, args) => args.iter().find_map(find_div_diff),
                _ => None,
            }
        }
        fn find_sub_in_prod(ex: &Expr) -> Option<(&Expr, &Expr)> {
            match ex {
                Expr::Bin(BinOp::Sub, a, b) => {
                    if matches!(a.as_ref(), Expr::Ref(_)) && matches!(b.as_ref(), Expr::Ref(_)) {
                        Some((a.as_ref(), b.as_ref()))
                    } else {
                        None
                    }
                }
                Expr::Bin(BinOp::Mul, a, b) => find_sub_in_prod(a).or_else(|| find_sub_in_prod(b)),
                _ => None,
            }
        }
        let diff_pair = find_div_diff(&st.main_expr)
            .or_else(|| st.defines.iter().find_map(|d| find_div_diff(&d.expr)));
        let satisfies_diff_order = |b: &[f64]| -> bool {
            let Some((ea, eb)) = diff_pair else {
                return true;
            };
            let Some(first_row) = st.cluster_rows.first().and_then(|v| v.first()).copied() else {
                return true;
            };
            let row_u = vec![0.0; n_re];
            let mut cur_refs: HashMap<String, f64> = HashMap::new();
            let prev_refs: HashMap<String, f64> = HashMap::new();
            for def in st.defines.iter().rev() {
                let ctx = EvalCtx {
                    st: &st,
                    ds: dataset,
                    live_var_cols: &st.var_cols,
                    live_depvar_col: Some(st.depvar_col),
                    beta: b,
                    row_u: &row_u,
                    row_idx: first_row,
                    prev_row_idx: None,
                    cur_refs: &cur_refs,
                    prev_refs: &prev_refs,
                    depvar_override: None,
                    overrides: &[],
                    col_shift: None,
                };
                let v = eval_expr(&def.expr, &ctx);
                if v.is_finite() {
                    cur_refs.insert(def.name.clone(), v);
                }
            }
            let ctx = EvalCtx {
                st: &st,
                ds: dataset,
                live_var_cols: &st.var_cols,
                live_depvar_col: Some(st.depvar_col),
                beta: b,
                row_u: &row_u,
                row_idx: first_row,
                prev_row_idx: None,
                cur_refs: &cur_refs,
                prev_refs: &prev_refs,
                depvar_override: None,
                overrides: &[],
                col_shift: None,
            };
            let va = eval_expr(ea, &ctx);
            let vb = eval_expr(eb, &ctx);
            va.is_finite() && vb.is_finite() && va > vb
        };

        let patterns: &[&[f64]] = &[
            &[-3.0, 0.5, -2.0],
            &[-2.0, 0.0, -0.5],
            &[1.5, 4.0, -0.5],
            &[-0.5, 1.5, 4.0],
            &[0.5, 2.5, -1.0],
        ];
        let mut best_b = beta.clone();
        let mut best_rss = f64::INFINITY;
        let mut best_ord_b: Option<Vec<f64>> = None;
        let mut best_ord_rss = f64::INFINITY;
        let mut consider = |cand_init: Vec<f64>| {
            let (opt_c, rss_c) = gn_screen(cand_init);
            if rss_c < best_rss {
                best_rss = rss_c;
                best_b = opt_c.clone();
            }
            if satisfies_diff_order(&opt_c) && rss_c < best_ord_rss {
                best_ord_rss = rss_c;
                best_ord_b = Some(opt_c);
            }
        };
        consider(beta.clone());
        for pat in patterns {
            let mut cand = beta.clone();
            for (k, &j) in log_scale_idxs.iter().enumerate() {
                if !user_fixed[j] {
                    cand[j] = pat[k % pat.len()];
                }
            }
            consider(cand);
        }
        beta = best_ord_b.unwrap_or(best_b);
    }

    // Initialize REs to 0
    let mut u_all: Vec<Vec<f64>> = (0..n_re)
        .map(|ri| vec![0.0; st.level_group_counts[st.re_lvl_idx[ri]]])
        .collect();

    // Initialize theta_re & theta_r
    let n_re_params = theta_off;
    let n_r_params = res_n_params(&st.res_type);
    // Apply variance/residual initializers from `initial(...)`
    let mut theta_re = vec![0.0; n_re_params];
    for blk in &st.cov_blocks {
        let q = blk.re_names.len();
        let off = blk.theta_offset;
        let init_ls = (0.25 * y_var).max(1e-4).sqrt().ln();
        let lvl_tag = st.level_paths[blk.lvl_idx].join(">").to_ascii_lowercase();
        let lookup_re_ls = |rn: &str| -> Option<f64> {
            let rl = rn.to_ascii_lowercase();
            let vk1 = format!("var({rl}[{lvl_tag}])");
            let sk1 = format!("sd({rl}[{lvl_tag}])");
            if let Some(&v) = init_var_map.get(&vk1) {
                return Some(0.5 * v.max(1e-12).ln());
            }
            if let Some(&s) = init_var_map.get(&sk1) {
                return Some(s.max(1e-12).ln());
            }
            for (k, &val) in &init_var_map {
                if k == &format!("var({rl})") {
                    return Some(0.5 * val.max(1e-12).ln());
                }
                if k == &format!("sd({rl})") {
                    return Some(val.max(1e-12).ln());
                }
            }
            None
        };
        match &blk.cov_type {
            ReCovType::Identity => {
                theta_re[off] = blk
                    .re_names
                    .first()
                    .and_then(|rn| lookup_re_ls(rn))
                    .unwrap_or(init_ls);
            }
            ReCovType::Independent => {
                for j in 0..q {
                    theta_re[off + j] = lookup_re_ls(&blk.re_names[j]).unwrap_or(init_ls);
                }
            }
            ReCovType::Exchangeable => {
                theta_re[off] = blk
                    .re_names
                    .first()
                    .and_then(|rn| lookup_re_ls(rn))
                    .unwrap_or(init_ls);
                theta_re[off + 1] = 0.0;
            }
            ReCovType::Unstructured => {
                for j in 0..q {
                    theta_re[off + j] = lookup_re_ls(&blk.re_names[j]).unwrap_or(init_ls);
                }
            }
            _ => {}
        }
    }
    let mut theta_r = vec![0.0; n_r_params];
    theta_r[0] = init_var_map
        .get("lnsigma")
        .or_else(|| init_var_map.get("lnsig_e"))
        .copied()
        .or_else(|| init_var_map.get("sigma").or_else(|| init_var_map.get("sd(e)")).map(|v| v.max(1e-12).ln()))
        .or_else(|| init_var_map.get("sigma2").or_else(|| init_var_map.get("var(e)")).map(|v| 0.5 * v.max(1e-12).ln()))
        .unwrap_or_else(|| (0.5 * y_var).max(1e-6).sqrt().ln());
    if matches!(st.res_type, MenlResType::PowerYhat { .. }) {
        theta_r[1] = init_var_map.get("delta").copied().unwrap_or(0.0);
        if theta_r.len() >= 3 {
            theta_r[2] = init_var_map.get("const").copied().unwrap_or(-1.0);
        }
    } else if matches!(st.res_type, MenlResType::Ar1 { .. } | MenlResType::Ctar1 { .. } | MenlResType::Exchangeable { .. }) {
        if let Some(&rho) = init_var_map.get("rho") {
            let clamped = rho.clamp(-0.999, 0.999);
            if theta_r.len() >= 2 {
                theta_r[1] = clamped.atanh();
            }
        }
    }
    // Stata's `initial(..., fixed)` supplies FE starting values only; all parameters are still estimated.
    let _ = parsed.init_fixed;

    let get_g_blocks = |tr: &[f64]| -> Vec<Vec<Vec<f64>>> {
        st.cov_blocks
            .iter()
            .map(|blk| {
                unpack_re_cov(
                    &blk.cov_type,
                    blk.re_names.len(),
                    &tr[blk.theta_offset..blk.theta_offset + blk.n_params],
                )
            })
            .collect()
    };

    // Quick NLS warm-start on `u = 0` to avoid bad initial local regions
    let eval_sse = |bv: &[f64]| -> f64 {
        let mut s = 0.0;
        for ci in 0..n_cl {
            let yh = eval_cluster(&st, dataset, ci, bv, &u_all, None, None);
            for &(pos, _, y) in &obs_pos_by_cl[ci] {
                let d = y - yh[pos];
                if !d.is_finite() {
                    return f64::INFINITY;
                }
                s += d * d;
            }
        }
        s
    };

    // Simple damped Gauss-Newton warm-start (u = 0) with optional cosine frequency probe
    let run_gn_warmstart = |mut bv: Vec<f64>, max_iters: usize| -> (Vec<f64>, f64) {
        let mut sse = eval_sse(&bv);
        if !sse.is_finite() {
            return (bv, sse);
        }
        let mut lam = 1e-2;
        for _ in 0..max_iters {
            let mut jtj = vec![vec![0.0; p]; p];
            let mut jtr = vec![0.0; p];
            for ci in 0..n_cl {
                let obs_list = &obs_pos_by_cl[ci];
                if obs_list.is_empty() {
                    continue;
                }
                let y0 = eval_cluster(&st, dataset, ci, &bv, &u_all, None, None);
                let m = obs_list.len();
                let mut jac = vec![vec![0.0; p]; m];
                for k in 0..p {
                    let hk = 1e-5 * (1.0 + bv[k].abs());
                    let mut bp = bv.clone();
                    let mut bm = bv.clone();
                    bp[k] += hk;
                    bm[k] -= hk;
                    let yp = eval_cluster(&st, dataset, ci, &bp, &u_all, None, None);
                    let ym = eval_cluster(&st, dataset, ci, &bm, &u_all, None, None);
                    for (mi, &(pos, _, _)) in obs_list.iter().enumerate() {
                        let d = (yp[pos] - ym[pos]) / (2.0 * hk);
                        jac[mi][k] = if d.is_finite() { d } else { 0.0 };
                    }
                }
                for (mi, &(pos, _, y)) in obs_list.iter().enumerate() {
                    let r = y - y0[pos];
                    if !r.is_finite() {
                        continue;
                    }
                    for a in 0..p {
                        jtr[a] += jac[mi][a] * r;
                        for b in a..p {
                            let v = jac[mi][a] * jac[mi][b];
                            jtj[a][b] += v;
                            if a != b {
                                jtj[b][a] += v;
                            }
                        }
                    }
                }
            }
            let mut step = vec![0.0; p];
            let mut accepted = false;
            for _ in 0..10 {
                let mut h = jtj.clone();
                for a in 0..p {
                    h[a][a] += lam * h[a][a].max(1e-4);
                }
                if let Ok(s) = crate::regression::solve_linear_system(&h, &jtr) {
                    let step_ok = bv.iter().zip(s.iter()).all(|(a, d)| {
                        d.is_finite() && d.abs() <= 5.0 * (1.0 + a.abs())
                    });
                    if step_ok {
                        let cand: Vec<f64> = bv.iter().zip(s.iter()).map(|(a, b)| a + b).collect();
                        let nsse = eval_sse(&cand);
                        if nsse.is_finite() && nsse < sse {
                            let improved = (sse - nsse) / sse.max(1e-12);
                            bv = cand;
                            sse = nsse;
                            step = s;
                            lam = (lam * 0.3).max(1e-8);
                            accepted = true;
                            if improved < 1e-7 {
                                return (bv, sse);
                            }
                            break;
                        }
                    }
                }
                lam *= 5.0;
            }
            if !accepted || step.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-6 {
                break;
            }
        }
        (bv, sse)
    };

    if rhs_low.contains("cos(") {
        if let Some(freq_idx) = (0..p).find(|&j| {
            (st.param_eqs[j] == "phi3" && st.param_names[j] == "_cons")
                || (st.param_eqs[j] == "/" && st.param_names[j] == "phi3")
        }) {
            let lin_idx: Vec<usize> = (0..p).filter(|&j| j != freq_idx).collect();
            let q_lin = lin_idx.len();
            let mut best_b = beta.clone();
            let mut best_sse = f64::INFINITY;
            for &f0 in &[0.4_f64, 1.5, 3.0, 6.2] {
                let mut seed = vec![0.0; p];
                seed[freq_idx] = f0;
                // Exact 1-step linear OLS for all parameters except `phi3` so every frequency
                // seed starts at the optimal `(phi1, phi2)` for that frequency.
                if q_lin > 0 {
                    let mut xtx = vec![vec![0.0; q_lin]; q_lin];
                    let mut xty = vec![0.0; q_lin];
                    for ci in 0..n_cl {
                        let obs_list = &obs_pos_by_cl[ci];
                        if obs_list.is_empty() {
                            continue;
                        }
                        let y0 = eval_cluster(&st, dataset, ci, &seed, &u_all, None, None);
                        let m = obs_list.len();
                        let mut jac = vec![vec![0.0; q_lin]; m];
                        for (lj, &k) in lin_idx.iter().enumerate() {
                            let mut bp = seed.clone();
                            bp[k] = 1.0;
                            let yp = eval_cluster(&st, dataset, ci, &bp, &u_all, None, None);
                            for (mi, &(pos, _, _)) in obs_list.iter().enumerate() {
                                let d = yp[pos] - y0[pos];
                                jac[mi][lj] = if d.is_finite() { d } else { 0.0 };
                            }
                        }
                        for (mi, &(pos, _, y)) in obs_list.iter().enumerate() {
                            let r = y - y0[pos];
                            if !r.is_finite() {
                                continue;
                            }
                            for a in 0..q_lin {
                                xty[a] += jac[mi][a] * r;
                                for b in a..q_lin {
                                    let v = jac[mi][a] * jac[mi][b];
                                    xtx[a][b] += v;
                                    if a != b {
                                        xtx[b][a] += v;
                                    }
                                }
                            }
                        }
                    }
                    if let Ok(lin_b) = crate::regression::solve_linear_system(&xtx, &xty) {
                        for (lj, &k) in lin_idx.iter().enumerate() {
                            if lin_b[lj].is_finite() {
                                seed[k] = lin_b[lj];
                            }
                        }
                    }
                }
                let (cb, cs) = run_gn_warmstart(seed, 25);
                if cs.is_finite() && cs < best_sse {
                    best_sse = cs;
                    best_b = cb;
                }
            }
            beta = best_b;
        } else {
            let (cb, _) = run_gn_warmstart(beta, 15);
            beta = cb;
        }
    } else {
        let (cb, _) = run_gn_warmstart(beta, 15);
        beta = cb;
    }

    // Outer Lindstrom–Bates alternating PNLS/LME loop
    let max_lb = parsed.iterate.unwrap_or(60).max(1);
    let mut last_ll = f64::NEG_INFINITY;
    let mut iters_done = 0usize;
    let mut x_tilde: Vec<Vec<Vec<f64>>> = vec![Vec::new(); n_cl];
    let mut z_tilde: Vec<Vec<Vec<f64>>> = vec![Vec::new(); n_cl];
    let mut w_vecs: Vec<Vec<f64>> = vec![Vec::new(); n_cl];
    let mut yhat_obs_by_cl: Vec<Vec<f64>> = vec![Vec::new(); n_cl];

    for lb in 0..max_lb {
        iters_done = lb + 1;
        let g_blocks = get_g_blocks(&theta_re);

        // Precompute `R_i^{-1}` and `G_c^{-1}` per cluster
        let mut r_inv_cl: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_cl);
        let mut g_inv_cl: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_cl);
        for ci in 0..n_cl {
            let obs_rows: Vec<usize> = obs_pos_by_cl[ci].iter().map(|&(_, r, _)| r).collect();
            let yh_full = eval_cluster(&st, dataset, ci, &beta, &u_all, None, None);
            let yh_obs: Vec<f64> = obs_pos_by_cl[ci].iter().map(|&(pos, _, _)| yh_full[pos]).collect();
            let rm = build_r_corr_or_var(&st, dataset, &obs_rows, &yh_obs, &theta_r);
            let ri = match chol_logdet(&rm) {
                Some((l, _)) => invert_chol(&l),
                None => {
                    let mut id = vec![vec![0.0; obs_rows.len()]; obs_rows.len()];
                    for i in 0..obs_rows.len() {
                        id[i][i] = 1.0 / (theta_r[0] * 2.0).exp().max(1e-8);
                    }
                    id
                }
            };
            r_inv_cl.push(ri);
            let qc = active_by_cl[ci].len();
            if qc > 0 {
                let gm = cluster_g_mat(&st, &active_by_cl[ci], &g_blocks);
                let gi = match chol_logdet(&gm) {
                    Some((l, _)) => invert_chol(&l),
                    None => pinv_symmetric(&gm, 1e-10),
                };
                g_inv_cl.push(gi);
            } else {
                g_inv_cl.push(Vec::new());
            }
        }

        // PNLS step (Schur-complement damped Gauss-Newton over `(beta, u)`)
        let eval_pnls = |bv: &[f64], uv: &[Vec<f64>]| -> f64 {
            let mut obj = 0.0;
            for ci in 0..n_cl {
                let obs_list = &obs_pos_by_cl[ci];
                if !obs_list.is_empty() {
                    let yh = eval_cluster(&st, dataset, ci, bv, uv, None, None);
                    let res: Vec<f64> = obs_list.iter().map(|&(pos, _, y)| y - yh[pos]).collect();
                    if res.iter().any(|v| !v.is_finite()) {
                        return f64::INFINITY;
                    }
                    let ri = &r_inv_cl[ci];
                    for a in 0..res.len() {
                        for b in 0..res.len() {
                            obj += res[a] * ri[a][b] * res[b];
                        }
                    }
                }
                let act = &active_by_cl[ci];
                if !act.is_empty() {
                    let gi = &g_inv_cl[ci];
                    let uc: Vec<f64> = act.iter().map(|&(ri, sg)| uv[ri][sg]).collect();
                    for a in 0..uc.len() {
                        for b in 0..uc.len() {
                            obj += uc[a] * gi[a][b] * uc[b];
                        }
                    }
                }
            }
            obj
        };

        let mut pnls_val = eval_pnls(&beta, &u_all);
        let mut lam = 1e-3;
        for _ in 0..15 {
            let mut h_bb = vec![vec![0.0; p]; p];
            let mut g_b = vec![0.0; p];
            let mut h_uu_inv_list = Vec::with_capacity(n_cl);
            let mut h_bu_list = Vec::with_capacity(n_cl);
            let mut g_u_list = Vec::with_capacity(n_cl);

            for ci in 0..n_cl {
                let obs_list = &obs_pos_by_cl[ci];
                let m = obs_list.len();
                let act = &active_by_cl[ci];
                let q = act.len();
                if m == 0 {
                    h_uu_inv_list.push(vec![vec![0.0; q]; q]);
                    h_bu_list.push(vec![vec![0.0; q]; p]);
                    g_u_list.push(vec![0.0; q]);
                    continue;
                }
                let y0 = eval_cluster(&st, dataset, ci, &beta, &u_all, None, None);
                let res: Vec<f64> = obs_list.iter().map(|&(pos, _, y)| y - y0[pos]).collect();
                let mut xt = vec![vec![0.0; p]; m];
                for k in 0..p {
                    let hk = 1e-5 * (1.0 + beta[k].abs());
                    let mut bp = beta.clone();
                    let mut bm = beta.clone();
                    bp[k] += hk;
                    bm[k] -= hk;
                    let yp = eval_cluster(&st, dataset, ci, &bp, &u_all, None, None);
                    let ym = eval_cluster(&st, dataset, ci, &bm, &u_all, None, None);
                    for (mi, &(pos, _, _)) in obs_list.iter().enumerate() {
                        let d = (yp[pos] - ym[pos]) / (2.0 * hk);
                        xt[mi][k] = if d.is_finite() { d } else { 0.0 };
                    }
                }
                let mut zt = vec![vec![0.0; q]; m];
                if q > 0 {
                    let mut u_tmp = u_all.clone();
                    for (qi, &(ri, sg)) in act.iter().enumerate() {
                        let orig = u_all[ri][sg];
                        let hq = 1e-5 * (1.0 + orig.abs());
                        u_tmp[ri][sg] = orig + hq;
                        let yp = eval_cluster(&st, dataset, ci, &beta, &u_tmp, None, None);
                        u_tmp[ri][sg] = orig - hq;
                        let ym = eval_cluster(&st, dataset, ci, &beta, &u_tmp, None, None);
                        u_tmp[ri][sg] = orig;
                        for (mi, &(pos, _, _)) in obs_list.iter().enumerate() {
                            let d = (yp[pos] - ym[pos]) / (2.0 * hq);
                            zt[mi][qi] = if d.is_finite() { d } else { 0.0 };
                        }
                    }
                }
                let r_inv = &r_inv_cl[ci];
                // `r_inv * res`, `r_inv * xt`, `r_inv * zt`
                let r_res = mat_vec(r_inv, &res);
                for a in 0..p {
                    let mut gb_a = 0.0;
                    for mi in 0..m {
                        gb_a += xt[mi][a] * r_res[mi];
                    }
                    g_b[a] += gb_a;
                }
                let mut r_xt = vec![vec![0.0; p]; m];
                for mi in 0..m {
                    for k in 0..p {
                        let mut s = 0.0;
                        for mj in 0..m {
                            s += r_inv[mi][mj] * xt[mj][k];
                        }
                        r_xt[mi][k] = s;
                    }
                }
                for a in 0..p {
                    for b in a..p {
                        let mut s = 0.0;
                        for mi in 0..m {
                            s += xt[mi][a] * r_xt[mi][b];
                        }
                        h_bb[a][b] += s;
                        if a != b {
                            h_bb[b][a] += s;
                        }
                    }
                }
                let mut h_bu = vec![vec![0.0; q]; p];
                let mut h_uu = vec![vec![0.0; q]; q];
                let mut g_u = vec![0.0; q];
                if q > 0 {
                    let gi = &g_inv_cl[ci];
                    let uc: Vec<f64> = act.iter().map(|&(ri, sg)| u_all[ri][sg]).collect();
                    let g_uc = mat_vec(gi, &uc);
                    for a in 0..q {
                        let mut s = -g_uc[a];
                        for mi in 0..m {
                            s += zt[mi][a] * r_res[mi];
                        }
                        g_u[a] = s;
                    }
                    for a in 0..p {
                        for b in 0..q {
                            let mut s = 0.0;
                            for mi in 0..m {
                                s += r_xt[mi][a] * zt[mi][b];
                            }
                            h_bu[a][b] = s;
                        }
                    }
                    for a in 0..q {
                        for b in a..q {
                            let mut s = gi[a][b];
                            for mi in 0..m {
                                for mj in 0..m {
                                    s += zt[mi][a] * r_inv[mi][mj] * zt[mj][b];
                                }
                            }
                            h_uu[a][b] = s;
                            if a != b {
                                h_uu[b][a] = s;
                            }
                        }
                    }
                    for a in 0..q {
                        h_uu[a][a] += lam * h_uu[a][a].max(1e-4);
                    }
                }
                let h_uu_inv = if q > 0 {
                    match chol_logdet(&h_uu) {
                        Some((l, _)) => invert_chol(&l),
                        None => pinv_symmetric(&h_uu, 1e-10),
                    }
                } else {
                    Vec::new()
                };
                // Schur complement contribution to `h_bb` and `g_b`
                if q > 0 {
                    let inv_gu = mat_vec(&h_uu_inv, &g_u);
                    for a in 0..p {
                        g_b[a] -= dot(&h_bu[a], &inv_gu);
                        for b in a..p {
                            let mut s = 0.0;
                            for c1 in 0..q {
                                let mut row_s = 0.0;
                                for c2 in 0..q {
                                    row_s += h_uu_inv[c1][c2] * h_bu[b][c2];
                                }
                                s += h_bu[a][c1] * row_s;
                            }
                            h_bb[a][b] -= s;
                            if a != b {
                                h_bb[b][a] -= s;
                            }
                        }
                    }
                }
                h_uu_inv_list.push(h_uu_inv);
                h_bu_list.push(h_bu);
                g_u_list.push(g_u);
            }
            for a in 0..p {
                h_bb[a][a] += lam * h_bb[a][a].max(1e-4);
            }
            let Ok(db) = crate::regression::solve_linear_system(&h_bb, &g_b) else {
                lam *= 10.0;
                continue;
            };
            if !beta.iter().zip(db.iter()).all(|(a, d)| {
                d.is_finite() && d.abs() <= 5.0 * (1.0 + a.abs())
            }) {
                lam *= 5.0;
                if lam > 1e6 {
                    break;
                }
                continue;
            }
            let cand_b: Vec<f64> = beta.iter().zip(db.iter()).map(|(a, b)| a + b).collect();
            let mut cand_u = u_all.clone();
            for ci in 0..n_cl {
                let act = &active_by_cl[ci];
                let q = act.len();
                if q == 0 {
                    continue;
                }
                let mut rhs = g_u_list[ci].clone();
                for c1 in 0..q {
                    for a in 0..p {
                        rhs[c1] -= h_bu_list[ci][a][c1] * db[a];
                    }
                }
                let du = mat_vec(&h_uu_inv_list[ci], &rhs);
                for (qi, &(ri, sg)) in act.iter().enumerate() {
                    cand_u[ri][sg] += du[qi];
                }
            }
            let nv = eval_pnls(&cand_b, &cand_u);
            if nv.is_finite() && nv < pnls_val {
                let rel = (pnls_val - nv) / pnls_val.max(1e-12);
                beta = cand_b;
                u_all = cand_u;
                pnls_val = nv;
                lam = (lam * 0.3).max(1e-8);
                if rel < 1e-7 {
                    break;
                }
            } else {
                lam *= 5.0;
                if lam > 1e6 {
                    break;
                }
            }
        }

        // Compute linearization `(X_tilde, Z_tilde, w)` at current `(beta, u)`
        for ci in 0..n_cl {
            let obs_list = &obs_pos_by_cl[ci];
            let m = obs_list.len();
            let act = &active_by_cl[ci];
            let q = act.len();
            let y0 = eval_cluster(&st, dataset, ci, &beta, &u_all, None, None);
            let mut xt = vec![vec![0.0; p]; m];
            for k in 0..p {
                let hk = 1e-5 * (1.0 + beta[k].abs());
                let mut bp = beta.clone();
                let mut bm = beta.clone();
                bp[k] += hk;
                bm[k] -= hk;
                let yp = eval_cluster(&st, dataset, ci, &bp, &u_all, None, None);
                let ym = eval_cluster(&st, dataset, ci, &bm, &u_all, None, None);
                for (mi, &(pos, _, _)) in obs_list.iter().enumerate() {
                    let d = (yp[pos] - ym[pos]) / (2.0 * hk);
                    xt[mi][k] = if d.is_finite() { d } else { 0.0 };
                }
            }
            let mut zt = vec![vec![0.0; q]; m];
            if q > 0 {
                let mut u_tmp = u_all.clone();
                for (qi, &(ri, sg)) in act.iter().enumerate() {
                    let orig = u_all[ri][sg];
                    let hq = 1e-5 * (1.0 + orig.abs());
                    u_tmp[ri][sg] = orig + hq;
                    let yp = eval_cluster(&st, dataset, ci, &beta, &u_tmp, None, None);
                    u_tmp[ri][sg] = orig - hq;
                    let ym = eval_cluster(&st, dataset, ci, &beta, &u_tmp, None, None);
                    u_tmp[ri][sg] = orig;
                    for (mi, &(pos, _, _)) in obs_list.iter().enumerate() {
                        let d = (yp[pos] - ym[pos]) / (2.0 * hq);
                        zt[mi][qi] = if d.is_finite() { d } else { 0.0 };
                    }
                }
            }
            let mut w = vec![0.0; m];
            let mut yh_obs = vec![0.0; m];
            let uc: Vec<f64> = act.iter().map(|&(ri, sg)| u_all[ri][sg]).collect();
            for (mi, &(pos, _, y)) in obs_list.iter().enumerate() {
                yh_obs[mi] = y0[pos];
                w[mi] = (y - y0[pos]) + dot(&xt[mi], &beta) + dot(&zt[mi], &uc);
            }
            x_tilde[ci] = xt;
            z_tilde[ci] = zt;
            w_vecs[ci] = w;
            yhat_obs_by_cl[ci] = yh_obs;
        }

        // LME step: maximize ML/REML log-likelihood over `(theta_re, theta_r)` (profiling `beta` by GLS)
        let lme_eval = |th: &[f64]| -> Option<(f64, Vec<f64>, Vec<Vec<Vec<f64>>>)> {
            let tr_re = &th[..n_re_params];
            let tr_r = &th[n_re_params..];
            let g_b = get_g_blocks(tr_re);

            let mut xtvix = vec![vec![0.0; p]; p];
            let mut xtviw = vec![0.0; p];
            let mut sum_ld_v = 0.0;
            let mut v_inv_list = Vec::with_capacity(n_cl);

            for ci in 0..n_cl {
                let m = obs_pos_by_cl[ci].len();
                if m == 0 {
                    v_inv_list.push(Vec::new());
                    continue;
                }
                let obs_rows: Vec<usize> = obs_pos_by_cl[ci].iter().map(|&(_, r, _)| r).collect();
                let mut v_mat = build_r_corr_or_var(&st, dataset, &obs_rows, &yhat_obs_by_cl[ci], tr_r);
                let act = &active_by_cl[ci];
                let q = act.len();
                if q > 0 {
                    let gm = cluster_g_mat(&st, act, &g_b);
                    let zt = &z_tilde[ci];
                    // `v_mat += zt * gm * zt^T`
                    let mut z_g = vec![vec![0.0; q]; m];
                    for mi in 0..m {
                        for c1 in 0..q {
                            let mut s = 0.0;
                            for c2 in 0..q {
                                s += zt[mi][c2] * gm[c2][c1];
                            }
                            z_g[mi][c1] = s;
                        }
                    }
                    for mi in 0..m {
                        for mj in mi..m {
                            let s = dot(&z_g[mi], &zt[mj]);
                            v_mat[mi][mj] += s;
                            if mi != mj {
                                v_mat[mj][mi] += s;
                            }
                        }
                    }
                }
                let (lv, ldv) = chol_logdet(&v_mat)?;
                sum_ld_v += ldv;
                let vi = invert_chol(&lv);
                let xt = &x_tilde[ci];
                let w = &w_vecs[ci];
                let vi_w = mat_vec(&vi, w);
                for a in 0..p {
                    let mut s = 0.0;
                    for mi in 0..m {
                        s += xt[mi][a] * vi_w[mi];
                    }
                    xtviw[a] += s;
                }
                for mi in 0..m {
                    for a in 0..p {
                        let mut vi_xa = 0.0;
                        for mj in 0..m {
                            vi_xa += vi[mi][mj] * xt[mj][a];
                        }
                        for b in a..p {
                            let inc = xt[mi][b] * vi_xa;
                            xtvix[b][a] += inc;
                            if a != b {
                                xtvix[a][b] += inc;
                            }
                        }
                    }
                }
                v_inv_list.push(vi);
            }
            symmetrize(&mut xtvix);
            let beta_gls = crate::regression::solve_linear_system(&xtvix, &xtviw).ok()?;
            let mut sum_rss = 0.0;
            for ci in 0..n_cl {
                let m = obs_pos_by_cl[ci].len();
                if m == 0 {
                    continue;
                }
                let xt = &x_tilde[ci];
                let w = &w_vecs[ci];
                let r: Vec<f64> = (0..m).map(|mi| w[mi] - dot(&xt[mi], &beta_gls)).collect();
                let vir = mat_vec(&v_inv_list[ci], &r);
                sum_rss += dot(&r, &vir);
            }
            let two_pi = std::f64::consts::TAU;
            let ll = if parsed.reml {
                let (_, ld_xvx) = chol_logdet(&xtvix)?;
                -0.5 * ((n_obs as f64 - p as f64) * two_pi.ln() + sum_ld_v + ld_xvx + sum_rss)
            } else {
                -0.5 * (n_obs as f64 * two_pi.ln() + sum_ld_v + sum_rss)
            };
            ll.is_finite().then_some((ll, beta_gls, v_inv_list))
        };

        let mut th0 = Vec::with_capacity(n_re_params + n_r_params);
        th0.extend_from_slice(&theta_re);
        th0.extend_from_slice(&theta_r);
        let (th_new, ll_new) = bfgs_max(&th0, 80, 1e-6, &|th| lme_eval(th).map(|(l, _, _)| l));
        theta_re = th_new[..n_re_params].to_vec();
        // Prevent premature variance-component collapse before PNLS updates random effects
        if lb < 2 {
            for blk in &st.cov_blocks {
                let off = blk.theta_offset;
                let nd = match &blk.cov_type {
                    ReCovType::Identity | ReCovType::Exchangeable => 1,
                    ReCovType::Independent | ReCovType::Unstructured => blk.re_names.len(),
                    _ => 0,
                };
                for j in 0..nd {
                    if theta_re[off + j] < -4.0 {
                        theta_re[off + j] = -4.0;
                    }
                }
            }
        }
        theta_r = th_new[n_re_params..].to_vec();

        if let Some((_, beta_gls, v_inv_list)) = lme_eval(&th_new) {
            let b_diff = beta
                .iter()
                .zip(beta_gls.iter())
                .map(|(a, b)| (a - b).abs() / (1.0 + a.abs()))
                .fold(0.0_f64, f64::max);
            // Recompute BLUPs `u_i = G_c Z_i^T V_i^{-1} (w_i - X_i beta)`
            let g_b = get_g_blocks(&theta_re);
            let mut u_new: Vec<Vec<f64>> = (0..n_re)
                .map(|ri| vec![0.0; st.level_group_counts[st.re_lvl_idx[ri]]])
                .collect();
            for ci in 0..n_cl {
                let act = &active_by_cl[ci];
                let m = obs_pos_by_cl[ci].len();
                if act.is_empty() || m == 0 {
                    continue;
                }
                let gm = cluster_g_mat(&st, act, &g_b);
                let xt = &x_tilde[ci];
                let zt = &z_tilde[ci];
                let w = &w_vecs[ci];
                let r: Vec<f64> = (0..m).map(|mi| w[mi] - dot(&xt[mi], &beta_gls)).collect();
                let vir = mat_vec(&v_inv_list[ci], &r);
                let mut zt_vir = vec![0.0; act.len()];
                for qi in 0..act.len() {
                    let mut s = 0.0;
                    for mi in 0..m {
                        s += zt[mi][qi] * vir[mi];
                    }
                    zt_vir[qi] = s;
                }
                let uc = mat_vec(&gm, &zt_vir);
                for (qi, &(ri, sg)) in act.iter().enumerate() {
                    u_new[ri][sg] = uc[qi];
                }
            }
            // Guard against wild linearized GLS jumps (e.g. `/lka -> 3377` on `quinidine` or wrong cosine period on `wafer`).
            let mut accepted = false;
            for &alpha in &[1.0_f64, 0.5, 0.25, 0.125] {
                let cand_b: Vec<f64> = beta
                    .iter()
                    .zip(beta_gls.iter())
                    .map(|(a, b)| a + alpha * (b - a))
                    .collect();
                let jump_ok = beta.iter().zip(cand_b.iter()).all(|(a, c)| {
                    c.is_finite() && (c - a).abs() <= 5.0 * (1.0 + a.abs())
                });
                if !jump_ok {
                    continue;
                }
                let cand_u: Vec<Vec<f64>> = u_all
                    .iter()
                    .zip(u_new.iter())
                    .map(|(ua, un)| {
                        ua.iter()
                            .zip(un.iter())
                            .map(|(a, b)| a + alpha * (b - a))
                            .collect()
                    })
                    .collect();
                let nv = eval_pnls(&cand_b, &cand_u);
                if nv.is_finite() && nv <= 2.0 * pnls_val.max(1e-6) + 1e-3 {
                    beta = cand_b;
                    u_all = cand_u;
                    accepted = true;
                    break;
                }
            }
            if !accepted {
                // Keep `beta` and `u_all` from PNLS; still retain updated `(theta_re, theta_r)`.
                let _ = &beta;
            }
            let l_diff = (ll_new - last_ll).abs();
            last_ll = ll_new;
            if lb >= 2 && b_diff < 1e-6 && l_diff < 1e-6 {
                break;
            }
        }
    }

    // Store fitted state values
    let final_g_blocks = get_g_blocks(&theta_re);
    let sigma2 = (2.0 * theta_r[0]).exp();
    let (res_delta, res_const, res_rho) = match &st.res_type {
        MenlResType::PowerYhat { noconstant } => (
            theta_r[1],
            if *noconstant { 0.0 } else { theta_r[2].exp() },
            0.0,
        ),
        MenlResType::Ar1 { .. } | MenlResType::Exchangeable { .. } => {
            (0.0, 0.0, theta_r[1].tanh())
        }
        MenlResType::Ctar1 { .. } => (0.0, 0.0, sigmoid(theta_r[1])),
        MenlResType::Identity => (0.0, 0.0, 0.0),
    };
    st.beta_hat = beta.clone();
    st.g_blocks = final_g_blocks.clone();
    st.sigma2 = sigma2;
    st.res_delta = res_delta;
    st.res_const = res_const;
    st.res_rho = res_rho;
    st.u_hat = u_all.clone();
    for ci in 0..n_cl {
        let yh = eval_cluster(&st, dataset, ci, &beta, &u_all, None, None);
        for (pos, &r) in st.cluster_rows[ci].iter().enumerate() {
            st.last_yhat_by_row.insert(r, yh[pos]);
        }
    }

    // Build Stata estimation-metric vector `[beta, re_est, res_est]` & full linearized LME Hessian VCE
    let mut b_est = beta.clone();
    let mut b_eqs = st.param_eqs.clone();
    let mut b_names = st.param_names.clone();

    let mut re_b_idxs = Vec::new();
    for (bi, blk) in st.cov_blocks.iter().enumerate() {
        let g = &final_g_blocks[bi];
        let q = blk.re_names.len();
        let mut idxs = Vec::new();
        match &blk.cov_type {
            ReCovType::Identity | ReCovType::Independent => {
                let count = if matches!(blk.cov_type, ReCovType::Identity) { 1 } else { q };
                for j in 0..count {
                    idxs.push(b_est.len());
                    b_est.push(g[j][j].max(1e-16).sqrt().ln());
                    b_eqs.push(format!("/{}", blk.path_label));
                    b_names.push(format!("lnsd({})", blk.re_names[j]));
                }
            }
            ReCovType::Exchangeable => {
                idxs.push(b_est.len());
                b_est.push(g[0][0].max(1e-16).sqrt().ln());
                b_eqs.push(format!("/{}", blk.path_label));
                b_names.push(format!("lnsd({})", blk.re_names[0]));
                if q > 1 {
                    let rho = if g[0][0] > 1e-16 { (g[0][1] / g[0][0]).clamp(-0.9999, 0.9999) } else { 0.0 };
                    idxs.push(b_est.len());
                    b_est.push(rho.atanh());
                    b_eqs.push(format!("/{}", blk.path_label));
                    b_names.push(format!("athcorr({},{})", blk.re_names[0], blk.re_names[1]));
                }
            }
            ReCovType::Unstructured => {
                for j in 0..q {
                    idxs.push(b_est.len());
                    b_est.push(g[j][j].max(1e-16).sqrt().ln());
                    b_eqs.push(format!("/{}", blk.path_label));
                    b_names.push(format!("lnsd({})", blk.re_names[j]));
                }
                for i in 0..q {
                    for j in (i + 1)..q {
                        let d = (g[i][i] * g[j][j]).max(1e-24).sqrt();
                        let rho = (g[i][j] / d).clamp(-0.9999, 0.9999);
                        idxs.push(b_est.len());
                        b_est.push(rho.atanh());
                        b_eqs.push(format!("/{}", blk.path_label));
                        b_names.push(format!("athcorr({},{})", blk.re_names[i], blk.re_names[j]));
                    }
                }
            }
            _ => {}
        }
        re_b_idxs.push(idxs);
    }

    let mut res_b_idxs = Vec::new();
    match &st.res_type {
        MenlResType::Identity => {
            res_b_idxs.push(b_est.len());
            b_est.push(sigma2.max(1e-16).sqrt().ln());
            b_eqs.push("/Residual".to_string());
            b_names.push("lnsd(e)".to_string());
        }
        MenlResType::PowerYhat { noconstant } => {
            res_b_idxs.push(b_est.len());
            b_est.push(sigma2.max(1e-16).sqrt().ln());
            b_eqs.push("/Residual".to_string());
            b_names.push("lnsd(e)".to_string());
            res_b_idxs.push(b_est.len());
            b_est.push(res_delta);
            b_eqs.push("/Residual".to_string());
            b_names.push("delta".to_string());
            if !noconstant {
                res_b_idxs.push(b_est.len());
                b_est.push(res_const.max(1e-16).ln());
                b_eqs.push("/Residual".to_string());
                b_names.push("lnconst".to_string());
            }
        }
        MenlResType::Ar1 { .. } | MenlResType::Exchangeable { .. } => {
            res_b_idxs.push(b_est.len());
            b_est.push(sigma2.max(1e-16).sqrt().ln());
            b_eqs.push("/Residual".to_string());
            b_names.push("lnsd(e)".to_string());
            res_b_idxs.push(b_est.len());
            b_est.push(res_rho.clamp(-0.9999, 0.9999).atanh());
            b_eqs.push("/Residual".to_string());
            b_names.push("athrho".to_string());
        }
        MenlResType::Ctar1 { .. } => {
            res_b_idxs.push(b_est.len());
            b_est.push(sigma2.max(1e-16).sqrt().ln());
            b_eqs.push("/Residual".to_string());
            b_names.push("lnsd(e)".to_string());
            let r_cl = res_rho.clamp(1e-6, 1.0 - 1e-6);
            res_b_idxs.push(b_est.len());
            b_est.push((r_cl / (1.0 - r_cl)).ln());
            b_eqs.push("/Residual".to_string());
            b_names.push("logitrho".to_string());
        }
    }

    // Evaluate linearized LME log-likelihood in Stata estimation metric for OIM Hessian
    let eval_full_est = |ep: &[f64]| -> Option<f64> {
        let bv = &ep[..p];
        let mut g_b = Vec::with_capacity(st.cov_blocks.len());
        for (bi, blk) in st.cov_blocks.iter().enumerate() {
            let idxs = &re_b_idxs[bi];
            let q = blk.re_names.len();
            let mut g = vec![vec![0.0; q]; q];
            match &blk.cov_type {
                ReCovType::Identity => {
                    let v = (2.0 * ep[idxs[0]].clamp(-16.0, 16.0)).exp();
                    for i in 0..q { g[i][i] = v; }
                }
                ReCovType::Independent => {
                    for i in 0..q { g[i][i] = (2.0 * ep[idxs[i]].clamp(-16.0, 16.0)).exp(); }
                }
                ReCovType::Exchangeable => {
                    let v = (2.0 * ep[idxs[0]].clamp(-16.0, 16.0)).exp();
                    let rho = ep[idxs[1]].tanh();
                    let c = v * rho;
                    for i in 0..q { for j in 0..q { g[i][j] = if i == j { v } else { c }; } }
                }
                ReCovType::Unstructured => {
                    let sds: Vec<f64> = (0..q).map(|i| ep[idxs[i]].clamp(-14.0, 14.0).exp()).collect();
                    for i in 0..q { g[i][i] = sds[i] * sds[i]; }
                    let mut k = q;
                    for i in 0..q {
                        for j in (i + 1)..q {
                            let c = ep[idxs[k]].tanh() * sds[i] * sds[j];
                            g[i][j] = c;
                            g[j][i] = c;
                            k += 1;
                        }
                    }
                    cholesky_lower_mat(&g)?;
                }
                _ => {}
            }
            g_b.push(g);
        }
        let mut tr_r = vec![0.0; n_r_params];
        tr_r[0] = ep[res_b_idxs[0]];
        match &st.res_type {
            MenlResType::PowerYhat { noconstant } => {
                tr_r[1] = ep[res_b_idxs[1]];
                if !noconstant {
                    tr_r[2] = ep[res_b_idxs[2]];
                }
            }
            MenlResType::Ctar1 { .. } | MenlResType::Ar1 { .. } | MenlResType::Exchangeable { .. } => {
                tr_r[1] = ep[res_b_idxs[1]];
            }
            MenlResType::Identity => {}
        }

        let mut xtvix = vec![vec![0.0; p]; p];
        let mut sum_ld_v = 0.0;
        let mut sum_rss = 0.0;
        for ci in 0..n_cl {
            let m = obs_pos_by_cl[ci].len();
            if m == 0 {
                continue;
            }
            let obs_rows: Vec<usize> = obs_pos_by_cl[ci].iter().map(|&(_, r, _)| r).collect();
            let mut v_mat = build_r_corr_or_var(&st, dataset, &obs_rows, &yhat_obs_by_cl[ci], &tr_r);
            let act = &active_by_cl[ci];
            let q = act.len();
            if q > 0 {
                let gm = cluster_g_mat(&st, act, &g_b);
                let zt = &z_tilde[ci];
                let mut z_g = vec![vec![0.0; q]; m];
                for mi in 0..m {
                    for c1 in 0..q {
                        let mut s = 0.0;
                        for c2 in 0..q { s += zt[mi][c2] * gm[c2][c1]; }
                        z_g[mi][c1] = s;
                    }
                }
                for mi in 0..m {
                    for mj in mi..m {
                        let s = dot(&z_g[mi], &zt[mj]);
                        v_mat[mi][mj] += s;
                        if mi != mj { v_mat[mj][mi] += s; }
                    }
                }
            }
            let (lv, ldv) = chol_logdet(&v_mat)?;
            sum_ld_v += ldv;
            let vi = invert_chol(&lv);
            let xt = &x_tilde[ci];
            let w = &w_vecs[ci];
            let r: Vec<f64> = (0..m).map(|mi| w[mi] - dot(&xt[mi], bv)).collect();
            let vir = mat_vec(&vi, &r);
            sum_rss += dot(&r, &vir);
            if parsed.reml {
                for mi in 0..m {
                    for a in 0..p {
                        let mut vi_xa = 0.0;
                        for mj in 0..m { vi_xa += vi[mi][mj] * xt[mj][a]; }
                        for b in a..p {
                            let inc = xt[mi][b] * vi_xa;
                            xtvix[b][a] += inc;
                            if a != b {
                                xtvix[a][b] += inc;
                            }
                        }
                    }
                }
            }
        }
        let two_pi = std::f64::consts::TAU;
        let ll = if parsed.reml {
            symmetrize(&mut xtvix);
            let (_, ld_xvx) = chol_logdet(&xtvix)?;
            -0.5 * ((n_obs as f64 - p as f64) * two_pi.ln() + sum_ld_v + ld_xvx + sum_rss)
        } else {
            -0.5 * (n_obs as f64 * two_pi.ln() + sum_ld_v + sum_rss)
        };
        ll.is_finite().then_some(ll)
    };

    let k_tot = b_est.len();
    let f0 = eval_full_est(&b_est).unwrap_or(last_ll);
    let mut vcov = vec![vec![0.0; k_tot]; k_tot];

    // Helper: build marginal cluster covariance `V_i(ep)` and `G` blocks from `ep`
    let build_v_for_cluster = |ep: &[f64], ci: usize| -> Option<Vec<Vec<f64>>> {
        let m = obs_pos_by_cl[ci].len();
        if m == 0 {
            return Some(Vec::new());
        }
        let mut g_b = Vec::with_capacity(st.cov_blocks.len());
        for (bi, blk) in st.cov_blocks.iter().enumerate() {
            let idxs = &re_b_idxs[bi];
            let q = blk.re_names.len();
            let mut g = vec![vec![0.0; q]; q];
            match &blk.cov_type {
                ReCovType::Identity => {
                    let v = (2.0 * ep[idxs[0]].clamp(-16.0, 16.0)).exp();
                    for i in 0..q { g[i][i] = v; }
                }
                ReCovType::Independent => {
                    for i in 0..q { g[i][i] = (2.0 * ep[idxs[i]].clamp(-16.0, 16.0)).exp(); }
                }
                ReCovType::Exchangeable => {
                    let v = (2.0 * ep[idxs[0]].clamp(-16.0, 16.0)).exp();
                    let rho = ep[idxs[1]].tanh();
                    let c = v * rho;
                    for i in 0..q { for j in 0..q { g[i][j] = if i == j { v } else { c }; } }
                }
                ReCovType::Unstructured => {
                    let sds: Vec<f64> = (0..q).map(|i| ep[idxs[i]].clamp(-14.0, 14.0).exp()).collect();
                    for i in 0..q { g[i][i] = sds[i] * sds[i]; }
                    let mut k = q;
                    for i in 0..q {
                        for j in (i + 1)..q {
                            let c = ep[idxs[k]].tanh() * sds[i] * sds[j];
                            g[i][j] = c;
                            g[j][i] = c;
                            k += 1;
                        }
                    }
                }
                _ => {}
            }
            g_b.push(g);
        }
        let mut tr_r = vec![0.0; n_r_params];
        tr_r[0] = ep[res_b_idxs[0]];
        match &st.res_type {
            MenlResType::PowerYhat { noconstant } => {
                tr_r[1] = ep[res_b_idxs[1]];
                if !noconstant { tr_r[2] = ep[res_b_idxs[2]]; }
            }
            MenlResType::Ctar1 { .. } | MenlResType::Ar1 { .. } | MenlResType::Exchangeable { .. } => {
                tr_r[1] = ep[res_b_idxs[1]];
            }
            MenlResType::Identity => {}
        }
        let obs_rows: Vec<usize> = obs_pos_by_cl[ci].iter().map(|&(_, r, _)| r).collect();
        let mut v_mat = build_r_corr_or_var(&st, dataset, &obs_rows, &yhat_obs_by_cl[ci], &tr_r);
        let act = &active_by_cl[ci];
        let q = act.len();
        if q > 0 {
            let gm = cluster_g_mat(&st, act, &g_b);
            let zt = &z_tilde[ci];
            let mut z_g = vec![vec![0.0; q]; m];
            for mi in 0..m {
                for c1 in 0..q {
                    let mut s = 0.0;
                    for c2 in 0..q { s += zt[mi][c2] * gm[c2][c1]; }
                    z_g[mi][c1] = s;
                }
            }
            for mi in 0..m {
                for mj in mi..m {
                    let s = dot(&z_g[mi], &zt[mj]);
                    v_mat[mi][mj] += s;
                    if mi != mj { v_mat[mj][mi] += s; }
                }
            }
        }
        Some(v_mat)
    };

    // Block 1 (FE `0..p`): exact linearized LME `(sum_i X_i^T V_i^{-1} X_i)^{-1}`
    let mut xtvix = vec![vec![0.0; p]; p];
    let mut v_inv_final = Vec::with_capacity(n_cl);
    for ci in 0..n_cl {
        let m = obs_pos_by_cl[ci].len();
        if m == 0 {
            v_inv_final.push(Vec::new());
            continue;
        }
        let vm = build_v_for_cluster(&b_est, ci).unwrap_or_default();
        let vi = match chol_logdet(&vm) {
            Some((l, _)) => invert_chol(&l),
            None => pinv_symmetric(&vm, 1e-10),
        };
        let xt = &x_tilde[ci];
        for mi in 0..m {
            for a in 0..p {
                let mut vi_xa = 0.0;
                for mj in 0..m { vi_xa += vi[mi][mj] * xt[mj][a]; }
                for b in a..p {
                    let inc = xt[mi][b] * vi_xa;
                    xtvix[b][a] += inc;
                    if a != b { xtvix[a][b] += inc; }
                }
            }
        }
        v_inv_final.push(vi);
    }
    symmetrize(&mut xtvix);
    let mut v_beta = invert_matrix(&xtvix).unwrap_or_else(|_| pinv_symmetric(&xtvix, 1e-10));
    // Pinheiro & Bates (2000) / Stata `menl` small-sample scaling for ML fixed-effect VCE
    if !parsed.reml && n_obs > p && p > 0 {
        let sc = (n_obs as f64) / ((n_obs - p) as f64);
        for i in 0..p {
            for j in 0..p { v_beta[i][j] *= sc; }
        }
    }
    for i in 0..p {
        for j in 0..p { vcov[i][j] = v_beta[i][j]; }
    }

    // Block 2 (variance/residual `p..k_tot`): observed Hessian of the linearized LME
    // log-likelihood with fixed effects held at `beta_hat` (matches Stata 19 `menl` on
    // `orange` NL-a/NL-e and `soybean` Ex 1), with Expected Fisher Information fallback.
    let m_th = k_tot.saturating_sub(p);
    if m_th > 0 {
        let mut info_th = vec![vec![0.0; m_th]; m_th];
        let h_vec: Vec<f64> = (p..k_tot).map(|i| 1e-4 * (1.0 + b_est[i].abs())).collect();
        for a in 0..m_th {
            let ia = p + a;
            let ha = h_vec[a];
            let mut pp = b_est.clone();
            let mut pm = b_est.clone();
            pp[ia] += ha;
            pm[ia] -= ha;
            if let (Some(fp), Some(fm)) = (eval_full_est(&pp), eval_full_est(&pm)) {
                info_th[a][a] = -(fp - 2.0 * f0 + fm) / (ha * ha);
            }
            for b in (a + 1)..m_th {
                let ib = p + b;
                let hb = h_vec[b];
                let mut ppp = b_est.clone();
                let mut ppm = b_est.clone();
                let mut pmp = b_est.clone();
                let mut pmm = b_est.clone();
                ppp[ia] += ha; ppp[ib] += hb;
                ppm[ia] += ha; ppm[ib] -= hb;
                pmp[ia] -= ha; pmp[ib] += hb;
                pmm[ia] -= ha; pmm[ib] -= hb;
                if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) = (
                    eval_full_est(&ppp),
                    eval_full_est(&ppm),
                    eval_full_est(&pmp),
                    eval_full_est(&pmm),
                ) {
                    let d2 = (fpp - fpm - fmp + fmm) / (4.0 * ha * hb);
                    info_th[a][b] = -d2;
                    info_th[b][a] = -d2;
                }
            }
        }
        symmetrize(&mut info_th);
        let v_th = if chol_logdet(&info_th).is_some() {
            invert_matrix(&info_th).unwrap_or_else(|_| pinv_symmetric(&info_th, 1e-10))
        } else {
            // Fallback: Expected Fisher Information `0.5 * sum_i tr(A_a A_b)`
            let mut exp_info = vec![vec![0.0; m_th]; m_th];
            let h_th: Vec<f64> = (p..k_tot).map(|i| 1e-5 * (1.0 + b_est[i].abs())).collect();
            for ci in 0..n_cl {
                let m = obs_pos_by_cl[ci].len();
                if m == 0 {
                    continue;
                }
                let vi = &v_inv_final[ci];
                let mut a_mats: Vec<Vec<Vec<f64>>> = Vec::with_capacity(m_th);
                for a in 0..m_th {
                    let ia = p + a;
                    let ha = h_th[a];
                    let mut pp = b_est.clone();
                    let mut pm = b_est.clone();
                    pp[ia] += ha;
                    pm[ia] -= ha;
                    let vp = build_v_for_cluster(&pp, ci).unwrap_or_default();
                    let vm = build_v_for_cluster(&pm, ci).unwrap_or_default();
                    let mut dv = vec![vec![0.0; m]; m];
                    for r in 0..m {
                        for c in 0..m {
                            dv[r][c] = (vp[r][c] - vm[r][c]) / (2.0 * ha);
                        }
                    }
                    let mut a_mat = vec![vec![0.0; m]; m];
                    for r in 0..m {
                        for c in 0..m {
                            let mut s = 0.0;
                            for k in 0..m { s += vi[r][k] * dv[k][c]; }
                            a_mat[r][c] = s;
                        }
                    }
                    a_mats.push(a_mat);
                }
                for a in 0..m_th {
                    for b in a..m_th {
                        let mut tr = 0.0;
                        let ma = &a_mats[a];
                        let mb = &a_mats[b];
                        for r in 0..m {
                            for c in 0..m {
                                tr += ma[r][c] * mb[c][r];
                            }
                        }
                        let inc = 0.5 * tr;
                        exp_info[a][b] += inc;
                        if a != b { exp_info[b][a] += inc; }
                    }
                }
            }
            symmetrize(&mut exp_info);
            invert_matrix(&exp_info).unwrap_or_else(|_| pinv_symmetric(&exp_info, 1e-10))
        };
        for a in 0..m_th {
            for b in 0..m_th {
                vcov[p + a][p + b] = v_th[a][b];
            }
        }
    }

    // Build RE covariance display blocks
    let alpha_ci = (100.0 - parsed.level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha_ci / 2.0);
    let mut re_covs = Vec::with_capacity(st.cov_blocks.len());
    for (bi, blk) in st.cov_blocks.iter().enumerate() {
        let g = &final_g_blocks[bi];
        let idxs = &re_b_idxs[bi];
        let q = blk.re_names.len();
        let mut p_labels = Vec::new();
        let mut p_ests = Vec::new();
        let mut p_ses = Vec::new();
        let mut p_lo = Vec::new();
        let mut p_hi = Vec::new();
        match &blk.cov_type {
            ReCovType::Identity | ReCovType::Independent => {
                let count = if matches!(blk.cov_type, ReCovType::Identity) { 1 } else { q };
                for j in 0..count {
                    let b_i = idxs[j];
                    let lns = b_est[b_i];
                    let se_l = vcov[b_i][b_i].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    p_labels.push(format!("var({})", blk.re_names[j]));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_l);
                    p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
                }
            }
            ReCovType::Exchangeable => {
                let b_l = idxs[0];
                let b_r = idxs[1];
                let lns = b_est[b_l];
                let se_l = vcov[b_l][b_l].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                for rn in &blk.re_names {
                    p_labels.push(format!("var({rn})"));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_l);
                    p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
                }
                let rho = b_est[b_r].tanh();
                let cval = var * rho;
                let g2 = [2.0 * cval, var * (1.0 - rho * rho)];
                let vc = g2[0] * g2[0] * vcov[b_l][b_l]
                    + 2.0 * g2[0] * g2[1] * vcov[b_l][b_r]
                    + g2[1] * g2[1] * vcov[b_r][b_r];
                let se_c = vc.max(0.0).sqrt();
                for i in 0..q {
                    for j in (i + 1)..q {
                        p_labels.push(format!("cov({},{})", blk.re_names[i], blk.re_names[j]));
                        p_ests.push(cval);
                        p_ses.push(se_c);
                        p_lo.push(cval - z_crit * se_c);
                        p_hi.push(cval + z_crit * se_c);
                    }
                }
            }
            ReCovType::Unstructured => {
                for j in 0..q {
                    let b_i = idxs[j];
                    let lns = b_est[b_i];
                    let se_l = vcov[b_i][b_i].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    p_labels.push(format!("var({})", blk.re_names[j]));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_l);
                    p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
                }
                let mut k = q;
                for i in 0..q {
                    for j in (i + 1)..q {
                        let bi_i = idxs[i];
                        let bi_j = idxs[j];
                        let bi_r = idxs[k];
                        let si = b_est[bi_i].exp();
                        let sj = b_est[bi_j].exp();
                        let rho = b_est[bi_r].tanh();
                        let cval = si * sj * rho;
                        let gr = [cval, cval, si * sj * (1.0 - rho * rho)];
                        let i3 = [bi_i, bi_j, bi_r];
                        let mut vc = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                vc += gr[a] * gr[b] * vcov[i3[a]][i3[b]];
                            }
                        }
                        let se_c = vc.max(0.0).sqrt();
                        p_labels.push(format!("cov({},{})", blk.re_names[i], blk.re_names[j]));
                        p_ests.push(cval);
                        p_ses.push(se_c);
                        p_lo.push(cval - z_crit * se_c);
                        p_hi.push(cval + z_crit * se_c);
                        k += 1;
                    }
                }
            }
            _ => {}
        }
        re_covs.push(ReCovResult {
            label: blk.path_label.clone(),
            level_var: blk.path_label.clone(),
            r_var: None,
            cov_type: blk.cov_type.clone(),
            term_names: blk.re_names.clone(),
            cov_mat: g.clone(),
            param_labels: p_labels,
            param_ests: p_ests,
            param_ses: p_ses,
            param_ci_lo: p_lo,
            param_ci_hi: p_hi,
            b_indices: idxs.clone(),
            is_r_factor: false,
            hierarchy_idx: blk.lvl_idx,
            has_intercept: false,
        });
    }

    // Residual display block
    let b_s = res_b_idxs[0];
    let lns_e = b_est[b_s];
    let se_ls = vcov[b_s][b_s].max(0.0).sqrt();
    let (res_labels, res_ests, res_ses, res_lo, res_hi) = match &st.res_type {
        MenlResType::Identity => (
            vec!["var(Residual)".to_string()],
            vec![sigma2],
            vec![2.0 * sigma2 * se_ls],
            vec![(2.0 * (lns_e - z_crit * se_ls)).exp()],
            vec![(2.0 * (lns_e + z_crit * se_ls)).exp()],
        ),
        MenlResType::PowerYhat { noconstant } => {
            let b_d = res_b_idxs[1];
            let se_d = vcov[b_d][b_d].max(0.0).sqrt();
            let mut ls = vec!["sigma2".to_string(), "delta".to_string()];
            let mut es = vec![sigma2, res_delta];
            let mut ss = vec![2.0 * sigma2 * se_ls, se_d];
            let mut lo = vec![(2.0 * (lns_e - z_crit * se_ls)).exp(), res_delta - z_crit * se_d];
            let mut hi = vec![(2.0 * (lns_e + z_crit * se_ls)).exp(), res_delta + z_crit * se_d];
            if !noconstant {
                let b_c = res_b_idxs[2];
                let se_lc = vcov[b_c][b_c].max(0.0).sqrt();
                ls.push("const".to_string());
                es.push(res_const);
                ss.push(res_const * se_lc);
                lo.push((b_est[b_c] - z_crit * se_lc).exp());
                hi.push((b_est[b_c] + z_crit * se_lc).exp());
            }
            (ls, es, ss, lo, hi)
        }
        MenlResType::Ar1 { .. } => {
            let b_r = res_b_idxs[1];
            let se_ar = vcov[b_r][b_r].max(0.0).sqrt();
            let se_rho = (1.0 - res_rho * res_rho) * se_ar;
            (
                vec!["var(e)".to_string(), "rho".to_string()],
                vec![sigma2, res_rho],
                vec![2.0 * sigma2 * se_ls, se_rho],
                vec![(2.0 * (lns_e - z_crit * se_ls)).exp(), (b_est[b_r] - z_crit * se_ar).tanh()],
                vec![(2.0 * (lns_e + z_crit * se_ls)).exp(), (b_est[b_r] + z_crit * se_ar).tanh()],
            )
        }
        MenlResType::Ctar1 { .. } => {
            let b_r = res_b_idxs[1];
            let se_lr = vcov[b_r][b_r].max(0.0).sqrt();
            let se_rho = res_rho * (1.0 - res_rho) * se_lr;
            (
                vec!["var(e)".to_string(), "rho".to_string()],
                vec![sigma2, res_rho],
                vec![2.0 * sigma2 * se_ls, se_rho],
                vec![(2.0 * (lns_e - z_crit * se_ls)).exp(), sigmoid(b_est[b_r] - z_crit * se_lr)],
                vec![(2.0 * (lns_e + z_crit * se_ls)).exp(), sigmoid(b_est[b_r] + z_crit * se_lr)],
            )
        }
        MenlResType::Exchangeable { .. } => {
            let b_r = res_b_idxs[1];
            let se_ar = vcov[b_r][b_r].max(0.0).sqrt();
            let se_rho = (1.0 - res_rho * res_rho) * se_ar;
            (
                vec!["var(e)".to_string(), "corr".to_string()],
                vec![sigma2, res_rho],
                vec![2.0 * sigma2 * se_ls, se_rho],
                vec![(2.0 * (lns_e - z_crit * se_ls)).exp(), (b_est[b_r] - z_crit * se_ar).tanh()],
                vec![(2.0 * (lns_e + z_crit * se_ls)).exp(), (b_est[b_r] + z_crit * se_ar).tanh()],
            )
        }
    };
    let resid = Some(MeResidualResult {
        spec: ResidualCovSpec::default(),
        by_labels: Vec::new(),
        param_labels: res_labels,
        param_ests: res_ests,
        param_ses: res_ses,
        param_ci_lo: res_lo,
        param_ci_hi: res_hi,
        sigma2: vec![sigma2],
        corr_params: vec![res_rho],
        full_cov: None,
        t_levels: Vec::new(),
        b_indices: res_b_idxs,
    });

    // Wald chi2 over non-`_cons` linear-combination parameters
    let non_cons_idx: Vec<usize> = (0..p)
        .filter(|&j| st.param_eqs[j] != "/" && st.param_names[j] != "_cons")
        .collect();
    let df_m = non_cons_idx.len() as f64;
    let (chi2, p_model) = if !non_cons_idx.is_empty() {
        let mk = non_cons_idx.len();
        let mut vb = vec![vec![0.0; mk]; mk];
        let mut bv = vec![0.0; mk];
        for (i, &ci) in non_cons_idx.iter().enumerate() {
            bv[i] = b_est[ci];
            for (j, &cj) in non_cons_idx.iter().enumerate() {
                vb[i][j] = vcov[ci][cj];
            }
        }
        let inv_vb = invert_matrix(&vb).unwrap_or_else(|_| pinv_symmetric(&vb, 1e-10));
        let c2 = dot(&bv, &mat_vec(&inv_vb, &bv)).max(0.0);
        (Some(c2), Some(chi2_sf(c2, df_m)))
    } else {
        (None, None)
    };

    let fe_names: Vec<String> = (0..p)
        .map(|j| {
            if st.param_eqs[j] == "/" {
                format!("/{}", st.param_names[j])
            } else {
                format!("{}:{}", st.param_eqs[j], st.param_names[j])
            }
        })
        .collect();

    let mut final_mask = vec![false; dataset.row_count()];
    for &r in &sample_rows {
        if dataset.rows[r][depvar_col].as_number().is_some() {
            final_mask[r] = true;
        }
    }

    let title = format!(
        "Mixed-effects {} nonlinear regression",
        if parsed.reml { "REML" } else { "ML" }
    );
    let _ = compiled_defines;

    Ok(MeFittedModel {
        cmd: MeCommand::Menl,
        title,
        cmdline: cmdline.to_string(),
        depvars: vec![depvar_name],
        depvar_cols: vec![depvar_col],
        family: MeFamily::Gaussian,
        link: MeLink::Identity,
        surv_dist: None,
        surv_aft: false,
        reml: parsed.reml,
        noconstant: false,
        has_intercept: false,
        offset_var: None,
        offset_col: None,
        offset_is_log: false,
        binomial_var: None,
        binomial_const: None,
        categories: Vec::new(),
        n_cuts: 0,
        ll_limit: None,
        ul_limit: None,
        ll_const: None,
        ul_const: None,
        n_unc: n_obs,
        n_lc: 0,
        n_rc: 0,
        n_int: 0,
        n_obs,
        sample_mask: final_mask,
        sample_rows,
        x_term_names: fe_names.clone(),
        x_terms: Vec::new(),
        x_omitted: vec![false; p],
        x_omitted_reasons: vec![None; p],
        fe_names,
        beta: beta.clone(),
        b: b_est,
        b_eqs,
        b_names,
        k_f: p,
        k_aux: 0,
        k_r: re_b_idxs.iter().map(|v| v.len()).sum(),
        k_rs: n_r_params,
        k_rc: 0,
        vcov_modelbased: vcov.clone(),
        vcov,
        ivars: st.level_paths.iter().map(|lp| lp.join(">")).collect(),
        ivar_cols: st.level_cols.iter().map(|cs| cs.last().copied().filter(|&c| c != usize::MAX)).collect(),
        row_group_ids: Vec::new(),
        group_keys: Vec::new(),
        groups,
        re_specs: Vec::new(),
        re_term_names: st.cov_blocks.iter().map(|b| b.re_names.clone()).collect(),
        re_terms: Vec::new(),
        re_covs,
        resid,
        aux_names: Vec::new(),
        aux_vals: Vec::new(),
        aux_ses: Vec::new(),
        aux_b_indices: Vec::new(),
        int_method: IntMethod::Laplace,
        int_points: 0,
        is_crossed: false,
        ll: f0,
        ll_0: None,
        ll_c: None,
        chi2,
        df_m,
        p_model,
        chi2_c: None,
        df_c: 0,
        p_c: None,
        lr_is_chibar: false,
        c_model_label: String::new(),
        converged: true,
        iterations: iters_done,
        vce: MeVce::Oim,
        clustvar: None,
        n_clust: None,
        level: parsed.level,
        wtype: None,
        wexp: None,
        higher_weights: Vec::new(),
        df_method: None,
        df_use_oim: false,
        df_vec: None,
        df_min: None,
        df_avg: None,
        df_max: None,
        f_stat: None,
        ddf_m: None,
        v_kr: None,
        dftable: None,
        eb_means: None,
        eb_means_ses: None,
        eb_modes: None,
        eb_modes_ses: None,
        re_eq_group_ids: Vec::new(),
        re_eq_group_keys: Vec::new(),
        show_eform: false,
        eform_label: None,
        show_variance: parsed.show_variance,
        nofvlabel: false,
        nogroup: parsed.nogroup,
        noheader: parsed.noheader,
        notable: parsed.notable,
        nofetable: parsed.nofetable,
        noretable: parsed.noretable,
        coeflegend: parsed.coeflegend,
        noci: parsed.noci,
        nopvalues: parsed.nopvalues,
        estmetric: parsed.estmetric,
        small_display: false,
        is_svy: false,
        extra_e: HashMap::new(),
        sd_cov_params: Vec::new(),
        menl_state: Some(st),
        mixed_cache: None,
        glmm_cache: None,
    })
}

// ---------------------------------------------------------------------------
// Postestimation prediction for `menl`
// ---------------------------------------------------------------------------

pub enum MenlPredictMode {
    Yhat,
    Residuals,
    Rstandard,
    NamedExpr(String),
}

/// Rebuild live cluster row lists and level `sg_id` mappings from the current `ds`
/// by resolving variable names dynamically, supporting out-of-sample rows when `fixedonly`
/// and matching `!st.tsmissing` row exclusion when evaluating recursive/lagged models.
fn build_live_clusters(
    st: &MenlState,
    ds: &Dataset,
    fixedonly: bool,
) -> (Vec<Vec<usize>>, HashMap<usize, Vec<usize>>) {
    let mut cluster_map: BTreeMap<String, usize> = BTreeMap::new();
    let mut cluster_rows: Vec<Vec<usize>> = Vec::new();
    let mut row_sg_ids: HashMap<usize, Vec<usize>> = HashMap::new();
    let n_lvls = st.level_paths.len();

    let live_var_cols = resolve_live_var_cols(st, ds);
    if live_var_cols.len() < st.var_cols.len() {
        return (cluster_rows, row_sg_ids);
    }
    let live_depvar_col = ds.column_index(&st.depvar_name).ok();
    let live_tsorder_col = st
        .tsorder_var
        .as_deref()
        .and_then(|v| ds.column_index(v).ok());
    let uses_ts = !st.tsinit.is_empty()
        || st.tsorder_var.is_some()
        || expr_uses_ts(&st.main_expr)
        || st.defines.iter().any(|d| expr_uses_ts(&d.expr));

    let mut live_level_cols: Vec<Option<Vec<usize>>> = Vec::with_capacity(n_lvls);
    for lp in &st.level_paths {
        if lp.len() == 1 && lp[0] == "_all" {
            live_level_cols.push(None);
        } else {
            let mut cols = Vec::with_capacity(lp.len());
            let mut missing_col = false;
            for nm in lp {
                if let Ok(c) = ds.column_index(nm) {
                    cols.push(c);
                } else {
                    missing_col = true;
                    break;
                }
            }
            if missing_col {
                if !fixedonly {
                    return (cluster_rows, row_sg_ids);
                }
                live_level_cols.push(None);
            } else {
                live_level_cols.push(Some(cols));
            }
        }
    }

    for r in 0..ds.row_count() {
        if !st.tsmissing && uses_ts {
            let has_y = live_depvar_col
                .is_some_and(|dc| ds.rows[r][dc].as_number().is_some());
            if !has_y {
                continue;
            }
        }
        let mut sgs = Vec::with_capacity(n_lvls);
        let mut ok = true;
        for li in 0..n_lvls {
            let key = if let Some(ref cols) = live_level_cols[li] {
                if cols
                    .iter()
                    .any(|&c| matches!(ds.rows[r][c], Cell::Missing | Cell::ExtendedMissing(_)))
                {
                    ok = false;
                    break;
                }
                cols.iter()
                    .map(|&c| cell_key(&ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f")
            } else {
                "_all".to_string()
            };
            if let Some(&sg) = st.level_group_maps[li].get(&key) {
                sgs.push(sg);
            } else if fixedonly {
                sgs.push(usize::MAX);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if live_var_cols
            .values()
            .any(|&c| matches!(ds.rows[r][c], Cell::Missing | Cell::ExtendedMissing(_)))
        {
            continue;
        }
        let ckey = if let Some(ref top_cols) = live_level_cols[0] {
            top_cols
                .iter()
                .map(|&c| cell_key(&ds.rows[r][c]))
                .collect::<Vec<_>>()
                .join("\x1f")
        } else {
            "_all".to_string()
        };
        let ci = if let Some(&id) = cluster_map.get(&ckey) {
            id
        } else {
            let id = cluster_rows.len();
            cluster_map.insert(ckey, id);
            cluster_rows.push(Vec::new());
            id
        };
        cluster_rows[ci].push(r);
        row_sg_ids.insert(r, sgs);
    }
    if let Some(tc) = live_tsorder_col {
        for rows in &mut cluster_rows {
            rows.sort_by(|&a, &b| {
                let va = ds.rows[a][tc].as_number().unwrap_or(0.0);
                let vb = ds.rows[b][tc].as_number().unwrap_or(0.0);
                va.total_cmp(&vb)
            });
        }
    }
    (cluster_rows, row_sg_ids)
}

pub fn predict_menl_vec(
    st: &MenlState,
    ds: &Dataset,
    mode: MenlPredictMode,
    relevel: Option<&str>,
    fixedonly: bool,
) -> Result<Vec<Option<f64>>, String> {
    let max_lvl_opt = if let Some(rl) = relevel {
        let rl_low = rl.trim().to_ascii_lowercase();
        let idx = st
            .level_paths
            .iter()
            .position(|lp| {
                lp.join(">").eq_ignore_ascii_case(&rl_low)
                    || lp.last().is_some_and(|l| l.eq_ignore_ascii_case(&rl_low))
            })
            .ok_or_else(|| rc_err(111, format!("relevel '{rl}' not found")))?;
        Some(idx)
    } else {
        None
    };

    let n = ds.row_count();
    let mut out = vec![None; n];
    let target_ref = match &mode {
        MenlPredictMode::NamedExpr(nm) => Some(nm.as_str()),
        _ => None,
    };
    let zero_u: Vec<Vec<f64>> = st.re_names.iter().map(|_| Vec::new()).collect();
    let u_use = if fixedonly { &zero_u } else { &st.u_hat };
    let needs_chol = matches!(mode, MenlPredictMode::Rstandard)
        && matches!(
            st.res_type,
            MenlResType::Ar1 { .. } | MenlResType::Ctar1 { .. } | MenlResType::Exchangeable { .. }
        );

    let live_depvar_col = ds.column_index(&st.depvar_name).ok();
    let live_res_t_col = match &st.res_type {
        MenlResType::Ar1 { t_var, .. } | MenlResType::Ctar1 { t_var, .. } => {
            ds.column_index(t_var).ok().or(st.res_t_col)
        }
        _ => st.res_t_col,
    };

    let (cluster_rows, row_sg_ids) = build_live_clusters(st, ds, fixedonly);
    for rows in &cluster_rows {
        let vals = eval_cluster_rows(
            st,
            ds,
            rows,
            &row_sg_ids,
            &st.beta_hat,
            u_use,
            max_lvl_opt,
            target_ref,
        );
        if needs_chol {
            let mut obs_rows = Vec::new();
            let mut yhat_obs = Vec::new();
            let mut raw_r = Vec::new();
            for (pos, &r) in rows.iter().enumerate() {
                let v = vals[pos];
                if let Some(y) = live_depvar_col.and_then(|dc| ds.rows[r][dc].as_number()) {
                    if v.is_finite() {
                        obs_rows.push(r);
                        yhat_obs.push(v);
                        raw_r.push(y - v);
                    }
                }
            }
            if obs_rows.is_empty() {
                continue;
            }
            if matches!(st.res_type, MenlResType::Ar1 { .. } | MenlResType::Ctar1 { .. }) {
                if let Some(tc) = live_res_t_col {
                    let mut perm: Vec<usize> = (0..obs_rows.len()).collect();
                    perm.sort_by(|&a, &b| {
                        let ta = ds.rows[obs_rows[a]][tc].as_number().unwrap_or(0.0);
                        let tb = ds.rows[obs_rows[b]][tc].as_number().unwrap_or(0.0);
                        ta.total_cmp(&tb)
                    });
                    obs_rows = perm.iter().map(|&i| obs_rows[i]).collect();
                    yhat_obs = perm.iter().map(|&i| yhat_obs[i]).collect();
                    raw_r = perm.iter().map(|&i| raw_r[i]).collect();
                }
            }
            let lns = 0.5 * st.sigma2.max(1e-18).ln();
            let rho_param = match &st.res_type {
                MenlResType::Ctar1 { .. } => {
                    let p = st.res_rho.clamp(1e-5, 1.0 - 1e-5);
                    (p / (1.0 - p)).ln()
                }
                _ => st.res_rho.clamp(-0.9999, 0.9999).atanh(),
            };
            let theta_r = [lns, rho_param];
            let r_mat = build_r_corr_or_var(st, ds, &obs_rows, &yhat_obs, &theta_r);
            if let Some((l, _)) = chol_logdet(&r_mat) {
                let rstd = solve_lower(&l, &raw_r);
                for (i, &r) in obs_rows.iter().enumerate() {
                    if rstd[i].is_finite() {
                        out[r] = Some(rstd[i]);
                    }
                }
            }
            continue;
        }
        for (pos, &r) in rows.iter().enumerate() {
            let v = vals[pos];
            let res_v = match &mode {
                MenlPredictMode::Yhat | MenlPredictMode::NamedExpr(_) => {
                    if v.is_finite() { Some(v) } else { None }
                }
                MenlPredictMode::Residuals => live_depvar_col
                    .and_then(|dc| ds.rows[r][dc].as_number())
                    .and_then(|y| if v.is_finite() { Some(y - v) } else { None }),
                MenlPredictMode::Rstandard => live_depvar_col
                    .and_then(|dc| ds.rows[r][dc].as_number())
                    .and_then(|y| {
                        if !v.is_finite() {
                            return None;
                        }
                        let sd = match &st.res_type {
                            MenlResType::PowerYhat { .. } => {
                                st.sigma2.sqrt() * (st.res_const + v.abs().max(1e-8).powf(st.res_delta))
                            }
                            _ => st.sigma2.sqrt(),
                        };
                        if sd > 0.0 { Some((y - v) / sd) } else { None }
                    }),
            };
            out[r] = res_v;
        }
    }
    Ok(out)
}

/// Return `(label, values)` for each random effect matching `relevel` (or all REs).
pub fn predict_menl_reffects(
    st: &MenlState,
    ds: &Dataset,
    relevel: Option<&str>,
) -> Result<Vec<(String, Vec<Option<f64>>)>, String> {
    let target_lvl = if let Some(rl) = relevel {
        let rl_low = rl.trim().to_ascii_lowercase();
        let idx = st
            .level_paths
            .iter()
            .position(|lp| {
                lp.join(">").eq_ignore_ascii_case(&rl_low)
                    || lp.last().is_some_and(|l| l.eq_ignore_ascii_case(&rl_low))
            })
            .ok_or_else(|| rc_err(111, format!("relevel '{rl}' not found")))?;
        Some(idx)
    } else {
        None
    };

    let n = ds.row_count();
    let (_, row_sg_ids) = build_live_clusters(st, ds, false);
    let mut cols = Vec::new();
    for ri in 0..st.re_names.len() {
        let li = st.re_lvl_idx[ri];
        if target_lvl.is_some_and(|tl| li != tl) {
            continue;
        }
        let lbl = format!("BLUP r.e. for {}[{}]", st.re_names[ri], st.re_paths[ri].join(">"));
        let mut col = vec![None; n];
        for (&r, sg_ids) in &row_sg_ids {
            let sg = sg_ids[li];
            if let Some(&v) = st.u_hat[ri].get(sg) {
                col[r] = Some(v);
            }
        }
        cols.push((lbl, col));
    }
    Ok(cols)
}
