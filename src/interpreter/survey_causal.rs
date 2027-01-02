use super::*;
use crate::output::println;

#[derive(Default)]
struct SvyOverResults {
    vars: Vec<String>,
    groups: usize,
    labels: Vec<String>,
    headers: Vec<String>,
    level: f64,
    noheader: bool,
}

fn svy_over_key(ds: &Dataset, row: usize, cols: &[usize]) -> String {
    let mut key = String::new();
    for &c in cols {
        let v = match &ds.rows[row][c] {
            Cell::Number(x) if *x == 0.0 => "0".to_string(),
            other => crate::regression::cell_key_string(other),
        };
        key.push_str(&format!("{}:{v}", v.len()));
    }
    key
}

fn svy_fpc_mult(fpc_opt: Option<f64>, nh: usize) -> f64 {
    let Some(fpc) = fpc_opt else {
        return 1.0;
    };
    if !fpc.is_finite() || fpc <= 0.0 {
        1.0
    } else if fpc > 1.0 {
        (1.0 - (nh as f64) / fpc).max(0.0)
    } else {
        (1.0 - fpc).max(0.0)
    }
}

/// Compute Taylor-linearized covariance matrix across PSUs and strata,
/// honoring `fpc` and `singleunit(missing|certainty|centered|scaled)`.
/// A `None` entry in `psu_scores_list` represents an undefined parameter
/// (e.g. zero denominator in `svy: ratio`) whose row/column in `V` is `NaN`.
fn svy_linearized_cov(
    psu_scores_list: &[Option<Vec<f64>>],
    strata_members: &[Vec<usize>],
    strata_fpc: &[Option<f64>],
    singleunit: &str,
) -> Vec<f64> {
    let k = psu_scores_list.len();
    let su = singleunit.to_ascii_lowercase();
    let mut cov = vec![0.0; k * k];

    // Count non-certainty strata and non-singleton strata for `singleunit(scaled)`.
    let mut n_non_cert = 0usize;
    let mut n_non_single = 0usize;
    for (sid, members) in strata_members.iter().enumerate() {
        let nh = members.len();
        let fpc_m = svy_fpc_mult(strata_fpc.get(sid).copied().flatten(), nh);
        if nh >= 2 {
            n_non_cert += 1;
            n_non_single += 1;
        } else if nh == 1 && fpc_m > 0.0 {
            n_non_cert += 1;
        }
    }

    // Precompute grand PSU means over non-certainty strata for `singleunit(centered)`.
    let non_cert_psus: Vec<usize> = strata_members
        .iter()
        .enumerate()
        .filter(|(sid, members)| {
            let nh = members.len();
            nh > 0 && svy_fpc_mult(strata_fpc.get(*sid).copied().flatten(), nh) > 0.0
        })
        .flat_map(|(_, members)| members.iter().copied())
        .collect();
    let grand_means: Vec<f64> = psu_scores_list
        .iter()
        .map(|opt| match opt {
            Some(v) if !non_cert_psus.is_empty() => {
                non_cert_psus.iter().map(|&pid| v[pid]).sum::<f64>() / (non_cert_psus.len() as f64)
            }
            _ => 0.0,
        })
        .collect();

    for a in 0..k {
        let Some(ref za) = psu_scores_list[a] else {
            for b in 0..k {
                cov[a * k + b] = f64::NAN;
                cov[b * k + a] = f64::NAN;
            }
            continue;
        };
        for b in a..k {
            let Some(ref zb) = psu_scores_list[b] else {
                cov[a * k + b] = f64::NAN;
                cov[b * k + a] = f64::NAN;
                continue;
            };
            let mut total = 0.0;
            let mut missing = false;
            for (sid, members) in strata_members.iter().enumerate() {
                let nh = members.len();
                let fpc_m = svy_fpc_mult(strata_fpc.get(sid).copied().flatten(), nh);
                if nh == 0 || fpc_m == 0.0 {
                    continue;
                }
                if nh == 1 {
                    let pid = members[0];
                    match su.as_str() {
                        "certainty" | "cert" => {}
                        "centered" | "cent" => {
                            total += fpc_m * (za[pid] - grand_means[a]) * (zb[pid] - grand_means[b]);
                        }
                        "scaled" | "scal" => {
                            // Scaled after loop
                        }
                        _ => {
                            // Stata default: singleunit(missing)
                            missing = true;
                        }
                    }
                    continue;
                }
                let nh_f = nh as f64;
                let ma = members.iter().map(|&pid| za[pid]).sum::<f64>() / nh_f;
                let mb = members.iter().map(|&pid| zb[pid]).sum::<f64>() / nh_f;
                let scale = fpc_m * (nh_f / (nh_f - 1.0));
                for &pid in members {
                    total += scale * (za[pid] - ma) * (zb[pid] - mb);
                }
            }
            if !missing && matches!(su.as_str(), "scaled" | "scal") && n_non_cert > n_non_single {
                if n_non_single == 0 {
                    missing = true;
                } else {
                    total *= (n_non_cert as f64) / (n_non_single as f64);
                }
            }
            let val = if missing { f64::NAN } else { total };
            cov[a * k + b] = val;
            cov[b * k + a] = val;
        }
    }
    cov
}

fn build_svy_r_table(
    param_names: &[String],
    ests: &[f64],
    ses: &[f64],
    df_r: f64,
    level: f64,
) -> StataMatrix {
    let k = param_names.len();
    let tcrit = if df_r > 0.0 && df_r.is_finite() {
        crate::regression::t_inv_cdf(0.5 + level / 200.0, df_r)
    } else {
        f64::NAN
    };
    let mut rt_data = vec![f64::NAN; 9 * k];
    for i in 0..k {
        let b = ests[i];
        let se = ses[i];
        let t = if se.is_finite() && se > 0.0 {
            b / se
        } else {
            f64::NAN
        };
        let p = if t.is_finite() && df_r > 0.0 && df_r.is_finite() {
            crate::regression::t_two_sided_p(t.abs(), df_r)
        } else {
            f64::NAN
        };
        let lb = if se.is_finite() && tcrit.is_finite() {
            b - tcrit * se
        } else {
            f64::NAN
        };
        let ub = if se.is_finite() && tcrit.is_finite() {
            b + tcrit * se
        } else {
            f64::NAN
        };
        rt_data[i] = b;
        rt_data[k + i] = se;
        rt_data[2 * k + i] = t;
        rt_data[3 * k + i] = p;
        rt_data[4 * k + i] = lb;
        rt_data[5 * k + i] = ub;
        rt_data[6 * k + i] = if df_r > 0.0 { df_r } else { f64::NAN };
        rt_data[7 * k + i] = tcrit;
        rt_data[8 * k + i] = 0.0;
    }
    let mut r_table = StataMatrix::new(9, k, rt_data);
    r_table.row_names = vec![
        "b".to_string(),
        "se".to_string(),
        "t".to_string(),
        "pvalue".to_string(),
        "ll".to_string(),
        "ul".to_string(),
        "df".to_string(),
        "crit".to_string(),
        "eform".to_string(),
    ];
    r_table.col_names = param_names.to_vec();
    r_table
}

/// Split `svy: ratio` specs allowing parenthesized `(name: y/x)`, `(y/x)`,
/// multiple unparenthesized `y1/x1 y2/x2`, and mixed forms `y1/x1 (r2: y2/x2)`.
fn split_ratio_specs(raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    let chars: Vec<char> = raw.trim().chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        if chars[i] == '(' {
            i += 1;
            let start = i;
            let mut depth = 1usize;
            while i < chars.len() && depth > 0 {
                match chars[i] {
                    '(' => depth += 1,
                    ')' => depth -= 1,
                    _ => {}
                }
                if depth > 0 {
                    i += 1;
                }
            }
            if depth != 0 {
                return Err(rc_err(198, format!("unmatched '(' in ratio specification: {raw}")));
            }
            let item: String = chars[start..i].iter().collect();
            let item = item.trim().to_string();
            if !item.is_empty() {
                out.push(item);
            }
            i += 1; // skip ')'
        } else {
            let start = i;
            while i < chars.len() && !chars[i].is_whitespace() && chars[i] != '(' {
                i += 1;
            }
            let tok: String = chars[start..i].iter().collect();
            let tok = tok.trim().to_string();
            if !tok.is_empty() {
                // Allow optional whitespace around `/` (e.g. `y / x`).
                if tok.ends_with('/') {
                    let mut acc = tok;
                    while i < chars.len() && chars[i].is_whitespace() {
                        i += 1;
                    }
                    let dstart = i;
                    while i < chars.len() && !chars[i].is_whitespace() && chars[i] != '(' {
                        i += 1;
                    }
                    let rhs: String = chars[dstart..i].iter().collect();
                    acc.push_str(rhs.trim());
                    out.push(acc);
                } else {
                    let mut j = i;
                    while j < chars.len() && chars[j].is_whitespace() {
                        j += 1;
                    }
                    if j < chars.len() && chars[j] == '/' {
                        j += 1;
                        while j < chars.len() && chars[j].is_whitespace() {
                            j += 1;
                        }
                        let dstart = j;
                        while j < chars.len() && !chars[j].is_whitespace() && chars[j] != '(' {
                            j += 1;
                        }
                        let rhs: String = chars[dstart..j].iter().collect();
                        out.push(format!("{tok}/{}", rhs.trim()));
                        i = j;
                    } else {
                        out.push(tok);
                    }
                }
            }
        }
    }
    // Preserve slashless single ratio syntax `svy: ratio y x` as `y/x`.
    if !raw.trim_start().starts_with('(')
        && out.len() == 2
        && !out[0].contains('/')
        && !out[0].contains(':')
        && !out[1].contains('/')
        && !out[1].contains(':')
    {
        return Ok(vec![format!("{}/{}", out[0], out[1])]);
    }
    Ok(out)
}

impl Interpreter {

    pub(super) fn exec_svyset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let stage_strs = crate::me::parser::split_double_bars(trimmed);
        let clear_opt = trimmed.eq_ignore_ascii_case("clear")
            || stage_strs.iter().any(|s| {
                let (_, opts) = split_comma(s);
                split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("clear"))
            });
        if clear_opt {
            self.svy_design = None;
            self.r_results.clear();
            self.r_results
                .insert("settings".to_string(), Cell::String(", clear".to_string()));
            return Ok(());
        }
        // Query mode: `svyset` with no arguments reports current settings and populates `r()`.
        if trimmed.is_empty() {
            self.r_results.clear();
            if let Some(ref d) = self.svy_design {
                let su1 = d.psu.as_deref().unwrap_or("_n");
                let mut settings = su1.to_string();
                if d.pweight_is_overall {
                    if let (Some(wt), Some(wv)) = (d.wtype.as_deref(), d.pweight.as_deref()) {
                        settings.push_str(&format!(" [{wt}={wv}]"));
                    }
                } else if let Some(ref wv) = d.pweight {
                    if let Some(wt) = d.wtype.as_deref() {
                        settings.push_str(&format!(" [{wt}={wv}]"));
                    }
                }
                let mut opt_parts = Vec::new();
                if let Some(ref st) = d.strata {
                    opt_parts.push(format!("strata({st})"));
                }
                if let Some(ref fpc) = d.fpc {
                    opt_parts.push(format!("fpc({fpc})"));
                }
                if let Some(ref vce) = d.vce {
                    opt_parts.push(format!("vce({vce})"));
                }
                if let Some(ref su) = d.singleunit {
                    opt_parts.push(format!("singleunit({su})"));
                }
                if !opt_parts.is_empty() {
                    settings.push_str(", ");
                    settings.push_str(&opt_parts.join(" "));
                }
                for (si, st) in d.stages.iter().enumerate().skip(1) {
                    let mut sopts = Vec::new();
                    if let Some(ref s) = st.strata {
                        sopts.push(format!("strata({s})"));
                    }
                    if let Some(ref f) = st.fpc {
                        sopts.push(format!("fpc({f})"));
                    }
                    if let Some(ref w) = st.weight {
                        sopts.push(format!("weight({w})"));
                    }
                    if sopts.is_empty() {
                        settings.push_str(&format!(" || {}", st.su));
                    } else {
                        settings.push_str(&format!(" || {}, {}", st.su, sopts.join(" ")));
                    }
                    let idx = si + 1;
                    self.r_results
                        .insert(format!("su{idx}"), Cell::String(st.su.clone()));
                    if let Some(ref s) = st.strata {
                        self.r_results
                            .insert(format!("strata{idx}"), Cell::String(s.clone()));
                    }
                    if let Some(ref f) = st.fpc {
                        self.r_results
                            .insert(format!("fpc{idx}"), Cell::String(f.clone()));
                    }
                    if let Some(ref w) = st.weight {
                        self.r_results
                            .insert(format!("wtype{idx}"), Cell::String("pweight".to_string()));
                        self.r_results
                            .insert(format!("wvar{idx}"), Cell::String(w.clone()));
                    }
                }
                let n_stages = d.stages.len().max(1);
                self.r_results
                    .insert("settings".to_string(), Cell::String(settings));
                self.r_results
                    .insert("su1".to_string(), Cell::String(su1.to_string()));
                self.r_results
                    .insert("stages".to_string(), Cell::Number(n_stages as f64));
                self.r_results.insert(
                    "vce".to_string(),
                    Cell::String(d.vce.clone().unwrap_or_else(|| "linearized".to_string())),
                );
                self.r_results.insert(
                    "singleunit".to_string(),
                    Cell::String(d.singleunit.clone().unwrap_or_else(|| "missing".to_string())),
                );
                if let Some(ref wt) = d.wtype {
                    self.r_results.insert("wtype".to_string(), Cell::String(wt.clone()));
                }
                if let Some(ref wv) = d.pweight {
                    self.r_results.insert("wvar".to_string(), Cell::String(wv.clone()));
                }
                if let Some(ref st) = d.strata {
                    self.r_results.insert("strata1".to_string(), Cell::String(st.clone()));
                }
                if let Some(ref fpc) = d.fpc {
                    self.r_results.insert("fpc1".to_string(), Cell::String(fpc.clone()));
                }
                if let Some(dof) = d.dof {
                    self.r_results.insert("dof".to_string(), Cell::Number(dof));
                }
                if !quiet {
                    println!("Sampling weights: {}", d.pweight.as_deref().unwrap_or("<none>"));
                    println!("             VCE: linearized");
                    println!("     Single unit: missing");
                    println!("        Strata 1: {}", d.strata.as_deref().unwrap_or("<one>"));
                    println!(" Sampling unit 1: {su1}");
                    println!("           FPC 1: {}", d.fpc.as_deref().unwrap_or("<zero>"));
                }
            } else {
                self.r_results
                    .insert("settings".to_string(), Cell::String(", clear".to_string()));
                if !quiet {
                    println!("no survey characteristics set");
                }
            }
            return Ok(());
        }

        let mut stages: Vec<SvyStage> = Vec::with_capacity(stage_strs.len());
        let mut vce: Option<String> = None;
        let mut singleunit: Option<String> = None;
        let mut dof: Option<f64> = None;
        let mut wtype: Option<String> = None;
        let mut stage0_used_bracket = false;
        let last_idx = stage_strs.len().saturating_sub(1);

        for (si, seg) in stage_strs.iter().enumerate() {
            let (s_main, s_opts) = split_comma(seg);
            let (su_part, weight_spec) = split_weight_clause(s_main)?;
            let su_tok = split_names(&su_part)
                .into_iter()
                .next()
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| "_n".to_string());
            let mut st_weight: Option<String> = None;
            if let Some((wk, w)) = weight_spec {
                let wt = match wk {
                    WeightKind::PWeight => "pweight",
                    WeightKind::FWeight => "fweight",
                    WeightKind::AWeight => "aweight",
                    WeightKind::IWeight => "iweight",
                };
                if si == 0 {
                    wtype = Some(wt.to_string());
                    stage0_used_bracket = true;
                }
                st_weight = Some(w);
            }
            let mut st_strata: Option<String> = None;
            let mut st_fpc: Option<String> = None;
            let allow_global = si == 0 || si == last_idx;
            for opt in split_option_tokens(s_opts) {
                if let Some(inner) = parse_paren_option(&opt, &["strata", "strat", "str"]) {
                    let s = inner.trim();
                    if !s.is_empty() {
                        st_strata = Some(s.to_string());
                    }
                } else if let Some(inner) = parse_paren_option(&opt, &["weight", "pw", "pweight"]) {
                    let s = inner.trim();
                    if !s.is_empty() {
                        st_weight = Some(s.to_string());
                        if si == 0 {
                            wtype = Some("pweight".to_string());
                            stage0_used_bracket = false;
                        }
                    }
                } else if let Some(inner) = parse_paren_option(&opt, &["fpc"]) {
                    let s = inner.trim();
                    if !s.is_empty() {
                        st_fpc = Some(s.to_string());
                    }
                } else if allow_global {
                    if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                        let s = inner.trim().to_ascii_lowercase();
                        if !s.is_empty() {
                            vce = Some(s);
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["singleunit", "single"]) {
                        let s = inner.trim().to_ascii_lowercase();
                        if !s.is_empty() {
                            singleunit = Some(s);
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["dof"]) {
                        dof = inner.trim().parse::<f64>().ok();
                    } else if parse_paren_option(&opt, &["poststrata", "postweight"]).is_some() {
                        // accepted
                    } else {
                        return Err(format!("svyset option is not implemented: {opt}"));
                    }
                } else {
                    return Err(format!("svyset stage-{} option is not implemented: {opt}", si + 1));
                }
            }
            stages.push(SvyStage {
                su: su_tok,
                strata: st_strata,
                fpc: st_fpc,
                weight: st_weight,
            });
        }
        let psu = stages.first().map(|s| s.su.clone()).filter(|s| !s.is_empty());
        let strata = stages.first().and_then(|s| s.strata.clone());
        let fpc = stages.first().and_then(|s| s.fpc.clone());
        let pweight = stages.first().and_then(|s| s.weight.clone());
        let any_later_weight = stages.iter().skip(1).any(|s| s.weight.is_some());
        let pweight_is_overall = stage0_used_bracket && stages.len() >= 2 && !any_later_weight;
        if !quiet {
            println!(
                "Survey design set: psu = {}, strata = {}, pweight = {}",
                psu.as_deref().unwrap_or("_n"),
                strata.as_deref().unwrap_or("<one>"),
                pweight.as_deref().unwrap_or("<none>")
            );
        }
        self.svy_design = Some(SvyDesign {
            psu,
            strata,
            pweight,
            wtype,
            fpc,
            vce,
            singleunit,
            dof,
            stages,
            pweight_is_overall,
        });
        // Populate r() to match Stata svyset
        self.exec_svyset("", true)
    }

    pub(super) fn exec_svmat(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let tokens = split_names(main.trim());
        if tokens.is_empty() {
            return Err("svmat requires a matrix name".to_string());
        }
        let (storage_type, mat_name) = if is_type_name(&tokens[0]) && tokens.len() >= 2 {
            (storage_type_from_name(Some(&tokens[0]))?, tokens[1].as_str())
        } else {
            (self.default_type, tokens[0].as_str())
        };
        let mut names_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["names", "name", "n"]) {
                names_opt = Some(inner.trim().to_string());
            } else {
                return Err(format!("svmat option is not implemented: {opt}"));
            }
        }
        let mat = resolve_matrix(
            mat_name,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| format!("matrix {mat_name} not found"))?;
        let ds = self.dataset.get_or_insert_with(|| Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: Vec::new(),
            rows: Vec::new(),
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        let width = ds.variables.len();
        while ds.rows.len() < mat.rows {
            ds.rows.push(vec![Cell::Missing; width]);
        }
        let n_rows = ds.rows.len();
        for c in 0..mat.cols {
            let var_name = match names_opt.as_deref() {
                Some("col") => mat
                    .col_names
                    .get(c)
                    .cloned()
                    .unwrap_or_else(|| format!("{mat_name}{}", c + 1)),
                Some("eqcol") => {
                    let eq = mat.col_eqs.get(c).map(String::as_str).unwrap_or("");
                    let cn = mat.col_names.get(c).map(String::as_str).unwrap_or("");
                    if !eq.is_empty() && eq != "_" {
                        format!("{eq}{cn}")
                    } else {
                        cn.to_string()
                    }
                }
                Some("matcol") => {
                    let cn = mat.col_names.get(c).map(String::as_str).unwrap_or("");
                    format!("{mat_name}{cn}")
                }
                Some(stub) => format!("{stub}{}", c + 1),
                None => format!("{mat_name}{}", c + 1),
            };
            let mut vals = vec![Cell::Missing; n_rows];
            for (r, cell) in vals.iter_mut().enumerate().take(mat.rows) {
                let v = mat.data[r * mat.cols + c];
                *cell = crate::matrix::mat_f64_to_cell(v);
            }
            ds.add_variable(var_name, storage_type, vals)?;
        }
        Ok(())
    }

    /// `[P] mkmat varlist [if] [in] [, matrix(name) nomissing rownames(varname)]`
    pub(super) fn exec_mkmat(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let mut mat_name: Option<String> = None;
        let mut nomissing = false;
        let mut rownames_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["matrix", "mat"]) {
                mat_name = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("nomissing") || opt.eq_ignore_ascii_case("nomiss") {
                nomissing = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rownames", "rowname"]) {
                rownames_var = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("mkmat option is not implemented: {opt}")));
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cols = expand_varlist_columns(ds, varlist_raw.trim())?;
        if cols.is_empty() {
            return Err(rc_err(100, "mkmat requires a varlist"));
        }
        let var_names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        let mask = self.selected_mask(ds, &qualifiers)?;
        let rn_col = match &rownames_var {
            Some(rn) => Some(ds.column_index(rn)?),
            None => None,
        };
        let mut kept_rows = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if nomissing && cols.iter().any(|&c| ds.rows[r][c].as_number().is_none()) {
                continue;
            }
            kept_rows.push(r);
        }
        let nr = kept_rows.len();
        let nc = cols.len();
        let mut row_names: Vec<String> = Vec::with_capacity(nr);
        for (idx, &r) in kept_rows.iter().enumerate() {
            if let Some(rc) = rn_col {
                row_names.push(format_cell_for_display(&ds.rows[r][rc]));
            } else {
                row_names.push(format!("r{}", idx + 1));
            }
        }
        if let Some(mname) = mat_name {
            let mut data = Vec::with_capacity(nr * nc);
            for &r in &kept_rows {
                for &c in &cols {
                    data.push(ds.rows[r][c].as_number().unwrap_or(f64::NAN));
                }
            }
            let mat = StataMatrix {
                rows: nr,
                cols: nc,
                data,
                row_names,
                col_names: var_names,
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); nc],
            };
            self.matrices.insert(mname, mat);
        } else {
            for (ci, vname) in var_names.into_iter().enumerate() {
                let c = cols[ci];
                let data: Vec<f64> = kept_rows
                    .iter()
                    .map(|&r| ds.rows[r][c].as_number().unwrap_or(f64::NAN))
                    .collect();
                let mat = StataMatrix {
                    rows: nr,
                    cols: 1,
                    data,
                    row_names: row_names.clone(),
                    col_names: vec![vname.clone()],
                    row_eqs: vec![String::new(); nr],
                    col_eqs: vec![String::new()],
                };
                self.matrices.insert(vname, mat);
            }
        }
        Ok(())
    }

    /// `[D] putmata varlist | X=(varlist) ... [if] [in] [, replace view omitmissing]`
    pub(super) fn exec_putmata(&mut self, rest: &str) -> Result<(), String> {
        use std::cell::RefCell;
        use std::rc::Rc;
        let (main, options) = split_comma(rest);
        let (spec_raw, qualifiers) = split_qualifiers(main)?;
        let mut replace = false;
        let mut omitmissing = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("omitmissing") || opt.eq_ignore_ascii_case("omit") {
                omitmissing = true;
            } else if opt.eq_ignore_ascii_case("view") {
                // accepted: materialized copy in Dodo
            } else {
                return Err(rc_err(198, format!("putmata option is not implemented: {opt}")));
            }
        }
        // Parse specs: either `M=(varlist)` / `M = (varlist)` or bare `varname` / `varlist`.
        // Inside `(...)`, numeric literals like `1` produce a constant column.
        enum PutCol {
            Col(usize),
            Const(f64),
        }
        let mut specs: Vec<(String, Vec<PutCol>)> = Vec::new();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let s = spec_raw.trim();
        let bytes = s.as_bytes();
        let mut i = 0usize;
        while i < bytes.len() {
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i >= bytes.len() {
                break;
            }
            let start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'=' {
                i += 1;
            }
            let tok = s[start..i].trim();
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i < bytes.len() && bytes[i] == b'=' {
                i += 1;
                while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                if i < bytes.len() && bytes[i] == b'(' {
                    i += 1;
                    let inner_start = i;
                    let mut depth = 1usize;
                    while i < bytes.len() && depth > 0 {
                        if bytes[i] == b'(' {
                            depth += 1;
                        } else if bytes[i] == b')' {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        i += 1;
                    }
                    let inner = &s[inner_start..i];
                    if i < bytes.len() && bytes[i] == b')' {
                        i += 1;
                    }
                    let mut cols: Vec<PutCol> = Vec::new();
                    for part in inner.split_whitespace() {
                        if let Ok(num) = part.parse::<f64>() {
                            if num.is_finite() {
                                cols.push(PutCol::Const(num));
                                continue;
                            }
                        }
                        for c in expand_varlist_columns(ds, part)? {
                            cols.push(PutCol::Col(c));
                        }
                    }
                    specs.push((tok.to_string(), cols));
                } else {
                    let rhs_start = i;
                    while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                        i += 1;
                    }
                    let rhs = s[rhs_start..i].trim();
                    let cols = expand_varlist_columns(ds, rhs)?
                        .into_iter()
                        .map(PutCol::Col)
                        .collect();
                    specs.push((tok.to_string(), cols));
                }
            } else if !tok.is_empty() {
                let cols = expand_varlist_columns(ds, tok)?;
                for c in cols {
                    let vname = ds.variables[c].name.clone();
                    specs.push((vname, vec![PutCol::Col(c)]));
                }
            }
        }
        if specs.is_empty() {
            return Err(rc_err(100, "putmata requires variable or matrix specifications"));
        }
        if !replace {
            if let Some(mata) = self.mata.as_ref() {
                for (mname, _) in &specs {
                    if mata.globals.contains_key(mname) {
                        return Err(rc_err(110, format!("Mata matrix {mname} already exists; specify replace")));
                    }
                }
            }
        }
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut all_cols: Vec<usize> = Vec::new();
        let mut resolved: Vec<(String, Vec<PutCol>, bool)> = Vec::new();
        for (mname, cols) in specs {
            let is_str = cols.iter().any(|pc| match pc {
                PutCol::Col(ci) => matches!(
                    ds.variables[*ci].storage_type,
                    VariableType::FixedString(_) | VariableType::LongString
                ),
                PutCol::Const(_) => false,
            });
            for pc in &cols {
                if let PutCol::Col(ci) = pc {
                    all_cols.push(*ci);
                }
            }
            resolved.push((mname, cols, is_str));
        }
        let mut kept_rows = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if omitmissing
                && all_cols.iter().any(|&c| match &ds.rows[r][c] {
                    Cell::Missing | Cell::ExtendedMissing(_) => true,
                    Cell::String(st) => st.is_empty(),
                    Cell::Number(x) => !x.is_finite(),
                })
            {
                continue;
            }
            kept_rows.push(r);
        }
        let nr = kept_rows.len();
        let mut built: Vec<(String, crate::mata::Value)> = Vec::with_capacity(resolved.len());
        for (mname, cols, is_str) in resolved {
            let nc = cols.len();
            let val = if is_str {
                let mut d = Vec::with_capacity(nr * nc);
                for &r in &kept_rows {
                    for pc in &cols {
                        d.push(match pc {
                            PutCol::Col(c) => match &ds.rows[r][*c] {
                                Cell::String(st) => st.clone(),
                                other => format_cell_for_display(other),
                            },
                            PutCol::Const(v) => format_stata_number(*v),
                        });
                    }
                }
                crate::mata::Value::Str(crate::mata::SMat { r: nr, c: nc, d })
            } else {
                let mut d = Vec::with_capacity(nr * nc);
                for &r in &kept_rows {
                    for pc in &cols {
                        d.push(match pc {
                            PutCol::Col(c) => ds.rows[r][*c].as_number().unwrap_or(crate::mata::MISSING),
                            PutCol::Const(v) => *v,
                        });
                    }
                }
                crate::mata::Value::Real(crate::mata::Mat { r: nr, c: nc, d })
            };
            built.push((mname, val));
        }
        let mata = self.mata.get_or_insert_with(crate::mata::Mata::default);
        for (mname, val) in built {
            mata.globals.insert(mname, Rc::new(RefCell::new(val)));
        }
        Ok(())
    }

    /// `[D] getmata newvar = matname | varlist [, force replace double]`
    pub(super) fn exec_getmata(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut force = false;
        let mut replace = false;
        let mut double_storage = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("double") {
                double_storage = true;
            } else if parse_paren_option(&opt, &["id"]).is_some()
                || opt.eq_ignore_ascii_case("update")
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("getmata option is not implemented: {opt}")));
            }
        }
        // Parse specs: `(v1 v2 ...)=mat`, `(stub*)=mat`, `newvar = matname`, or bare `matname`.
        let mut specs: Vec<(Vec<String>, String)> = Vec::new();
        let s = main.trim();
        let bytes = s.as_bytes();
        let mut i = 0usize;
        while i < bytes.len() {
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i >= bytes.len() {
                break;
            }
            let lhs_vars: Vec<String> = if bytes[i] == b'(' {
                i += 1;
                let start = i;
                while i < bytes.len() && bytes[i] != b')' {
                    i += 1;
                }
                let inner = s[start..i].trim();
                if i < bytes.len() && bytes[i] == b')' {
                    i += 1;
                }
                split_names(inner)
            } else {
                let start = i;
                while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'=' {
                    i += 1;
                }
                let tok = s[start..i].trim();
                if tok.is_empty() {
                    Vec::new()
                } else {
                    vec![tok.to_string()]
                }
            };
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i < bytes.len() && bytes[i] == b'=' {
                i += 1;
                while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                let rstart = i;
                while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                let rhs = s[rstart..i].trim().to_string();
                if !lhs_vars.is_empty() && !rhs.is_empty() {
                    specs.push((lhs_vars, rhs));
                }
            } else if lhs_vars.len() == 1 {
                let name = lhs_vars[0].clone();
                specs.push((vec![name.clone()], name));
            }
        }
        if specs.is_empty() {
            return Err(rc_err(100, "getmata requires variable/matrix specifications"));
        }
        let mut resolved: Vec<(String, crate::mata::Value)> = Vec::new();
        {
            let mata = self
                .mata
                .as_ref()
                .ok_or_else(|| rc_err(111, "Mata matrix not found"))?;
            for (lhs_vars, mname) in specs {
                let val = mata
                    .globals
                    .get(&mname)
                    .ok_or_else(|| rc_err(111, format!("Mata matrix {mname} not found")))?
                    .borrow()
                    .clone();
                let ncols = match &val {
                    crate::mata::Value::Real(m) => m.c,
                    crate::mata::Value::Str(m) => m.c,
                    _ => 1,
                };
                let target_names: Vec<String> = if lhs_vars.len() == 1 && lhs_vars[0].ends_with('*')
                {
                    let stub = lhs_vars[0].trim_end_matches('*');
                    (1..=ncols).map(|c| format!("{stub}{c}")).collect()
                } else {
                    lhs_vars
                };
                if target_names.len() == 1 {
                    resolved.push((target_names[0].clone(), val));
                } else {
                    for (col_idx, vname) in target_names.into_iter().enumerate() {
                        match &val {
                            crate::mata::Value::Real(m) => {
                                let mut col_d = Vec::with_capacity(m.r);
                                for r in 0..m.r {
                                    col_d.push(if col_idx < m.c {
                                        m.at(r, col_idx)
                                    } else {
                                        f64::NAN
                                    });
                                }
                                resolved.push((
                                    vname,
                                    crate::mata::Value::Real(crate::mata::Mat {
                                        r: m.r,
                                        c: 1,
                                        d: col_d,
                                    }),
                                ));
                            }
                            crate::mata::Value::Str(m) => {
                                let mut col_d = Vec::with_capacity(m.r);
                                for r in 0..m.r {
                                    col_d.push(if col_idx < m.c {
                                        m.d[r * m.c + col_idx].clone()
                                    } else {
                                        String::new()
                                    });
                                }
                                resolved.push((
                                    vname,
                                    crate::mata::Value::Str(crate::mata::SMat {
                                        r: m.r,
                                        c: 1,
                                        d: col_d,
                                    }),
                                ));
                            }
                            other => resolved.push((vname, other.clone())),
                        }
                    }
                }
            }
        }
        let max_rows = resolved
            .iter()
            .map(|(_, v)| match v {
                crate::mata::Value::Real(m) => m.r,
                crate::mata::Value::Str(m) => m.r,
                _ => 0,
            })
            .max()
            .unwrap_or(0);
        let ds = self.dataset.get_or_insert_with(|| Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: Vec::new(),
            rows: Vec::new(),
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        let cur_n = ds.row_count();
        if cur_n != max_rows && !force && cur_n != 0 {
            return Err(rc_err(
                459,
                format!("getmata: matrix rows ({max_rows}) differ from _N ({cur_n}); specify force"),
            ));
        }
        let target_n = cur_n.max(max_rows);
        if target_n > cur_n {
            let blank_row: Vec<Cell> = ds
                .variables
                .iter()
                .map(|v| match v.storage_type {
                    VariableType::FixedString(_) | VariableType::LongString => {
                        Cell::String(String::new())
                    }
                    _ => Cell::Missing,
                })
                .collect();
            while ds.rows.len() < target_n {
                ds.rows.push(blank_row.clone());
            }
        }
        let stype = if double_storage || self.default_type == VariableType::Double {
            VariableType::Double
        } else {
            VariableType::Float
        };
        for (vname, val) in resolved {
            if replace && ds.column_index(&vname).is_ok() {
                let _ = ds.drop_variable(&vname);
            }
            match val {
                crate::mata::Value::Real(m) => {
                    if m.c <= 1 {
                        let mut col = vec![Cell::Missing; target_n];
                        for (r, slot) in col.iter_mut().enumerate().take(m.r) {
                            let x = m.d[r];
                            if !crate::mata::is_miss(x) && x.is_finite() {
                                *slot = Cell::Number(x);
                            }
                        }
                        ds.add_variable(vname, stype, col)?;
                    } else {
                        for c in 0..m.c {
                            let cname = format!("{vname}{}", c + 1);
                            if replace && ds.column_index(&cname).is_ok() {
                                let _ = ds.drop_variable(&cname);
                            }
                            let mut col = vec![Cell::Missing; target_n];
                            for (r, slot) in col.iter_mut().enumerate().take(m.r) {
                                let x = m.d[r * m.c + c];
                                if !crate::mata::is_miss(x) && x.is_finite() {
                                    *slot = Cell::Number(x);
                                }
                            }
                            ds.add_variable(cname, stype, col)?;
                        }
                    }
                }
                crate::mata::Value::Str(m) => {
                    let mut col = vec![Cell::String(String::new()); target_n];
                    let mut max_len = 1usize;
                    for (r, slot) in col.iter_mut().enumerate().take(m.r) {
                        let s = m.d[r * m.c].clone();
                        max_len = max_len.max(s.len());
                        *slot = Cell::String(s);
                    }
                    let st = VariableType::FixedString(max_len.min(2045) as u16);
                    ds.add_variable(vname, st, col)?;
                }
                _ => return Err(rc_err(198, format!("getmata: unsupported matrix type for {vname}"))),
            }
        }
        Ok(())
    }

    pub(super) fn exec_unab(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut min_vars: usize = 1;
        let mut max_vars: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["min"]) {
                if let Ok(v) = inner.trim().parse::<usize>() {
                    min_vars = v;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["max"]) {
                if let Ok(v) = inner.trim().parse::<usize>() {
                    max_vars = Some(v);
                }
            }
        }
        let (lmac, varlist) = main
            .split_once(':')
            .ok_or_else(|| "unab requires syntax: unab lmacname : varlist".to_string())?;
        let lmac = lmac.trim();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, varlist.trim())?;
        if cols.len() < min_vars {
            return Err(crate::errors::rc_err(
                111,
                format!("variable {} not found", varlist.trim()),
            ));
        }
        if let Some(mx) = max_vars {
            if cols.len() > mx {
                return Err(crate::errors::rc_err(103, "too many variables specified"));
            }
        }
        let names: Vec<String> = cols
            .into_iter()
            .map(|c| ds.variables[c].name.clone())
            .collect();
        self.locals.insert(lmac.to_string(), names.join(" "));
        Ok(())
    }

    pub(super) fn exec_svy(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let design = self.svy_design.clone();
        self.exec_svy_inner(rest, quiet)?;
        // The svy prefix stores the weight metadata of the declared survey design.
        // Downstream programs, such as DASP's clorenz, read e(wvar) after svy: total.
        if let Some(design) = design {
            self.e_results.remove("wvar");
            self.e_results.remove("wtype");
            self.e_results.remove("wexp");
            if let Some(weight) = design.pweight {
                let canonical = self
                    .dataset
                    .as_ref()
                    .and_then(|ds| ds.column_index(&weight).ok().map(|c| ds.variables[c].name.clone()))
                    .unwrap_or(weight);
                self.e_results
                    .insert("wvar".to_string(), Cell::String(canonical.clone()));
                let wtype = design.wtype.unwrap_or_else(|| "pweight".to_string());
                self.e_results
                    .insert("wtype".to_string(), Cell::String(wtype));
                self.e_results
                    .insert("wexp".to_string(), Cell::String(format!("= {canonical}")));
            }
        }
        Ok(())
    }

    fn exec_svy_inner(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let design = self
            .svy_design
            .clone()
            .ok_or_else(|| "data not set up for svy, use svyset".to_string())?;
        let (prefix_part, after_colon) = {
            let t = rest.trim();
            let (first_tok, _) = split_word(t);
            let fl = first_tok.to_ascii_lowercase();
            if matches!(
                fl.as_str(),
                "fmm"
                    | "fmm:"
                    | "fmm,"
                    | "sem"
                    | "sem,"
                    | "gsem"
                    | "gsem,"
                    | "meglm"
                    | "melogit"
                    | "meqrlogit"
                    | "meprobit"
                    | "mecloglog"
                    | "meologit"
                    | "meoprobit"
                    | "mepoisson"
                    | "meqrpoisson"
                    | "menbreg"
                    | "metobit"
                    | "meintreg"
                    | "mestreg"
                    | "mixed"
                    | "xtmixed"
                    | "menl"
                    | "ratio"
            ) {
                ("", t)
            } else {
                // Find the prefix separator `:` outside parentheses (so `myrat: y/x` inside
                // `ratio (myrat: y/x)` is not mistaken for the svy prefix colon).
                let mut depth = 0usize;
                let mut colon_pos = None;
                for (i, ch) in t.char_indices() {
                    match ch {
                        '(' => depth += 1,
                        ')' => depth = depth.saturating_sub(1),
                        ':' if depth == 0 => {
                            colon_pos = Some(i);
                            break;
                        }
                        _ => {}
                    }
                }
                match colon_pos {
                    Some(i) => (t[..i].trim(), t[i + 1..].trim()),
                    None => ("", t),
                }
            }
        };

        // Parse optional svy prefix options, e.g. subpop(varname [if exp]) or or/eform
        let mut subpop_expr: Option<String> = None;
        let mut prefix_or = false;
        if !prefix_part.is_empty() {
            let p_opts = prefix_part
                .split_once(',')
                .map(|(_, o)| o)
                .unwrap_or(prefix_part);
            for opt in split_option_tokens(p_opts) {
                if let Some(inner) = parse_paren_option(&opt, &["subpop", "sub"]) {
                    subpop_expr = Some(inner.trim().to_string());
                } else if opt.eq_ignore_ascii_case("or") {
                    prefix_or = true;
                }
            }
        }

        let compute_subpop = |interp: &Interpreter,
                              ds: &Dataset,
                              base_mask: &mut [bool]|
         -> Result<Option<Vec<bool>>, String> {
            let Some(ref expr) = subpop_expr else {
                return Ok(None);
            };
            // Parse "[varname] [if exp]"
            let (var_part, if_part) = if let Some(rest_if) = expr.strip_prefix("if ") {
                ("", Some(rest_if.trim()))
            } else if let Some(idx) = expr.find(" if ") {
                (expr[..idx].trim(), Some(expr[idx + 4..].trim()))
            } else {
                (expr.trim(), None)
            };
            let var_col = if !var_part.is_empty() {
                Some(ds.column_index(var_part)?)
            } else {
                None
            };
            let if_mask = if let Some(cond) = if_part {
                let q = Qualifiers {
                    condition: Some(cond.to_string()),
                    in_range: None,
                };
                Some(interp.selected_mask(ds, &q)?)
            } else {
                None
            };
            let mut sm = vec![false; ds.row_count()];
            for r in 0..ds.row_count() {
                if !base_mask[r] {
                    continue;
                }
                let mut in_sub = true;
                if let Some(vc) = var_col {
                    match ds.rows[r][vc].as_number() {
                        Some(v) => {
                            if v == 0.0 {
                                in_sub = false;
                            }
                        }
                        None => {
                            // Missing subpop indicator omits the observation from estimation entirely
                            base_mask[r] = false;
                            continue;
                        }
                    }
                }
                if let Some(ref im) = if_mask {
                    if !im[r] {
                        in_sub = false;
                    }
                }
                sm[r] = in_sub;
            }
            Ok(Some(sm))
        };

        let (subcmd, subrest) = split_word(after_colon);
        let low = subcmd.to_ascii_lowercase();
        if low == "menl" {
            return Err(rc_err(119, "menl is not supported by svy"));
        }
        if let Some(me_cmd) = match low.as_str() {
            "mixed" | "xtmixed" => Some(crate::me::MeCommand::Mixed),
            "meglm" => Some(crate::me::MeCommand::Meglm),
            "melogit" | "meqrlogit" => Some(crate::me::MeCommand::Melogit),
            "meprobit" => Some(crate::me::MeCommand::Meprobit),
            "mecloglog" => Some(crate::me::MeCommand::Mecloglog),
            "meologit" => Some(crate::me::MeCommand::Meologit),
            "meoprobit" => Some(crate::me::MeCommand::Meoprobit),
            "mepoisson" | "meqrpoisson" => Some(crate::me::MeCommand::Mepoisson),
            "menbreg" => Some(crate::me::MeCommand::Menbreg),
            "metobit" => Some(crate::me::MeCommand::Metobit),
            "meintreg" => Some(crate::me::MeCommand::Meintreg),
            "mestreg" => Some(crate::me::MeCommand::Mestreg),
            _ => None,
        } {
            let sm = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut mask = vec![true; ds.row_count()];
                compute_subpop(self, ds, &mut mask)?
            };
            return self.exec_me_svy(
                me_cmd,
                subrest,
                design.psu.as_deref(),
                design.strata.as_deref(),
                design.pweight.as_deref(),
                &design.stages,
                design.pweight_is_overall,
                sm.as_deref(),
                quiet,
            );
        }
        // For non-ME svy: commands, combine all multistage weights into a temporary column
        // and clean it up unconditionally after dispatch.
        const TEMP_SVY_PW: &str = "__dodo_svy_pw_comb";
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
        let (eff_pw_name, added_temp_pw, orig_pw_label): (Option<String>, bool, Option<String>) =
            if stage_weights.len() > 1 {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut cols = Vec::with_capacity(stage_weights.len());
                for wn in &stage_weights {
                    cols.push(ds.column_index(wn)?);
                }
                let col_vals: Vec<Cell> = ds
                    .rows
                    .iter()
                    .map(|row| {
                        let mut prod = 1.0_f64;
                        for &c in &cols {
                            match row[c].as_number() {
                                Some(v) if v.is_finite() && v >= 0.0 => prod *= v,
                                _ => return Cell::Missing,
                            }
                        }
                        Cell::Number(prod)
                    })
                    .collect();
                ds.variables.push(VariableMeta {
                    name: TEMP_SVY_PW.to_string(),
                    storage_type: VariableType::Double,
                    format: "%10.0g".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                for (r, cell) in col_vals.into_iter().enumerate() {
                    ds.rows[r].push(cell);
                }
                (
                    Some(TEMP_SVY_PW.to_string()),
                    true,
                    Some(stage_weights.join("*")),
                )
            } else if let Some(single) = stage_weights.into_iter().next() {
                (Some(single.clone()), false, Some(single))
            } else {
                (None, false, None)
            };
        let eff_pw_ref = eff_pw_name.as_deref();
        let dispatch_res: Result<(), String> = (|| {
        if low == "irt" {
            let sm = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut mask = vec![true; ds.row_count()];
                compute_subpop(self, ds, &mut mask)?
            };
            return self.exec_irt_svy(
                subrest,
                design.psu.as_deref(),
                design.strata.as_deref(),
                eff_pw_ref,
                sm.as_deref(),
                quiet,
            );
        }
        if matches!(low.as_str(), "sem" | "sem,") {
            let sem_rest = if low == "sem," {
                format!(", {subrest}")
            } else {
                subrest.to_string()
            };
            let (subpop_base, sm_opt) = if subpop_expr.is_some() {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut base = vec![true; ds.row_count()];
                let sm = compute_subpop(self, ds, &mut base)?;
                (Some(base), sm)
            } else {
                (None, None)
            };
            return self.exec_sem_with_svy(
                &sem_rest,
                true,
                design.psu.as_deref(),
                design.strata.as_deref(),
                eff_pw_ref,
                subpop_base.as_deref(),
                sm_opt.as_deref(),
                quiet,
            );
        }
        if matches!(low.as_str(), "gsem" | "gsem,") {
            let gsem_rest = if low == "gsem," {
                format!(", {subrest}")
            } else {
                subrest.to_string()
            };
            let (subpop_base, sm_opt) = if subpop_expr.is_some() {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut base = vec![true; ds.row_count()];
                let sm = compute_subpop(self, ds, &mut base)?;
                (Some(base), sm)
            } else {
                (None, None)
            };
            return self.exec_gsem_with_svy(
                &gsem_rest,
                true,
                design.psu.as_deref(),
                design.strata.as_deref(),
                eff_pw_ref,
                subpop_base.as_deref(),
                sm_opt.as_deref(),
                quiet,
            );
        }
        if matches!(low.as_str(), "fmm" | "fmm:" | "fmm,") {
            let fmm_rest = if low == "fmm:" {
                format!(": {subrest}")
            } else if low == "fmm," {
                format!(", {subrest}")
            } else {
                subrest.to_string()
            };
            let (subpop_base, sm_opt) = if subpop_expr.is_some() {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut base = vec![true; ds.row_count()];
                let sm = compute_subpop(self, ds, &mut base)?;
                (Some(base), sm)
            } else {
                (None, None)
            };
            return self.exec_fmm_svy(
                &fmm_rest,
                design.psu.as_deref(),
                design.strata.as_deref(),
                eff_pw_ref,
                subpop_base.as_deref(),
                sm_opt.as_deref(),
                quiet,
            );
        }
        if matches!(low.as_str(), "regress" | "reg" | "regr" | "regre" | "regres") {
            let (main, _opts) = split_comma(subrest);
            let (varlist_str, qualifiers) = split_qualifiers(main)?;
            let tokens = split_names(&varlist_str);
            let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                return Err("svy: regress requires a dependent variable".to_string());
            };
            let (fitted, n_strata, n_psu, pop_size) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut mask = self.selected_mask(ds, &qualifiers)?;
                let sm = compute_subpop(self, ds, &mut mask)?;
                crate::regression::fit_svy_regress(
                    ds,
                    depvar,
                    rhs_tokens,
                    &mask,
                    sm.as_deref(),
                    design.psu.as_deref(),
                    design.strata.as_deref(),
                    eff_pw_ref,
                )?
            };
            if !quiet {
                println!(
                    "Survey: Linear regression   Strata = {n_strata}, PSUs = {n_psu}, Obs = {}, Pop = {pop_size:.0}, R2 = {:.4}",
                    fitted.n_obs, fitted.r2
                );
                for (i, name) in fitted.term_names.iter().enumerate() {
                    println!("  {:14} | {:11.7}  {:10.7}", name, fitted.coefs[i], fitted.ses[i]);
                }
                let ci = fitted.coefs.len() - 1;
                println!("  {:14} | {:11.7}  {:10.7}", "_cons", fitted.coefs[ci], fitted.ses[ci]);
            }
            let mut pnames = fitted.term_names.clone();
            pnames.push("_cons".to_string());
            let k = fitted.coefs.len();
            let df_r = (n_psu.saturating_sub(n_strata)).max(1) as f64;
            let tcrit = crate::regression::t_inv_cdf(0.975, df_r);
            let mut b_mat = crate::matrix::StataMatrix::new(1, k, fitted.coefs.clone());
            b_mat.row_names = vec!["y1".to_string()];
            b_mat.col_names = pnames.clone();
            let mut v_data = vec![0.0_f64; k * k];
            let mut rt_data = vec![f64::NAN; 6 * k];
            for j in 0..k {
                let b = fitted.coefs[j];
                let se = fitted.ses[j];
                if j < fitted.vcov.len() {
                    for c in 0..k.min(fitted.vcov[j].len()) {
                        v_data[j * k + c] = fitted.vcov[j][c];
                    }
                } else if se.is_finite() {
                    v_data[j * k + j] = se * se;
                }
                let t = if se.is_finite() && se > 0.0 { b / se } else { f64::NAN };
                let p = if t.is_finite() {
                    crate::regression::t_two_sided_p(t.abs(), df_r)
                } else {
                    f64::NAN
                };
                let lb = if se.is_finite() { b - tcrit * se } else { f64::NAN };
                let ub = if se.is_finite() { b + tcrit * se } else { f64::NAN };
                rt_data[j] = b;
                rt_data[k + j] = se;
                rt_data[2 * k + j] = t;
                rt_data[3 * k + j] = p;
                rt_data[4 * k + j] = lb;
                rt_data[5 * k + j] = ub;
            }
            let mut v_mat = crate::matrix::StataMatrix::new(k, k, v_data);
            v_mat.row_names = pnames.clone();
            v_mat.col_names = pnames.clone();
            let mut r_table = crate::matrix::StataMatrix::new(6, k, rt_data);
            r_table.row_names = vec![
                "b".to_string(),
                "se".to_string(),
                "t".to_string(),
                "pvalue".to_string(),
                "ll".to_string(),
                "ul".to_string(),
            ];
            r_table.col_names = pnames;
            self.e_results = fitted.to_e_results();
            self.e_results
                .insert("prefix".to_string(), Cell::String("svy".to_string()));
            self.e_results
                .insert("N_strata".to_string(), Cell::Number(n_strata as f64));
            self.e_results
                .insert("N_psu".to_string(), Cell::Number(n_psu as f64));
            self.e_results
                .insert("N_pop".to_string(), Cell::Number(pop_size));
            self.b_coefs = Some(fitted.coef_map());
            self.se_coefs = Some(fitted.se_map());
            self.store_fitted_regression(fitted);
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
            self.r_matrices.insert("table".to_string(), r_table);
            Ok(())
        } else if matches!(
            low.as_str(),
            "logit" | "logistic" | "probit" | "poisson" | "pois" | "poiss" | "poisso"
        ) {
            let (main, sub_opts) = split_comma(subrest);
            let sub_or = split_option_tokens(sub_opts)
                .iter()
                .any(|o| o.eq_ignore_ascii_case("or"));
            let (varlist_str, qualifiers) = split_qualifiers(main)?;
            let tokens = split_names(&varlist_str);
            let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                return Err(format!("svy: {subcmd} requires a dependent variable"));
            };
            let is_logistic = low == "logistic" || (low == "logit" && (prefix_or || sub_or));
            let kind = match low.as_str() {
                "logit" | "logistic" => crate::regression::ModelKind::Logit,
                "probit" => crate::regression::ModelKind::Probit,
                _ => crate::regression::ModelKind::Poisson,
            };
            let (fitted, n_strata, n_psu, pop_size, n_sub, n_subpop) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut mask = self.selected_mask(ds, &qualifiers)?;
                let sm = compute_subpop(self, ds, &mut mask)?;
                crate::regression::fit_svy_mle(
                    ds,
                    depvar,
                    rhs_tokens,
                    &mask,
                    sm.as_deref(),
                    kind,
                    design.psu.as_deref(),
                    design.strata.as_deref(),
                    eff_pw_ref,
                )?
            };
            if !quiet {
                let title = match kind {
                    crate::regression::ModelKind::Logit => "Logistic regression",
                    crate::regression::ModelKind::Probit => "Probit regression",
                    crate::regression::ModelKind::Poisson => "Poisson regression",
                    _ => "Regression",
                };
                println!(
                    "Survey: {title}   Strata = {n_strata}, PSUs = {n_psu}, Obs = {}, Pop = {pop_size:.0}",
                    fitted.n_obs
                );
                if subpop_expr.is_some() {
                    println!("  Subpop obs = {n_sub}, Subpop size = {n_subpop:.0}");
                }
                if is_logistic {
                    let df = n_psu.saturating_sub(n_strata).max(1) as f64;
                    let alpha = 1.0 - self.level / 100.0;
                    let t_crit = crate::regression::t_inv_two_sided(alpha, df);
                    let lvl_txt = if (self.level - self.level.round()).abs() < 1e-9 {
                        format!("{}", self.level.round() as i64)
                    } else {
                        format!("{}", self.level)
                    };
                    println!(
                        "{:>12}   {:>10} {:>10} {:>6} {:>7}    [{lvl_txt}% conf. interval]",
                        depvar, "Odds ratio", "Std. err.", "t", "P>|t|"
                    );
                    let pnames = fitted.param_names();
                    for (i, name) in pnames.iter().enumerate() {
                        let b = fitted.coefs[i];
                        let se_b = fitted.ses[i];
                        let or = b.exp();
                        let se_or = or * se_b;
                        let t_val = if se_b > 0.0 { b / se_b } else { f64::NAN };
                        let p_val = if t_val.is_finite() {
                            crate::regression::t_two_sided_p(t_val.abs(), df)
                        } else {
                            f64::NAN
                        };
                        let lo = (b - t_crit * se_b).exp();
                        let hi = (b + t_crit * se_b).exp();
                        println!(
                            "{name:>12}   {:>10} {:>10} {:>6.2} {:>7.3} {:>11} {:>11}",
                            coef_table::fmt_g(or, 9),
                            coef_table::fmt_g(se_or, 9),
                            t_val,
                            p_val,
                            coef_table::fmt_g(lo, 9),
                            coef_table::fmt_g(hi, 9),
                        );
                    }
                    println!("Note: _cons estimates baseline odds.");
                } else {
                    for (i, name) in fitted.term_names.iter().enumerate() {
                        println!("  {:14} | {:11.7}  {:10.7}", name, fitted.coefs[i], fitted.ses[i]);
                    }
                    let ci = fitted.coefs.len() - 1;
                    println!("  {:14} | {:11.7}  {:10.7}", "_cons", fitted.coefs[ci], fitted.ses[ci]);
                }
            }
            self.e_results = fitted.to_e_results();
            self.e_results
                .insert("prefix".to_string(), Cell::String("svy".to_string()));
            if is_logistic {
                self.e_results
                    .insert("cmd".to_string(), Cell::String("logistic".to_string()));
            }
            self.b_coefs = Some(fitted.coef_map());
            self.se_coefs = Some(fitted.se_map());
            self.store_fitted_regression(fitted);
            Ok(())
        } else if low == "mean" || low == "total" || low == "proportion" || low == "prop" {
            let (main, opts) = split_comma(subrest);
            let (varlist_str, qualifiers) = split_qualifiers(main)?;
            let is_mean = low == "mean";
            let is_prop = low == "proportion" || low == "prop";
            let mut over_spec: Option<String> = None;
            let mut over_out = SvyOverResults {
                level: self.default_level,
                ..Default::default()
            };
            let mut over_nolabel = false;
            {
                let tokens = split_option_tokens(opts);
                let prefix_opts = prefix_part.split_once(',').map(|(_, o)| o).unwrap_or("");
                for opt in split_option_tokens(prefix_opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                        over_out.level = inner.trim().parse::<f64>().map_err(|_| {
                            rc_err(198, format!("invalid level({inner})"))
                        })?;
                        if !(over_out.level > 0.0 && over_out.level < 100.0) {
                            return Err(rc_err(198, format!("invalid level({inner})")));
                        }
                    } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                        over_out.noheader = true;
                    } else if opt.eq_ignore_ascii_case("nolabel") {
                        over_nolabel = true;
                    }
                }
                for opt in &tokens {
                    let name = opt.split('(').next().unwrap_or("").trim().to_ascii_lowercase();
                    if name == "over" {
                        if over_spec.is_some() {
                            return Err(rc_err(198, "option over() not allowed more than once"));
                        }
                        over_spec = Some(parse_paren_option(opt, &["over"]).ok_or_else(|| {
                            rc_err(198, "over() requires a list of variables")
                        })?);
                    } else if let Some(inner) = parse_paren_option(opt, &["level"]) {
                        over_out.level = inner.trim().parse::<f64>().map_err(|_| {
                            rc_err(198, format!("invalid level({inner})"))
                        })?;
                        if !(over_out.level > 0.0 && over_out.level < 100.0) {
                            return Err(rc_err(198, format!("invalid level({inner})")));
                        }
                    } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                        over_out.noheader = true;
                    } else if opt.eq_ignore_ascii_case("nolabel") {
                        over_nolabel = true;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
            }
            let singleunit_mode = design
                .singleunit
                .as_deref()
                .unwrap_or("missing")
                .to_string();
            let (var_names, ests, ses, cov_flat, n_obs, n_strata, n_psu, pop_size, n_sub, n_subpop) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let cols = expand_varlist_columns(ds, &varlist_str)?;
                let over_cols: Vec<usize> = match &over_spec {
                    Some(spec) => expand_varlist_columns(ds, spec)?,
                    None => Vec::new(),
                };
                if over_spec.is_some() && (over_cols.is_empty() || cols.is_empty()) {
                    return Err(rc_err(100, "varlist required"));
                }
                for &c in &over_cols {
                    if matches!(
                        ds.variables[c].storage_type,
                        dta::stata::dta::variable_type::VariableType::FixedString(_)
                            | dta::stata::dta::variable_type::VariableType::LongString
                    ) {
                        return Err(rc_err(
                            109,
                            format!("{}: over() requires numeric variables", ds.variables[c].name),
                        ));
                    }
                }
                let mut mask = self.selected_mask(ds, &qualifiers)?;
                let sm = compute_subpop(self, ds, &mut mask)?;
                let psu_col = match design.psu.as_deref() {
                    Some(v) if v != "_n" => Some(ds.column_index(v)?),
                    _ => None,
                };
                let strata_col = match design.strata.as_deref() {
                    Some(v) => Some(ds.column_index(v)?),
                    None => None,
                };
                let fpc_col = match design.fpc.as_deref() {
                    Some(v) => Some(ds.column_index(v)?),
                    None => None,
                };
                let pw_col = match eff_pw_ref {
                    Some(v) => Some(ds.column_index(v)?),
                    None => None,
                };
                let mut rows_idx = Vec::new();
                let mut ws = Vec::new();
                let mut in_sub_v = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let is_sub = sm.as_ref().map(|m| m[r]).unwrap_or(true);
                    if is_sub && !over_cols.is_empty() {
                        if over_cols.iter().any(|&c| {
                            ds.rows[r][c].is_missing()
                                || matches!(&ds.rows[r][c], Cell::String(v) if v.is_empty())
                        }) {
                            continue;
                        }
                        for &c in &over_cols {
                            match ds.rows[r][c].as_number() {
                                Some(v) if v >= 0.0 && v.fract() == 0.0 => {}
                                Some(_) => return Err(rc_err(
                                    459,
                                    format!("{} must contain nonnegative integer values in over()", ds.variables[c].name),
                                )),
                                None => return Err(rc_err(
                                    109,
                                    format!("{}: over() requires numeric variables", ds.variables[c].name),
                                )),
                            }
                        }
                    }
                    if is_sub && !cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                        continue;
                    }
                    let w = if let Some(wc) = pw_col {
                        match ds.rows[r][wc].as_number() {
                            Some(x) if x >= 0.0 => x,
                            _ => continue,
                        }
                    } else {
                        1.0
                    };
                    if let Some(sc) = strata_col {
                        if ds.rows[r][sc].is_missing() {
                            continue;
                        }
                    }
                    if let Some(pc) = psu_col {
                        if ds.rows[r][pc].is_missing() {
                            continue;
                        }
                    }
                    rows_idx.push(r);
                    ws.push(w);
                    in_sub_v.push(is_sub);
                }
                let pop: f64 = ws.iter().sum();
                let sub_n = in_sub_v.iter().filter(|&&b| b).count();
                let sub_pop: f64 = (0..rows_idx.len())
                    .filter(|&i| in_sub_v[i])
                    .map(|i| ws[i])
                    .sum();

                // Index strata, PSUs, and optional FPC once for joint covariance.
                let mut stratum_ids: HashMap<String, usize> = HashMap::new();
                let mut psu_ids: HashMap<(usize, String), usize> = HashMap::new();
                let mut strata_members: Vec<Vec<usize>> = Vec::new();
                let mut strata_fpc: Vec<Option<f64>> = Vec::new();
                let mut row_psu = Vec::with_capacity(rows_idx.len());
                for &r in &rows_idx {
                    let sk = strata_col
                        .map(|sc| crate::regression::cell_key_string(&ds.rows[r][sc]))
                        .unwrap_or_else(|| "1".to_string());
                    let pk = psu_col
                        .map(|pc| crate::regression::cell_key_string(&ds.rows[r][pc]))
                        .unwrap_or_else(|| r.to_string());
                    let next_s = stratum_ids.len();
                    let sid = *stratum_ids.entry(sk).or_insert(next_s);
                    if sid == strata_members.len() {
                        strata_members.push(Vec::new());
                        let fpc_val = fpc_col.and_then(|fc| ds.rows[r][fc].as_number());
                        strata_fpc.push(fpc_val);
                    }
                    let next_p = psu_ids.len();
                    let pid = *psu_ids.entry((sid, pk)).or_insert(next_p);
                    if pid == next_p {
                        strata_members[sid].push(pid);
                    }
                    row_psu.push(pid);
                }
                let n_st = strata_members.len();
                let n_p = psu_ids.len();

                let mut names = Vec::new();
                let mut ests = Vec::new();
                let mut score_vecs: Vec<Option<Vec<f64>>> = Vec::new();

                if !over_cols.is_empty() {
                    let mut group_map: HashMap<String, usize> = HashMap::new();
                    let mut groups: Vec<usize> = Vec::new();
                    let mut keys = Vec::with_capacity(rows_idx.len());
                    for (i, &r) in rows_idx.iter().enumerate() {
                        let key = svy_over_key(ds, r, &over_cols);
                        if in_sub_v[i] && !group_map.contains_key(&key) {
                            group_map.insert(key.clone(), groups.len());
                            groups.push(r);
                        }
                        keys.push(key);
                    }
                    if groups.is_empty() {
                        return Err(rc_err(2000, "no observations"));
                    }
                    groups.sort_by(|&a, &b| {
                        for &c in &over_cols {
                            let ord = crate::dataset::compare_cells(&ds.rows[a][c], &ds.rows[b][c]);
                            if ord != std::cmp::Ordering::Equal {
                                return ord;
                            }
                        }
                        std::cmp::Ordering::Equal
                    });
                    for (g, &r) in groups.iter().enumerate() {
                        group_map.insert(svy_over_key(ds, r, &over_cols), g);
                    }
                    let assignment: Vec<Option<usize>> = (0..rows_idx.len())
                        .map(|i| if in_sub_v[i] { group_map.get(&keys[i]).copied() } else { None })
                        .collect();
                    let mut group_w = vec![0.0; groups.len()];
                    for i in 0..rows_idx.len() {
                        if let Some(g) = assignment[i] {
                            group_w[g] += ws[i];
                        }
                    }
                    if group_w.iter().any(|&w| w <= 0.0) {
                        return Err(rc_err(2000, "no observations with positive weights in an over() group"));
                    }
                    over_out.vars = over_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
                    over_out.groups = groups.len();
                    let over_header_suffix = over_out.vars.join("#");

                    if is_prop {
                        for &c in &cols {
                            let vname = &ds.variables[c].name;
                            let mut vals: Vec<f64> = Vec::new();
                            for (i, &r) in rows_idx.iter().enumerate() {
                                if assignment[i].is_none() {
                                    continue;
                                }
                                let v = ds.rows[r][c].as_number().unwrap();
                                if !vals.iter().any(|&x| (x - v).abs() < 1e-12) {
                                    vals.push(v);
                                }
                            }
                            vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                            for v in vals {
                                let v_str = if (v - v.round()).abs() < 1e-12 {
                                    format!("{}", v.round() as i64)
                                } else {
                                    format!("{v}")
                                };
                                for (g, &gr) in groups.iter().enumerate() {
                                    let tot_cat: f64 = rows_idx
                                        .iter()
                                        .enumerate()
                                        .filter(|&(i, &r)| {
                                            assignment[i] == Some(g)
                                                && (ds.rows[r][c].as_number().unwrap() - v).abs() < 1e-12
                                        })
                                        .map(|(i, _)| ws[i])
                                        .sum();
                                    let est = tot_cat / group_w[g];
                                    let mut agg = vec![0.0; n_p];
                                    for (i, &r) in rows_idx.iter().enumerate() {
                                        if assignment[i] == Some(g) {
                                            let ind = if (ds.rows[r][c].as_number().unwrap() - v).abs()
                                                < 1e-12
                                            {
                                                1.0
                                            } else {
                                                0.0
                                            };
                                            agg[row_psu[i]] += ws[i] * (ind - est) / group_w[g];
                                        }
                                    }
                                    let levels: Vec<String> = over_cols
                                        .iter()
                                        .map(|&oc| crate::regression::cell_key_string(&ds.rows[gr][oc]))
                                        .collect();
                                    let level_names: Vec<String> = levels
                                        .iter()
                                        .zip(&over_out.vars)
                                        .map(|(l, ov)| format!("{l}.{ov}"))
                                        .collect();
                                    let display: Vec<String> = levels
                                        .iter()
                                        .zip(&over_out.vars)
                                        .map(|(l, ov)| {
                                            if over_nolabel {
                                                l.clone()
                                            } else {
                                                coef_table::lookup_value_label(Some(ds), ov, l)
                                                    .unwrap_or_else(|| l.clone())
                                            }
                                        })
                                        .collect();
                                    names.push(format!("{v_str}.{vname}@{}", level_names.join("#")));
                                    ests.push(est);
                                    over_out.labels.push(display.join("#"));
                                    over_out.headers.push(format!("{v_str}.{vname}@{over_header_suffix}"));
                                    score_vecs.push(Some(agg));
                                }
                            }
                        }
                    } else {
                        for &c in &cols {
                            let vname = &ds.variables[c].name;
                            let mut sums = vec![0.0; groups.len()];
                            for (i, &r) in rows_idx.iter().enumerate() {
                                if let Some(g) = assignment[i] {
                                    sums[g] += ws[i] * ds.rows[r][c].as_number().unwrap();
                                }
                            }
                            for (g, &gr) in groups.iter().enumerate() {
                                let est = if is_mean { sums[g] / group_w[g] } else { sums[g] };
                                let mut agg = vec![0.0; n_p];
                                for (i, &r) in rows_idx.iter().enumerate() {
                                    if assignment[i] == Some(g) {
                                        let y = ds.rows[r][c].as_number().unwrap();
                                        if is_mean {
                                            agg[row_psu[i]] += ws[i] * (y - est) / group_w[g];
                                        } else {
                                            agg[row_psu[i]] += ws[i] * y;
                                        }
                                    }
                                }
                                let levels: Vec<String> = over_cols
                                    .iter()
                                    .map(|&oc| crate::regression::cell_key_string(&ds.rows[gr][oc]))
                                    .collect();
                                let level_names: Vec<String> = levels
                                    .iter()
                                    .zip(&over_out.vars)
                                    .map(|(l, ov)| format!("{l}.{ov}"))
                                    .collect();
                                let display: Vec<String> = levels
                                    .iter()
                                    .zip(&over_out.vars)
                                    .map(|(l, ov)| {
                                        if over_nolabel {
                                            l.clone()
                                        } else {
                                            coef_table::lookup_value_label(Some(ds), ov, l)
                                                .unwrap_or_else(|| l.clone())
                                        }
                                    })
                                    .collect();
                                names.push(format!("c.{vname}@{}", level_names.join("#")));
                                ests.push(est);
                                over_out.labels.push(display.join("#"));
                                over_out.headers.push(format!("c.{vname}@{over_header_suffix}"));
                                score_vecs.push(Some(agg));
                            }
                        }
                    }
                } else if is_prop {
                    for &c in &cols {
                        let vname = &ds.variables[c].name;
                        let mut vals: Vec<f64> = Vec::new();
                        for (i, &r) in rows_idx.iter().enumerate() {
                            if !in_sub_v[i] {
                                continue;
                            }
                            let v = ds.rows[r][c].as_number().unwrap();
                            if !vals.iter().any(|&x| (x - v).abs() < 1e-12) {
                                vals.push(v);
                            }
                        }
                        vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        for v in vals {
                            let tot_cat: f64 = rows_idx
                                .iter()
                                .enumerate()
                                .filter(|&(i, &r)| {
                                    in_sub_v[i]
                                        && (ds.rows[r][c].as_number().unwrap() - v).abs() < 1e-12
                                })
                                .map(|(i, _)| ws[i])
                                .sum();
                            let prop = tot_cat / sub_pop;
                            let mut agg = vec![0.0; n_p];
                            for (i, &r) in rows_idx.iter().enumerate() {
                                if in_sub_v[i] {
                                    let ind = if (ds.rows[r][c].as_number().unwrap() - v).abs()
                                        < 1e-12
                                    {
                                        1.0
                                    } else {
                                        0.0
                                    };
                                    agg[row_psu[i]] += ws[i] * (ind - prop) / sub_pop;
                                }
                            }
                            let v_str = if (v - v.round()).abs() < 1e-12 {
                                format!("{}", v.round() as i64)
                            } else {
                                format!("{v}")
                            };
                            names.push(format!("{v_str}.{vname}"));
                            ests.push(prop);
                            score_vecs.push(Some(agg));
                        }
                    }
                } else {
                    for &c in &cols {
                        let tot: f64 = rows_idx
                            .iter()
                            .enumerate()
                            .filter(|&(i, _)| in_sub_v[i])
                            .map(|(i, &r)| ws[i] * ds.rows[r][c].as_number().unwrap())
                            .sum();
                        let est = if is_mean { tot / sub_pop } else { tot };
                        let mut agg = vec![0.0; n_p];
                        for (i, &r) in rows_idx.iter().enumerate() {
                            if in_sub_v[i] {
                                let y = ds.rows[r][c].as_number().unwrap();
                                if is_mean {
                                    agg[row_psu[i]] += ws[i] * (y - est) / sub_pop;
                                } else {
                                    agg[row_psu[i]] += ws[i] * y;
                                }
                            }
                        }
                        names.push(ds.variables[c].name.clone());
                        ests.push(est);
                        score_vecs.push(Some(agg));
                    }
                }
                let k = names.len();
                let cov = svy_linearized_cov(&score_vecs, &strata_members, &strata_fpc, &singleunit_mode);
                let ses: Vec<f64> = (0..k)
                    .map(|i| {
                        let v = cov[i * k + i];
                        if v.is_finite() { v.max(0.0).sqrt() } else { f64::NAN }
                    })
                    .collect();
                (names, ests, ses, cov, rows_idx.len(), n_st, n_p, pop, sub_n, sub_pop)
            };
            let df_r = match design.dof {
                Some(d) => d,
                None => n_psu.saturating_sub(n_strata) as f64,
            };
            let est_label = if is_prop {
                "Proportion"
            } else if is_mean {
                "Mean"
            } else {
                "Total"
            };
            if !quiet && over_spec.is_some() {
                let level = over_out.level;
                let tcrit = if df_r > 0.0 && df_r.is_finite() {
                    crate::regression::t_inv_cdf(0.5 + level / 200.0, df_r)
                } else {
                    f64::NAN
                };
                if !over_out.noheader {
                    println!(
                        "Survey: {est_label} estimation   Strata = {n_strata}, PSUs = {n_psu}, Obs = {n_obs}, Pop = {pop_size:.0}"
                    );
                    println!("Design df = {df_r}");
                }
                let width = over_out.labels.iter().chain(&over_out.headers)
                    .map(|l| l.chars().count()).max().unwrap_or(0).max(12);
                println!("{:>width$}   {:>10}  {:>10}", "", "", "Linearized");
                println!(
                    "{:>width$}   {:>10}  {:>10}     [{level:.0}% conf. interval]",
                    "", est_label, "Std. err."
                );
                println!("{}+{}", "-".repeat(width + 1), "-".repeat(58));
                let mut last_header = "";
                for i in 0..var_names.len() {
                    let header = over_out.headers[i].as_str();
                    if header != last_header {
                        println!("{header:>width$}");
                        last_header = header;
                    }
                    let m = ests[i];
                    let se = ses[i];
                    println!(
                        "{:>width$}   {:>10}  {:>10}  {:>12}  {:>12}",
                        over_out.labels[i],
                        coef_table::fmt_g(m, 9),
                        coef_table::fmt_g(se, 9),
                        coef_table::fmt_g(m - tcrit * se, 9),
                        coef_table::fmt_g(m + tcrit * se, 9),
                    );
                }
            } else if !quiet {
                println!(
                    "Survey: {est_label} estimation   Strata = {n_strata}, PSUs = {n_psu}, Obs = {n_obs}, Pop = {pop_size:.0}"
                );
                for i in 0..var_names.len() {
                    println!("  {:14} | {:12.6}  {:10.6}", var_names[i], ests[i], ses[i]);
                }
            }
            let mut bmap = HashMap::new();
            let mut semap = HashMap::new();
            let k = var_names.len();
            for i in 0..k {
                bmap.insert(var_names[i].clone(), ests[i]);
                semap.insert(var_names[i].clone(), ses[i]);
            }
            self.b_coefs = Some(bmap);
            self.se_coefs = Some(semap);
            self.last_regression = None;
            let mut b_mat = StataMatrix::new(1, k, ests.clone());
            b_mat.row_names = vec!["y1".to_string()];
            b_mat.col_names = var_names.clone();
            let mut v_mat = StataMatrix::new(k, k, cov_flat);
            v_mat.row_names = var_names.clone();
            v_mat.col_names = var_names.clone();
            let r_table = build_svy_r_table(&var_names, &ests, &ses, df_r, over_out.level);
            self.e_matrices.clear();
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
            self.r_matrices.insert("table".to_string(), r_table);
            let mut e_map = HashMap::new();
            e_map.insert(
                "cmd".to_string(),
                Cell::String(if is_prop { "proportion".to_string() } else { low }),
            );
            e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
            e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
            e_map.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
            e_map.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
            e_map.insert("N_pop".to_string(), Cell::Number(pop_size));
            e_map.insert("df_r".to_string(), Cell::Number(df_r));
            if subpop_expr.is_some() {
                e_map.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
                e_map.insert("N_subpop".to_string(), Cell::Number(n_subpop));
            }
            if over_spec.is_some() {
                e_map.insert("over".to_string(), Cell::String(over_out.vars.join(" ")));
                e_map.insert("N_over".to_string(), Cell::Number(over_out.groups as f64));
            }
            self.e_results = e_map;
            Ok(())
        } else if low == "ratio" {
            let (main, opts) = split_comma(subrest);
            let (specs_raw, qualifiers) = split_qualifiers(main)?;
            let mut over_spec: Option<String> = None;
            let mut level = self.default_level;
            let mut noheader = false;
            let mut nolegend = false;
            let mut nolabel = false;
            let prefix_opts = prefix_part.split_once(',').map(|(_, o)| o).unwrap_or("");
            for opt in split_option_tokens(prefix_opts) {
                if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                    level = inner.trim().parse::<f64>().map_err(|_| {
                        rc_err(198, format!("invalid level({inner})"))
                    })?;
                    if !(level > 0.0 && level < 100.0) {
                        return Err(rc_err(198, format!("invalid level({inner})")));
                    }
                } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                    noheader = true;
                    nolegend = true;
                } else if opt.eq_ignore_ascii_case("nolegend") || opt.eq_ignore_ascii_case("noleg") {
                    nolegend = true;
                } else if opt.eq_ignore_ascii_case("nolabel") {
                    nolabel = true;
                }
            }
            for opt in split_option_tokens(opts) {
                let name = opt.split('(').next().unwrap_or("").trim().to_ascii_lowercase();
                if name == "over" {
                    if over_spec.is_some() {
                        return Err(rc_err(198, "option over() not allowed more than once"));
                    }
                    over_spec = Some(parse_paren_option(&opt, &["over"]).ok_or_else(|| {
                        rc_err(198, "over() requires a list of variables")
                    })?);
                } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                    level = inner.trim().parse::<f64>().map_err(|_| {
                        rc_err(198, format!("invalid level({inner})"))
                    })?;
                    if !(level > 0.0 && level < 100.0) {
                        return Err(rc_err(198, format!("invalid level({inner})")));
                    }
                } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                    noheader = true;
                    nolegend = true;
                } else if opt.eq_ignore_ascii_case("nolegend") || opt.eq_ignore_ascii_case("noleg") {
                    nolegend = true;
                } else if opt.eq_ignore_ascii_case("nolabel") {
                    nolabel = true;
                } else {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }

            let trimmed = specs_raw.trim();
            if trimmed.is_empty() {
                return Err(rc_err(100, "ratio requires at least one numerator/denominator pair"));
            }
            let raw_items = split_ratio_specs(trimmed)?;
            let mut specs: Vec<(String, String, String)> = Vec::new();
            for (idx, item) in raw_items.iter().enumerate() {
                let (name, expr) = if let Some((nm, rhs)) = item.split_once(':') {
                    (nm.trim().to_string(), rhs.trim().to_string())
                } else {
                    (format!("_ratio_{}", idx + 1), item.trim().to_string())
                };
                let (num, den) = if let Some((n, d)) = expr.split_once('/') {
                    (n.trim().to_string(), d.trim().to_string())
                } else {
                    let parts = split_names(&expr);
                    if parts.len() != 2 {
                        return Err(rc_err(198, format!("invalid ratio specification: {item}")));
                    }
                    (parts[0].clone(), parts[1].clone())
                };
                specs.push((name, num, den));
            }
            if specs.is_empty() {
                return Err(rc_err(100, "ratio requires at least one numerator/denominator pair"));
            }

            let (
                param_names,
                ests,
                ses,
                cov_flat,
                n_obs,
                n_strata,
                n_psu,
                pop_size,
                n_sub,
                n_subpop,
                over_vars,
                n_over,
                legend_items,
                display_labels,
            ) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut spec_cols: Vec<(String, usize, usize, String, String)> = Vec::new();
                for (name, num, den) in &specs {
                    let nc = ds.column_index(num)?;
                    let dc = ds.column_index(den)?;
                    spec_cols.push((
                        name.clone(),
                        nc,
                        dc,
                        ds.variables[nc].name.clone(),
                        ds.variables[dc].name.clone(),
                    ));
                }
                let over_cols: Vec<usize> = match &over_spec {
                    Some(spec) => expand_varlist_columns(ds, spec)?,
                    None => Vec::new(),
                };
                if over_spec.is_some() && over_cols.is_empty() {
                    return Err(rc_err(100, "varlist required"));
                }
                for &c in &over_cols {
                    if matches!(
                        ds.variables[c].storage_type,
                        dta::stata::dta::variable_type::VariableType::FixedString(_)
                            | dta::stata::dta::variable_type::VariableType::LongString
                    ) {
                        return Err(rc_err(
                            109,
                            format!("{}: over() requires numeric variables", ds.variables[c].name),
                        ));
                    }
                }
                let mut mask = self.selected_mask(ds, &qualifiers)?;
                let sm = compute_subpop(self, ds, &mut mask)?;
                let psu_col = match design.psu.as_deref() {
                    Some(v) if v != "_n" => Some(ds.column_index(v)?),
                    _ => None,
                };
                let strata_col = match design.strata.as_deref() {
                    Some(v) => Some(ds.column_index(v)?),
                    None => None,
                };
                let fpc_col = match design.fpc.as_deref() {
                    Some(v) => Some(ds.column_index(v)?),
                    None => None,
                };
                let pw_col = match eff_pw_ref {
                    Some(v) => Some(ds.column_index(v)?),
                    None => None,
                };

                let mut rows_idx = Vec::new();
                let mut ws = Vec::new();
                let mut in_sub_v = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let is_sub = sm.as_ref().map(|m| m[r]).unwrap_or(true);
                    if is_sub && !over_cols.is_empty() {
                        if over_cols.iter().any(|&c| {
                            ds.rows[r][c].is_missing()
                                || matches!(&ds.rows[r][c], Cell::String(v) if v.is_empty())
                        }) {
                            continue;
                        }
                        for &c in &over_cols {
                            match ds.rows[r][c].as_number() {
                                Some(v) if v >= 0.0 && v.fract() == 0.0 => {}
                                Some(_) => {
                                    return Err(rc_err(
                                        459,
                                        format!(
                                            "{} must contain nonnegative integer values in over()",
                                            ds.variables[c].name
                                        ),
                                    ))
                                }
                                None => {
                                    return Err(rc_err(
                                        109,
                                        format!(
                                            "{}: over() requires numeric variables",
                                            ds.variables[c].name
                                        ),
                                    ))
                                }
                            }
                        }
                    }
                    if is_sub
                        && !spec_cols.iter().all(|&(_, nc, dc, _, _)| {
                            ds.rows[r][nc].as_number().is_some()
                                && ds.rows[r][dc].as_number().is_some()
                        })
                    {
                        continue;
                    }
                    let w = if let Some(wc) = pw_col {
                        match ds.rows[r][wc].as_number() {
                            Some(x) if x >= 0.0 => x,
                            _ => continue,
                        }
                    } else {
                        1.0
                    };
                    if let Some(sc) = strata_col {
                        if ds.rows[r][sc].is_missing() {
                            continue;
                        }
                    }
                    if let Some(pc) = psu_col {
                        if ds.rows[r][pc].is_missing() {
                            continue;
                        }
                    }
                    rows_idx.push(r);
                    ws.push(w);
                    in_sub_v.push(is_sub);
                }
                if rows_idx.is_empty() {
                    return Err(rc_err(2000, "no observations"));
                }
                let pop: f64 = ws.iter().sum();
                let sub_n = in_sub_v.iter().filter(|&&b| b).count();
                let sub_pop: f64 = rows_idx
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| in_sub_v[i])
                    .map(|(i, _)| ws[i])
                    .sum();
                if sub_n == 0 || sub_pop <= 0.0 {
                    return Err(rc_err(2000, "no observations in subpopulation"));
                }

                // Index strata, PSUs, and optional FPC for joint Taylor-linearized covariance.
                let mut stratum_ids: HashMap<String, usize> = HashMap::new();
                let mut psu_ids: HashMap<(usize, String), usize> = HashMap::new();
                let mut strata_members: Vec<Vec<usize>> = Vec::new();
                let mut strata_fpc: Vec<Option<f64>> = Vec::new();
                let mut row_psu = Vec::with_capacity(rows_idx.len());
                for &r in &rows_idx {
                    let sk = strata_col
                        .map(|sc| crate::regression::cell_key_string(&ds.rows[r][sc]))
                        .unwrap_or_else(|| "1".to_string());
                    let pk = psu_col
                        .map(|pc| crate::regression::cell_key_string(&ds.rows[r][pc]))
                        .unwrap_or_else(|| r.to_string());
                    let next_s = stratum_ids.len();
                    let sid = *stratum_ids.entry(sk).or_insert(next_s);
                    if sid == strata_members.len() {
                        strata_members.push(Vec::new());
                        let fpc_val = fpc_col.and_then(|fc| ds.rows[r][fc].as_number());
                        strata_fpc.push(fpc_val);
                    }
                    let next_p = psu_ids.len();
                    let pid = *psu_ids.entry((sid, pk)).or_insert(next_p);
                    if pid == next_p {
                        strata_members[sid].push(pid);
                    }
                    row_psu.push(pid);
                }
                let n_st = strata_members.len();
                let n_p = psu_ids.len();

                let over_vnames: Vec<String> =
                    over_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
                let mut groups: Vec<Option<usize>> = Vec::new();
                let mut assignment: Vec<Option<usize>> = Vec::with_capacity(rows_idx.len());
                if over_cols.is_empty() {
                    groups.push(None);
                    for &is_s in &in_sub_v {
                        assignment.push(if is_s { Some(0) } else { None });
                    }
                } else {
                    let mut group_map: HashMap<String, usize> = HashMap::new();
                    let mut group_rows: Vec<usize> = Vec::new();
                    let mut keys = Vec::with_capacity(rows_idx.len());
                    for (i, &r) in rows_idx.iter().enumerate() {
                        let key = svy_over_key(ds, r, &over_cols);
                        if in_sub_v[i] && !group_map.contains_key(&key) {
                            group_map.insert(key.clone(), group_rows.len());
                            group_rows.push(r);
                        }
                        keys.push(key);
                    }
                    if group_rows.is_empty() {
                        return Err(rc_err(2000, "no observations"));
                    }
                    group_rows.sort_by(|&a, &b| {
                        for &c in &over_cols {
                            let ord = crate::dataset::compare_cells(&ds.rows[a][c], &ds.rows[b][c]);
                            if ord != std::cmp::Ordering::Equal {
                                return ord;
                            }
                        }
                        std::cmp::Ordering::Equal
                    });
                    for (g, &r) in group_rows.iter().enumerate() {
                        group_map.insert(svy_over_key(ds, r, &over_cols), g);
                    }
                    for (i, key) in keys.iter().enumerate() {
                        assignment.push(if in_sub_v[i] {
                            group_map.get(key).copied()
                        } else {
                            None
                        });
                    }
                    groups = group_rows.into_iter().map(Some).collect();
                }

                let mut names = Vec::new();
                let mut ests = Vec::new();
                let mut display_labels = Vec::new();
                let mut score_vecs: Vec<Option<Vec<f64>>> = Vec::new();
                let singleunit_mode = design
                    .singleunit
                    .as_deref()
                    .unwrap_or("missing")
                    .to_string();

                for (sname, nc, dc, _, _) in &spec_cols {
                    for (g, gr_opt) in groups.iter().enumerate() {
                        let mut sum_y = 0.0;
                        let mut sum_x = 0.0;
                        for (i, &r) in rows_idx.iter().enumerate() {
                            if assignment[i] == Some(g) {
                                let y = ds.rows[r][*nc].as_number().unwrap();
                                let x = ds.rows[r][*dc].as_number().unwrap();
                                sum_y += ws[i] * y;
                                sum_x += ws[i] * x;
                            }
                        }
                        let r_hat = if sum_x.abs() > 0.0 {
                            sum_y / sum_x
                        } else {
                            f64::NAN
                        };
                        let score_opt = if sum_x.abs() > 0.0 && r_hat.is_finite() {
                            let mut agg = vec![0.0; n_p];
                            for (i, &r) in rows_idx.iter().enumerate() {
                                if assignment[i] == Some(g) {
                                    let y = ds.rows[r][*nc].as_number().unwrap();
                                    let x = ds.rows[r][*dc].as_number().unwrap();
                                    agg[row_psu[i]] += ws[i] * (y - r_hat * x) / sum_x;
                                }
                            }
                            Some(agg)
                        } else {
                            None
                        };
                        let (pname, dlbl) = if let Some(gr) = gr_opt {
                            let levels: Vec<String> = over_cols
                                .iter()
                                .map(|&oc| crate::regression::cell_key_string(&ds.rows[*gr][oc]))
                                .collect();
                            let level_names: Vec<String> = levels
                                .iter()
                                .zip(&over_vnames)
                                .map(|(l, v)| format!("{l}.{v}"))
                                .collect();
                            let display: Vec<String> = levels
                                .iter()
                                .zip(&over_vnames)
                                .map(|(l, v)| {
                                    if nolabel {
                                        l.clone()
                                    } else {
                                        coef_table::lookup_value_label(Some(ds), v, l)
                                            .unwrap_or_else(|| l.clone())
                                    }
                                })
                                .collect();
                            let pn = format!("{sname}@{}", level_names.join("#"));
                            let dl = format!("{sname}@{}", display.join("#"));
                            (pn, dl)
                        } else {
                            (sname.clone(), sname.clone())
                        };
                        names.push(pname);
                        display_labels.push(dlbl);
                        ests.push(r_hat);
                        score_vecs.push(score_opt);
                    }
                }
                let k = names.len();
                let cov = svy_linearized_cov(&score_vecs, &strata_members, &strata_fpc, &singleunit_mode);
                let ses: Vec<f64> = (0..k)
                    .map(|i| {
                        let v = cov[i * k + i];
                        if v.is_finite() { v.max(0.0).sqrt() } else { f64::NAN }
                    })
                    .collect();
                let legend: Vec<(String, String, String)> = spec_cols
                    .iter()
                    .map(|(s, _, _, nn, dn)| (s.clone(), nn.clone(), dn.clone()))
                    .collect();
                (
                    names,
                    ests,
                    ses,
                    cov,
                    rows_idx.len(),
                    n_st,
                    n_p,
                    pop,
                    sub_n,
                    sub_pop,
                    over_vnames,
                    groups.len(),
                    legend,
                    display_labels,
                )
            };

            let k = param_names.len();
            let df_r = match design.dof {
                Some(d) => d,
                None => n_psu.saturating_sub(n_strata) as f64,
            };
            let tcrit = if df_r > 0.0 && df_r.is_finite() {
                crate::regression::t_inv_cdf(0.5 + level / 200.0, df_r)
            } else {
                f64::NAN
            };
            if !quiet {
                if !noheader {
                    println!(
                        "Survey: Ratio estimation   Strata = {n_strata}, PSUs = {n_psu}, Obs = {n_obs}, Pop = {pop_size:.0}"
                    );
                    println!("Design df = {df_r}");
                }
                if !nolegend {
                    for (sname, nn, dn) in &legend_items {
                        println!("{sname:>14}: {nn}/{dn}");
                    }
                }
                let width = display_labels
                    .iter()
                    .map(|l| l.chars().count())
                    .max()
                    .unwrap_or(0)
                    .max(12);
                println!("{:>width$}   {:>10}  {:>10}", "", "", "Linearized");
                println!(
                    "{:>width$}   {:>10}  {:>10}     [{level:.0}% conf. interval]",
                    "", "Ratio", "Std. err."
                );
                println!("{}+{}", "-".repeat(width + 1), "-".repeat(58));
                for i in 0..k {
                    let est = ests[i];
                    let se = ses[i];
                    println!(
                        "{:>width$}   {:>10}  {:>10}  {:>12}  {:>12}",
                        display_labels[i],
                        coef_table::fmt_g(est, 9),
                        coef_table::fmt_g(se, 9),
                        coef_table::fmt_g(est - tcrit * se, 9),
                        coef_table::fmt_g(est + tcrit * se, 9),
                    );
                }
            }
            let mut bmap = HashMap::new();
            let mut semap = HashMap::new();
            for i in 0..k {
                bmap.insert(param_names[i].clone(), ests[i]);
                semap.insert(param_names[i].clone(), ses[i]);
            }
            let r_table = build_svy_r_table(&param_names, &ests, &ses, df_r, level);
            self.b_coefs = Some(bmap);
            self.se_coefs = Some(semap);
            self.last_regression = None;
            let mut b_mat = StataMatrix::new(1, k, ests);
            b_mat.row_names = vec!["y1".to_string()];
            b_mat.col_names = param_names.clone();
            let mut v_mat = StataMatrix::new(k, k, cov_flat);
            v_mat.row_names = param_names.clone();
            v_mat.col_names = param_names;
            self.e_matrices.clear();
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
            self.r_matrices.insert("table".to_string(), r_table);
            let mut e_map = HashMap::new();
            e_map.insert("cmd".to_string(), Cell::String("ratio".to_string()));
            e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
            e_map.insert("vce".to_string(), Cell::String("linearized".to_string()));
            e_map.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
            e_map.insert(
                "namelist".to_string(),
                Cell::String(
                    legend_items
                        .iter()
                        .map(|(s, _, _)| s.clone())
                        .collect::<Vec<_>>()
                        .join(" "),
                ),
            );
            e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
            e_map.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
            e_map.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
            e_map.insert("N_pop".to_string(), Cell::Number(pop_size));
            e_map.insert("df_r".to_string(), Cell::Number(df_r));
            if subpop_expr.is_some() {
                e_map.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
                e_map.insert("N_subpop".to_string(), Cell::Number(n_subpop));
            }
            if over_spec.is_some() {
                e_map.insert("over".to_string(), Cell::String(over_vars.join(" ")));
                e_map.insert("N_over".to_string(), Cell::Number(n_over as f64));
            }
            self.e_results = e_map;
            Ok(())
        } else {
            Err(format!(
                "svy: {subcmd} is not implemented (supported: regress, logit, logistic, probit, poisson, mean, total, proportion, ratio)"
            ))
        }
        })();
        if added_temp_pw {
            if let Some(ds) = self.dataset.as_mut() {
                if let Some(pos) = ds.variables.iter().position(|v| v.name == TEMP_SVY_PW) {
                    ds.variables.remove(pos);
                    for row in &mut ds.rows {
                        if pos < row.len() {
                            row.remove(pos);
                        }
                    }
                }
            }
            if let Some(ref lbl) = orig_pw_label {
                for key in ["wvar", "wexp"] {
                    if let Some(Cell::String(s)) = self.e_results.get_mut(key) {
                        if s.contains(TEMP_SVY_PW) {
                            *s = s.replace(TEMP_SVY_PW, lbl);
                        }
                    }
                }
            }
        }
        dispatch_res
    }

    pub(super) fn exec_teffects(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest);
        let method = match subcmd.to_ascii_lowercase().as_str() {
            "ra" => crate::regression::TeffectsMethod::Ra,
            "ipw" => crate::regression::TeffectsMethod::Ipw,
            "aipw" => crate::regression::TeffectsMethod::Aipw,
            other => {
                return Err(format!(
                    "teffects {other} is not implemented (supported: ra, ipw, aipw)"
                ))
            }
        };

        // Extract two parenthesized groups: (ovar [omvars] [, omodel]) (tvar [tmvars] [, tmodel])
        let extract_paren = |s: &str| -> Result<(String, String), String> {
            let s = s.trim_start();
            if !s.starts_with('(') {
                return Err(format!("expected '(' in teffects syntax: {s}"));
            }
            let mut depth = 0usize;
            for (idx, ch) in s.char_indices() {
                match ch {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            return Ok((s[1..idx].trim().to_string(), s[idx + 1..].trim().to_string()));
                        }
                    }
                    _ => {}
                }
            }
            Err("unclosed '(' in teffects".to_string())
        };

        let (om_spec, rem1) = extract_paren(after_sub)?;
        let (tm_spec, rem2) = extract_paren(&rem1)?;

        let (om_main, om_opts) = split_comma(&om_spec);
        let om_tokens = split_names(om_main);
        let Some((ovar, om_rhs)) = om_tokens.split_first() else {
            return Err("teffects outcome model requires an outcome variable".to_string());
        };
        let mut omodel = crate::regression::TeffectsOutcomeModel::Linear;
        for opt in split_option_tokens(om_opts) {
            match opt.to_ascii_lowercase().as_str() {
                "linear" => omodel = crate::regression::TeffectsOutcomeModel::Linear,
                "logit" => omodel = crate::regression::TeffectsOutcomeModel::Logit,
                "probit" => omodel = crate::regression::TeffectsOutcomeModel::Probit,
                "poisson" => omodel = crate::regression::TeffectsOutcomeModel::Poisson,
                _ => {}
            }
        }

        let (tm_main, tm_opts) = split_comma(&tm_spec);
        let tm_tokens = split_names(tm_main);
        let Some((tvar, tm_rhs)) = tm_tokens.split_first() else {
            return Err("teffects treatment model requires a treatment variable".to_string());
        };
        let mut tmodel = crate::regression::TeffectsTreatModel::Logit;
        for opt in split_option_tokens(tm_opts) {
            match opt.to_ascii_lowercase().as_str() {
                "logit" => tmodel = crate::regression::TeffectsTreatModel::Logit,
                "probit" => tmodel = crate::regression::TeffectsTreatModel::Probit,
                _ => {}
            }
        }

        let (qual_str, cmd_opts) = split_comma(&rem2);
        let (_, qualifiers) = split_qualifiers(qual_str)?;
        let mut stat = crate::regression::TeffectsStat::Ate;
        for opt in split_option_tokens(cmd_opts) {
            match opt.to_ascii_lowercase().as_str() {
                "ate" => stat = crate::regression::TeffectsStat::Ate,
                "atet" => stat = crate::regression::TeffectsStat::Atet,
                "pomeans" => stat = crate::regression::TeffectsStat::Pomeans,
                _ => {}
            }
        }

        let res = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_teffects(
                ds, method, stat, ovar, om_rhs, omodel, tvar, tm_rhs, tmodel, &mask,
            )?
        };

        if !quiet {
            let mname = match res.method {
                crate::regression::TeffectsMethod::Ra => "regression adjustment",
                crate::regression::TeffectsMethod::Ipw => "inverse-probability weights",
                crate::regression::TeffectsMethod::Aipw => "augmented IPW",
            };
            println!(
                "Treatment-effects estimation ({mname})   Number of obs = {}",
                res.n_obs
            );
            for i in 0..res.coef_names.len() {
                println!(
                    "  {:28} | {:11.6}  {:10.6}",
                    res.coef_names[i], res.coefs[i], res.ses[i]
                );
            }
        }

        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for i in 0..res.coef_names.len() {
            bmap.insert(res.coef_names[i].clone(), res.coefs[i]);
            semap.insert(res.coef_names[i].clone(), res.ses[i]);
            if let Some((_, short)) = res.coef_names[i].split_once(':') {
                bmap.entry(short.to_string()).or_insert(res.coefs[i]);
                semap.entry(short.to_string()).or_insert(res.ses[i]);
            }
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("teffects".to_string()));
        e_map.insert("subcmd".to_string(), Cell::String(subcmd.to_ascii_lowercase()));
        e_map.insert("depvar".to_string(), Cell::String(res.depvar));
        e_map.insert("tvar".to_string(), Cell::String(res.tvar));
        e_map.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results = e_map;
        Ok(())
    }

    pub(super) fn exec_didregress(&mut self, rest: &str, is_xt: bool, quiet: bool) -> Result<(), String> {
        let extract_paren = |s: &str| -> Result<(String, String), String> {
            let s = s.trim_start();
            if !s.starts_with('(') {
                return Err(format!("expected '(' in didregress syntax: {s}"));
            }
            let mut depth = 0usize;
            for (idx, ch) in s.char_indices() {
                match ch {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            return Ok((s[1..idx].trim().to_string(), s[idx + 1..].trim().to_string()));
                        }
                    }
                    _ => {}
                }
            }
            Err("unclosed '(' in didregress".to_string())
        };

        let (om_spec, rem1) = extract_paren(rest)?;
        let (tm_spec, rem2) = extract_paren(&rem1)?;
        let om_tokens = split_names(&om_spec);
        let Some((ovar, covars)) = om_tokens.split_first() else {
            return Err("didregress requires an outcome variable".to_string());
        };
        let tm_tokens = split_names(&tm_spec);
        let Some(tvar) = tm_tokens.first() else {
            return Err("didregress requires a treatment variable".to_string());
        };

        let (qual_str, opts_str) = split_comma(&rem2);
        let (_, qualifiers) = split_qualifiers(qual_str)?;
        let mut group_var: Option<String> = None;
        let mut time_var: Option<String> = None;
        for opt in split_option_tokens(opts_str) {
            if let Some(g) = parse_paren_option(&opt, &["group", "gr", "gro", "grou"]) {
                group_var = Some(g.trim().to_string());
            } else if let Some(t) = parse_paren_option(&opt, &["time", "ti", "tim"]) {
                time_var = Some(t.trim().to_string());
            }
        }
        if is_xt {
            if group_var.is_none() {
                group_var = self.panel_var.clone();
            }
            if time_var.is_none() {
                time_var = self.time_var.clone();
            }
        }
        let gvar = group_var.ok_or_else(|| "didregress requires group(varname)".to_string())?;
        let tvar_time = time_var.ok_or_else(|| "didregress requires time(varname)".to_string())?;

        let (fitted, n_ctrl, n_trt) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_didregress(ds, ovar, covars, tvar, &gvar, &tvar_time, &mask)?
        };

        let atet = fitted.coefs[0];
        let se = fitted.ses[0];
        if !quiet {
            println!(
                "Difference-in-differences regression   Number of obs = {}   Clusters ({gvar}) = {} (Control = {n_ctrl}, Treated = {n_trt})",
                fitted.n_obs,
                n_ctrl + n_trt
            );
            println!("  ATET ({tvar})        | {:11.7}  {:10.7}", atet, se);
        }

        let mut bmap = fitted.coef_map();
        let mut semap = fitted.se_map();
        bmap.insert(format!("ATET:r1vs0.{tvar}"), atet);
        semap.insert(format!("ATET:r1vs0.{tvar}"), se);
        bmap.insert(format!("r1vs0.{tvar}"), atet);
        semap.insert(format!("r1vs0.{tvar}"), se);
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);

        self.e_results = fitted.to_e_results();
        self.e_results.insert(
            "cmd".to_string(),
            Cell::String(if is_xt { "xtdidregress" } else { "didregress" }.to_string()),
        );
        self.e_results
            .insert("N_clust".to_string(), Cell::Number((n_ctrl + n_trt) as f64));
        self.e_results
            .insert("N_ctrl".to_string(), Cell::Number(n_ctrl as f64));
        self.e_results
            .insert("N_trt".to_string(), Cell::Number(n_trt as f64));
        self.store_fitted_regression(fitted);
        Ok(())
    }
}
