use std::collections::HashMap;

use dta::stata::dta::characteristic::CharacteristicTarget;
use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{default_format, Cell, Dataset, VariableMeta};
use crate::errors::rc_err;
use crate::matrix::StataMatrix;
use crate::output::println;

#[derive(Debug, Clone)]
pub struct SsdGroup {
    pub group_id: i64,
    pub n_obs: Option<usize>,
    pub has_means: bool,
    pub means: Vec<f64>,
    pub has_vs: bool,
    pub vs_kind: String, // "var" or "sd"
    pub vs: Vec<f64>,
    pub has_cc: bool,
    pub cc_kind: String, // "cov" or "corr"
    /// Full symmetric k x k matrix (either covariance or correlation)
    pub cc: Vec<Vec<f64>>,
}

#[derive(Debug, Clone)]
pub struct SsdData {
    pub group_var: String,
    pub vars: Vec<String>,
    pub groups: Vec<SsdGroup>,
}

impl SsdData {
    /// Extract covariance matrix for group index `g` (unbiased N-1 convention as stored by Stata).
    pub fn group_cov_unbiased(&self, g: usize) -> Result<Vec<Vec<f64>>, String> {
        let grp = &self.groups[g];
        let k = self.vars.len();
        if !grp.has_cc {
            return Err(rc_err(
                459,
                "covariances or correlations not set in summary statistics data",
            ));
        }
        let mut cov = vec![vec![0.0; k]; k];
        if grp.cc_kind == "cov" {
            for i in 0..k {
                for j in 0..k {
                    cov[i][j] = grp.cc[i][j];
                }
            }
            Ok(cov)
        } else {
            let sds: Vec<f64> = if grp.has_vs {
                if grp.vs_kind == "var" {
                    grp.vs.iter().map(|v| v.max(0.0).sqrt()).collect()
                } else {
                    grp.vs.clone()
                }
            } else {
                vec![1.0; k]
            };
            for i in 0..k {
                for j in 0..k {
                    cov[i][j] = grp.cc[i][j] * sds[i] * sds[j];
                }
            }
            Ok(cov)
        }
    }

    pub fn group_cov_ml(&self, g: usize, nm1: bool) -> Result<Vec<Vec<f64>>, String> {
        let mut cov = self.group_cov_unbiased(g)?;
        let n = self.groups[g].n_obs.unwrap_or(1) as f64;
        if !nm1 && n > 1.0 {
            let scale = (n - 1.0) / n;
            for row in &mut cov {
                for v in row.iter_mut() {
                    *v *= scale;
                }
            }
        }
        Ok(cov)
    }

    pub fn is_complete_group(&self, g: usize) -> bool {
        let grp = &self.groups[g];
        grp.n_obs.is_some() && grp.has_cc
    }
}

fn get_dta_char<'a>(ds: &'a Dataset, name: &str) -> Option<&'a str> {
    ds.characteristics
        .iter()
        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name)
        .map(|c| c.value())
}

pub fn is_ssd_dataset(ds: &Dataset) -> bool {
    get_dta_char(ds, "ssd_marker") == Some("SSD")
}

pub fn extract_ssd_data(ds: &Dataset) -> Result<Option<SsdData>, String> {
    if !is_ssd_dataset(ds) {
        return Ok(None);
    }
    let group_var = get_dta_char(ds, "ssd_groupvar")
        .unwrap_or("_group")
        .to_string();
    let ssd_vars_str = get_dta_char(ds, "ssd_vars").unwrap_or("");
    let all_vars: Vec<String> = if !ssd_vars_str.is_empty() {
        ssd_vars_str.split_whitespace().map(|s| s.to_string()).collect()
    } else {
        ds.variables.iter().map(|v| v.name.clone()).collect()
    };
    if all_vars.len() < 3 {
        return Err(rc_err(459, "corrupt summary statistics dataset"));
    }
    let g_count: usize = get_dta_char(ds, "ssd_G")
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(1);

    let mut g_col = ds
        .variable_index(&group_var)
        .or_else(|| ds.variable_index("_group"));
    let t_col = ds
        .variable_index("_type")
        .ok_or_else(|| rc_err(459, "SSD _type variable not found"))?;
    if g_col.is_none() {
        let known_vars: std::collections::HashSet<&str> = all_vars
            .iter()
            .skip(1)
            .map(|s| s.as_str())
            .filter(|&s| s != "_type")
            .collect();
        g_col = ds
            .variables
            .iter()
            .enumerate()
            .position(|(ci, vm)| ci != t_col && !known_vars.contains(vm.name.as_str()))
            .or_else(|| ds.variable_index(&all_vars[0]));
    }
    let g_col = g_col.ok_or_else(|| rc_err(459, format!("SSD group variable {group_var} not found")))?;
    let actual_g_name = ds.variables[g_col].name.clone();
    let vars: Vec<String> = all_vars
        .iter()
        .filter(|v| {
            v.as_str() != group_var
                && v.as_str() != actual_g_name
                && v.as_str() != "_group"
                && v.as_str() != "_type"
        })
        .cloned()
        .collect();
    let mut vars_resolved: Vec<String> = Vec::with_capacity(vars.len());
    let mut var_cols: Vec<usize> = Vec::with_capacity(vars.len());
    let all_present = vars.iter().all(|v| ds.variable_index(v).is_some());
    if all_present {
        for v in &vars {
            let ci = ds.variable_index(v).unwrap();
            vars_resolved.push(v.clone());
            var_cols.push(ci);
        }
    } else {
        // Recover renamed variables preserving dataset column order when ssd_pos
        // was dropped by `rename` on any variable; otherwise order by `ssd_pos`.
        let mut by_pos: Vec<(Option<usize>, usize, String)> = Vec::new();
        for (ci, vm) in ds.variables.iter().enumerate() {
            if ci == g_col || ci == t_col {
                continue;
            }
            let pos = ds
                .characteristics
                .iter()
                .find(|c| {
                    matches!(c.target(), CharacteristicTarget::Variable(ref vn) if vn == &vm.name)
                        && c.name() == "ssd_pos"
                })
                .and_then(|c| c.value().trim().parse::<usize>().ok());
            by_pos.push((pos, ci, vm.name.clone()));
        }
        if by_pos.iter().all(|x| x.0.is_some()) {
            by_pos.sort_by_key(|x| (x.0.unwrap(), x.1));
        } else {
            by_pos.sort_by_key(|x| x.1);
        }
        if by_pos.is_empty() {
            return Err(rc_err(459, "no SSD analysis variables found"));
        }
        for (_, ci, nm) in by_pos {
            vars_resolved.push(nm);
            var_cols.push(ci);
        }
    }
    let vars = vars_resolved;
    let k = vars.len();

    let mut groups = Vec::with_capacity(g_count);
    for gi in 1..=g_count {
        let n_obs = get_dta_char(ds, &format!("ssd_N{gi}"))
            .and_then(|s| s.trim().parse::<usize>().ok())
            .filter(|&n| n > 0);
        let has_means = get_dta_char(ds, &format!("ssd_hasM{gi}"))
            .map(|s| s.trim() == "1")
            .unwrap_or(false);
        let has_vs = get_dta_char(ds, &format!("ssd_hasVS{gi}"))
            .map(|s| s.trim() == "1")
            .unwrap_or(false);
        let vs_kind = get_dta_char(ds, &format!("ssd_VS{gi}"))
            .unwrap_or("var")
            .trim()
            .to_string();
        let has_cc = get_dta_char(ds, &format!("ssd_hasCC{gi}"))
            .map(|s| s.trim() == "1")
            .unwrap_or(false);
        let cc_kind = get_dta_char(ds, &format!("ssd_CC{gi}"))
            .unwrap_or("cov")
            .trim()
            .to_string();

        let mut means = vec![f64::NAN; k];
        let mut vs = vec![f64::NAN; k];
        let mut cc = vec![vec![f64::NAN; k]; k];

        for row in &ds.rows {
            let gid = match row.get(g_col) {
                Some(Cell::Number(v)) if v.is_finite() => v.round() as i64,
                _ => continue,
            };
            if gid != gi as i64 {
                continue;
            }
            let rtype = match row.get(t_col) {
                Some(Cell::Number(v)) if v.is_finite() => v.round() as i64,
                _ => continue,
            };
            if rtype == 1 {
                for j in 0..k {
                    means[j] = cell_f64(&row[var_cols[j]]).unwrap_or(f64::NAN);
                }
            } else if rtype == 2 {
                for j in 0..k {
                    vs[j] = cell_f64(&row[var_cols[j]]).unwrap_or(f64::NAN);
                }
            } else if rtype >= 3 && (rtype - 3) < k as i64 {
                let r = (rtype - 3) as usize;
                for j in 0..k {
                    cc[r][j] = cell_f64(&row[var_cols[j]]).unwrap_or(f64::NAN);
                }
            }
        }

        if has_cc {
            for i in 0..k {
                for j in (i + 1)..k {
                    if cc[i][j].is_nan() && !cc[j][i].is_nan() {
                        cc[i][j] = cc[j][i];
                    } else if cc[j][i].is_nan() && !cc[i][j].is_nan() {
                        cc[j][i] = cc[i][j];
                    }
                }
            }
            if cc_kind == "cov" && !has_vs {
                for i in 0..k {
                    vs[i] = cc[i][i];
                }
            }
        }

        let actual_has_means = has_means && means.iter().all(|v| v.is_finite());
        let actual_has_vs = has_vs && vs.iter().all(|v| v.is_finite());
        let actual_has_cc = has_cc && cc.iter().all(|r| r.iter().all(|v| v.is_finite()));

        groups.push(SsdGroup {
            group_id: gi as i64,
            n_obs,
            has_means: actual_has_means,
            means,
            has_vs: actual_has_vs,
            vs_kind,
            vs,
            has_cc: actual_has_cc,
            cc_kind,
            cc,
        });
    }

    Ok(Some(SsdData {
        group_var: actual_g_name,
        vars,
        groups,
    }))
}

fn cell_f64(c: &Cell) -> Option<f64> {
    match c {
        Cell::Number(v) if v.is_finite() => Some(*v),
        _ => None,
    }
}

pub fn write_ssd_to_dataset(ssd: &SsdData, existing_labels: Option<&Dataset>) -> Result<Dataset, String> {
    let k = ssd.vars.len();
    let total_vars = 2 + k;
    let mut variables = Vec::with_capacity(total_vars);

    let mut group_meta = VariableMeta {
        name: ssd.group_var.clone(),
        storage_type: VariableType::Long,
        format: "%9.0g".to_string(),
        label: String::new(),
        value_label: String::new(),
    };
    if let Some(ex) = existing_labels {
        if let Some(idx) = ex.variable_index(&ssd.group_var) {
            group_meta.label = ex.variables[idx].label.clone();
            group_meta.value_label = ex.variables[idx].value_label.clone();
        }
    }
    variables.push(group_meta);

    variables.push(VariableMeta {
        name: "_type".to_string(),
        storage_type: VariableType::Byte,
        format: "%8.0g".to_string(),
        label: String::new(),
        value_label: String::new(),
    });

    for v in &ssd.vars {
        let mut meta = VariableMeta {
            name: v.clone(),
            storage_type: VariableType::Double,
            format: default_format(VariableType::Double).to_string(),
            label: String::new(),
            value_label: String::new(),
        };
        if let Some(ex) = existing_labels {
            if let Some(idx) = ex.variable_index(v) {
                meta.label = ex.variables[idx].label.clone();
                meta.value_label = ex.variables[idx].value_label.clone();
            }
        }
        variables.push(meta);
    }

    let mut rows = Vec::with_capacity(ssd.groups.len() * (k + 2));
    for grp in &ssd.groups {
        let mut r_mean = Vec::with_capacity(total_vars);
        r_mean.push(Cell::Number(grp.group_id as f64));
        r_mean.push(Cell::Number(1.0));
        for j in 0..k {
            let val = if grp.has_means && j < grp.means.len() && grp.means[j].is_finite() {
                Cell::Number(grp.means[j])
            } else {
                Cell::Missing
            };
            r_mean.push(val);
        }
        rows.push(r_mean);

        let mut r_vs = Vec::with_capacity(total_vars);
        r_vs.push(Cell::Number(grp.group_id as f64));
        r_vs.push(Cell::Number(2.0));
        for j in 0..k {
            let val = if grp.has_vs && j < grp.vs.len() && grp.vs[j].is_finite() {
                Cell::Number(grp.vs[j])
            } else {
                Cell::Missing
            };
            r_vs.push(val);
        }
        rows.push(r_vs);

        for i in 0..k {
            let mut r_cc = Vec::with_capacity(total_vars);
            r_cc.push(Cell::Number(grp.group_id as f64));
            r_cc.push(Cell::Number((i + 3) as f64));
            for j in 0..k {
                let val = if grp.has_cc
                    && i < grp.cc.len()
                    && j < grp.cc[i].len()
                    && grp.cc[i][j].is_finite()
                {
                    Cell::Number(grp.cc[i][j])
                } else {
                    Cell::Missing
                };
                r_cc.push(val);
            }
            rows.push(r_cc);
        }
    }

    let mut ds = Dataset::empty();
    ds.variables = variables;
    ds.rows = rows;
    if let Some(ex) = existing_labels {
        ds.dataset_label = ex.dataset_label.clone();
        ds.value_labels = ex.value_labels.clone();
        for ch in &ex.characteristics {
            if !ch.name().starts_with("ssd_") {
                let _ = ds.set_characteristic(ch.target().clone(), ch.name(), ch.value());
            }
        }
    }

    let all_names: Vec<&str> = std::iter::once(ssd.group_var.as_str())
        .chain(std::iter::once("_type"))
        .chain(ssd.vars.iter().map(|s| s.as_str()))
        .collect();
    ds.set_characteristic(CharacteristicTarget::Dataset, "ssd_marker", "SSD")?;
    ds.set_characteristic(CharacteristicTarget::Dataset, "ssd_version", "1")?;
    ds.set_characteristic(CharacteristicTarget::Dataset, "ssd_K", &total_vars.to_string())?;
    ds.set_characteristic(CharacteristicTarget::Dataset, "ssd_n", &total_vars.to_string())?;
    ds.set_characteristic(CharacteristicTarget::Dataset, "ssd_vars", &all_names.join(" "))?;
    ds.set_characteristic(CharacteristicTarget::Dataset, "ssd_groupvar", &ssd.group_var)?;
    ds.set_characteristic(
        CharacteristicTarget::Dataset,
        "ssd_G",
        &ssd.groups.len().to_string(),
    )?;
    for (idx, name) in all_names.iter().enumerate() {
        ds.set_characteristic(
            CharacteristicTarget::Variable((*name).to_string()),
            "ssd_pos",
            &(idx + 1).to_string(),
        )?;
    }
    for (i, grp) in ssd.groups.iter().enumerate() {
        let g = i + 1;
        if let Some(n) = grp.n_obs {
            ds.set_characteristic(
                CharacteristicTarget::Dataset,
                &format!("ssd_N{g}"),
                &n.to_string(),
            )?;
        }
        ds.set_characteristic(
            CharacteristicTarget::Dataset,
            &format!("ssd_hasM{g}"),
            if grp.has_means { "1" } else { "0" },
        )?;
        ds.set_characteristic(
            CharacteristicTarget::Dataset,
            &format!("ssd_hasVS{g}"),
            if grp.has_vs { "1" } else { "0" },
        )?;
        if grp.has_vs {
            ds.set_characteristic(
                CharacteristicTarget::Dataset,
                &format!("ssd_VS{g}"),
                &grp.vs_kind,
            )?;
        }
        ds.set_characteristic(
            CharacteristicTarget::Dataset,
            &format!("ssd_hasCC{g}"),
            if grp.has_cc { "1" } else { "0" },
        )?;
        if grp.has_cc {
            ds.set_characteristic(
                CharacteristicTarget::Dataset,
                &format!("ssd_CC{g}"),
                &grp.cc_kind,
            )?;
        }
    }

    Ok(ds)
}

fn parse_number_tokens(s: &str) -> Result<Vec<f64>, String> {
    let mut out = Vec::new();
    for tok in s.split_whitespace() {
        let v: f64 = tok
            .parse()
            .map_err(|_| rc_err(198, format!("invalid number '{tok}' in ssd set")))?;
        out.push(v);
    }
    Ok(out)
}

fn parse_tri_matrix(s: &str, k: usize, is_corr: bool) -> Result<Vec<Vec<f64>>, String> {
    let trimmed = s.trim();
    let mut mat = vec![vec![0.0; k]; k];

    let (mode, body) = if let Some(rest) = trimmed.strip_prefix("(ltd)") {
        ("ltd", rest.trim())
    } else if let Some(rest) = trimmed.strip_prefix("(dut)") {
        ("dut", rest.trim())
    } else {
        ("auto", trimmed)
    };

    if body.contains('\\') {
        let rows: Vec<&str> = body.split('\\').collect();
        if rows.len() != k {
            return Err(rc_err(
                503,
                format!("matrix has {} rows; expected {k}", rows.len()),
            ));
        }
        let mut vals_per_row = Vec::with_capacity(k);
        for r in &rows {
            vals_per_row.push(parse_number_tokens(r)?);
        }
        let is_ltd = vals_per_row[0].len() == 1 && vals_per_row[k - 1].len() == k;
        let is_dut = vals_per_row[0].len() == k && vals_per_row[k - 1].len() == 1;
        let is_full = vals_per_row.iter().all(|r| r.len() == k);
        if is_ltd {
            for i in 0..k {
                if vals_per_row[i].len() != i + 1 {
                    return Err(rc_err(198, "invalid lower-triangular matrix row length"));
                }
                for j in 0..=i {
                    mat[i][j] = vals_per_row[i][j];
                    mat[j][i] = vals_per_row[i][j];
                }
            }
        } else if is_dut {
            for i in 0..k {
                if vals_per_row[i].len() != k - i {
                    return Err(rc_err(198, "invalid upper-triangular matrix row length"));
                }
                for (off, &v) in vals_per_row[i].iter().enumerate() {
                    let j = i + off;
                    mat[i][j] = v;
                    mat[j][i] = v;
                }
            }
        } else if is_full {
            for i in 0..k {
                for j in 0..k {
                    mat[i][j] = vals_per_row[i][j];
                }
            }
        } else {
            return Err(rc_err(198, "invalid matrix layout in ssd set"));
        }
    } else {
        let vals = parse_number_tokens(body)?;
        let tri_len = k * (k + 1) / 2;
        if vals.len() == tri_len {
            let mut idx = 0;
            if mode == "dut" {
                for i in 0..k {
                    for j in i..k {
                        mat[i][j] = vals[idx];
                        mat[j][i] = vals[idx];
                        idx += 1;
                    }
                }
            } else {
                for i in 0..k {
                    for j in 0..=i {
                        mat[i][j] = vals[idx];
                        mat[j][i] = vals[idx];
                        idx += 1;
                    }
                }
            }
        } else if vals.len() == k * k {
            for i in 0..k {
                for j in 0..k {
                    mat[i][j] = vals[i * k + j];
                }
            }
        } else {
            return Err(rc_err(
                503,
                format!("matrix has {} elements; expected {tri_len} or {}", vals.len(), k * k),
            ));
        }
    }

    if is_corr {
        for i in 0..k {
            if (mat[i][i] - 1.0).abs() > 1e-6 {
                return Err(rc_err(
                    506,
                    format!(
                        "correlation diagonal entry ({},{}) is {} instead of 1",
                        i + 1,
                        i + 1,
                        mat[i][i]
                    ),
                ));
            }
            for j in 0..k {
                if mat[i][j] < -1.0001 || mat[i][j] > 1.0001 {
                    return Err(rc_err(
                        506,
                        "correlation matrix entries must be between -1 and 1",
                    ));
                }
            }
        }
    }
    Ok(mat)
}

pub fn ssd_init(args: &str, quiet: bool) -> Result<Dataset, String> {
    let vars: Vec<String> = args
        .split_whitespace()
        .filter(|s| !s.is_empty())
        .map(|s| s.to_string())
        .collect();
    if vars.is_empty() {
        return Err(rc_err(100, "varlist required"));
    }
    let mut seen = HashMap::new();
    for v in &vars {
        if seen.insert(v.clone(), ()).is_some() {
            return Err(rc_err(110, format!("variable {v} already defined")));
        }
    }
    let k = vars.len();
    let ssd = SsdData {
        group_var: "_group".to_string(),
        vars,
        groups: vec![SsdGroup {
            group_id: 1,
            n_obs: None,
            has_means: false,
            means: vec![f64::NAN; k],
            has_vs: false,
            vs_kind: "var".to_string(),
            vs: vec![f64::NAN; k],
            has_cc: false,
            cc_kind: "cov".to_string(),
            cc: vec![vec![f64::NAN; k]; k],
        }],
    };
    let ds = write_ssd_to_dataset(&ssd, None)?;
    if !quiet {
        println!("Summary statistics data initialized.  Next use, in any order,");
        println!();
        println!("    ssd set observations (required)");
        println!("        It is best to do this first.");
        println!();
        println!("    ssd set means (optional)");
        println!("        Default setting is to leave means unset.");
        println!();
        println!("    ssd set variances or ssd set sd (optional)");
        println!("        Use this only if you have set or will set correlations and, even");
        println!("        then, this is optional.");
        println!();
        println!("    ssd set covariances or ssd set correlations (required)");
    }
    Ok(ds)
}

pub fn ssd_set(
    ds: &Dataset,
    main_args: &str,
    lookup_mat: impl Fn(&str) -> Option<StataMatrix>,
    lookup_mata: impl Fn(&str) -> Option<StataMatrix>,
    quiet: bool,
) -> Result<Dataset, String> {
    let mut ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;

    let t = main_args.trim();
    let (first, rem1) = split_first_word(t);
    let (group_num, stat_raw, val_str) = if let Ok(g) = first.parse::<usize>() {
        let (st, vs) = split_first_word(rem1);
        (g, st.to_ascii_lowercase(), vs.trim())
    } else {
        (ssd.groups.len(), first.to_ascii_lowercase(), rem1.trim())
    };
    if group_num == 0 || group_num > ssd.groups.len() {
        return Err(rc_err(198, format!("group {group_num} not found")));
    }
    let k = ssd.vars.len();
    let grp = &mut ssd.groups[group_num - 1];

    match stat_raw.as_str() {
        "observations" | "observation" | "obs" | "ob" => {
            let n: usize = val_str
                .parse()
                .map_err(|_| rc_err(198, format!("invalid observation count '{val_str}'")))?;
            if n == 0 {
                return Err(rc_err(198, "observations must be positive"));
            }
            grp.n_obs = Some(n);
        }
        "means" | "mean" => {
            let vals = parse_number_tokens(val_str)?;
            if vals.len() != k {
                return Err(rc_err(
                    503,
                    format!("{} means supplied; expected {k}", vals.len()),
                ));
            }
            grp.means = vals;
            grp.has_means = true;
        }
        "variances" | "variance" | "var" | "va" => {
            let vals = parse_number_tokens(val_str)?;
            if vals.len() != k {
                return Err(rc_err(
                    503,
                    format!("{} variances supplied; expected {k}", vals.len()),
                ));
            }
            if vals.iter().any(|&v| v < 0.0) {
                return Err(rc_err(506, "variances must be nonnegative"));
            }
            grp.vs = vals;
            grp.vs_kind = "var".to_string();
            grp.has_vs = true;
        }
        "sd" | "sds" => {
            let vals = parse_number_tokens(val_str)?;
            if vals.len() != k {
                return Err(rc_err(
                    503,
                    format!("{} standard deviations supplied; expected {k}", vals.len()),
                ));
            }
            if vals.iter().any(|&v| v < 0.0) {
                return Err(rc_err(506, "standard deviations must be nonnegative"));
            }
            grp.vs = vals;
            grp.vs_kind = "sd".to_string();
            grp.has_vs = true;
        }
        "covariances" | "covariance" | "cov" | "co" => {
            let mat = if let Some(mname) = val_str.strip_prefix("(stata)") {
                let m = lookup_mat(mname.trim())
                    .ok_or_else(|| rc_err(111, format!("matrix {} not found", mname.trim())))?;
                if m.rows != k || m.cols != k {
                    return Err(rc_err(503, format!("matrix {} must be {k} x {k}", mname.trim())));
                }
                (0..k)
                    .map(|i| (0..k).map(|j| m.data[i * k + j]).collect())
                    .collect()
            } else if let Some(mname) = val_str.strip_prefix("(mata)") {
                let m = lookup_mata(mname.trim())
                    .ok_or_else(|| rc_err(3499, format!("Mata matrix {} not found", mname.trim())))?;
                if m.rows != k || m.cols != k {
                    return Err(rc_err(503, format!("matrix {} must be {k} x {k}", mname.trim())));
                }
                (0..k)
                    .map(|i| (0..k).map(|j| m.data[i * k + j]).collect())
                    .collect()
            } else {
                parse_tri_matrix(val_str, k, false)?
            };
            grp.cc = mat;
            grp.cc_kind = "cov".to_string();
            grp.has_cc = true;
            if !grp.has_vs {
                grp.vs = (0..k).map(|i| grp.cc[i][i]).collect();
                grp.vs_kind = "var".to_string();
                grp.has_vs = true;
            }
        }
        "correlations" | "correlation" | "corr" | "cor" => {
            let mat = if let Some(mname) = val_str.strip_prefix("(stata)") {
                let m = lookup_mat(mname.trim())
                    .ok_or_else(|| rc_err(111, format!("matrix {} not found", mname.trim())))?;
                if m.rows != k || m.cols != k {
                    return Err(rc_err(503, format!("matrix {} must be {k} x {k}", mname.trim())));
                }
                (0..k)
                    .map(|i| (0..k).map(|j| m.data[i * k + j]).collect())
                    .collect()
            } else if let Some(mname) = val_str.strip_prefix("(mata)") {
                let m = lookup_mata(mname.trim())
                    .ok_or_else(|| rc_err(3499, format!("Mata matrix {} not found", mname.trim())))?;
                if m.rows != k || m.cols != k {
                    return Err(rc_err(503, format!("matrix {} must be {k} x {k}", mname.trim())));
                }
                (0..k)
                    .map(|i| (0..k).map(|j| m.data[i * k + j]).collect())
                    .collect()
            } else {
                parse_tri_matrix(val_str, k, true)?
            };
            grp.cc = mat;
            grp.cc_kind = "corr".to_string();
            grp.has_cc = true;
        }
        other => {
            return Err(rc_err(198, format!("unknown ssd set item '{other}'")));
        }
    }

    if !quiet {
        println!("  (values recorded)");
    }
    write_ssd_to_dataset(&ssd, Some(ds))
}

pub fn ssd_addgroup(ds: &Dataset, args: &str, quiet: bool) -> Result<Dataset, String> {
    let mut ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;
    let new_name = args.trim();
    if ssd.groups.len() == 1 && !new_name.is_empty() {
        ssd.group_var = new_name.to_string();
    }
    let next_id = ssd.groups.len() as i64 + 1;
    let k = ssd.vars.len();
    ssd.groups.push(SsdGroup {
        group_id: next_id,
        n_obs: None,
        has_means: false,
        means: vec![f64::NAN; k],
        has_vs: false,
        vs_kind: "var".to_string(),
        vs: vec![f64::NAN; k],
        has_cc: false,
        cc_kind: "cov".to_string(),
        cc: vec![vec![f64::NAN; k]; k],
    });
    if !quiet {
        println!("  (group {next_id} added; group variable is {})", ssd.group_var);
    }
    write_ssd_to_dataset(&ssd, Some(ds))
}

pub fn ssd_unaddgroup(ds: &Dataset, args: &str, quiet: bool) -> Result<Dataset, String> {
    let mut ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;
    let g: usize = args
        .trim()
        .parse()
        .map_err(|_| rc_err(198, "group number required"))?;
    if ssd.groups.len() <= 1 || g == 0 || g > ssd.groups.len() {
        return Err(rc_err(198, "invalid group number"));
    }
    ssd.groups.remove(g - 1);
    for (i, grp) in ssd.groups.iter_mut().enumerate() {
        grp.group_id = (i + 1) as i64;
    }
    if !quiet {
        println!("  (group {g} removed)");
    }
    write_ssd_to_dataset(&ssd, Some(ds))
}

pub fn ssd_build(
    ds: &Dataset,
    vars: &[String],
    group_var: Option<&str>,
    mask: &[bool],
    quiet: bool,
) -> Result<Dataset, String> {
    let var_cols: Vec<usize> = vars
        .iter()
        .map(|v| ds.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let canonical_vars: Vec<String> =
        var_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let k = canonical_vars.len();
    let g_col = if let Some(gv) = group_var {
        Some(ds.column_index(gv)?)
    } else {
        None
    };

    let mut group_order: Vec<i64> = Vec::new();
    let mut group_rows: HashMap<i64, Vec<Vec<f64>>> = HashMap::new();
    for (i, row) in ds.rows.iter().enumerate() {
        if !mask[i] {
            continue;
        }
        let gid = if let Some(gc) = g_col {
            match cell_f64(&row[gc]) {
                Some(v) => v.round() as i64,
                None => continue,
            }
        } else {
            1
        };
        let mut vals = Vec::with_capacity(k);
        let mut all_ok = true;
        for &c in &var_cols {
            match cell_f64(&row[c]) {
                Some(v) => vals.push(v),
                None => {
                    all_ok = false;
                    break;
                }
            }
        }
        if !all_ok {
            continue;
        }
        if !group_rows.contains_key(&gid) {
            group_order.push(gid);
        }
        group_rows.entry(gid).or_default().push(vals);
    }
    group_order.sort();

    let mut groups = Vec::new();
    for (gi, gid) in group_order.iter().enumerate() {
        let r = &group_rows[gid];
        let n = r.len();
        if n == 0 {
            continue;
        }
        let mut means = vec![0.0; k];
        for row in r {
            for j in 0..k {
                means[j] += row[j];
            }
        }
        for j in 0..k {
            means[j] /= n as f64;
        }
        let mut cov = vec![vec![0.0; k]; k];
        let denom = if n > 1 { (n - 1) as f64 } else { 1.0 };
        for row in r {
            for a in 0..k {
                let da = row[a] - means[a];
                for b in 0..k {
                    cov[a][b] += da * (row[b] - means[b]);
                }
            }
        }
        for a in 0..k {
            for b in 0..k {
                cov[a][b] /= denom;
            }
        }
        let vs: Vec<f64> = (0..k).map(|a| cov[a][a]).collect();
        groups.push(SsdGroup {
            group_id: if g_col.is_some() { *gid } else { (gi + 1) as i64 },
            n_obs: Some(n),
            has_means: true,
            means,
            has_vs: true,
            vs_kind: "var".to_string(),
            vs,
            has_cc: true,
            cc_kind: "cov".to_string(),
            cc: cov,
        });
    }

    let gname = group_var
        .and_then(|gv| ds.column_index(gv).ok().map(|c| ds.variables[c].name.clone()))
        .unwrap_or_else(|| "_group".to_string());
    let ssd = SsdData {
        group_var: gname,
        vars: canonical_vars,
        groups,
    };
    if !quiet {
        println!("  (summary statistics dataset built)");
    }
    write_ssd_to_dataset(&ssd, Some(ds))
}

pub fn ssd_status(ds: &Dataset, quiet: bool) -> Result<HashMap<String, Cell>, String> {
    let ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;
    let complete = (0..ssd.groups.len()).all(|g| ssd.is_complete_group(g));
    let complete_means = ssd.groups.iter().all(|g| g.has_means);
    let complete_cov = ssd.groups.iter().all(|g| g.has_cc);
    let n_total: usize = ssd.groups.iter().filter_map(|g| g.n_obs).sum();
    if !quiet {
        println!();
        println!("  Summary statistics data");
        for (i, grp) in ssd.groups.iter().enumerate() {
            if ssd.groups.len() > 1 {
                println!("  Group {}:", i + 1);
            }
            let n_str = grp
                .n_obs
                .map(|n| n.to_string())
                .unwrap_or_else(|| "unset".to_string());
            println!("    Observations:  {n_str}");
            println!("    Variables:     {}", ssd.vars.len());
            println!(
                "    Means:         {}",
                if grp.has_means { "set" } else { "unset" }
            );
            println!(
                "    Var/SD:        {}",
                if grp.has_vs {
                    if grp.vs_kind == "sd" { "sd set" } else { "var set" }
                } else {
                    "unset"
                }
            );
            println!(
                "    Cov/Corr:      {}",
                if grp.has_cc {
                    if grp.cc_kind == "corr" { "corr set" } else { "cov set" }
                } else {
                    "unset"
                }
            );
        }
        println!(
            "  Status: {}",
            if complete { "complete" } else { "incomplete" }
        );
    }
    let mut r = HashMap::new();
    r.insert("N".to_string(), Cell::Number(n_total as f64));
    r.insert("k".to_string(), Cell::Number(ssd.vars.len() as f64));
    r.insert("G".to_string(), Cell::Number(ssd.groups.len() as f64));
    r.insert("complete".to_string(), Cell::Number(if complete { 1.0 } else { 0.0 }));
    r.insert("complete_means".to_string(), Cell::Number(if complete_means { 1.0 } else { 0.0 }));
    r.insert("complete_covariances".to_string(), Cell::Number(if complete_cov { 1.0 } else { 0.0 }));
    Ok(r)
}

pub fn ssd_describe(ds: &Dataset, quiet: bool) -> Result<HashMap<String, Cell>, String> {
    let ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;
    let complete = (0..ssd.groups.len()).all(|g| ssd.is_complete_group(g));
    let complete_means = ssd.groups.iter().all(|g| g.has_means);
    let complete_cov = ssd.groups.iter().all(|g| g.has_cc);
    let n_total: usize = ssd.groups.iter().filter_map(|g| g.n_obs).sum();
    if !quiet {
        println!();
        println!("  Summary statistics data");
        if !ds.dataset_label.is_empty() {
            println!("  {}", ds.dataset_label);
        }
        if ssd.groups.len() > 1 || ssd.group_var != "_group" {
            println!(
                "  Group variable: {} ({} groups)",
                ssd.group_var,
                ssd.groups.len()
            );
            let obs_list: Vec<String> = ssd
                .groups
                .iter()
                .map(|g| g.n_obs.map(|n| n.to_string()).unwrap_or_else(|| "?".to_string()))
                .collect();
            println!("  Obs by group:   {}", obs_list.join(", "));
        }
        println!("  Observations:   {n_total}");
        println!("  Variables:      {}", ssd.vars.len());
        println!("  --------------------------------------------------------------");
        for v in &ssd.vars {
            let lbl = ds
                .variable_index(v)
                .map(|i| ds.variables[i].label.as_str())
                .unwrap_or("");
            println!("    {v:<16} {lbl}");
        }
        println!("  --------------------------------------------------------------");
    }
    let mut r = HashMap::new();
    r.insert("N".to_string(), Cell::Number(n_total as f64));
    r.insert("k".to_string(), Cell::Number(ssd.vars.len() as f64));
    r.insert("G".to_string(), Cell::Number(ssd.groups.len() as f64));
    r.insert("complete".to_string(), Cell::Number(if complete { 1.0 } else { 0.0 }));
    r.insert("complete_means".to_string(), Cell::Number(if complete_means { 1.0 } else { 0.0 }));
    r.insert("complete_covariances".to_string(), Cell::Number(if complete_cov { 1.0 } else { 0.0 }));
    r.insert("groupvar".to_string(), Cell::String(ssd.group_var.clone()));
    for (i, v) in ssd.vars.iter().enumerate() {
        r.insert(format!("v{}", i + 1), Cell::String(v.clone()));
    }
    Ok(r)
}

pub fn ssd_list(ds: &Dataset, quiet: bool) -> Result<(), String> {
    let ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;
    if quiet {
        return Ok(());
    }
    let k = ssd.vars.len();
    for (gi, grp) in ssd.groups.iter().enumerate() {
        if ssd.groups.len() > 1 {
            println!(
                "\n  Group {} ({} = {}):",
                gi + 1,
                ssd.group_var,
                grp.group_id
            );
        }
        println!(
            "  Observations = {}",
            grp.n_obs
                .map(|n| n.to_string())
                .unwrap_or_else(|| "unset".to_string())
        );
        if grp.has_means {
            println!("  Means:");
            let line: Vec<String> = grp
                .means
                .iter()
                .enumerate()
                .map(|(j, v)| format!("{}: {:.7}", ssd.vars[j], v))
                .collect();
            println!("    {}", line.join("  "));
        }
        if grp.has_vs {
            println!(
                "  {}:",
                if grp.vs_kind == "sd" {
                    "Standard deviations"
                } else {
                    "Variances"
                }
            );
            let line: Vec<String> = grp
                .vs
                .iter()
                .enumerate()
                .map(|(j, v)| format!("{}: {:.7}", ssd.vars[j], v))
                .collect();
            println!("    {}", line.join("  "));
        }
        if grp.has_cc {
            println!(
                "  {}:",
                if grp.cc_kind == "corr" {
                    "Correlations"
                } else {
                    "Covariances"
                }
            );
            for i in 0..k {
                let row_s: Vec<String> = (0..=i).map(|j| format!("{:>10.3}", grp.cc[i][j])).collect();
                println!("  {:<10} {}", ssd.vars[i], row_s.join(" "));
            }
        }
    }
    Ok(())
}

pub fn ssd_repair(ds: &Dataset, quiet: bool) -> Result<Dataset, String> {
    let ssd = extract_ssd_data(ds)?
        .ok_or_else(|| rc_err(459, "data in memory are not summary statistics data"))?;
    if !quiet {
        println!("  (summary statistics data repaired)");
    }
    write_ssd_to_dataset(&ssd, Some(ds))
}

fn split_first_word(s: &str) -> (&str, &str) {
    let s = s.trim_start();
    if let Some(pos) = s.find(|c: char| c.is_whitespace()) {
        (&s[..pos], s[pos..].trim_start())
    } else {
        (s, "")
    }
}
