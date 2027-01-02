//! Tier A `[ST]` data management & count-time core algorithms.

use std::collections::{BTreeMap, BTreeSet};

use crate::dataset::{Cell, Dataset};
use dta::stata::dta::variable_type::VariableType;
use crate::st::{
    cell_key, fmt_cell_labeled, require_st_cols, st_id_col, CtSettings, StSettings,
};

// ---------------------------------------------------------------------------
// `stdescribe`
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct StDescribeStats {
    pub n_sub: usize,
    pub n_records: usize,
    pub rec_min: f64,
    pub rec_mean: f64,
    pub rec_med: f64,
    pub rec_max: f64,
    pub t0_min: f64,
    pub t0_mean: f64,
    pub t0_med: f64,
    pub t0_max: f64,
    pub t1_min: f64,
    pub t1_mean: f64,
    pub t1_med: f64,
    pub t1_max: f64,
    pub gap_count: usize,
    pub gap_total: f64,
    pub gap_min: f64,
    pub gap_mean: f64,
    pub gap_med: f64,
    pub gap_max: f64,
    pub tr_total: f64,
    pub tr_min: f64,
    pub tr_mean: f64,
    pub tr_med: f64,
    pub tr_max: f64,
    pub fail_total: f64,
    pub fail_min: f64,
    pub fail_mean: f64,
    pub fail_med: f64,
    pub fail_max: f64,
    #[allow(dead_code)]
    pub single_record: bool,
    pub has_gaps: bool,
    #[allow(dead_code)]
    pub has_multiple_fail: bool,
    #[allow(dead_code)]
    pub has_weights: bool,
    #[allow(dead_code)]
    pub weight_sum: f64,
}

fn summary_stats(vals: &mut [f64]) -> (f64, f64, f64, f64) {
    if vals.is_empty() {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    let min = vals[0];
    let max = vals[n - 1];
    let mean = vals.iter().sum::<f64>() / (n as f64);
    let med = if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    };
    (min, mean, med, max)
}

pub fn compute_stdescribe(ds: &Dataset, mask: &[bool]) -> Result<StDescribeStats, String> {
    let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
    let id_col = st_id_col(ds);
    let w_col = crate::st::st_weight_col(ds).map(|(_, c)| c);

    // Group spans by subject ID (or row index if no id()).
    let mut by_id: BTreeMap<String, Vec<(f64, f64, f64, f64)>> = BTreeMap::new();
    let mut n_records = 0usize;
    let mut weight_sum = 0.0_f64;
    for (r, row) in ds.rows.iter().enumerate() {
        if !mask[r] || row[st_col].as_number() != Some(1.0) {
            continue;
        }
        let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
            continue;
        };
        if !t.is_finite() || !t0.is_finite() || t <= t0 {
            continue;
        }
        let d = if row[d_col].as_number().unwrap_or(0.0) != 0.0 {
            1.0
        } else {
            0.0
        };
        let w = w_col
            .and_then(|wc| row[wc].as_number())
            .filter(|&v| v > 0.0 && v.is_finite())
            .unwrap_or(1.0);
        let key = match id_col {
            Some(ic) => cell_key(&row[ic]),
            None => format!("{r:012}"),
        };
        by_id.entry(key).or_default().push((t0, t, d, w));
        n_records += 1;
        weight_sum += w;
    }

    let n_sub = by_id.len();
    let mut rec_counts = Vec::with_capacity(n_sub);
    let mut t0_firsts = Vec::with_capacity(n_sub);
    let mut t1_lasts = Vec::with_capacity(n_sub);
    let mut gaps = Vec::new();
    let mut subj_with_gap = 0usize;
    let mut trs = Vec::with_capacity(n_sub);
    let mut fails = Vec::with_capacity(n_sub);
    let mut single_record = true;
    let mut has_multiple_fail = false;

    for spans in by_id.values_mut() {
        spans.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        if spans.len() > 1 {
            single_record = false;
        }
        rec_counts.push(spans.len() as f64);
        t0_firsts.push(spans[0].0);
        t1_lasts.push(spans[spans.len() - 1].1);
        let mut tr = 0.0;
        let mut nf = 0.0;
        let mut this_subj_gap = 0.0;
        let mut this_subj_has_gap = false;
        for (i, &(s0, s1, d, _w)) in spans.iter().enumerate() {
            tr += s1 - s0;
            nf += d;
            if i > 0 {
                let g = s0 - spans[i - 1].1;
                if g > 1e-12 {
                    this_subj_gap += g;
                    this_subj_has_gap = true;
                }
            }
        }
        if this_subj_has_gap {
            subj_with_gap += 1;
            gaps.push(this_subj_gap);
        }
        if nf > 1.0 {
            has_multiple_fail = true;
        }
        trs.push(tr);
        fails.push(nf);
    }

    let (rec_min, rec_mean, rec_med, rec_max) = summary_stats(&mut rec_counts);
    let (t0_min, t0_mean, t0_med, t0_max) = summary_stats(&mut t0_firsts);
    let (t1_min, t1_mean, t1_med, t1_max) = summary_stats(&mut t1_lasts);
    let gap_total: f64 = gaps.iter().sum();
    let gap_count = subj_with_gap;
    let (gap_min, gap_mean, gap_med, gap_max) = summary_stats(&mut gaps);
    let tr_total: f64 = trs.iter().sum();
    let (tr_min, tr_mean, tr_med, tr_max) = summary_stats(&mut trs);
    let fail_total: f64 = fails.iter().sum();
    let (fail_min, fail_mean, fail_med, fail_max) = summary_stats(&mut fails);

    Ok(StDescribeStats {
        n_sub,
        n_records,
        rec_min,
        rec_mean,
        rec_med,
        rec_max,
        t0_min,
        t0_mean,
        t0_med,
        t0_max,
        t1_min,
        t1_mean,
        t1_med,
        t1_max,
        gap_count,
        gap_total,
        gap_min,
        gap_mean,
        gap_med,
        gap_max,
        tr_total,
        tr_min,
        tr_mean,
        tr_med,
        tr_max,
        fail_total,
        fail_min,
        fail_mean,
        fail_med,
        fail_max,
        single_record,
        has_gaps: gap_count > 0,
        has_multiple_fail,
        has_weights: w_col.is_some(),
        weight_sum,
    })
}

// ---------------------------------------------------------------------------
// `stvary`
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct StVaryRow {
    pub varname: String,
    pub cons: usize,
    pub varies: usize,
    pub never: usize,
    pub always: usize,
    pub miss: usize,
}

pub fn compute_stvary(ds: &Dataset, vars: &[String], mask: &[bool]) -> Result<Vec<StVaryRow>, String> {
    let (st_col, _d_col, _t_col, _t0_col) = require_st_cols(ds)?;
    let id_col = st_id_col(ds);

    let cols: Vec<(String, usize)> = if vars.is_empty() {
        ds.variables
            .iter()
            .enumerate()
            .filter(|(_, v)| !matches!(v.name.as_str(), "_st" | "_d" | "_t" | "_t0"))
            .filter(|(i, _)| Some(*i) != id_col)
            .map(|(i, v)| (v.name.clone(), i))
            .collect()
    } else {
        let mut out = Vec::with_capacity(vars.len());
        for nm in vars {
            let idx = ds.column_index(nm)?;
            out.push((ds.variables[idx].name.clone(), idx));
        }
        out
    };

    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if !mask[r] || row[st_col].as_number() != Some(1.0) {
            continue;
        }
        let key = match id_col {
            Some(ic) => cell_key(&row[ic]),
            None => format!("{r:012}"),
        };
        groups.entry(key).or_default().push(r);
    }

    let mut rows = Vec::with_capacity(cols.len());
    for (vname, col) in cols {
        let mut cons = 0usize;
        let mut varies = 0usize;
        let mut never = 0usize;
        let mut always = 0usize;
        let mut miss = 0usize;
        for id_rows in groups.values() {
            let mut n_miss = 0usize;
            let mut n_nonmiss = 0usize;
            let mut first_val: Option<String> = None;
            let mut changed = false;
            for &r in id_rows {
                let c = &ds.rows[r][col];
                if c.is_missing() {
                    n_miss += 1;
                } else {
                    n_nonmiss += 1;
                    let k = cell_key(c);
                    match &first_val {
                        None => first_val = Some(k),
                        Some(fv) if fv != &k => changed = true,
                        _ => {}
                    }
                }
            }
            if n_nonmiss == 0 {
                always += 1;
            } else if n_miss == 0 {
                never += 1;
            } else {
                miss += 1;
            }
            if n_nonmiss > 0 {
                if changed {
                    varies += 1;
                } else {
                    cons += 1;
                }
            }
        }
        rows.push(StVaryRow {
            varname: vname,
            cons,
            varies,
            never,
            always,
            miss,
        });
    }
    Ok(rows)
}

// ---------------------------------------------------------------------------
// `stfill`
// ---------------------------------------------------------------------------

pub fn apply_stfill(
    ds: &mut Dataset,
    vars: &[String],
    baseline: bool,
    forward: bool,
) -> Result<Vec<(String, usize)>, String> {
    let (_st_col, _d_col, t_col, t0_col) = require_st_cols(ds)?;
    let id_col = st_id_col(ds)
        .ok_or_else(|| "stfill requires multiple-record data with id() set (r(119))".to_string())?;
    let cols: Vec<(String, usize)> = vars
        .iter()
        .map(|v| ds.column_index(v).map(|i| (ds.variables[i].name.clone(), i)))
        .collect::<Result<_, _>>()?;

    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (r, row) in ds.rows.iter().enumerate() {
        let key = cell_key(&row[id_col]);
        groups.entry(key).or_default().push(r);
    }
    // Sort each subject's records chronologically by (_t0, _t)
    for id_rows in groups.values_mut() {
        id_rows.sort_by(|&a, &b| {
            let t0a = ds.rows[a][t0_col].as_number().unwrap_or(f64::INFINITY);
            let t0b = ds.rows[b][t0_col].as_number().unwrap_or(f64::INFINITY);
            let ta = ds.rows[a][t_col].as_number().unwrap_or(f64::INFINITY);
            let tb = ds.rows[b][t_col].as_number().unwrap_or(f64::INFINITY);
            t0a.total_cmp(&t0b).then(ta.total_cmp(&tb))
        });
    }

    let mut changes = Vec::with_capacity(cols.len());
    for (vname, col) in cols {
        let mut n_changed = 0usize;
        for id_rows in groups.values() {
            if baseline {
                // Find the earliest nonmissing value for this subject
                let base_val = id_rows
                    .iter()
                    .find_map(|&r| {
                        let c = &ds.rows[r][col];
                        if !c.is_missing() {
                            Some(c.clone())
                        } else {
                            None
                        }
                    });
                if let Some(bv) = base_val {
                    for &r in id_rows {
                        if cell_key(&ds.rows[r][col]) != cell_key(&bv) {
                            ds.rows[r][col] = bv.clone();
                            n_changed += 1;
                        }
                    }
                }
            } else if forward {
                let mut last: Option<Cell> = None;
                for &r in id_rows {
                    let cur = ds.rows[r][col].clone();
                    if cur.is_missing() {
                        if let Some(ref lv) = last {
                            ds.rows[r][col] = lv.clone();
                            n_changed += 1;
                        }
                    } else {
                        last = Some(cur);
                    }
                }
            }
        }
        changes.push((vname, n_changed));
    }
    Ok(changes)
}

// ---------------------------------------------------------------------------
// `stjoin`
// ---------------------------------------------------------------------------

pub fn apply_stjoin(
    ds: &mut Dataset,
    censored_vals: &[f64],
) -> Result<usize, String> {
    let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
    let id_col = st_id_col(ds)
        .ok_or_else(|| "stjoin requires id() variable to be stset (r(119))".to_string())?;
    let settings = StSettings::read(ds);
    let tv_col = settings.as_ref().and_then(|s| ds.variable_index(&s.timevar));
    let t0v_col = settings.as_ref().and_then(|s| s.time0_var.as_deref()).and_then(|v| ds.variable_index(v));
    let fv_col = settings.as_ref().and_then(|s| s.fail_var.as_deref()).and_then(|v| ds.variable_index(v));
    let mut special_cols: BTreeSet<usize> = [st_col, d_col, t_col, t0_col, id_col].into_iter().collect();
    for c in [tv_col, t0v_col, fv_col].into_iter().flatten() {
        special_cols.insert(c);
    }
    let other_cols: Vec<usize> = (0..ds.variables.len())
        .filter(|i| !special_cols.contains(i))
        .collect();

    let orig_n = ds.row_count();
    let mut order: Vec<usize> = (0..orig_n).collect();
    order.sort_by(|&a, &b| {
        let ka = cell_key(&ds.rows[a][id_col]);
        let kb = cell_key(&ds.rows[b][id_col]);
        ka.cmp(&kb)
            .then_with(|| {
                let sta = ds.rows[a][st_col].as_number().unwrap_or(0.0);
                let stb = ds.rows[b][st_col].as_number().unwrap_or(0.0);
                stb.total_cmp(&sta)
            })
            .then_with(|| {
                let t0a = ds.rows[a][t0_col].as_number().unwrap_or(f64::INFINITY);
                let t0b = ds.rows[b][t0_col].as_number().unwrap_or(f64::INFINITY);
                t0a.total_cmp(&t0b)
            })
            .then_with(|| {
                let ta = ds.rows[a][t_col].as_number().unwrap_or(f64::INFINITY);
                let tb = ds.rows[b][t_col].as_number().unwrap_or(f64::INFINITY);
                ta.total_cmp(&tb)
            })
    });

    let mut out_rows: Vec<Vec<Cell>> = Vec::with_capacity(orig_n);
    for r in order {
        let cur = ds.rows[r].clone();
        let can_merge = if let Some(prev) = out_rows.last() {
            let same_id = cell_key(&prev[id_col]) == cell_key(&cur[id_col]);
            let both_st = prev[st_col].as_number() == Some(1.0)
                && cur[st_col].as_number() == Some(1.0);
            let adj = match (prev[t_col].as_number(), cur[t0_col].as_number()) {
                (Some(pt1), Some(ct0)) => (pt1 - ct0).abs() <= 1e-12,
                _ => false,
            };
            let prev_d = prev[d_col].as_number().unwrap_or(f64::NAN);
            let prev_cens = censored_vals.iter().any(|&v| (v - prev_d).abs() <= 1e-12);
            let same_other = other_cols
                .iter()
                .all(|&c| cell_key(&prev[c]) == cell_key(&cur[c]));
            same_id && both_st && adj && prev_cens && same_other
        } else {
            false
        };
        if can_merge {
            let prev = out_rows.last_mut().unwrap();
            prev[t_col] = cur[t_col].clone();
            prev[d_col] = cur[d_col].clone();
            if let Some(c) = tv_col {
                prev[c] = cur[c].clone();
            }
            if let Some(c) = fv_col {
                prev[c] = cur[c].clone();
            }
        } else {
            out_rows.push(cur);
        }
    }
    let eliminated = orig_n.saturating_sub(out_rows.len());
    ds.rows = out_rows;
    Ok(eliminated)
}

// ---------------------------------------------------------------------------
// `stbase`
// ---------------------------------------------------------------------------

pub struct StBaseInfo {
    #[allow(dead_code)]
    pub orig_n: usize,
    #[allow(dead_code)]
    pub new_n: usize,
    pub has_gaps: bool,
    pub has_mult_fail: bool,
    pub has_mult_rec: bool,
    pub cross_sec: bool,
    pub id_name: String,
    pub t0_name: String,
    pub gap_name: String,
    pub t_name: String,
    pub d_name: String,
    pub summary: Vec<(String, usize, f64, f64, f64, f64)>,
}

pub fn apply_stbase(
    ds: &mut Dataset,
    at_time: Option<f64>,
    gap_var: Option<&str>,
) -> Result<StBaseInfo, String> {
    let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
    let id_col = st_id_col(ds)
        .ok_or_else(|| "stbase requires multiple-record data with id() set (r(119))".to_string())?;
    let settings = StSettings::read(ds);
    let id_name = ds.variables[id_col].name.clone();
    let tv_col = settings.as_ref().and_then(|s| ds.variable_index(&s.timevar));
    let t0v_col = settings
        .as_ref()
        .and_then(|s| s.time0_var.as_deref())
        .and_then(|v| ds.variable_index(v));
    let fv_col = settings
        .as_ref()
        .and_then(|s| s.fail_var.as_deref())
        .and_then(|v| ds.variable_index(v));
    let orig_n = ds.row_count();

    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if row[st_col].as_number() != Some(1.0) {
            continue;
        }
        let key = cell_key(&row[id_col]);
        groups.entry(key).or_default().push(r);
    }
    for id_rows in groups.values_mut() {
        id_rows.sort_by(|&a, &b| {
            let t0a = ds.rows[a][t0_col].as_number().unwrap_or(0.0);
            let t0b = ds.rows[b][t0_col].as_number().unwrap_or(0.0);
            let ta = ds.rows[a][t_col].as_number().unwrap_or(0.0);
            let tb = ds.rows[b][t_col].as_number().unwrap_or(0.0);
            t0a.total_cmp(&t0b).then(ta.total_cmp(&tb))
        });
    }

    if let Some(at) = at_time {
        let t0_name = t0v_col
            .map(|c| ds.variables[c].name.clone())
            .unwrap_or_else(|| "time0".to_string());
        let t_name = tv_col
            .map(|c| ds.variables[c].name.clone())
            .unwrap_or_else(|| "time".to_string());
        let d_name = fv_col
            .map(|c| ds.variables[c].name.clone())
            .unwrap_or_else(|| "d".to_string());
        let gap_name = gap_var.unwrap_or("gap").to_string();

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(groups.len());
        let mut gap_vals: Vec<Cell> = Vec::with_capacity(groups.len());
        for id_rows in groups.values() {
            let first_r = id_rows[0];
            let last_r = *id_rows.last().unwrap();
            let min_t0 = ds.rows[first_r][t0_col].as_number().unwrap_or(0.0);
            let max_t = ds.rows[last_r][t_col].as_number().unwrap_or(0.0);
            if min_t0 > at + 1e-12 || max_t < at - 1e-12 {
                continue;
            }
            let total_gap: f64 = id_rows
                .windows(2)
                .map(|w| {
                    let prev_t = ds.rows[w[0]][t_col].as_number().unwrap_or(0.0);
                    let cur_t0 = ds.rows[w[1]][t0_col].as_number().unwrap_or(0.0);
                    if cur_t0 <= at + 1e-12 {
                        (cur_t0.min(at) - prev_t).max(0.0)
                    } else {
                        0.0
                    }
                })
                .sum();
            let mut n_fail = 0.0;
            for &r in id_rows {
                let t = ds.rows[r][t_col].as_number().unwrap_or(0.0);
                let d = ds.rows[r][d_col].as_number().unwrap_or(0.0);
                if t <= at + 1e-12 && d != 0.0 {
                    n_fail += 1.0;
                }
            }
            let mut base_row = ds.rows[first_r].clone();
            if let Some(c) = t0v_col {
                base_row[c] = Cell::Number(min_t0);
            }
            if let Some(c) = tv_col {
                base_row[c] = Cell::Number(at);
            }
            if let Some(c) = fv_col {
                base_row[c] = Cell::Number(n_fail);
            }
            new_rows.push(base_row);
            gap_vals.push(Cell::Number(total_gap));
        }

        let new_n = new_rows.len();
        ds.rows = new_rows;
        for sv in ["_st", "_d", "_t", "_t0", "_origin"] {
            let _ = ds.drop_variable(sv);
        }
        crate::st::clear_all_st_chars(ds);
        if ds.variable_index(&gap_name).is_none() {
            ds.add_variable(gap_name.clone(), VariableType::Double, gap_vals)?;
        }
        // Reorder columns to match Stata: id, covariates..., fail, time, time0, gap.
        let mut order: Vec<usize> = Vec::with_capacity(ds.variables.len());
        if let Some(i) = ds.variable_index(&id_name) {
            order.push(i);
        }
        let trailing: Vec<Option<usize>> = vec![
            ds.variable_index(&d_name),
            ds.variable_index(&t_name),
            ds.variable_index(&t0_name),
            ds.variable_index(&gap_name),
        ];
        for i in 0..ds.variables.len() {
            if order.contains(&i) || trailing.contains(&Some(i)) {
                continue;
            }
            order.push(i);
        }
        for idx in trailing.into_iter().flatten() {
            if !order.contains(&idx) {
                order.push(idx);
            }
        }
        if order.len() == ds.variables.len() {
            let old_vars = std::mem::take(&mut ds.variables);
            ds.variables = order.iter().map(|&i| old_vars[i].clone()).collect();
            for row in &mut ds.rows {
                let old_row = std::mem::take(row);
                *row = order.iter().map(|&i| old_row[i].clone()).collect();
            }
        }
        let col_stats = |nm: &str| -> (String, usize, f64, f64, f64, f64) {
            if let Some(ci) = ds.variable_index(nm) {
                let vals: Vec<f64> = ds
                    .rows
                    .iter()
                    .filter_map(|r| r[ci].as_number())
                    .collect();
                let n = vals.len();
                if n == 0 {
                    return (nm.to_string(), 0, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
                }
                let mean = vals.iter().sum::<f64>() / (n as f64);
                let var = if n > 1 {
                    vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / ((n - 1) as f64)
                } else {
                    0.0
                };
                let mn = vals.iter().copied().fold(f64::INFINITY, f64::min);
                let mx = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                (nm.to_string(), n, mean, var.sqrt(), mn, mx)
            } else {
                (nm.to_string(), 0, f64::NAN, f64::NAN, f64::NAN, f64::NAN)
            }
        };
        let summary = vec![
            col_stats(&t0_name),
            col_stats(&gap_name),
            col_stats(&t_name),
            col_stats(&d_name),
        ];
        return Ok(StBaseInfo {
            orig_n,
            new_n,
            has_gaps: false,
            has_mult_fail: false,
            has_mult_rec: false,
            cross_sec: true,
            id_name,
            t0_name,
            gap_name,
            t_name,
            d_name,
            summary,
        });
    }

    // Without `at()`: collapse contiguous non-failing, non-gapped spells, keep baseline covariates,
    // and propagate cumulative failure status within each subject (`mfail.dta` Stata semantics).
    let mut has_gaps = false;
    let mut has_mult_fail = false;
    let mut has_mult_rec = false;
    let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(orig_n);
    for id_rows in groups.values() {
        let base_template = ds.rows[id_rows[0]].clone();
        let mut seen_fail = false;
        let mut spell_start = 0usize;
        let mut id_out_count = 0usize;
        for k in 0..id_rows.len() {
            let r = id_rows[k];
            let cur_t = ds.rows[r][t_col].as_number().unwrap_or(0.0);
            let cur_d = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
            let gap_next = if k + 1 < id_rows.len() {
                let nt0 = ds.rows[id_rows[k + 1]][t0_col].as_number().unwrap_or(0.0);
                nt0 > cur_t + 1e-12
            } else {
                false
            };
            if gap_next {
                has_gaps = true;
            }
            if cur_d && seen_fail {
                has_mult_fail = true;
            }
            if k + 1 < id_rows.len() && seen_fail {
                has_mult_fail = true;
            }
            let end_spell = k + 1 == id_rows.len() || cur_d || gap_next;
            if end_spell {
                let sr = id_rows[spell_start];
                let st0 = ds.rows[sr][t0_col].as_number().unwrap_or(0.0);
                let eff_d = if cur_d || seen_fail { 1.0 } else { 0.0 };
                let mut row = base_template.clone();
                row[st_col] = Cell::Number(1.0);
                row[t0_col] = Cell::Number(st0);
                row[t_col] = Cell::Number(cur_t);
                row[d_col] = Cell::Number(eff_d);
                if let Some(c) = t0v_col {
                    row[c] = Cell::Number(st0);
                }
                if let Some(c) = tv_col {
                    row[c] = Cell::Number(cur_t);
                }
                if let Some(c) = fv_col {
                    row[c] = Cell::Number(eff_d);
                }
                new_rows.push(row);
                id_out_count += 1;
                spell_start = k + 1;
            }
            if cur_d {
                seen_fail = true;
            }
        }
        if id_out_count > 1 {
            has_mult_rec = true;
        }
    }

    let new_n = new_rows.len();
    ds.rows = new_rows;
    Ok(StBaseInfo {
        orig_n,
        new_n,
        has_gaps,
        has_mult_fail,
        has_mult_rec,
        cross_sec: false,
        id_name,
        t0_name: String::new(),
        gap_name: String::new(),
        t_name: String::new(),
        d_name: String::new(),
        summary: Vec::new(),
    })
}

// ---------------------------------------------------------------------------
// `cttost`
// ---------------------------------------------------------------------------

pub fn apply_cttost(ds: &mut Dataset) -> Result<(usize, usize), String> {
    let ct = CtSettings::read(ds)
        .ok_or_else(|| "data not ctset (r(119))".to_string())?;
    let t_col = ds.column_index(&ct.t)?;
    let nfail_col = ds.column_index(&ct.nfail)?;
    let ncens_col = match &ct.ncens {
        Some(v) => Some(ds.column_index(v)?),
        None => None,
    };
    let nent_col = match &ct.nent {
        Some(v) => Some(ds.column_index(v)?),
        None => None,
    };
    let by_cols: Vec<usize> = ct
        .by
        .iter()
        .map(|v| ds.column_index(v))
        .collect::<Result<_, _>>()?;

    let orig_n = ds.row_count();
    let mut new_rows: Vec<Vec<Cell>> = Vec::new();
    let mut w_vals: Vec<Cell> = Vec::new();
    let mut fail_vals: Vec<Cell> = Vec::new();
    let mut out_t_vals: Vec<Cell> = Vec::new();

    // Group by `by` variables
    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (r, row) in ds.rows.iter().enumerate() {
        let key = if by_cols.is_empty() {
            String::new()
        } else {
            by_cols
                .iter()
                .map(|&c| cell_key(&row[c]))
                .collect::<Vec<_>>()
                .join("|")
        };
        groups.entry(key).or_default().push(r);
    }

    for id_rows in groups.values_mut() {
        id_rows.sort_by(|&a, &b| {
            let ta = ds.rows[a][t_col].as_number().unwrap_or(f64::INFINITY);
            let tb = ds.rows[b][t_col].as_number().unwrap_or(f64::INFINITY);
            ta.total_cmp(&tb)
        });
        // Check if `nent` is provided (late entries) or not (assume everyone enters at 0)
        for &r in id_rows.iter() {
            let row = &ds.rows[r];
            let Some(t) = row[t_col].as_number() else {
                continue;
            };
            let nf = row[nfail_col].as_number().unwrap_or(0.0);
            let nc = ncens_col.and_then(|c| row[c].as_number()).unwrap_or(0.0);
            let _ne = nent_col.and_then(|c| row[c].as_number()).unwrap_or(0.0);
            if nf > 0.0 {
                new_rows.push(row.clone());
                out_t_vals.push(Cell::Number(t));
                fail_vals.push(Cell::Number(1.0));
                w_vals.push(Cell::Number(nf));
            }
            if nc > 0.0 {
                new_rows.push(row.clone());
                out_t_vals.push(Cell::Number(t));
                fail_vals.push(Cell::Number(0.0));
                w_vals.push(Cell::Number(nc));
            }
        }
    }

    let n_new = new_rows.len();
    let fail_name = ct.nfail.clone();
    let t_name = ct.t.clone();
    // Keep only `by` vars and `t`, then add `fail` (0/1) and `w` (frequency)
    let mut keep_vars: Vec<crate::dataset::VariableMeta> = Vec::new();
    let mut keep_idx: Vec<usize> = Vec::new();
    for &bc in &by_cols {
        if !keep_idx.contains(&bc) {
            keep_vars.push(ds.variables[bc].clone());
            keep_idx.push(bc);
        }
    }
    let built_rows: Vec<Vec<Cell>> = new_rows
        .iter()
        .map(|r| keep_idx.iter().map(|&c| r[c].clone()).collect())
        .collect();
    ds.variables = keep_vars;
    ds.rows = built_rows;
    ds.add_variable(t_name, VariableType::Double, out_t_vals)?;
    ds.add_variable(fail_name, VariableType::Byte, fail_vals)?;
    ds.add_variable("w".to_string(), VariableType::Double, w_vals)?;
    Ok((orig_n, n_new))
}

// ---------------------------------------------------------------------------
// Formatting helper for `stdescribe` / `stvary`
// ---------------------------------------------------------------------------

pub fn format_stdescribe_table(ds: &Dataset, s: &StDescribeStats) -> Vec<String> {
    let fg = |v: f64| crate::st::fmt_num(v, 10);
    let mut lines = Vec::new();
    lines.extend(crate::st::format_st_show_lines(ds));
    lines.push(String::new());
    lines.push(format!(
        "{:<32} {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
        "Category", "Total", "Mean", "Min", "Median", "Max"
    ));
    lines.push("-".repeat(92));
    lines.push(format!("{:<32} {:>10}", "Number of subjects", s.n_sub));
    lines.push(format!(
        "{:<32} {:>10}  {}  {}  {}  {}",
        "Number of records",
        s.n_records,
        fg(s.rec_mean),
        fg(s.rec_min),
        fg(s.rec_med),
        fg(s.rec_max)
    ));
    lines.push(String::new());
    lines.push(format!(
        "{:<32} {:>10}  {}  {}  {}  {}",
        "Entry time (first)",
        "",
        fg(s.t0_mean),
        fg(s.t0_min),
        fg(s.t0_med),
        fg(s.t0_max)
    ));
    lines.push(format!(
        "{:<32} {:>10}  {}  {}  {}  {}",
        "Exit time (final)",
        "",
        fg(s.t1_mean),
        fg(s.t1_min),
        fg(s.t1_med),
        fg(s.t1_max)
    ));
    lines.push(String::new());
    if s.has_gaps {
        lines.push(format!(
            "{:<32} {:>10}  {}  {}  {}  {}",
            "Subjects with gap",
            s.gap_count,
            fg(s.gap_mean),
            fg(s.gap_min),
            fg(s.gap_med),
            fg(s.gap_max)
        ));
        lines.push(format!(
            "{:<32} {:>10}  {}  {}  {}  {}",
            "Time on gap",
            fg(s.gap_total),
            fg(s.gap_mean),
            fg(s.gap_min),
            fg(s.gap_med),
            fg(s.gap_max)
        ));
    } else {
        lines.push(format!("{:<32} {:>10}", "Subjects with gap", 0));
        lines.push(format!("{:<32} {:>10}", "Time on gap if gap", 0));
    }
    lines.push(format!(
        "{:<32} {:>10}  {}  {}  {}  {}",
        "Time at risk",
        fg(s.tr_total),
        fg(s.tr_mean),
        fg(s.tr_min),
        fg(s.tr_med),
        fg(s.tr_max)
    ));
    lines.push(String::new());
    lines.push(format!(
        "{:<32} {:>10}  {}  {}  {}  {}",
        "Failures",
        fg(s.fail_total),
        fg(s.fail_mean),
        fg(s.fail_min),
        fg(s.fail_med),
        fg(s.fail_max)
    ));
    lines.push("-".repeat(92));
    lines
}

pub fn format_stvary_table(ds: &Dataset, rows: &[StVaryRow]) -> Vec<String> {
    let mut lines = Vec::new();
    lines.extend(crate::st::format_st_show_lines(ds));
    lines.push(String::new());
    lines.push(format!(
        "{:>16} | {:>9} {:>9} {:>9} {:>9} {:>9}",
        "Variable", "Constant", "Varying", "Never", "Always", "Sometimes"
    ));
    lines.push(format!("{}+{}", "-".repeat(17), "-".repeat(52)));
    for r in rows {
        lines.push(format!(
            "{:>16} | {:>9} {:>9} {:>9} {:>9} {:>9}",
            r.varname, r.cons, r.varies, r.never, r.always, r.miss
        ));
    }
    let _ = fmt_cell_labeled;
    lines
}
