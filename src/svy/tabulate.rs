//! One-way and two-way survey tabulation (`svy: tabulate`), logit-transformed
//! confidence intervals, Rao-Scott first/second-order corrections (default & null),
//! Wald & log-linear Wald independence tests, and `collect` integration.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::HashMap;

use crate::dataset::{compare_cells, Cell, Dataset};
use crate::errors::rc_err;
use crate::regression::{chi2_sf, f_sf, invert_matrix, t_inv_cdf};
use crate::svy::variance::{compute_multistage_cov, compute_srs_cov, StageColumns};
use crate::svy::SvyDesign;

/// Stored tabulation state enabling `svy: tabulate, ...` replay.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct SvyTabState {
    pub is_twoway: bool,
    pub row_var: String,
    pub col_var: Option<String>,
    pub row_vlab: String,
    pub col_vlab: String,
    pub row_vals: Vec<Cell>,
    pub col_vals: Vec<Cell>,
    pub row_labels: Vec<String>,
    pub col_labels: Vec<String>,
    pub tab_var: Option<String>,
    pub r: usize,
    pub c: usize,
    pub n_obs: usize,
    pub n_sub: Option<usize>,
    pub n_pop: f64,
    pub n_subpop: Option<f64>,
    pub n_strata: usize,
    pub n_psu: usize,
    pub n_subpsu: Option<usize>,
    pub df_r: f64,
    pub total_w: f64,
    pub obs_mat: Vec<f64>,        // r x c
    pub count_mat: Vec<f64>,      // r x c
    pub prop_mat: Vec<f64>,       // r x c (cell proportions)
    pub row_prop_mat: Vec<f64>,   // r x c
    pub col_prop_mat: Vec<f64>,   // r x c
    pub row_marg: Vec<f64>,       // r (weighted totals)
    pub col_marg: Vec<f64>,       // c (weighted totals)
    /// Variance item type computed at run time: "cell" | "count" | "row" | "column"
    pub setype: String,
    pub se_mat: Vec<f64>,         // r x c for setype
    pub se_row_marg: Vec<f64>,    // r (SE of row marginal proportion or count)
    pub se_col_marg: Vec<f64>,    // c (SE of col marginal proportion or count)
    pub deff_mat: Vec<f64>,       // r x c
    pub deft_mat: Vec<f64>,       // r x c
    pub deff_sub_mat: Vec<f64>,   // r x c (srssubpop)
    pub deft_sub_mat: Vec<f64>,   // r x c (srssubpop)
    pub v_cells: Vec<f64>,        // (r*c) x (r*c) variance of cell proportions
    pub v_srs_cells: Vec<f64>,    // (r*c) x (r*c)
    pub v_srssub_cells: Vec<f64>, // (r*c) x (r*c)
    pub v_counts: Vec<f64>,       // (r*c) x (r*c) variance of weighted counts
    pub v_row: Vec<f64>,          // r x r variance of row totals
    pub v_col: Vec<f64>,          // c x c variance of col totals
    pub v_srs_row: Vec<f64>,      // r x r
    pub v_srs_col: Vec<f64>,      // c x c
    pub deff_row: Vec<f64>,       // r
    pub deft_row: Vec<f64>,       // r
    pub deff_col: Vec<f64>,       // c
    pub deft_col: Vec<f64>,       // c
    pub has_single_missing: bool,
    pub has_census: bool,
    pub tests: Option<SvyTabTests>,
    /// Whether runtime had `se`, `ci`, `deff`, `deft`, `cv`, `srssubpop`.
    pub var_computed_for: Option<String>,
    /// Whether `wald`/`llwald` were requested at runtime.
    pub has_wald: bool,
    pub has_llwald: bool,
    pub stdize_n_strata: Option<usize>,
    pub n_poststrata: Option<usize>,
    pub is_rep_vce: bool,
    pub rep_vce_label: Option<String>,
    pub n_reps: Option<usize>,
}

/// All 8 two-way independence test statistics stored in `e()`.
#[derive(Debug, Clone, Default)]
pub struct SvyTabTests {
    pub mgdeff: f64,
    pub cvgdeff: f64,
    // Pearson Rao-Scott (default)
    pub cun_pear: f64,
    pub f_pear: f64,
    pub df1_pear: f64,
    pub df2_pear: f64,
    pub p_pear: f64,
    // Pearson Rao-Scott (null)
    pub cun_penl: f64,
    pub f_penl: f64,
    pub df1_penl: f64,
    pub df2_penl: f64,
    pub p_penl: f64,
    // LR Rao-Scott (default)
    pub cun_lr: f64,
    pub f_lr: f64,
    pub df1_lr: f64,
    pub df2_lr: f64,
    pub p_lr: f64,
    // LR Rao-Scott (null)
    pub cun_lrnl: f64,
    pub f_lrnl: f64,
    pub df1_lrnl: f64,
    pub df2_lrnl: f64,
    pub p_lrnl: f64,
    // Wald (Pearson)
    pub cun_wald: f64,
    pub fun_wald: f64,
    pub pun_wald: f64,
    pub f_wald: f64,
    pub p_wald: f64,
    // Log-linear Wald
    pub cun_llw: f64,
    pub fun_llw: f64,
    pub pun_llw: f64,
    pub f_llw: f64,
    pub p_llw: f64,
    pub has_zero_cell: bool,
}

/// Display options for rendering `svy: tabulate`.
#[derive(Debug, Clone)]
pub struct SvyTabDisplayOpts {
    pub cell: bool,
    pub count: bool,
    pub row: bool,
    pub column: bool,
    pub se: bool,
    pub ci: bool,
    pub deff: bool,
    pub deft: bool,
    pub cv: bool,
    pub srssubpop: bool,
    pub obs: bool,
    pub percent: bool,
    pub vertical: bool,
    pub nomarginals: bool,
    pub nolabel: bool,
    pub notable: bool,
    pub level: f64,
    pub format: Option<String>,
    pub pearson: bool,
    pub lr: bool,
    pub null: bool,
    pub wald: bool,
    pub llwald: bool,
    pub noadjust: bool,
}

impl Default for SvyTabDisplayOpts {
    fn default() -> Self {
        Self {
            cell: false,
            count: false,
            row: false,
            column: false,
            se: false,
            ci: false,
            deff: false,
            deft: false,
            cv: false,
            srssubpop: false,
            obs: false,
            percent: false,
            vertical: false,
            nomarginals: false,
            nolabel: false,
            notable: false,
            level: 95.0,
            format: None,
            pearson: false,
            lr: false,
            null: false,
            wald: false,
            llwald: false,
            noadjust: false,
        }
    }
}

impl SvyTabDisplayOpts {
    pub fn primary_item(&self) -> &'static str {
        if self.count {
            "count"
        } else if self.row {
            "row"
        } else if self.column {
            "column"
        } else {
            "cell"
        }
    }

    #[allow(dead_code)]
    pub fn has_var_item(&self) -> bool {
        self.se || self.ci || self.deff || self.deft || self.cv || self.srssubpop
    }
}

/// Compute logit-transformed CI for proportion `p` with standard error `se`.
pub fn logit_ci(p: f64, se: f64, df_r: f64, level: f64) -> (f64, f64) {
    if !p.is_finite() || !se.is_finite() || se < 0.0 {
        return (f64::NAN, f64::NAN);
    }
    if p <= 0.0 {
        return (0.0, 0.0);
    }
    if p >= 1.0 {
        return (1.0, 1.0);
    }
    if se == 0.0 {
        return (p, p);
    }
    let tcrit = if df_r.is_finite() && df_r > 0.0 {
        t_inv_cdf(0.5 + level / 200.0, df_r)
    } else {
        crate::regression::normal_inv_cdf(0.5 + level / 200.0)
    };
    let lp = (p / (1.0 - p)).ln();
    let sel = se / (p * (1.0 - p));
    let inv_logit = |y: f64| {
        if y > 50.0 {
            1.0
        } else if y < -50.0 {
            0.0
        } else {
            let e = y.exp();
            e / (1.0 + e)
        }
    };
    (inv_logit(lp - tcrit * sel), inv_logit(lp + tcrit * sel))
}

/// Compute Wald CI for count `c` with standard error `se`.
pub fn wald_ci(val: f64, se: f64, df_r: f64, level: f64) -> (f64, f64) {
    if !val.is_finite() || !se.is_finite() || se < 0.0 {
        return (f64::NAN, f64::NAN);
    }
    let tcrit = if df_r.is_finite() && df_r > 0.0 {
        t_inv_cdf(0.5 + level / 200.0, df_r)
    } else {
        crate::regression::normal_inv_cdf(0.5 + level / 200.0)
    };
    (val - tcrit * se, val + tcrit * se)
}

fn value_label_for(ds: &Dataset, var_name: &str, cell: &Cell, nolabel: bool) -> String {
    if !nolabel {
        if let Some(meta) = ds.variables.iter().find(|v| v.name == var_name) {
            if !meta.value_label.is_empty() {
                if let Some(v) = cell.as_number() {
                    let iv = v.round() as i64;
                    if (v - iv as f64).abs() < 1e-12 {
                        if let Some(vl) = ds.value_labels.iter().find(|l| l.name() == meta.value_label) {
                            if let Some(entry) = vl.entries().iter().find(|e| e.value() == iv as i32) {
                                return entry.label().to_string();
                            }
                        }
                    }
                }
            }
        }
    }
    match cell {
        Cell::Number(v) => {
            if (*v - v.round()).abs() < 1e-12 && v.abs() < 1e15 {
                format!("{}", v.round() as i64)
            } else {
                format!("{v}")
            }
        }
        Cell::String(s) => s.clone(),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(c) => format!(".{c}"),
    }
}

/// Core computation for one-way or two-way `svy: tabulate`.
pub fn compute_svy_tabulate(
    ds: &Dataset,
    design: &SvyDesign,
    row_var: &str,
    col_var: Option<&str>,
    tab_var: Option<&str>,
    missing_opt: bool,
    base_mask: &[bool],
    subpop_mask: Option<&[bool]>,
    eff_pw_col: Option<usize>,
    primary_item: &str,
    stdize: Option<(&str, &str)>,
    matrices: &HashMap<String, crate::matrix::StataMatrix>,
    dof_override: Option<f64>,
    dofsubpop: bool,
) -> Result<SvyTabState, String> {
    let r_col = ds.column_index(row_var)?;
    let row_name = ds.variables[r_col].name.clone();
    let row_vlab = ds.variables[r_col].label.clone();
    let c_col = match col_var {
        Some(cv) => Some(ds.column_index(cv)?),
        None => None,
    };
    let col_name = c_col.map(|c| ds.variables[c].name.clone());
    let col_vlab = c_col
        .map(|c| ds.variables[c].label.clone())
        .unwrap_or_default();
    let tab_col = match tab_var {
        Some(tv) => Some(ds.column_index(tv)?),
        None => None,
    };
    let tab_name = tab_col.map(|c| ds.variables[c].name.clone());

    let stage_defs = crate::svy::variance::effective_stages(design);
    let mut design_cols = Vec::new();
    for st in &stage_defs {
        if let Some(ref s) = st.strata {
            if !s.is_empty() && s != "_n" {
                design_cols.push(ds.column_index(s)?);
            }
        }
        if !st.su.is_empty() && st.su != "_n" {
            design_cols.push(ds.column_index(&st.su)?);
        }
        if let Some(ref f) = st.fpc {
            if !f.is_empty() {
                design_cols.push(ds.column_index(f)?);
            }
        }
    }

    // Collect estimation sample rows (retaining out-of-subpop rows for variance!).
    let mut row_indices = Vec::new();
    let mut base_w = Vec::new();
    let mut in_sub_v = Vec::new();
    for r in 0..ds.row_count() {
        if !base_mask[r] {
            continue;
        }
        if design_cols.iter().any(|&c| ds.rows[r][c].is_missing()) {
            continue;
        }
        let w = if let Some(wc) = eff_pw_col {
            match ds.rows[r][wc].as_number() {
                Some(x) if x.is_finite() && x >= 0.0 => x,
                _ => continue,
            }
        } else {
            1.0
        };
        let is_s = subpop_mask.map(|m| m[r]).unwrap_or(true);
        if is_s && !missing_opt {
            if ds.rows[r][r_col].is_missing() {
                continue;
            }
            if let Some(cc) = c_col {
                if ds.rows[r][cc].is_missing() {
                    continue;
                }
            }
        }
        if is_s {
            if let Some(tc) = tab_col {
                if ds.rows[r][tc].as_number().is_none() {
                    continue;
                }
            }
        }
        row_indices.push(r);
        base_w.push(w);
        in_sub_v.push(is_s);
    }

    if row_indices.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }

    // Optional poststratification or calibration
    let ps_res = if let (Some(psv), Some(pwv)) =
        (design.poststrata.as_deref(), design.postweight.as_deref())
    {
        Some(crate::svy::calibrate::apply_poststratification(
            ds,
            &row_indices,
            &base_w,
            psv,
            pwv,
        )?)
    } else {
        None
    };
    let cal_res = if let Some(ref cal_spec) = design.calibration {
        let w_in = ps_res.as_ref().map(|p| p.weights.as_slice()).unwrap_or(&base_w);
        Some(crate::svy::calibrate::apply_calibration(
            ds,
            &row_indices,
            w_in,
            cal_spec,
            matrices,
        )?)
    } else {
        None
    };
    let eff_w: Vec<f64> = if let Some(ref c) = cal_res {
        c.weights.clone()
    } else if let Some(ref p) = ps_res {
        p.weights.clone()
    } else {
        base_w.clone()
    };

    let n_obs = row_indices.len();
    let n_pop: f64 = eff_w.iter().sum();
    let n_sub = in_sub_v.iter().filter(|&&b| b).count();
    let n_subpop: f64 = (0..n_obs)
        .filter(|&i| in_sub_v[i])
        .map(|i| eff_w[i])
        .sum();
    if n_sub == 0 {
        return Err(rc_err(2000, "no observations in subpopulation"));
    }

    // Distinct row and column values in sorted Stata order
    let mut row_vals: Vec<Cell> = Vec::new();
    let mut col_vals: Vec<Cell> = Vec::new();
    for (i, &r) in row_indices.iter().enumerate() {
        if !in_sub_v[i] {
            continue;
        }
        let rv = &ds.rows[r][r_col];
        if !row_vals
            .iter()
            .any(|existing| compare_cells(existing, rv) == std::cmp::Ordering::Equal)
        {
            row_vals.push(rv.clone());
        }
        if let Some(cc) = c_col {
            let cv = &ds.rows[r][cc];
            if !col_vals
                .iter()
                .any(|existing| compare_cells(existing, cv) == std::cmp::Ordering::Equal)
            {
                col_vals.push(cv.clone());
            }
        }
    }
    row_vals.sort_by(compare_cells);
    if col_vals.is_empty() {
        col_vals.push(Cell::Number(1.0));
    } else {
        col_vals.sort_by(compare_cells);
    }

    let n_r = row_vals.len();
    let n_c = col_vals.len();
    let k = n_r * n_c;
    let is_twoway = c_col.is_some();

    let row_labels: Vec<String> = row_vals
        .iter()
        .map(|v| value_label_for(ds, &row_name, v, false))
        .collect();
    let col_labels: Vec<String> = if let Some(ref cn) = col_name {
        col_vals
            .iter()
            .map(|v| value_label_for(ds, cn, v, false))
            .collect()
    } else {
        vec!["proportion".to_string()]
    };

    // Map each sample row to (ri, ci) and tab(x) value
    let mut row_idx_map: Vec<Option<usize>> = vec![None; n_obs];
    let mut col_idx_map: Vec<Option<usize>> = vec![None; n_obs];
    let mut tab_x: Vec<f64> = vec![1.0; n_obs];
    let mut obs_mat = vec![0.0_f64; k];
    let mut count_mat = vec![0.0_f64; k];
    for i in 0..n_obs {
        if !in_sub_v[i] {
            continue;
        }
        let r = row_indices[i];
        let rv = &ds.rows[r][r_col];
        let ri = row_vals
            .iter()
            .position(|v| compare_cells(v, rv) == std::cmp::Ordering::Equal);
        let ci = if let Some(cc) = c_col {
            let cv = &ds.rows[r][cc];
            col_vals
                .iter()
                .position(|v| compare_cells(v, cv) == std::cmp::Ordering::Equal)
        } else {
            Some(0)
        };
        let xval = tab_col
            .and_then(|tc| ds.rows[r][tc].as_number())
            .unwrap_or(1.0);
        row_idx_map[i] = ri;
        col_idx_map[i] = ci;
        tab_x[i] = xval;
        if let (Some(ri), Some(ci)) = (ri, ci) {
            let cell = ri * n_c + ci;
            obs_mat[cell] += 1.0;
            count_mat[cell] += eff_w[i] * xval;
        }
    }

    let std_info = if let Some((svar, swvar)) = stdize {
        Some(crate::svy::calibrate::prepare_stdize(
            ds,
            &row_indices,
            if subpop_mask.is_some() {
                Some(&in_sub_v)
            } else {
                None
            },
            svar,
            swvar,
        )?)
    } else {
        None
    };

    // Totals & proportions
    let mut total_w = 0.0_f64;
    let mut row_marg = vec![0.0_f64; n_r];
    let mut col_marg = vec![0.0_f64; n_c];
    for ri in 0..n_r {
        for ci in 0..n_c {
            let val = count_mat[ri * n_c + ci];
            row_marg[ri] += val;
            col_marg[ci] += val;
            total_w += val;
        }
    }
    let mut prop_mat = vec![0.0_f64; k];
    let mut row_prop_mat = vec![0.0_f64; k];
    let mut col_prop_mat = vec![0.0_f64; k];
    for ri in 0..n_r {
        for ci in 0..n_c {
            let idx = ri * n_c + ci;
            prop_mat[idx] = if total_w > 0.0 {
                count_mat[idx] / total_w
            } else {
                0.0
            };
            row_prop_mat[idx] = if row_marg[ri] > 0.0 {
                count_mat[idx] / row_marg[ri]
            } else {
                0.0
            };
            col_prop_mat[idx] = if col_marg[ci] > 0.0 {
                count_mat[idx] / col_marg[ci]
            } else {
                0.0
            };
        }
    }

    // Build linearized score helper with optional poststrat/calibration residualization
    let finish_weighted_scores = |raw: &[f64]| -> Vec<f64> {
        if let Some(ref c) = cal_res {
            crate::svy::calibrate::residualize_calibration_scores(raw, c)
        } else if let Some(ref p) = ps_res {
            crate::svy::calibrate::residualize_poststrat_scores(raw, &base_w, p)
        } else {
            raw.iter().zip(&eff_w).map(|(z, w)| z * w).collect()
        }
    };

    let stage_cols = StageColumns::extract(ds, design, &row_indices, false)?;
    let su_mode = design.effective_singleunit();
    let has_fpc = design.has_fpc1();
    let sub_ref = if subpop_mask.is_some() {
        Some(in_sub_v.as_slice())
    } else {
        None
    };

    // 1. Cell proportion scores: z_{rc,j} = x_j * (I_{rc,j} - p_{rc}) / total_w
    let mut cell_raw_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
    let mut cell_w_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
    let mut count_raw_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
    let mut count_w_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
    for ri in 0..n_r {
        for ci in 0..n_c {
            let p_rc = prop_mat[ri * n_c + ci];
            let mut z_prop = vec![0.0_f64; n_obs];
            let mut z_cnt = vec![0.0_f64; n_obs];
            for i in 0..n_obs {
                if !in_sub_v[i] {
                    continue;
                }
                let ind = if row_idx_map[i] == Some(ri) && col_idx_map[i] == Some(ci) {
                    1.0
                } else {
                    0.0
                };
                let x = tab_x[i];
                z_prop[i] = if total_w > 0.0 {
                    x * (ind - p_rc) / total_w
                } else {
                    0.0
                };
                z_cnt[i] = x * ind;
            }
            cell_w_scores.push(Some(finish_weighted_scores(&z_prop)));
            cell_raw_scores.push(Some(z_prop));
            count_w_scores.push(Some(finish_weighted_scores(&z_cnt)));
            count_raw_scores.push(Some(z_cnt));
        }
    }

    let lin_cells = compute_multistage_cov(&cell_w_scores, &stage_cols, sub_ref, &su_mode);
    let (v_srs_cells, _) = compute_srs_cov(&cell_raw_scores, &eff_w, None, has_fpc, false);
    let (v_srssub_cells, _) =
        compute_srs_cov(&cell_raw_scores, &eff_w, sub_ref, has_fpc, sub_ref.is_some());

    let lin_counts = compute_multistage_cov(&count_w_scores, &stage_cols, sub_ref, &su_mode);
    let (v_srs_counts, _) = compute_srs_cov(&count_raw_scores, &eff_w, None, has_fpc, false);
    let (v_srssub_counts, _) =
        compute_srs_cov(&count_raw_scores, &eff_w, sub_ref, has_fpc, sub_ref.is_some());

    // Row/col marginal total & proportion variances
    let mut row_raw_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_r);
    let mut row_w_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_r);
    let mut row_prop_raw: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_r);
    let mut row_prop_w: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_r);
    for ri in 0..n_r {
        let p_r = if total_w > 0.0 {
            row_marg[ri] / total_w
        } else {
            0.0
        };
        let mut z_tot = vec![0.0_f64; n_obs];
        let mut z_pr = vec![0.0_f64; n_obs];
        for i in 0..n_obs {
            if !in_sub_v[i] {
                continue;
            }
            let ind = if row_idx_map[i] == Some(ri) { 1.0 } else { 0.0 };
            let x = tab_x[i];
            z_tot[i] = x * ind;
            z_pr[i] = if total_w > 0.0 {
                x * (ind - p_r) / total_w
            } else {
                0.0
            };
        }
        row_w_scores.push(Some(finish_weighted_scores(&z_tot)));
        row_raw_scores.push(Some(z_tot));
        row_prop_w.push(Some(finish_weighted_scores(&z_pr)));
        row_prop_raw.push(Some(z_pr));
    }
    let lin_row = compute_multistage_cov(&row_w_scores, &stage_cols, sub_ref, &su_mode);
    let (v_srs_row, v_srswr_row) = compute_srs_cov(&row_raw_scores, &eff_w, sub_ref, has_fpc, false);
    let lin_row_p = compute_multistage_cov(&row_prop_w, &stage_cols, sub_ref, &su_mode);

    let mut col_raw_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_c);
    let mut col_w_scores: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_c);
    let mut col_prop_raw: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_c);
    let mut col_prop_w: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_c);
    for ci in 0..n_c {
        let p_c = if total_w > 0.0 {
            col_marg[ci] / total_w
        } else {
            0.0
        };
        let mut z_tot = vec![0.0_f64; n_obs];
        let mut z_pc = vec![0.0_f64; n_obs];
        for i in 0..n_obs {
            if !in_sub_v[i] {
                continue;
            }
            let ind = if col_idx_map[i] == Some(ci) { 1.0 } else { 0.0 };
            let x = tab_x[i];
            z_tot[i] = x * ind;
            z_pc[i] = if total_w > 0.0 {
                x * (ind - p_c) / total_w
            } else {
                0.0
            };
        }
        col_w_scores.push(Some(finish_weighted_scores(&z_tot)));
        col_raw_scores.push(Some(z_tot));
        col_prop_w.push(Some(finish_weighted_scores(&z_pc)));
        col_prop_raw.push(Some(z_pc));
    }
    let lin_col = compute_multistage_cov(&col_w_scores, &stage_cols, sub_ref, &su_mode);
    let (v_srs_col, v_srswr_col) = compute_srs_cov(&col_raw_scores, &eff_w, sub_ref, has_fpc, false);
    let lin_col_p = compute_multistage_cov(&col_prop_w, &stage_cols, sub_ref, &su_mode);

    let mut deff_row = vec![f64::NAN; n_r];
    let mut deft_row = vec![f64::NAN; n_r];
    for i in 0..n_r {
        let v = lin_row.cov[i * n_r + i];
        let vs = v_srs_row[i * n_r + i];
        let vw = v_srswr_row[i * n_r + i];
        if v.is_finite() && vs > 0.0 {
            deff_row[i] = v / vs;
        }
        if v.is_finite() && vw > 0.0 {
            deft_row[i] = (v / vw).max(0.0).sqrt();
        }
    }
    let mut deff_col = vec![f64::NAN; n_c];
    let mut deft_col = vec![f64::NAN; n_c];
    for i in 0..n_c {
        let v = lin_col.cov[i * n_c + i];
        let vs = v_srs_col[i * n_c + i];
        let vw = v_srswr_col[i * n_c + i];
        if v.is_finite() && vs > 0.0 {
            deff_col[i] = v / vs;
        }
        if v.is_finite() && vw > 0.0 {
            deft_col[i] = (v / vw).max(0.0).sqrt();
        }
    }

    // Choose SE/DEFF/DEFT matrix matching `primary_item`
    let (se_mat, deff_mat, deft_mat, deff_sub_mat, deft_sub_mat, se_row_marg, se_col_marg) =
        match primary_item {
            "count" => {
                let (_, v_srswr_c) = compute_srs_cov(&count_raw_scores, &eff_w, sub_ref, false, false);
                let (_, v_srssubwr_c) =
                    compute_srs_cov(&count_raw_scores, &eff_w, sub_ref, false, sub_ref.is_some());
                let mut se = vec![f64::NAN; k];
                let mut df = vec![f64::NAN; k];
                let mut dt = vec![f64::NAN; k];
                let mut dfs = vec![f64::NAN; k];
                let mut dts = vec![f64::NAN; k];
                for i in 0..k {
                    let v = lin_counts.cov[i * k + i];
                    if v.is_finite() {
                        se[i] = v.max(0.0).sqrt();
                    }
                    let vs = v_srs_counts[i * k + i];
                    let vw = v_srswr_c[i * k + i];
                    if v.is_finite() && vs > 0.0 {
                        df[i] = v / vs;
                    }
                    if v.is_finite() && vw > 0.0 {
                        dt[i] = (v / vw).max(0.0).sqrt();
                    }
                    let vss = v_srssub_counts[i * k + i];
                    let vsw = v_srssubwr_c[i * k + i];
                    if v.is_finite() && vss > 0.0 {
                        dfs[i] = v / vss;
                    }
                    if v.is_finite() && vsw > 0.0 {
                        dts[i] = (v / vsw).max(0.0).sqrt();
                    }
                }
                let srm: Vec<f64> = (0..n_r)
                    .map(|i| lin_row.cov[i * n_r + i].max(0.0).sqrt())
                    .collect();
                let scm: Vec<f64> = (0..n_c)
                    .map(|i| lin_col.cov[i * n_c + i].max(0.0).sqrt())
                    .collect();
                (se, df, dt, dfs, dts, srm, scm)
            }
            "row" => {
                let mut rp_raw: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
                let mut rp_w: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
                for ri in 0..n_r {
                    for ci in 0..n_c {
                        let pr = row_prop_mat[ri * n_c + ci];
                        let mr = row_marg[ri];
                        let mut z = vec![0.0_f64; n_obs];
                        for i in 0..n_obs {
                            if in_sub_v[i] && row_idx_map[i] == Some(ri) && mr > 0.0 {
                                let ind = if col_idx_map[i] == Some(ci) { 1.0 } else { 0.0 };
                                z[i] = tab_x[i] * (ind - pr) / mr;
                            }
                        }
                        rp_w.push(Some(finish_weighted_scores(&z)));
                        rp_raw.push(Some(z));
                    }
                }
                let lin_rp = compute_multistage_cov(&rp_w, &stage_cols, sub_ref, &su_mode);
                let (vs, vw) = compute_srs_cov(&rp_raw, &eff_w, sub_ref, has_fpc, false);
                let (vss, vsw) =
                    compute_srs_cov(&rp_raw, &eff_w, sub_ref, has_fpc, sub_ref.is_some());
                let mut se = vec![f64::NAN; k];
                let mut df = vec![f64::NAN; k];
                let mut dt = vec![f64::NAN; k];
                let mut dfs = vec![f64::NAN; k];
                let mut dts = vec![f64::NAN; k];
                for i in 0..k {
                    let v = lin_rp.cov[i * k + i];
                    if v.is_finite() {
                        se[i] = v.max(0.0).sqrt();
                    }
                    if v.is_finite() && vs[i * k + i] > 0.0 {
                        df[i] = v / vs[i * k + i];
                    }
                    if v.is_finite() && vw[i * k + i] > 0.0 {
                        dt[i] = (v / vw[i * k + i]).max(0.0).sqrt();
                    }
                    if v.is_finite() && vss[i * k + i] > 0.0 {
                        dfs[i] = v / vss[i * k + i];
                    }
                    if v.is_finite() && vsw[i * k + i] > 0.0 {
                        dts[i] = (v / vsw[i * k + i]).max(0.0).sqrt();
                    }
                }
                let scm: Vec<f64> = (0..n_c)
                    .map(|i| lin_col_p.cov[i * n_c + i].max(0.0).sqrt())
                    .collect();
                (se, df, dt, dfs, dts, vec![0.0; n_r], scm)
            }
            "column" => {
                let mut cp_raw: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
                let mut cp_w: Vec<Option<Vec<f64>>> = Vec::with_capacity(k);
                for ri in 0..n_r {
                    for ci in 0..n_c {
                        let pc = col_prop_mat[ri * n_c + ci];
                        let mc = col_marg[ci];
                        let mut z = vec![0.0_f64; n_obs];
                        for i in 0..n_obs {
                            if in_sub_v[i] && col_idx_map[i] == Some(ci) && mc > 0.0 {
                                let ind = if row_idx_map[i] == Some(ri) { 1.0 } else { 0.0 };
                                z[i] = tab_x[i] * (ind - pc) / mc;
                            }
                        }
                        cp_w.push(Some(finish_weighted_scores(&z)));
                        cp_raw.push(Some(z));
                    }
                }
                let lin_cp = compute_multistage_cov(&cp_w, &stage_cols, sub_ref, &su_mode);
                let (vs, vw) = compute_srs_cov(&cp_raw, &eff_w, sub_ref, has_fpc, false);
                let (vss, vsw) =
                    compute_srs_cov(&cp_raw, &eff_w, sub_ref, has_fpc, sub_ref.is_some());
                let mut se = vec![f64::NAN; k];
                let mut df = vec![f64::NAN; k];
                let mut dt = vec![f64::NAN; k];
                let mut dfs = vec![f64::NAN; k];
                let mut dts = vec![f64::NAN; k];
                for i in 0..k {
                    let v = lin_cp.cov[i * k + i];
                    if v.is_finite() {
                        se[i] = v.max(0.0).sqrt();
                    }
                    if v.is_finite() && vs[i * k + i] > 0.0 {
                        df[i] = v / vs[i * k + i];
                    }
                    if v.is_finite() && vw[i * k + i] > 0.0 {
                        dt[i] = (v / vw[i * k + i]).max(0.0).sqrt();
                    }
                    if v.is_finite() && vss[i * k + i] > 0.0 {
                        dfs[i] = v / vss[i * k + i];
                    }
                    if v.is_finite() && vsw[i * k + i] > 0.0 {
                        dts[i] = (v / vsw[i * k + i]).max(0.0).sqrt();
                    }
                }
                let srm: Vec<f64> = (0..n_r)
                    .map(|i| lin_row_p.cov[i * n_r + i].max(0.0).sqrt())
                    .collect();
                (se, df, dt, dfs, dts, srm, vec![0.0; n_c])
            }
            _ => {
                // cell
                let (_, v_srswr_p) = compute_srs_cov(&cell_raw_scores, &eff_w, sub_ref, false, false);
                let (_, v_srssubwr_p) =
                    compute_srs_cov(&cell_raw_scores, &eff_w, sub_ref, false, sub_ref.is_some());
                let mut se = vec![f64::NAN; k];
                let mut df = vec![f64::NAN; k];
                let mut dt = vec![f64::NAN; k];
                let mut dfs = vec![f64::NAN; k];
                let mut dts = vec![f64::NAN; k];
                for i in 0..k {
                    let v = lin_cells.cov[i * k + i];
                    if v.is_finite() {
                        se[i] = v.max(0.0).sqrt();
                    }
                    let vs = v_srs_cells[i * k + i];
                    let vw = v_srswr_p[i * k + i];
                    if v.is_finite() && vs > 0.0 {
                        df[i] = v / vs;
                    }
                    if v.is_finite() && vw > 0.0 {
                        dt[i] = (v / vw).max(0.0).sqrt();
                    }
                    let vss = v_srssub_cells[i * k + i];
                    let vsw = v_srssubwr_p[i * k + i];
                    if v.is_finite() && vss > 0.0 {
                        dfs[i] = v / vss;
                    }
                    if v.is_finite() && vsw > 0.0 {
                        dts[i] = (v / vsw).max(0.0).sqrt();
                    }
                }
                let srm: Vec<f64> = (0..n_r)
                    .map(|i| lin_row_p.cov[i * n_r + i].max(0.0).sqrt())
                    .collect();
                let scm: Vec<f64> = (0..n_c)
                    .map(|i| lin_col_p.cov[i * n_c + i].max(0.0).sqrt())
                    .collect();
                (se, df, dt, dfs, dts, srm, scm)
            }
        };

    let n_strata = lin_cells.stages.first().map(|s| s.n_strata).unwrap_or(1);
    let n_psu = lin_cells.n_psu;
    let n_subpsu = if subpop_mask.is_some() {
        Some(lin_cells.n_subpsu)
    } else {
        None
    };
    let df_r = match dof_override.or(design.dof) {
        Some(d) => d,
        None if dofsubpop && subpop_mask.is_some() => {
            lin_cells.n_subpsu.saturating_sub(n_strata) as f64
        }
        None => lin_cells.df_r as f64,
    };

    // Compute all 8 two-way independence tests
    let tests = if is_twoway && n_r >= 2 && n_c >= 2 {
        Some(compute_twoway_tests(
            n_r,
            n_c,
            n_sub,
            n_obs,
            df_r,
            total_w,
            &prop_mat,
            &count_mat,
            &row_marg,
            &col_marg,
            &lin_cells.cov,
            &lin_counts.cov,
        ))
    } else {
        None
    };

    Ok(SvyTabState {
        is_twoway,
        row_var: row_name,
        col_var: col_name,
        row_vlab,
        col_vlab,
        row_vals,
        col_vals,
        row_labels,
        col_labels,
        tab_var: tab_name,
        r: n_r,
        c: n_c,
        n_obs,
        n_sub: if subpop_mask.is_some() {
            Some(n_sub)
        } else {
            None
        },
        n_pop,
        n_subpop: if subpop_mask.is_some() {
            Some(n_subpop)
        } else {
            None
        },
        n_strata,
        n_psu,
        n_subpsu,
        df_r,
        total_w,
        obs_mat,
        count_mat,
        prop_mat,
        row_prop_mat,
        col_prop_mat,
        row_marg,
        col_marg,
        setype: primary_item.to_string(),
        se_mat,
        se_row_marg,
        se_col_marg,
        deff_mat,
        deft_mat,
        deff_sub_mat,
        deft_sub_mat,
        v_cells: lin_cells.cov,
        v_srs_cells,
        v_srssub_cells,
        v_counts: lin_counts.cov,
        v_row: lin_row.cov,
        v_col: lin_col.cov,
        v_srs_row,
        v_srs_col,
        deff_row,
        deft_row,
        deff_col,
        deft_col,
        has_single_missing: lin_cells.has_single_missing,
        has_census: lin_cells.has_census,
        tests,
        var_computed_for: None,
        has_wald: false,
        has_llwald: false,
        stdize_n_strata: std_info.map(|s| s.n_strata),
        n_poststrata: ps_res.map(|p| p.n_poststrata),
        is_rep_vce: false,
        rep_vce_label: None,
        n_reps: None,
    })
}

/// Compute all 8 Stata `svy: tabulate twoway` independence test statistics
/// following `[SVY] svy: tabulate twoway` Methods and formulas (Rao & Scott
/// 1984; Thomas & Rao 1987; Koch, Freeman, & Freeman 1975).
fn compute_twoway_tests(
    n_r: usize,
    n_c: usize,
    m: usize,
    m_full: usize,
    df_r: f64,
    total_w: f64,
    prop_mat: &[f64],
    count_mat: &[f64],
    row_marg: &[f64],
    col_marg: &[f64],
    v_cells: &[f64],
    v_counts: &[f64],
) -> SvyTabTests {
    let k = n_r * n_c;
    let d0 = (n_r - 1) * (n_c - 1);
    let d0_f = d0 as f64;
    let mf = m as f64;
    let mf_full = m_full as f64;
    let mut out = SvyTabTests::default();

    let pr: Vec<f64> = row_marg
        .iter()
        .map(|&v| if total_w > 0.0 { v / total_w } else { 0.0 })
        .collect();
    let pc: Vec<f64> = col_marg
        .iter()
        .map(|&v| if total_w > 0.0 { v / total_w } else { 0.0 })
        .collect();
    let mut p0 = vec![0.0_f64; k];
    let mut has_zero_cell = false;
    let mut x2_pear = 0.0_f64;
    let mut x2_lr = 0.0_f64;
    let mut x2_pear_unadj = 0.0_f64;
    let mut x2_lr_unadj = 0.0_f64;
    for ri in 0..n_r {
        for ci in 0..n_c {
            let idx = ri * n_c + ci;
            let p_rc = prop_mat[idx];
            let p0_rc = pr[ri] * pc[ci];
            p0[idx] = p0_rc;
            if p_rc <= 0.0 {
                has_zero_cell = true;
            }
            if p0_rc > 0.0 {
                let d_pear = (p_rc - p0_rc).powi(2) / p0_rc;
                x2_pear += mf * d_pear;
                x2_pear_unadj += mf_full * d_pear;
                if p_rc > 0.0 {
                    let d_lr = 2.0 * p_rc * (p_rc / p0_rc).ln();
                    x2_lr += mf * d_lr;
                    x2_lr_unadj += mf_full * d_lr;
                }
            }
        }
    }
    out.cun_pear = x2_pear_unadj;
    out.cun_penl = x2_pear_unadj;
    out.cun_lr = if has_zero_cell { f64::NAN } else { x2_lr_unadj };
    out.cun_lrnl = if has_zero_cell { f64::NAN } else { x2_lr_unadj };
    out.has_zero_cell = has_zero_cell;

    // Build contrast matrix C (k x d0) for interaction terms (r,c) in 0..n_r-1 x 0..n_c-1:
    // C[(i,j), (r,c)] = (delta_{ir} - delta_{i,n_r-1}) * (delta_{jc} - delta_{j,n_c-1})
    let mut c_mat = vec![0.0_f64; k * d0];
    for ri in 0..(n_r - 1) {
        for ci in 0..(n_c - 1) {
            let col = ri * (n_c - 1) + ci;
            for i in 0..n_r {
                let row_sgn = if i == ri {
                    1.0
                } else if i == n_r - 1 {
                    -1.0
                } else {
                    0.0
                };
                if row_sgn == 0.0 {
                    continue;
                }
                for j in 0..n_c {
                    let col_sgn = if j == ci {
                        1.0
                    } else if j == n_c - 1 {
                        -1.0
                    } else {
                        0.0
                    };
                    if col_sgn != 0.0 {
                        c_mat[(i * n_c + j) * d0 + col] = row_sgn * col_sgn;
                    }
                }
            }
        }
    }

    // Rao-Scott second-order correction helper given reference proportion vector `p_ref`
    // Uses Delta = (C' D_p^-1 V_srs D_p^-1 C)^-1 (C' D_p^-1 V D_p^-1 C)
    let rao_scott = |p_ref: &[f64]| -> Option<(f64, f64, f64, f64)> {
        // B = D_p^-1 C (k x d0)
        let mut b_mat = vec![0.0_f64; k * d0];
        for i in 0..k {
            let pv = p_ref[i];
            if pv <= 0.0 {
                continue;
            }
            for j in 0..d0 {
                b_mat[i * d0 + j] = c_mat[i * d0 + j] / pv;
            }
        }
        // Compute A_srs = B' V_srs B and A_v = B' V B
        // Note: V_srs = (diag(p_ref) - p_ref p_ref') / m, so D_p^-1 V_srs D_p^-1 = (diag(1/p_ref) - 11') / m
        // and since C' 1 = 0, we still compute directly using D_p^-1 V_srs D_p^-1 to be exact.
        let mut a_srs = vec![vec![0.0_f64; d0]; d0];
        let mut a_v = vec![vec![0.0_f64; d0]; d0];
        for a in 0..d0 {
            for b in a..d0 {
                let mut ss = 0.0_f64;
                for i in 0..k {
                    if p_ref[i] > 0.0 {
                        ss += c_mat[i * d0 + a] * c_mat[i * d0 + b] / (p_ref[i] * mf);
                    }
                }
                // Subtract (1/m) * (sum_i c[i,a]) * (sum_j c[j,b]) (= 0 for centered C)
                a_srs[a][b] = ss;
                a_srs[b][a] = ss;
                let mut sv = 0.0_f64;
                for i in 0..k {
                    let bi = b_mat[i * d0 + a];
                    if bi == 0.0 {
                        continue;
                    }
                    for j in 0..k {
                        let bj = b_mat[j * d0 + b];
                        if bj == 0.0 {
                            continue;
                        }
                        let vij = v_cells[i * k + j];
                        if vij.is_finite() {
                            sv += bi * vij * bj;
                        }
                    }
                }
                a_v[a][b] = sv;
                a_v[b][a] = sv;
            }
        }
        let a_srs_inv = invert_matrix(&a_srs).ok()?;
        let mut delta = vec![vec![0.0_f64; d0]; d0];
        for i in 0..d0 {
            for j in 0..d0 {
                let mut s = 0.0_f64;
                for l in 0..d0 {
                    s += a_srs_inv[i][l] * a_v[l][j];
                }
                delta[i][j] = s;
            }
        }
        let mut tr_d = 0.0_f64;
        let mut tr_d2 = 0.0_f64;
        for i in 0..d0 {
            tr_d += delta[i][i];
            for j in 0..d0 {
                tr_d2 += delta[i][j] * delta[j][i];
            }
        }
        if tr_d <= 0.0 || tr_d2 <= 0.0 {
            return None;
        }
        let mgdeff = tr_d / d0_f;
        let a2 = (tr_d2 / (d0_f * mgdeff * mgdeff) - 1.0).max(0.0);
        let cvgdeff = a2.sqrt();
        let d_satt = (tr_d * tr_d) / tr_d2;
        Some((tr_d, d_satt, mgdeff, cvgdeff))
    };

    if let Some((tr_d, d_satt, mgdeff, cvgdeff)) = rao_scott(prop_mat) {
        out.mgdeff = mgdeff;
        out.cvgdeff = cvgdeff;
        let f_p = x2_pear / tr_d;
        let df2 = df_r * d_satt;
        out.f_pear = f_p;
        out.df1_pear = d_satt;
        out.df2_pear = df2;
        out.p_pear = f_sf(f_p, d_satt, df2);
        if !has_zero_cell {
            let f_l = x2_lr / tr_d;
            out.f_lr = f_l;
            out.df1_lr = d_satt;
            out.df2_lr = df2;
            out.p_lr = f_sf(f_l, d_satt, df2);
        }
    }

    if let Some((tr_d, d_satt, _, _)) = rao_scott(&p0) {
        let f_p = x2_pear / tr_d;
        let df2 = df_r * d_satt;
        out.f_penl = f_p;
        out.df1_penl = d_satt;
        out.df2_penl = df2;
        out.p_penl = f_sf(f_p, d_satt, df2);
        if !has_zero_cell {
            let f_l = x2_lr / tr_d;
            out.f_lrnl = f_l;
            out.df1_lrnl = d_satt;
            out.df2_lrnl = df2;
            out.p_lrnl = f_sf(f_l, d_satt, df2);
        }
    }

    // Wald (Pearson) test on Y_rc = N_rc - N_r. * N_.c / N_.. for r < R-1, c < C-1
    if total_w > 0.0 && df_r > 0.0 {
        let mut y_vec = Vec::with_capacity(d0);
        let mut j_n = vec![0.0_f64; d0 * k];
        for ri in 0..(n_r - 1) {
            for ci in 0..(n_c - 1) {
                let row = ri * (n_c - 1) + ci;
                let nr = row_marg[ri];
                let nc = col_marg[ci];
                y_vec.push(count_mat[ri * n_c + ci] - nr * nc / total_w);
                for i in 0..n_r {
                    for j in 0..n_c {
                        let col = i * n_c + j;
                        let d_rc = if i == ri && j == ci { 1.0 } else { 0.0 };
                        let d_r = if i == ri { 1.0 } else { 0.0 };
                        let d_c = if j == ci { 1.0 } else { 0.0 };
                        j_n[row * k + col] = d_rc
                            - (d_r * nc + nr * d_c) / total_w
                            + (nr * nc) / (total_w * total_w);
                    }
                }
            }
        }
        let mut vy = vec![vec![0.0_f64; d0]; d0];
        for a in 0..d0 {
            for b in a..d0 {
                let mut s = 0.0;
                for i in 0..k {
                    let ai = j_n[a * k + i];
                    if ai == 0.0 {
                        continue;
                    }
                    for j in 0..k {
                        let bj = j_n[b * k + j];
                        if bj == 0.0 {
                            continue;
                        }
                        s += ai * v_counts[i * k + j] * bj;
                    }
                }
                vy[a][b] = s;
                vy[b][a] = s;
            }
        }
        if let Ok(vy_inv) = invert_matrix(&vy) {
            let mut w = 0.0_f64;
            for a in 0..d0 {
                for b in 0..d0 {
                    w += y_vec[a] * vy_inv[a][b] * y_vec[b];
                }
            }
            out.cun_wald = w;
            let fun = w / d0_f;
            out.fun_wald = fun;
            out.pun_wald = f_sf(fun, d0_f, df_r);
            let df2 = df_r - d0_f + 1.0;
            if df2 > 0.0 {
                let fadj = (df2 / (d0_f * df_r)) * w;
                out.f_wald = fadj;
                out.p_wald = f_sf(fadj, d0_f, df2);
            }
        }

        // Log-linear Wald test: W_LL = (C' ln p)' (C' J_p V J_p' C)^-1 (C' ln p)
        if !has_zero_cell {
            let lnp: Vec<f64> = prop_mat.iter().map(|&p| p.ln()).collect();
            let mut g_vec = vec![0.0_f64; d0];
            for a in 0..d0 {
                let mut s = 0.0;
                for i in 0..k {
                    s += c_mat[i * d0 + a] * lnp[i];
                }
                g_vec[a] = s;
            }
            let mut b_mat = vec![0.0_f64; k * d0];
            for i in 0..k {
                let inv_p = 1.0 / prop_mat[i];
                for a in 0..d0 {
                    b_mat[i * d0 + a] = c_mat[i * d0 + a] * inv_p;
                }
            }
            let mut vg = vec![vec![0.0_f64; d0]; d0];
            for a in 0..d0 {
                for b in a..d0 {
                    let mut s = 0.0;
                    for i in 0..k {
                        let ai = b_mat[i * d0 + a];
                        if ai == 0.0 {
                            continue;
                        }
                        for j in 0..k {
                            let bj = b_mat[j * d0 + b];
                            if bj == 0.0 {
                                continue;
                            }
                            s += ai * v_cells[i * k + j] * bj;
                        }
                    }
                    vg[a][b] = s;
                    vg[b][a] = s;
                }
            }
            if let Ok(vg_inv) = invert_matrix(&vg) {
                let mut w_ll = 0.0_f64;
                for a in 0..d0 {
                    for b in 0..d0 {
                        w_ll += g_vec[a] * vg_inv[a][b] * g_vec[b];
                    }
                }
                out.cun_llw = w_ll;
                let fun = w_ll / d0_f;
                out.fun_llw = fun;
                out.pun_llw = f_sf(fun, d0_f, df_r);
                let df2 = df_r - d0_f + 1.0;
                if df2 > 0.0 {
                    let fadj = (df2 / (d0_f * df_r)) * w_ll;
                    out.f_llw = fadj;
                    out.p_llw = f_sf(fadj, d0_f, df2);
                }
            }
        }
    }

    let _ = chi2_sf;
    out
}

/// Format a number using a Stata-style format like `%7.4f`, `%11.3g`, `%6.0g`, `%11.0fc`.
pub fn fmt_tab_num(val: f64, fmt: Option<&str>) -> String {
    if !val.is_finite() {
        return ".".to_string();
    }
    let f = fmt.unwrap_or("%6.0g").trim().trim_start_matches('%');
    let add_commas = f.contains('c');
    let f_clean = f.replace('c', "");
    let raw = if let Some(rest) = f_clean.strip_suffix('f') {
        let dec = rest
            .split('.')
            .nth(1)
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(4);
        format!("{val:.dec$}")
    } else if let Some(rest) = f_clean.strip_suffix('g') {
        let (w_s, d_s) = rest.split_once('.').unwrap_or((rest, "0"));
        let w = w_s.parse::<usize>().unwrap_or(6);
        let d = d_s.parse::<usize>().unwrap_or(0);
        if d > 0 {
            let abs = val.abs();
            if abs > 0.0 && (abs >= 10_f64.powi(d as i32) || abs < 1e-4) {
                let prec = d.saturating_sub(1);
                let s = format!("{val:.prec$e}");
                if let Some((m, e)) = s.split_once('e') {
                    let exp: i32 = e.parse().unwrap_or(0);
                    let sign = if exp < 0 { '-' } else { '+' };
                    format!("{m}e{sign}{:02}", exp.abs())
                } else {
                    s
                }
            } else {
                crate::interpreter::coef_table::fmt_g(val, d)
            }
        } else if w == 6 {
            // Stata %6.0g default for proportions
            if val == 0.0 {
                "0".to_string()
            } else if val.abs() == 1.0 {
                "1".to_string()
            } else if val.abs() < 1e-3 {
                format!("{val:.1e}")
            } else if val.abs() >= 1e5 {
                format!("{val:.0}")
            } else {
                let s = format!("{val:.4}");
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            }
        } else {
            crate::interpreter::coef_table::fmt_g(val, w.clamp(3, 12))
        }
    } else {
        format!("{val:.4}")
    };
    if add_commas {
        add_thousands_commas(&raw)
    } else {
        raw
    }
}

pub fn add_thousands_commas(s: &str) -> String {
    let (sign, rest) = if let Some(r) = s.strip_prefix('-') {
        ("-", r)
    } else {
        ("", s)
    };
    let (int_part, frac_part) = match rest.split_once('.') {
        Some((i, f)) => (i, Some(f)),
        None => (rest, None),
    };
    if int_part.len() <= 3 || !int_part.chars().all(|c| c.is_ascii_digit()) {
        return s.to_string();
    }
    let mut out = String::new();
    for (idx, ch) in int_part.chars().rev().enumerate() {
        if idx > 0 && idx % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    let int_fmt: String = out.chars().rev().collect();
    match frac_part {
        Some(f) => format!("{sign}{int_fmt}.{f}"),
        None => format!("{sign}{int_fmt}"),
    }
}

/// Format a printed table string for `svy: tabulate` (both one-way and two-way).
pub fn format_svy_tabulate(st: &SvyTabState, opts: &SvyTabDisplayOpts) -> Vec<String> {
    let mut lines = Vec::new();
    let mult = if opts.percent { 100.0 } else { 1.0 };
    let primary = opts.primary_item();
    let is_prop = primary != "count";
    let fmt = opts.format.as_deref();

    if !opts.notable {
        // Header block
        let pop_s = format_pop(st.n_pop);
        if st.is_rep_vce {
            let n_reps = st.n_reps.unwrap_or(0);
            lines.push(format!(
                "{:<38} Number of obs   = {:>10}",
                "",
                add_thousands_commas(&st.n_obs.to_string())
            ));
            lines.push(format!(
                "{:<38} Population size = {:>10}",
                "", pop_s
            ));
            lines.push(format!("{:<38} Replications    = {:>10}", "", n_reps));
            if st.df_r.is_finite() && st.df_r > 0.0 {
                lines.push(format!(
                    "{:<38} Design df       = {:>10}",
                    "",
                    add_thousands_commas(&(st.df_r.round() as i64).to_string())
                ));
            }
        } else {
            lines.push(format!(
                "Number of strata = {:<19} Number of obs   = {:>10}",
                st.n_strata,
                add_thousands_commas(&st.n_obs.to_string())
            ));
            lines.push(format!(
                "Number of PSUs   = {:<19} Population size = {:>10}",
                st.n_psu, pop_s
            ));
            if let (Some(ns), Some(nsp), Some(np)) = (st.n_sub, st.n_subpop, st.n_subpsu) {
                lines.push(format!(
                    "Subpop. no. PSUs = {:<19} Subpop. no. obs = {:>10}",
                    np,
                    add_thousands_commas(&ns.to_string())
                ));
                lines.push(format!(
                    "{:<38} Subpop. size    = {:>10}",
                    "",
                    format_pop(nsp)
                ));
            }
            if let Some(ns) = st.stdize_n_strata {
                lines.push(format!(
                    "N. of std strata = {:<19} Design df       = {:>10}",
                    ns,
                    add_thousands_commas(&(st.df_r.round() as i64).to_string())
                ));
            } else {
                lines.push(format!(
                    "{:<38} Design df       = {:>10}",
                    "",
                    add_thousands_commas(&(st.df_r.round() as i64).to_string())
                ));
            }
        }
        lines.push(String::new());

        let r_title = if !opts.nolabel && !st.row_vlab.is_empty() {
            st.row_vlab.as_str()
        } else {
            st.row_var.as_str()
        };
        let stub_w = st
            .row_labels
            .iter()
            .map(|s| s.len())
            .max()
            .unwrap_or(5)
            .max(r_title.len())
            .max(5)
            + 2;

        if !st.is_twoway {
            // One-way table: columns are requested items
            let mut cols: Vec<String> = Vec::new();
            let show_prop = !opts.count || opts.cell;
            if show_prop {
                cols.push(if opts.percent { "percent".into() } else { "proportion".into() });
            }
            if opts.count {
                cols.push("count".into());
            }
            if opts.se {
                cols.push("se".into());
            }
            if opts.ci {
                cols.push("lb".into());
                cols.push("ub".into());
            }
            if opts.deff {
                cols.push("deff".into());
            }
            if opts.deft {
                cols.push("deft".into());
            }
            if opts.cv {
                cols.push("cv".into());
            }
            if opts.obs {
                cols.push("obs".into());
            }
            let cw = 12usize;
            let mut hdr = format!("{r_title:>stub_w$} ");
            for cn in &cols {
                hdr.push_str(&format!(" {cn:>cw$}"));
            }
            lines.push(hdr);
            lines.push(format!(
                "{}+{}",
                "-".repeat(stub_w + 1),
                "-".repeat(cols.len() * (cw + 1))
            ));
            for ri in 0..st.r {
                let lbl = if opts.nolabel {
                    cell_plain(&st.row_vals[ri])
                } else {
                    st.row_labels[ri].clone()
                };
                let mut row_s = format!("{lbl:>stub_w$} ");
                let p = st.prop_mat[ri];
                let cnt = st.count_mat[ri];
                let se = st.se_mat[ri];
                let (lb, ub) = if is_prop {
                    logit_ci(p, se, st.df_r, opts.level)
                } else {
                    wald_ci(cnt, se, st.df_r, opts.level)
                };
                let deff = if opts.srssubpop {
                    st.deff_sub_mat[ri]
                } else {
                    st.deff_mat[ri]
                };
                let deft = if opts.srssubpop {
                    st.deft_sub_mat[ri]
                } else {
                    st.deft_mat[ri]
                };
                for cn in &cols {
                    let s = match cn.as_str() {
                        "proportion" | "percent" => fmt_tab_num(p * mult, fmt),
                        "count" => fmt_tab_num(cnt, fmt),
                        "se" => fmt_tab_num(if is_prop { se * mult } else { se }, fmt),
                        "lb" => fmt_tab_num(if is_prop { lb * mult } else { lb }, fmt),
                        "ub" => fmt_tab_num(if is_prop { ub * mult } else { ub }, fmt),
                        "deff" => format_deff(deff),
                        "deft" => format_deff(deft),
                        "cv" => {
                            let est = if is_prop { p } else { cnt };
                            if est != 0.0 && se.is_finite() {
                                format!("{:.4}", 100.0 * se / est.abs())
                            } else {
                                ".".to_string()
                            }
                        }
                        "obs" => format!("{}", st.obs_mat[ri].round() as i64),
                        _ => String::new(),
                    };
                    row_s.push_str(&format!(" {s:>cw$}"));
                }
                lines.push(row_s);
            }
            if !opts.nomarginals {
                lines.push(String::new());
                let mut tot_s = format!("{:>stub_w$} ", "Total");
                for cn in &cols {
                    let s = match cn.as_str() {
                        "proportion" => "1".to_string(),
                        "percent" => "100".to_string(),
                        "count" => fmt_tab_num(st.total_w, fmt),
                        "obs" => format!("{}", st.obs_mat.iter().sum::<f64>().round() as i64),
                        _ => String::new(),
                    };
                    tot_s.push_str(&format!(" {s:>cw$}"));
                }
                lines.push(tot_s);
            }
        } else {
            // Two-way table
            let c_title = if !opts.nolabel && !st.col_vlab.is_empty() {
                st.col_vlab.as_str()
            } else {
                st.col_var.as_deref().unwrap_or("")
            };
            let cw = if opts.ci && !opts.vertical { 17usize } else { 10usize };
            let n_disp_cols = if opts.nomarginals { st.c } else { st.c + 1 };
            lines.push(format!("{:>stub_w$}   {c_title}", ""));
            let mut hdr = format!("{r_title:>stub_w$} ");
            for ci in 0..st.c {
                let cl = if opts.nolabel {
                    cell_plain(&st.col_vals[ci])
                } else {
                    st.col_labels[ci].clone()
                };
                hdr.push_str(&format!(" {cl:>cw$}"));
            }
            if !opts.nomarginals {
                hdr.push_str(&format!(" {:>cw$}", "Total"));
            }
            lines.push(hdr);
            lines.push(format!(
                "{}+{}",
                "-".repeat(stub_w + 1),
                "-".repeat(n_disp_cols * (cw + 1))
            ));
            let val_mat = match primary {
                "count" => &st.count_mat,
                "row" => &st.row_prop_mat,
                "column" => &st.col_prop_mat,
                _ => &st.prop_mat,
            };
            for ri in 0..st.r {
                let lbl = if opts.nolabel {
                    cell_plain(&st.row_vals[ri])
                } else {
                    st.row_labels[ri].clone()
                };
                let mut l_main = format!("{lbl:>stub_w$} ");
                for ci in 0..st.c {
                    let v = val_mat[ri * st.c + ci];
                    let s = if is_prop {
                        fmt_tab_num(v * mult, fmt)
                    } else {
                        fmt_tab_num(v, fmt)
                    };
                    l_main.push_str(&format!(" {s:>cw$}"));
                }
                if !opts.nomarginals {
                    let m_s = match primary {
                        "count" => fmt_tab_num(st.row_marg[ri], fmt),
                        "row" => fmt_tab_num(1.0 * mult, fmt),
                        _ => fmt_tab_num(
                            if st.total_w > 0.0 {
                                (st.row_marg[ri] / st.total_w) * mult
                            } else {
                                0.0
                            },
                            fmt,
                        ),
                    };
                    l_main.push_str(&format!(" {m_s:>cw$}"));
                }
                lines.push(l_main);

                if opts.se {
                    let mut ls = format!("{:>stub_w$} ", "");
                    for ci in 0..st.c {
                        let se = st.se_mat[ri * st.c + ci];
                        let s = format!("({})", fmt_tab_num(if is_prop { se * mult } else { se }, fmt));
                        ls.push_str(&format!(" {s:>cw$}"));
                    }
                    lines.push(ls);
                }
                if opts.ci {
                    let mut lci = format!("{:>stub_w$} ", "");
                    let mut lci2 = format!("{:>stub_w$} ", "");
                    for ci in 0..st.c {
                        let idx = ri * st.c + ci;
                        let v = val_mat[idx];
                        let se = st.se_mat[idx];
                        let (lb, ub) = if is_prop {
                            let (a, b) = logit_ci(v, se, st.df_r, opts.level);
                            (a * mult, b * mult)
                        } else {
                            wald_ci(v, se, st.df_r, opts.level)
                        };
                        if opts.vertical {
                            lci.push_str(&format!(" {:>cw$}", fmt_tab_num(lb, fmt)));
                            lci2.push_str(&format!(" {:>cw$}", fmt_tab_num(ub, fmt)));
                        } else {
                            let s = format!("[{},{}]", fmt_tab_num(lb, fmt), fmt_tab_num(ub, fmt));
                            lci.push_str(&format!(" {s:>cw$}"));
                        }
                    }
                    lines.push(lci);
                    if opts.vertical {
                        lines.push(lci2);
                    }
                }
                if opts.obs {
                    let mut lo = format!("{:>stub_w$} ", "");
                    for ci in 0..st.c {
                        let n = st.obs_mat[ri * st.c + ci].round() as i64;
                        lo.push_str(&format!(" {n:>cw$}"));
                    }
                    if !opts.nomarginals {
                        let rn: f64 = (0..st.c).map(|ci| st.obs_mat[ri * st.c + ci]).sum();
                        lo.push_str(&format!(" {:>cw$}", rn.round() as i64));
                    }
                    lines.push(lo);
                }
            }
            if !opts.nomarginals {
                lines.push(String::new());
                let mut lt = format!("{:>stub_w$} ", "Total");
                for ci in 0..st.c {
                    let s = match primary {
                        "count" => fmt_tab_num(st.col_marg[ci], fmt),
                        "column" => fmt_tab_num(1.0 * mult, fmt),
                        _ => fmt_tab_num(
                            if st.total_w > 0.0 {
                                (st.col_marg[ci] / st.total_w) * mult
                            } else {
                                0.0
                            },
                            fmt,
                        ),
                    };
                    lt.push_str(&format!(" {s:>cw$}"));
                }
                let grand = match primary {
                    "count" => fmt_tab_num(st.total_w, fmt),
                    _ => fmt_tab_num(1.0 * mult, fmt),
                };
                lt.push_str(&format!(" {grand:>cw$}"));
                lines.push(lt);
                if opts.obs {
                    let mut lo = format!("{:>stub_w$} ", "");
                    for ci in 0..st.c {
                        let cn: f64 = (0..st.r).map(|ri| st.obs_mat[ri * st.c + ci]).sum();
                        lo.push_str(&format!(" {:>cw$}", cn.round() as i64));
                    }
                    let tn: f64 = st.obs_mat.iter().sum();
                    lo.push_str(&format!(" {:>cw$}", tn.round() as i64));
                    lines.push(lo);
                }
            }
        }
        lines.push(String::new());
        let key_lbl = match primary {
            "count" => "Weighted count",
            "row" => "Row proportion",
            "column" => "Column proportion",
            _ => "Cell proportion",
        };
        lines.push(format!("  Key: {key_lbl}"));
        if opts.obs {
            lines.push("       Number of observations".to_string());
        }
    }

    // Two-way independence test statistics
    if let Some(ref t) = st.tests {
        let d0 = (st.r - 1) * (st.c - 1);
        let any_explicit = opts.pearson || opts.lr || opts.wald || opts.llwald;
        let show_pear = !any_explicit || opts.pearson;
        if show_pear {
            lines.push("  Pearson:".to_string());
            lines.push(format!(
                "    Uncorrected   chi2({d0})          = {:>10.4}",
                t.cun_pear
            ));
            if opts.null {
                lines.push(format!(
                    "    D-B (null)    F({:.2}, {:.2})   = {:>10.4}     P = {:.4}",
                    t.df1_penl, t.df2_penl, t.f_penl, t.p_penl
                ));
            }
            lines.push(format!(
                "    Design-based  F({:.2}, {:.2})   = {:>10.4}     P = {:.4}",
                t.df1_pear, t.df2_pear, t.f_pear, t.p_pear
            ));
        }
        if opts.lr {
            lines.push("  Likelihood ratio:".to_string());
            lines.push(format!(
                "    Uncorrected   chi2({d0})          = {:>10.4}",
                t.cun_lr
            ));
            if opts.null {
                lines.push(format!(
                    "    D-B (null)    F({:.2}, {:.2})   = {:>10.4}     P = {:.4}",
                    t.df1_lrnl, t.df2_lrnl, t.f_lrnl, t.p_lrnl
                ));
            }
            lines.push(format!(
                "    Design-based  F({:.2}, {:.2})   = {:>10.4}     P = {:.4}",
                t.df1_lr, t.df2_lr, t.f_lr, t.p_lr
            ));
        }
        if opts.wald {
            let df2_adj = st.df_r - (d0 as f64) + 1.0;
            lines.push("  Wald (Pearson):".to_string());
            lines.push(format!(
                "    Unadjusted    chi2({d0})          = {:>10.4}",
                t.cun_wald
            ));
            if opts.noadjust {
                lines.push(format!(
                    "    Unadjusted    F({d0}, {:.0})         = {:>10.4}     P = {:.4}",
                    st.df_r, t.fun_wald, t.pun_wald
                ));
            }
            lines.push(format!(
                "    Adjusted      F({d0}, {:.0})         = {:>10.4}     P = {:.4}",
                df2_adj, t.f_wald, t.p_wald
            ));
        }
        if opts.llwald {
            let df2_adj = st.df_r - (d0 as f64) + 1.0;
            lines.push("  Wald (log-linear):".to_string());
            lines.push(format!(
                "    Unadjusted    chi2({d0})          = {:>10.4}",
                t.cun_llw
            ));
            if opts.noadjust {
                lines.push(format!(
                    "    Unadjusted    F({d0}, {:.0})         = {:>10.4}     P = {:.4}",
                    st.df_r, t.fun_llw, t.pun_llw
                ));
            }
            lines.push(format!(
                "    Adjusted      F({d0}, {:.0})         = {:>10.4}     P = {:.4}",
                df2_adj, t.f_llw, t.p_llw
            ));
        }
    }

    lines
}

fn format_pop(p: f64) -> String {
    if !p.is_finite() {
        return ".".to_string();
    }
    if (p - p.round()).abs() < 1e-4 && p.abs() < 1e15 {
        add_thousands_commas(&format!("{}", p.round() as i64))
    } else {
        add_thousands_commas(&format!("{p:.2}"))
    }
}

fn format_deff(v: f64) -> String {
    if !v.is_finite() {
        ".".to_string()
    } else if v.abs() >= 100.0 {
        format!("{v:.1}")
    } else if v.abs() >= 10.0 {
        format!("{v:.2}")
    } else {
        format!("{v:.3}")
    }
}

fn cell_plain(c: &Cell) -> String {
    match c {
        Cell::Number(v) => {
            if (*v - v.round()).abs() < 1e-12 && v.abs() < 1e15 {
                format!("{}", v.round() as i64)
            } else {
                format!("{v}")
            }
        }
        Cell::String(s) => s.clone(),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(ch) => format!(".{ch}"),
    }
}
