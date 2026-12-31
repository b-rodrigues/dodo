use crate::mi::{rubin_combine, RubinResult};
use crate::regression::{f_sf, invert_matrix, t_inv_cdf, DesignTerm};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// Single saved completed-data estimation inside a `.ster` file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SterEst {
    pub m_id: usize,
    pub n_obs: usize,
    pub df_r: usize,
    pub noconstant: bool,
    pub kind_name: String,
    pub param_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub coefs: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub rc: i32,
    #[serde(default)]
    pub df_r_posted: Option<f64>,
    #[serde(default)]
    pub categories: Vec<f64>,
    #[serde(default)]
    pub base_outcome: Option<f64>,
    #[serde(default)]
    pub offset_col: Option<usize>,
    #[serde(default)]
    pub offset_is_log: bool,
    #[serde(default)]
    pub var_names: Vec<String>,
    #[serde(skip)]
    pub missing_offset_var: Option<String>,
}

/// Cached raw per-imputation estimates on `Interpreter` for replay (`mcerror`, `dftable`, `vartable`, `or`, `hr`).
#[derive(Debug, Clone)]
pub struct MiEstCache {
    pub ster: SterFile,
    pub df_c: Option<f64>,
    pub nosmall: bool,
    pub ufmitest: bool,
    pub level: f64,
    pub eform_label: Option<String>,
    pub exprs: Vec<(String, String)>,
    pub esampvary: bool,
    pub errorok: bool,
    #[allow(dead_code)]
    pub modeltest_idx: Vec<usize>,
}

/// Self-describing `.ster` file produced by `mi estimate, saving(filename)`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SterFile {
    pub cmd: String,
    pub cmdline: String,
    pub depvar: String,
    pub title: String,
    pub wvce: String,
    pub ests: Vec<SterEst>,
}

impl SterFile {
    pub fn save(&self, path: &Path) -> Result<(), String> {
        let data =
            toml::to_string(self).map_err(|e| format!("failed to serialize miest file: {e}"))?;
        std::fs::write(path, data).map_err(|e| format!("failed to write {}: {e}", path.display()))
    }

    pub fn load(path: &Path) -> Result<Self, String> {
        let txt = std::fs::read_to_string(path)
            .map_err(|_| crate::errors::rc_err(601, format!("file {} not found", path.display())))?;
        toml::from_str(&txt).map_err(|e| {
            crate::errors::rc_err(
                610,
                format!(
                    "file {} is not a valid Dodo miest file: {e}",
                    path.display()
                ),
            )
        })
    }
}

/// Li–Raghunathan–Rubin (1991) large-sample denominator degrees of freedom.
pub fn lrr_df(k: usize, m: usize, r_avg: f64) -> f64 {
    if r_avg <= 1e-12 {
        return 1e9;
    }
    let kf = k as f64;
    let t = kf * ((m.saturating_sub(1)) as f64);
    if t > 4.0 {
        4.0 + (t - 4.0) * (1.0 + (1.0 - 2.0 / t) / r_avg).powi(2)
    } else if t > 0.0 {
        0.5 * t * (1.0 + 1.0 / kf) * (1.0 + 1.0 / r_avg).powi(2)
    } else {
        1e9
    }
}

/// Exact Reiter (2007, *Biometrika* 94:502–508, eq. 5) small-sample denominator
/// degrees of freedom for equal-FMI multi-component Wald F-tests.
pub fn reiter_df(k: usize, m: usize, r_avg: f64, df_c: f64) -> f64 {
    if r_avg <= 1e-12 {
        return ((df_c + 1.0) / (df_c + 3.0)) * df_c;
    }
    let kf = k as f64;
    let mf = m as f64;
    let t = kf * (mf - 1.0);
    if t <= 4.0 {
        let gamma = r_avg / (1.0 + r_avg);
        let nu_obs = df_c * (df_c + 1.0) * (1.0 - gamma).max(1e-12) / (df_c + 3.0);
        let nu_large = (mf - 1.0) * (1.0 + 1.0 / r_avg).powi(2);
        let nu_1 = 1.0 / (1.0 / nu_large + 1.0 / nu_obs);
        return (kf + 1.0) * nu_1 / 2.0;
    }
    let a = r_avg * t / (t - 2.0);
    let vs = ((df_c + 1.0) / (df_c + 3.0)) * df_c;
    let c0 = 1.0 / (t - 4.0);
    let c1 = vs - 2.0 * (1.0 + a);
    let c2 = vs - 4.0 * (1.0 + a);
    if c2 > 1e-6 && c1 > 1e-6 {
        let op = 1.0 + a;
        let z = 1.0 / c2
            + c0 * (a * a * c1) / (op * op * c2)
            + c0 * (8.0 * a * a * c1) / (op * c2 * c2)
            + c0 * (4.0 * a * a) / (op * c2)
            + c0 * (4.0 * a * a) / (c2 * c1)
            + c0 * (16.0 * a * a) / (c2 * c2);
        4.0 + 1.0 / z
    } else {
        let gamma = r_avg / (1.0 + r_avg);
        let nu_obs = vs * (1.0 - gamma).max(1e-12);
        let nu_large = lrr_df(k, m, r_avg);
        1.0 / (1.0 / nu_large + 1.0 / nu_obs)
    }
}

#[derive(Debug, Clone)]
pub struct MiWaldResult {
    pub f_stat: f64,
    pub df_m: usize,
    pub df_r: f64,
    pub p_val: f64,
    pub rvi: f64,
}

/// Multi-component Wald F-test for `H_0: q = 0` after Rubin combination.
#[allow(clippy::needless_range_loop)]
pub fn mi_wald_test(
    q_bar: &[f64],
    w_sub: &[Vec<f64>],
    b_sub: &[Vec<f64>],
    m: usize,
    df_c: Option<f64>,
    nosmall: bool,
    ufmitest: bool,
) -> Result<MiWaldResult, String> {
    let k = q_bar.len();
    if k == 0 {
        return Err("mi wald test: zero constraints".to_string());
    }
    let m_f = m as f64;
    let w_inv = invert_matrix(w_sub)?;
    let mut tr_bw = 0.0;
    for i in 0..k {
        for j in 0..k {
            tr_bw += b_sub[i][j] * w_inv[j][i];
        }
    }
    let r_avg = ((1.0 + 1.0 / m_f) * tr_bw / (k as f64)).max(0.0);

    let (f_stat, df_r) = if !ufmitest {
        let mut quad = 0.0;
        for i in 0..k {
            for j in 0..k {
                quad += q_bar[i] * w_inv[i][j] * q_bar[j];
            }
        }
        let f = (quad / ((k as f64) * (1.0 + r_avg))).max(0.0);
        let dfr = if k == 1 {
            // Single constraint: exact univariate Barnard-Rubin (1999) df
            let nu_large = if r_avg > 1e-12 {
                (m_f - 1.0) * (1.0 + 1.0 / r_avg).powi(2)
            } else {
                1e9
            };
            if !nosmall {
                if let Some(dfc) = df_c.filter(|&v| v > 0.0) {
                    let gamma = r_avg / (1.0 + r_avg);
                    let nu_obs = dfc * (dfc + 1.0) * (1.0 - gamma).max(1e-12) / (dfc + 3.0);
                    1.0 / (1.0 / nu_large + 1.0 / nu_obs)
                } else {
                    nu_large
                }
            } else {
                nu_large
            }
        } else if !nosmall {
            if let Some(dfc) = df_c.filter(|&v| v > 0.0) {
                reiter_df(k, m, r_avg, dfc)
            } else {
                lrr_df(k, m, r_avg)
            }
        } else {
            lrr_df(k, m, r_avg)
        };
        (f, dfr)
    } else {
        let infl = 1.0 + 1.0 / m_f;
        let mut t_mat = vec![vec![0.0; k]; k];
        for i in 0..k {
            for j in 0..k {
                t_mat[i][j] = w_sub[i][j] + infl * b_sub[i][j];
            }
        }
        let t_inv = invert_matrix(&t_mat)?;
        let mut quad = 0.0;
        for i in 0..k {
            for j in 0..k {
                quad += q_bar[i] * t_inv[i][j] * q_bar[j];
            }
        }
        let f = (quad / (k as f64)).max(0.0);
        // Unrestricted FMI denominator df: Stata [MI] mi estimate eq. (5) /
        // Barnard-Rubin (1999) / Marchenko-Reiter (2009).
        let nu_large = if r_avg > 1e-12 {
            (m_f - 1.0) * (1.0 + 1.0 / r_avg).powi(2)
        } else {
            1e9
        };
        let dfr = if !nosmall {
            if let Some(dfc) = df_c.filter(|&v| v > 0.0) {
                let mut tr_bt = 0.0;
                for i in 0..k {
                    for j in 0..k {
                        tr_bt += b_sub[i][j] * t_inv[j][i];
                    }
                }
                let gamma_u = (infl * tr_bt / (k as f64)).clamp(0.0, 1.0 - 1e-12);
                let nu_obs = dfc * (dfc + 1.0) * (1.0 - gamma_u) / (dfc + 3.0);
                if r_avg > 1e-12 {
                    1.0 / (1.0 / nu_large + 1.0 / nu_obs)
                } else {
                    nu_obs
                }
            } else {
                nu_large
            }
        } else {
            nu_large
        };
        (f, dfr)
    };
    let p_val = f_sf(f_stat, k as f64, df_r);
    Ok(MiWaldResult {
        f_stat,
        df_m: k,
        df_r,
        p_val,
        rvi: r_avg,
    })
}

/// Extended Rubin summary including t-stats, p-values, CIs, and PISE.
#[derive(Debug, Clone)]
pub struct RubinFull {
    pub base: RubinResult,
    pub t_mi: Vec<f64>,
    pub p_mi: Vec<f64>,
    pub ci_lo: Vec<f64>,
    pub ci_hi: Vec<f64>,
    pub pise_mi: Vec<f64>,
    pub rvi_avg: f64,
    pub fmi_max: f64,
    pub df_min: f64,
    pub df_avg: f64,
    pub df_max: f64,
}

pub fn rubin_full(
    param_names: Vec<String>,
    q_list: &[Vec<f64>],
    u_list: &[Vec<Vec<f64>>],
    n_list: &[usize],
    df_c: Option<f64>,
    nosmall: bool,
    level: f64,
) -> Result<RubinFull, String> {
    let base = rubin_combine(param_names, q_list, u_list, n_list, df_c, nosmall)?;
    let k = base.param_names.len();
    let alpha = (1.0 - level / 100.0) * 0.5;
    let mut t_mi = Vec::with_capacity(k);
    let mut p_mi = Vec::with_capacity(k);
    let mut ci_lo = Vec::with_capacity(k);
    let mut ci_hi = Vec::with_capacity(k);
    let mut pise_mi = Vec::with_capacity(k);

    let is_omitted = |j: usize| {
        base.b_mi[j].abs() <= 1e-30
            && base.w_mi[j][j].abs() <= 1e-30
            && base.b_var_mi[j][j].abs() <= 1e-30
    };

    for j in 0..k {
        let se = base.se_mi[j];
        let df = base.df_mi[j];
        if is_omitted(j) || se <= 1e-30 || df <= 0.0 {
            t_mi.push(0.0);
            p_mi.push(0.0);
            ci_lo.push(base.b_mi[j]);
            ci_hi.push(base.b_mi[j]);
            pise_mi.push(0.0);
            continue;
        }
        let t = base.b_mi[j] / se;
        let p = if df > 1e7 {
            2.0 * (1.0 - crate::regression::normal_cdf(t.abs()))
        } else {
            f_sf(t * t, 1.0, df)
        };
        let tcrit = if df > 1e7 {
            crate::regression::normal_inv_cdf(1.0 - alpha)
        } else {
            t_inv_cdf(1.0 - alpha, df)
        };
        t_mi.push(t);
        p_mi.push(p);
        ci_lo.push(base.b_mi[j] - tcrit * se);
        ci_hi.push(base.b_mi[j] + tcrit * se);
        let w = base.w_mi[j][j];
        let v = base.v_mi[j][j];
        pise_mi.push(if w > 1e-30 {
            ((v / w).sqrt() - 1.0) * 100.0
        } else {
            0.0
        });
    }
    let active: Vec<usize> = (0..k).filter(|&j| !is_omitted(j)).collect();
    let ka = active.len();
    // Stata's Average RVI is the multivariate average RVI: (1 + 1/M) * tr(B * W^-1) / k_active
    let rvi_avg = if ka > 0 {
        let mut w_act = vec![vec![0.0; ka]; ka];
        let mut b_act = vec![vec![0.0; ka]; ka];
        for (ii, &ri) in active.iter().enumerate() {
            for (jj, &cj) in active.iter().enumerate() {
                w_act[ii][jj] = base.w_mi[ri][cj];
                b_act[ii][jj] = base.b_var_mi[ri][cj];
            }
        }
        let kaf = ka as f64;
        if let Ok(w_inv) = invert_matrix(&w_act) {
            let mut tr = 0.0;
            for i in 0..ka {
                for j in 0..ka {
                    tr += b_act[i][j] * w_inv[j][i];
                }
            }
            ((1.0 + 1.0 / (base.m as f64)) * tr / kaf).max(0.0)
        } else {
            active.iter().map(|&j| base.rvi_mi[j]).sum::<f64>() / kaf
        }
    } else {
        0.0
    };
    let fmi_max = active
        .iter()
        .map(|&j| base.fmi_mi[j])
        .fold(0.0_f64, f64::max);
    let df_min = active
        .iter()
        .map(|&j| base.df_mi[j])
        .fold(f64::INFINITY, f64::min);
    let df_max = active
        .iter()
        .map(|&j| base.df_mi[j])
        .fold(f64::NEG_INFINITY, f64::max);
    let df_avg = if ka > 0 {
        active.iter().map(|&j| base.df_mi[j]).sum::<f64>() / (ka as f64)
    } else {
        0.0
    };

    Ok(RubinFull {
        base,
        t_mi,
        p_mi,
        ci_lo,
        ci_hi,
        pise_mi,
        rvi_avg,
        fmi_max,
        df_min: if df_min.is_finite() { df_min } else { 0.0 },
        df_avg,
        df_max: if df_max.is_finite() { df_max } else { 0.0 },
    })
}

/// Jackknife Monte Carlo error estimates across leave-one-imputation-out Rubin fits.
#[derive(Debug, Clone)]
pub struct MiMcError {
    pub b: Vec<f64>,
    pub se: Vec<f64>,
    pub t: Vec<f64>,
    pub p: Vec<f64>,
    pub ci_lo: Vec<f64>,
    pub ci_hi: Vec<f64>,
    pub w: Vec<f64>,
    pub b_var: Vec<f64>,
    pub v: Vec<f64>,
    pub rvi: Vec<f64>,
    pub fmi: Vec<f64>,
    pub re: Vec<f64>,
    pub df: Vec<f64>,
    pub pise: Vec<f64>,
}

fn jk_se(vals: &[f64]) -> f64 {
    let m = vals.len();
    if m < 2 {
        return 0.0;
    }
    let mf = m as f64;
    let mean = vals.iter().sum::<f64>() / mf;
    let ss: f64 = vals.iter().map(|v| (v - mean) * (v - mean)).sum();
    (((mf - 1.0) / mf) * ss).sqrt()
}

pub fn compute_mcerror(
    param_names: &[String],
    q_list: &[Vec<f64>],
    u_list: &[Vec<Vec<f64>>],
    n_list: &[usize],
    df_c: Option<f64>,
    nosmall: bool,
    level: f64,
    eform: bool,
) -> Result<MiMcError, String> {
    let m = q_list.len();
    if m < 3 {
        return Err(crate::errors::rc_err(
            198,
            "mcerror requires at least 3 imputations",
        ));
    }
    let k = param_names.len();
    let mut b_jk = vec![Vec::with_capacity(m); k];
    let mut se_jk = vec![Vec::with_capacity(m); k];
    let mut t_jk = vec![Vec::with_capacity(m); k];
    let mut p_jk = vec![Vec::with_capacity(m); k];
    let mut lo_jk = vec![Vec::with_capacity(m); k];
    let mut hi_jk = vec![Vec::with_capacity(m); k];
    let mut w_jk = vec![Vec::with_capacity(m); k];
    let mut bv_jk = vec![Vec::with_capacity(m); k];
    let mut v_jk = vec![Vec::with_capacity(m); k];
    let mut rvi_jk = vec![Vec::with_capacity(m); k];
    let mut fmi_jk = vec![Vec::with_capacity(m); k];
    let mut re_jk = vec![Vec::with_capacity(m); k];
    let mut df_jk = vec![Vec::with_capacity(m); k];
    let mut pise_jk = vec![Vec::with_capacity(m); k];

    for drop_i in 0..m {
        let qs: Vec<Vec<f64>> = q_list
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != drop_i)
            .map(|(_, q)| q.clone())
            .collect();
        let us: Vec<Vec<Vec<f64>>> = u_list
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != drop_i)
            .map(|(_, u)| u.clone())
            .collect();
        let ns: Vec<usize> = n_list
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != drop_i)
            .map(|(_, &n)| n)
            .collect();
        let r = rubin_full(param_names.to_vec(), &qs, &us, &ns, df_c, nosmall, level)?;
        for j in 0..k {
            if eform {
                let eb = r.base.b_mi[j].exp();
                b_jk[j].push(eb);
                se_jk[j].push(eb * r.base.se_mi[j]);
                lo_jk[j].push(r.ci_lo[j].exp());
                hi_jk[j].push(r.ci_hi[j].exp());
            } else {
                b_jk[j].push(r.base.b_mi[j]);
                se_jk[j].push(r.base.se_mi[j]);
                lo_jk[j].push(r.ci_lo[j]);
                hi_jk[j].push(r.ci_hi[j]);
            }
            t_jk[j].push(r.t_mi[j]);
            p_jk[j].push(r.p_mi[j]);
            w_jk[j].push(r.base.w_mi[j][j]);
            bv_jk[j].push(r.base.b_var_mi[j][j]);
            v_jk[j].push(r.base.v_mi[j][j]);
            rvi_jk[j].push(r.base.rvi_mi[j]);
            fmi_jk[j].push(r.base.fmi_mi[j]);
            re_jk[j].push(r.base.re_mi[j]);
            df_jk[j].push(if r.base.df_mi[j].is_finite() {
                r.base.df_mi[j]
            } else {
                0.0
            });
            pise_jk[j].push(r.pise_mi[j]);
        }
    }

    Ok(MiMcError {
        b: b_jk.iter().map(|v| jk_se(v)).collect(),
        se: se_jk.iter().map(|v| jk_se(v)).collect(),
        t: t_jk.iter().map(|v| jk_se(v)).collect(),
        p: p_jk.iter().map(|v| jk_se(v)).collect(),
        ci_lo: lo_jk.iter().map(|v| jk_se(v)).collect(),
        ci_hi: hi_jk.iter().map(|v| jk_se(v)).collect(),
        w: w_jk.iter().map(|v| jk_se(v)).collect(),
        b_var: bv_jk.iter().map(|v| jk_se(v)).collect(),
        v: v_jk.iter().map(|v| jk_se(v)).collect(),
        rvi: rvi_jk.iter().map(|v| jk_se(v)).collect(),
        fmi: fmi_jk.iter().map(|v| jk_se(v)).collect(),
        re: re_jk.iter().map(|v| jk_se(v)).collect(),
        df: df_jk.iter().map(|v| jk_se(v)).collect(),
        pise: pise_jk.iter().map(|v| jk_se(v)).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ufmitest_k1_matches_univariate_rubin_and_barnard_rubin() {
        // M = 20, k = 1, W = 1.0, B = (1 / (1 + 1/20)) -> r_avg = 1.0
        let m = 20usize;
        let infl = 1.0 + 1.0 / (m as f64);
        let w = vec![vec![1.0]];
        let b = vec![vec![1.0 / infl]];
        let q = vec![2.0];

        let eq_large = mi_wald_test(&q, &w, &b, m, None, true, false).unwrap();
        let uf_large = mi_wald_test(&q, &w, &b, m, None, true, true).unwrap();
        // Exact univariate Rubin df: (20 - 1) * (1 + 1/1)^2 = 76.0
        assert!((eq_large.df_r - 76.0).abs() < 1e-10);
        assert!((uf_large.df_r - 76.0).abs() < 1e-10);
        assert!((eq_large.f_stat - uf_large.f_stat).abs() < 1e-10);

        let eq_small = mi_wald_test(&q, &w, &b, m, Some(50.0), false, false).unwrap();
        let uf_small = mi_wald_test(&q, &w, &b, m, Some(50.0), false, true).unwrap();
        assert!((eq_small.df_r - uf_small.df_r).abs() < 1e-10);
    }

    #[test]
    fn ufmitest_k_gt_1_uses_unrestricted_fmi_df() {
        let m = 20usize;
        let infl = 1.0 + 1.0 / (m as f64);
        let w = vec![vec![1.0, 0.0], vec![0.0, 1.0]];
        let b = vec![vec![0.5 / infl, 0.0], vec![0.0, 1.5 / infl]]; // r_avg = 1.0
        let q = vec![1.0, 2.0];
        let uf = mi_wald_test(&q, &w, &b, m, None, true, true).unwrap();
        assert!((uf.df_r - 76.0).abs() < 1e-10);
        let uf_s = mi_wald_test(&q, &w, &b, m, Some(50.0), false, true).unwrap();
        // Heterogeneous FMIs: gamma_u = mean(0.5/1.5, 1.5/2.5) = (1/3 + 3/5)/2 = 7/15 != 0.5
        let gamma_u = (0.5 / 1.5 + 1.5 / 2.5) / 2.0;
        let nu_obs = 50.0 * 51.0 * (1.0 - gamma_u) / 53.0;
        let exp_df = 1.0 / (1.0 / 76.0 + 1.0 / nu_obs);
        assert!((uf_s.df_r - exp_df).abs() < 1e-10);
        assert!(uf_s.df_r > 0.0 && uf_s.df_r < 50.0);
        let naive_nu_obs = 50.0 * 51.0 * 0.5 / 53.0;
        let naive_df = 1.0 / (1.0 / 76.0 + 1.0 / naive_nu_obs);
        assert!((uf_s.df_r - naive_df).abs() > 0.1);
    }
}
