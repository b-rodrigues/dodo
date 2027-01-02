#![allow(clippy::needless_range_loop)]
//! Tier C `[ST]` competing-risks regression (`stcrreg`, Fine–Gray subdistribution hazard model).

use std::collections::BTreeMap;

use crate::regression::{chi2_sf, invert_matrix, sandwich_matrix, solve_linear_system};
use crate::st::cox::eval_texp_at;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StcrregMeta {
    pub compete_var: String,
    pub compete_vals: Vec<f64>,
    pub term_names: Vec<String>,
    pub tvc_vars: Vec<String>,
    pub tvc_names: Vec<String>,
    pub texp: Option<String>,
    pub offset_var: Option<String>,
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_sub: usize,
    pub n_fail: usize,
    pub n_compete: usize,
    pub n_censor: usize,
    pub risk: f64,
    pub log_lik: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub noshr: bool,
    pub cluster_var: Option<String>,
    pub n_clusters: usize,
    pub sample_mask: Vec<bool>,
    pub mean_x: Vec<f64>,
    pub base_csh: Vec<f64>,
    pub base_cif: Vec<f64>,
    pub xb: Vec<f64>,
    pub stdp: Vec<f64>,
    pub dfbeta: Vec<Vec<f64>>,
    pub scores: Vec<Vec<f64>>,
    pub curve_t: Vec<f64>,
    pub curve_csh: Vec<f64>,
    pub curve_cif: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct CrObs {
    pub row_idx: usize,
    pub id_key: String,
    pub cluster_key: String,
    pub t0: f64,
    pub t: f64,
    /// `1` = failure of interest, `2` = competing event, `0` = censored.
    pub status: u8,
    pub w: f64,
    pub x_main: Vec<f64>,
    pub x_tvc_base: Vec<f64>,
    pub offset: f64,
}

pub struct CrFitOutput {
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub ll: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub base_csh: Vec<f64>,
    pub base_cif: Vec<f64>,
    pub xb: Vec<f64>,
    pub stdp: Vec<f64>,
    pub dfbeta: Vec<Vec<f64>>,
    pub scores: Vec<Vec<f64>>,
    pub curve_t: Vec<f64>,
    pub curve_csh: Vec<f64>,
    pub curve_cif: Vec<f64>,
}

/// Compute censoring survival function `G(t)` via Kaplan–Meier on `status == 0`.
/// Returns sorted distinct times `g_t` and `g_val` (`G(t+)`), and a left-continuous evaluator `G(t-)`.
fn compute_censoring_km(obs: &[CrObs]) -> (Vec<f64>, Vec<f64>) {
    let mut ts: Vec<f64> = obs.iter().map(|o| o.t).collect();
    ts.sort_by(|a, b| a.total_cmp(b));
    ts.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    let mut g_t = Vec::with_capacity(ts.len());
    let mut g_v = Vec::with_capacity(ts.len());
    let mut cur = 1.0_f64;
    for &ti in &ts {
        let n_at: f64 = obs
            .iter()
            .filter(|o| o.t0 < ti - 1e-12 && o.t >= ti - 1e-12)
            .map(|o| o.w)
            .sum();
        let c_at: f64 = obs
            .iter()
            .filter(|o| o.status == 0 && (o.t - ti).abs() <= 1e-12)
            .map(|o| o.w)
            .sum();
        if n_at > 0.0 && c_at > 0.0 {
            cur *= (1.0 - c_at / n_at).max(1e-12);
        }
        g_t.push(ti);
        g_v.push(cur);
    }
    (g_t, g_v)
}

fn eval_g_left(g_t: &[f64], g_v: &[f64], t: f64) -> f64 {
    if let Some(pos) = g_t.iter().rposition(|&tt| tt < t - 1e-12) {
        g_v[pos].max(1e-12)
    } else {
        1.0
    }
}

struct CrFailGroup {
    t: f64,
    texp_val: f64,
    /// `(obs_idx, ipcw_weight)` for risk set at time `t`.
    risk: Vec<(usize, f64)>,
    fail: Vec<usize>,
}

fn build_cr_groups(obs: &[CrObs], g_t: &[f64], g_v: &[f64], texp: Option<&str>) -> Vec<CrFailGroup> {
    let mut ftimes: Vec<f64> = obs
        .iter()
        .filter(|o| o.status == 1)
        .map(|o| o.t)
        .collect();
    ftimes.sort_by(|a, b| a.total_cmp(b));
    ftimes.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    // Track subjects who already experienced a competing event (using last record per id)
    let mut out = Vec::with_capacity(ftimes.len());
    for &ti in &ftimes {
        let g_ti = eval_g_left(g_t, g_v, ti);
        let mut risk = Vec::new();
        let mut fail = Vec::new();
        for (i, o) in obs.iter().enumerate() {
            let in_normal = o.t0 < ti - 1e-12 && o.t >= ti - 1e-12;
            let in_extended = o.status == 2 && o.t < ti - 1e-12;
            if in_normal {
                risk.push((i, o.w));
                if o.status == 1 && (o.t - ti).abs() <= 1e-12 {
                    fail.push(i);
                }
            } else if in_extended {
                let g_tj = eval_g_left(g_t, g_v, o.t);
                let wt = o.w * (g_ti / g_tj).clamp(0.0, 1e6);
                risk.push((i, wt));
            }
        }
        if !fail.is_empty() && !risk.is_empty() {
            out.push(CrFailGroup {
                t: ti,
                texp_val: eval_texp_at(texp, ti),
                risk,
                fail,
            });
        }
    }
    out
}

fn fill_x(o: &CrObs, te: f64, p_main: usize, buf: &mut [f64]) {
    buf[..p_main].copy_from_slice(&o.x_main[..p_main]);
    for j in 0..o.x_tvc_base.len() {
        buf[p_main + j] = o.x_tvc_base[j] * te;
    }
}

fn cr_eval(
    obs: &[CrObs],
    fgs: &[CrFailGroup],
    beta: &[f64],
    p_main: usize,
    need_gh: bool,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let p = beta.len();
    let mut ll = 0.0_f64;
    let mut g = vec![0.0_f64; p];
    let mut h = vec![vec![0.0_f64; p]; p];
    let mut xbuf = vec![0.0_f64; p];

    let eta = |i: usize, te: f64| -> f64 {
        let o = &obs[i];
        let mut s = o.offset;
        for j in 0..p_main {
            s += beta[j] * o.x_main[j];
        }
        for j in 0..o.x_tvc_base.len() {
            s += beta[p_main + j] * (o.x_tvc_base[j] * te);
        }
        s.clamp(-500.0, 500.0)
    };

    for fg in fgs {
        let te = fg.texp_val;
        let max_eta = fg
            .risk
            .iter()
            .map(|&(i, _)| eta(i, te))
            .fold(f64::NEG_INFINITY, f64::max);
        let mut s0 = 0.0_f64;
        let mut s1 = vec![0.0_f64; p];
        let mut s2 = if need_gh {
            vec![vec![0.0_f64; p]; p]
        } else {
            Vec::new()
        };
        for &(i, wt) in &fg.risk {
            let wr = wt * (eta(i, te) - max_eta).exp();
            s0 += wr;
            if need_gh && p > 0 {
                fill_x(&obs[i], te, p_main, &mut xbuf);
                for j in 0..p {
                    s1[j] += wr * xbuf[j];
                    for k in j..p {
                        s2[j][k] += wr * xbuf[j] * xbuf[k];
                    }
                }
            }
        }
        let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
        for &i in &fg.fail {
            ll += obs[i].w * (eta(i, te) - max_eta);
            if need_gh && p > 0 {
                fill_x(&obs[i], te, p_main, &mut xbuf);
                for j in 0..p {
                    g[j] += obs[i].w * xbuf[j];
                }
            }
        }
        ll -= d_wt * s0.max(1e-300).ln();
        if need_gh && p > 0 {
            let inv_s0 = 1.0 / s0.max(1e-300);
            for j in 0..p {
                let xbj = s1[j] * inv_s0;
                g[j] -= d_wt * xbj;
                for k in j..p {
                    let xbk = s1[k] * inv_s0;
                    let val = d_wt * (s2[j][k] * inv_s0 - xbj * xbk);
                    h[j][k] += val;
                    if k != j {
                        h[k][j] += val;
                    }
                }
            }
        }
    }
    (ll, g, h)
}

/// Fit Fine–Gray competing-risks regression (`stcrreg`).
pub fn fit_stcrreg(
    obs: &[CrObs],
    n_ds: usize,
    p_main: usize,
    p_tvc: usize,
    texp: Option<&str>,
) -> Result<CrFitOutput, String> {
    let p = p_main + p_tvc;
    let (g_t, g_v) = compute_censoring_km(obs);
    let fgs = build_cr_groups(obs, &g_t, &g_v, texp);

    let mut beta = vec![0.0_f64; p];
    let (mut ll, mut g, mut h) = cr_eval(obs, &fgs, &beta, p_main, p > 0);
    if p > 0 {
        for _ in 0..60 {
            let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if gnorm < 1e-8 {
                break;
            }
            let mut h_reg = h.clone();
            for j in 0..p {
                h_reg[j][j] += 1e-10;
            }
            let step = solve_linear_system(&h_reg, &g)
                .unwrap_or_else(|_| g.iter().map(|v| v * 0.01).collect());
            let dir_d: f64 = g.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
            if dir_d <= 0.0 {
                break;
            }
            let mut alpha = 1.0_f64;
            let mut ok = false;
            for _ in 0..25 {
                let cand: Vec<f64> = beta
                    .iter()
                    .zip(step.iter())
                    .map(|(b, s)| (b + alpha * s).clamp(-20.0, 20.0))
                    .collect();
                let (cll, _, _) = cr_eval(obs, &fgs, &cand, p_main, false);
                if cll.is_finite() && cll >= ll - 1e-12 {
                    beta = cand;
                    let (nll, ng, nh) = cr_eval(obs, &fgs, &beta, p_main, true);
                    ll = nll;
                    g = ng;
                    h = nh;
                    ok = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !ok {
                break;
            }
        }
    }

    let v_oim = if p > 0 {
        invert_matrix(&h).unwrap_or_else(|_| vec![vec![0.0; p]; p])
    } else {
        Vec::new()
    };

    // Score residuals (Lin-Wei + Fine-Gray IPCW adjustment approximation via cluster sum)
    let n = obs.len();
    let mut scores_obs = vec![vec![0.0_f64; p]; n];
    let mut xbuf = vec![0.0_f64; p];
    for fg in &fgs {
        if p == 0 {
            break;
        }
        let te = fg.texp_val;
        let eta_i = |i: usize| -> f64 {
            let o = &obs[i];
            let mut s = o.offset;
            for j in 0..p_main {
                s += beta[j] * o.x_main[j];
            }
            for j in 0..o.x_tvc_base.len() {
                s += beta[p_main + j] * (o.x_tvc_base[j] * te);
            }
            s.clamp(-500.0, 500.0)
        };
        let max_eta = fg
            .risk
            .iter()
            .map(|&(i, _)| eta_i(i))
            .fold(f64::NEG_INFINITY, f64::max);
        let mut s0 = 0.0_f64;
        let mut s1 = vec![0.0_f64; p];
        for &(i, wt) in &fg.risk {
            let wr = wt * (eta_i(i) - max_eta).exp();
            s0 += wr;
            fill_x(&obs[i], te, p_main, &mut xbuf);
            for j in 0..p {
                s1[j] += wr * xbuf[j];
            }
        }
        let inv_s0 = 1.0 / s0.max(1e-300);
        let xbar: Vec<f64> = s1.iter().map(|v| v * inv_s0).collect();
        let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
        let h0 = d_wt * inv_s0;
        for &i in &fg.fail {
            fill_x(&obs[i], te, p_main, &mut xbuf);
            for j in 0..p {
                scores_obs[i][j] += obs[i].w * (xbuf[j] - xbar[j]);
            }
        }
        for &(i, wt) in &fg.risk {
            let r = (eta_i(i) - max_eta).exp();
            fill_x(&obs[i], te, p_main, &mut xbuf);
            for j in 0..p {
                scores_obs[i][j] -= wt * r * h0 * (xbuf[j] - xbar[j]);
            }
        }
    }

    // Fine & Gray (1999) IPCW censoring score adjustment (psi_i)
    if p > 0 {
        let mut cens_times: Vec<f64> = obs
            .iter()
            .filter(|o| o.status == 0)
            .map(|o| o.t)
            .collect();
        cens_times.sort_by(|a, b| a.total_cmp(b));
        cens_times.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
        // Precompute per-failure-group (t, te, max_eta, xbar, h0)
        let mut fg_stats: Vec<(f64, f64, f64, Vec<f64>, f64)> = Vec::with_capacity(fgs.len());
        for fg in &fgs {
            let te = fg.texp_val;
            let eta_i = |i: usize| -> f64 {
                let o = &obs[i];
                let mut s = o.offset;
                for j in 0..p_main {
                    s += beta[j] * o.x_main[j];
                }
                for j in 0..o.x_tvc_base.len() {
                    s += beta[p_main + j] * (o.x_tvc_base[j] * te);
                }
                s.clamp(-500.0, 500.0)
            };
            let max_eta = fg
                .risk
                .iter()
                .map(|&(i, _)| eta_i(i))
                .fold(f64::NEG_INFINITY, f64::max);
            let mut s0 = 0.0_f64;
            let mut s1 = vec![0.0_f64; p];
            for &(i, wt) in &fg.risk {
                let wr = wt * (eta_i(i) - max_eta).exp();
                s0 += wr;
                fill_x(&obs[i], te, p_main, &mut xbuf);
                for j in 0..p {
                    s1[j] += wr * xbuf[j];
                }
            }
            let inv_s0 = 1.0 / s0.max(1e-300);
            let xbar: Vec<f64> = s1.iter().map(|v| v * inv_s0).collect();
            let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
            let h0 = d_wt * inv_s0;
            fg_stats.push((fg.t, te, max_eta, xbar, h0));
        }
        for &u in &cens_times {
            let pi_u: f64 = obs
                .iter()
                .filter(|o| o.t0 < u - 1e-12 && o.t >= u - 1e-12)
                .map(|o| o.w)
                .sum();
            if pi_u <= 0.0 {
                continue;
            }
            let c_u: f64 = obs
                .iter()
                .filter(|o| o.status == 0 && (o.t - u).abs() <= 1e-12)
                .map(|o| o.w)
                .sum();
            if c_u <= 0.0 {
                continue;
            }
            let mut q_u = vec![0.0_f64; p];
            for (fgi, fg) in fgs.iter().enumerate() {
                let (tk, te, max_eta, ref xbar, h0) = fg_stats[fgi];
                if tk < u - 1e-12 {
                    continue;
                }
                for &(i, wt) in &fg.risk {
                    let o = &obs[i];
                    if o.status == 2 && o.t < u - 1e-12 {
                        let mut s = o.offset;
                        for j in 0..p_main {
                            s += beta[j] * o.x_main[j];
                        }
                        for j in 0..o.x_tvc_base.len() {
                            s += beta[p_main + j] * (o.x_tvc_base[j] * te);
                        }
                        let r = (s.clamp(-500.0, 500.0) - max_eta).exp();
                        fill_x(o, te, p_main, &mut xbuf);
                        for j in 0..p {
                            q_u[j] += wt * r * h0 * (xbuf[j] - xbar[j]);
                        }
                    }
                }
            }
            let dl_c = c_u / pi_u;
            for (i, o) in obs.iter().enumerate() {
                if o.status == 0 && (o.t - u).abs() <= 1e-12 {
                    for j in 0..p {
                        scores_obs[i][j] += o.w * q_u[j] / pi_u;
                    }
                }
                if o.t0 < u - 1e-12 && o.t >= u - 1e-12 {
                    for j in 0..p {
                        scores_obs[i][j] -= o.w * dl_c * q_u[j] / pi_u;
                    }
                }
            }
        }
    }

    let v_mat = if p > 0 {
        let mut by_cl: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
        for (i, o) in obs.iter().enumerate() {
            let entry = by_cl
                .entry(o.cluster_key.as_str())
                .or_insert_with(|| vec![0.0_f64; p]);
            // Stata fweight/iweight _robust: cluster sum of sqrt(w_i) * u_i where scores_obs = w_i * u_i
            let inv_sw = 1.0 / o.w.max(1e-30).sqrt();
            for j in 0..p {
                entry[j] += scores_obs[i][j] * inv_sw;
            }
        }
        let mut meat = vec![vec![0.0_f64; p]; p];
        for sv in by_cl.values() {
            for j in 0..p {
                for k in 0..p {
                    meat[j][k] += sv[j] * sv[k];
                }
            }
        }
        let g_cnt = by_cl.len();
        let scale = if g_cnt > 1 {
            (g_cnt as f64) / ((g_cnt - 1) as f64)
        } else {
            1.0
        };
        sandwich_matrix(&v_oim, &meat, scale)
    } else {
        Vec::new()
    };

    let chi2 = if p > 0 {
        solve_linear_system(&v_mat, &beta)
            .map(|vb| beta.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
            .unwrap_or(0.0)
    } else {
        0.0
    };
    let p_chi2 = if p > 0 {
        chi2_sf(chi2, p as f64)
    } else {
        f64::NAN
    };

    // Baseline cumulative subhazard and CIF
    let mut curve_t = Vec::with_capacity(fgs.len());
    let mut curve_csh = Vec::with_capacity(fgs.len());
    let mut curve_cif = Vec::with_capacity(fgs.len());
    let mut csh = 0.0_f64;
    for fg in &fgs {
        let mut denom = 0.0_f64;
        for &(i, wt) in &fg.risk {
            let o = &obs[i];
            let mut e = o.offset;
            for j in 0..p_main {
                e += beta[j] * o.x_main[j];
            }
            for j in 0..o.x_tvc_base.len() {
                e += beta[p_main + j] * (o.x_tvc_base[j] * fg.texp_val);
            }
            denom += wt * e.clamp(-500.0, 500.0).exp();
        }
        let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
        csh += d_wt / denom.max(1e-300);
        curve_t.push(fg.t);
        curve_csh.push(csh);
        curve_cif.push(1.0 - (-csh).exp());
    }

    let mut base_csh = vec![f64::NAN; n_ds];
    let mut base_cif = vec![f64::NAN; n_ds];
    let mut xb = vec![f64::NAN; n_ds];
    let mut stdp = vec![f64::NAN; n_ds];
    let mut scores_ds = vec![vec![f64::NAN; n_ds]; p];
    let mut dfbeta_ds = vec![vec![f64::NAN; n_ds]; p];

    for (i, o) in obs.iter().enumerate() {
        let mut e = o.offset;
        for j in 0..p_main {
            e += beta[j] * o.x_main[j];
        }
        xb[o.row_idx] = e;
        if p > 0 {
            let mut v = 0.0;
            for j in 0..p_main {
                for k in 0..p_main {
                    v += o.x_main[j] * v_mat[j][k] * o.x_main[k];
                }
            }
            stdp[o.row_idx] = v.max(0.0).sqrt();
            for j in 0..p {
                scores_ds[j][o.row_idx] = scores_obs[i][j];
                let mut df = 0.0;
                for k in 0..p {
                    df += v_mat[j][k] * scores_obs[i][k];
                }
                dfbeta_ds[j][o.row_idx] = df;
            }
        } else {
            stdp[o.row_idx] = 0.0;
        }
        if let Some(pos) = curve_t.iter().rposition(|&tt| tt <= o.t + 1e-12) {
            base_csh[o.row_idx] = curve_csh[pos];
            base_cif[o.row_idx] = curve_cif[pos];
        } else {
            base_csh[o.row_idx] = 0.0;
            base_cif[o.row_idx] = 0.0;
        }
    }

    Ok(CrFitOutput {
        beta,
        v_mat,
        ll,
        chi2,
        p_chi2,
        base_csh,
        base_cif,
        xb,
        stdp,
        dfbeta: dfbeta_ds,
        scores: scores_ds,
        curve_t,
        curve_csh,
        curve_cif,
    })
}
