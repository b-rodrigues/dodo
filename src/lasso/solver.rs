use super::LassoModel;

/// Standard normal PDF.
pub fn norm_pdf(x: f64) -> f64 {
    const INV_SQRT_2PI: f64 = 0.398_942_280_401_432_7;
    INV_SQRT_2PI * (-0.5 * x * x).exp()
}

/// Standard normal CDF (accurate to ~1e-12).
pub fn norm_cdf(x: f64) -> f64 {
    crate::regression::normal_cdf(x)
}

/// Inverse standard normal CDF (accurate to ~1e-12).
pub fn norm_inv(p: f64) -> f64 {
    crate::regression::normal_inv_cdf(p)
}

/// Standardized column-major design data for fast coordinate descent.
#[derive(Debug, Clone)]
pub struct StdDesign {
    pub n: usize,
    pub p: usize,
    /// Column-major standardized matrix: column j is `z[j * n .. (j + 1) * n]`.
    pub z: Vec<f64>,
    pub means: Vec<f64>,
    pub sds: Vec<f64>,
    /// Weighted second moment of each standardized column (`sum_i w_i z_ij^2`).
    pub v: Vec<f64>,
    /// True if column has positive variance and can enter the model.
    pub alive: Vec<bool>,
    pub y_mean: f64,
    pub y_centered: Vec<f64>,
    pub w_norm: Vec<f64>,
    pub noconstant: bool,
}

impl StdDesign {
    pub fn build(
        x_cols: &[Vec<f64>],
        y: &[f64],
        w_norm: &[f64],
        noconstant: bool,
        center_y: bool,
    ) -> Self {
        let n = y.len();
        let p = x_cols.len();
        let mut z = vec![0.0; n * p];
        let mut means = vec![0.0; p];
        let mut sds = vec![1.0; p];
        let mut v = vec![0.0; p];
        let mut alive = vec![false; p];

        for j in 0..p {
            let col = &x_cols[j];
            let m = if noconstant {
                0.0
            } else {
                let mut s = 0.0;
                for i in 0..n {
                    s += w_norm[i] * col[i];
                }
                s
            };
            let mut ss = 0.0;
            for i in 0..n {
                let d = col[i] - m;
                ss += w_norm[i] * d * d;
            }
            let sd = ss.sqrt();
            means[j] = m;
            if sd > 1e-12 && sd.is_finite() {
                sds[j] = sd;
                alive[j] = true;
                let inv = 1.0 / sd;
                let base = j * n;
                let mut vj = 0.0;
                for i in 0..n {
                    let zv = (col[i] - m) * inv;
                    z[base + i] = zv;
                    vj += w_norm[i] * zv * zv;
                }
                v[j] = vj;
            } else {
                sds[j] = 0.0;
                alive[j] = false;
                v[j] = 0.0;
            }
        }

        let y_mean = if !center_y || noconstant {
            0.0
        } else {
            let mut s = 0.0;
            for i in 0..n {
                s += w_norm[i] * y[i];
            }
            s
        };
        let y_centered: Vec<f64> = y.iter().map(|&yi| yi - y_mean).collect();
        Self {
            n,
            p,
            z,
            means,
            sds,
            v,
            alive,
            y_mean,
            y_centered,
            w_norm: w_norm.to_vec(),
            noconstant,
        }
    }

    pub fn col(&self, j: usize) -> &[f64] {
        let start = j * self.n;
        &self.z[start..start + self.n]
    }
}

/// Normalize observation weights (optionally cluster-normalized per Stata eq. in `[LASSO] lasso`).
pub fn normalize_weights(raw_w: Option<&[f64]>, cluster_ids: Option<&[usize]>, n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    let w: Vec<f64> = match raw_w {
        Some(rw) => rw.to_vec(),
        None => vec![1.0; n],
    };
    if let Some(cids) = cluster_ids {
        let max_c = cids.iter().copied().max().unwrap_or(0);
        let mut csum = vec![0.0; max_c + 1];
        for i in 0..n {
            csum[cids[i]] += w[i];
        }
        let mut w_hat = vec![0.0; n];
        let mut total = 0.0;
        for i in 0..n {
            let d = csum[cids[i]];
            let val = if d > 0.0 { w[i] / d } else { 0.0 };
            w_hat[i] = val;
            total += val;
        }
        if total > 0.0 {
            for v in &mut w_hat {
                *v /= total;
            }
        }
        return w_hat;
    }
    let total: f64 = w.iter().sum();
    if total > 0.0 {
        w.into_iter().map(|v| v / total).collect()
    } else {
        vec![1.0 / n as f64; n]
    }
}

/// Detect collinear columns within `alwaysvars` (including intercept if `!noconstant`).
/// Returns indices (into `x_cols`) to keep and indices to omit.
pub fn filter_collinear_always(
    x_cols: &[Vec<f64>],
    n: usize,
    noconstant: bool,
) -> (Vec<usize>, Vec<usize>) {
    let mut keep = Vec::new();
    let mut omit = Vec::new();
    let mut basis: Vec<Vec<f64>> = Vec::new();
    if !noconstant && n > 0 {
        let norm = (n as f64).sqrt();
        basis.push(vec![1.0 / norm; n]);
    }
    for (j, col) in x_cols.iter().enumerate() {
        let mut v = col.clone();
        let orig_norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if orig_norm <= 1e-12 || !orig_norm.is_finite() {
            omit.push(j);
            continue;
        }
        // Modified Gram-Schmidt twice for numerical stability
        for _ in 0..2 {
            for b in &basis {
                let dot: f64 = v.iter().zip(b.iter()).map(|(a, c)| a * c).sum();
                for i in 0..n {
                    v[i] -= dot * b[i];
                }
            }
        }
        let rem_norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if rem_norm <= 1e-8 * orig_norm {
            omit.push(j);
        } else {
            let inv = 1.0 / rem_norm;
            for x in &mut v {
                *x *= inv;
            }
            basis.push(v);
            keep.push(j);
        }
    }
    (keep, omit)
}

#[inline]
pub fn soft_threshold(z: f64, gamma: f64) -> f64 {
    if z > gamma {
        z - gamma
    } else if z < -gamma {
        z + gamma
    } else {
        0.0
    }
}

/// Cox survival data sorted by ascending time `_t`.
#[derive(Debug, Clone)]
pub struct CoxData {
    /// Original observation index -> sorted index mapping (`sorted_to_orig`).
    pub sorted_to_orig: Vec<usize>,
    pub t: Vec<f64>,
    pub t0: Vec<f64>,
    pub d: Vec<f64>,
    pub fail_times: Vec<f64>,
    /// Indices (in sorted space) of failures at each unique failure time.
    pub fail_groups: Vec<Vec<usize>>,
    /// Weighted sum of failures at each unique failure time.
    pub fail_w_sum: Vec<f64>,
    /// Risk-set interval `[start, end)` in sorted space? Note: with delayed entry `t0`, we store exact ranges or checks.
    pub has_delayed_entry: bool,
    /// For no-delayed-entry case: first index in sorted space with `t >= fail_time`.
    pub risk_start: Vec<usize>,
    pub l_sat: f64,
    pub l_null: f64,
}

impl CoxData {
    pub fn build(t: &[f64], t0: &[f64], d: &[f64], w_norm: &[f64]) -> Self {
        let n = t.len();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| t[a].total_cmp(&t[b]).then_with(|| a.cmp(&b)));
        let st: Vec<f64> = order.iter().map(|&i| t[i]).collect();
        let st0: Vec<f64> = order.iter().map(|&i| t0[i]).collect();
        let sd: Vec<f64> = order.iter().map(|&i| d[i]).collect();
        let sw: Vec<f64> = order.iter().map(|&i| w_norm[i]).collect();

        let has_delayed_entry = st0.iter().any(|&v| v > 0.0);
        let mut fail_times: Vec<f64> = Vec::new();
        let mut fail_groups: Vec<Vec<usize>> = Vec::new();
        let mut fail_w_sum: Vec<f64> = Vec::new();
        let mut risk_start: Vec<usize> = Vec::new();

        let mut i = 0usize;
        while i < n {
            if sd[i] > 0.0 {
                let ft = st[i];
                let mut grp = vec![i];
                let mut wsum = sw[i];
                let mut k = i + 1;
                while k < n && (st[k] - ft).abs() == 0.0 {
                    if sd[k] > 0.0 {
                        grp.push(k);
                        wsum += sw[k];
                    }
                    k += 1;
                }
                if let Some(&last_ft) = fail_times.last() {
                    if (ft - last_ft).abs() == 0.0 {
                        let gl = fail_groups.last_mut().unwrap();
                        gl.extend(grp);
                        *fail_w_sum.last_mut().unwrap() += wsum;
                        i = k;
                        continue;
                    }
                }
                fail_times.push(ft);
                fail_groups.push(grp);
                fail_w_sum.push(wsum);
                risk_start.push(i);
                i = k;
            } else {
                i += 1;
            }
        }
        // Make risk_start be the FIRST sorted index with t >= ft
        for (g, &ft) in fail_times.iter().enumerate() {
            let mut rs = risk_start[g];
            while rs > 0 && st[rs - 1] >= ft {
                rs -= 1;
            }
            risk_start[g] = rs;
        }

        let mut l_sat = 0.0;
        let mut l_null = 0.0;
        for (g, &ft) in fail_times.iter().enumerate() {
            let dj = fail_w_sum[g];
            if dj > 0.0 {
                l_sat -= dj * dj.ln();
                let mut rsum = 0.0;
                if has_delayed_entry {
                    for k in 0..n {
                        if st0[k] < ft && ft <= st[k] {
                            rsum += sw[k];
                        }
                    }
                } else {
                    for &s in &sw[risk_start[g]..n] {
                        rsum += s;
                    }
                }
                if rsum > 0.0 {
                    l_null -= dj * rsum.ln();
                }
            }
        }

        Self {
            sorted_to_orig: order,
            t: st,
            t0: st0,
            d: sd,
            fail_times,
            fail_groups,
            fail_w_sum,
            has_delayed_entry,
            risk_start,
            l_sat,
            l_null,
        }
    }

    pub fn reorder_vec(&self, v: &[f64]) -> Vec<f64> {
        self.sorted_to_orig.iter().map(|&i| v[i]).collect()
    }

    /// Compute negative Breslow weighted partial log-likelihood, gradient wrt eta, and diagonal Hessian wrt eta.
    /// Returns `(neg_ll, grad_eta, hess_eta)` in sorted space!
    pub fn partial_ll_grad_hess(
        &self,
        eta_sorted: &[f64],
        w_sorted: &[f64],
        need_derivs: bool,
    ) -> (f64, Vec<f64>, Vec<f64>) {
        let n = eta_sorted.len();
        let max_eta = eta_sorted
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
            .min(500.0);
        let exp_eta: Vec<f64> = eta_sorted
            .iter()
            .map(|&e| (e - max_eta).clamp(-500.0, 500.0).exp())
            .collect();
        let w_exp: Vec<f64> = (0..n).map(|i| w_sorted[i] * exp_eta[i]).collect();

        // Suffix sums for fast O(n) no-delayed-entry risk sets
        let mut suffix_we = vec![0.0; n + 1];
        if !self.has_delayed_entry {
            for i in (0..n).rev() {
                suffix_we[i] = suffix_we[i + 1] + w_exp[i];
            }
        }

        let m = self.fail_times.len();
        let mut s0 = vec![0.0; m];
        let mut neg_ll = 0.0;
        for g in 0..m {
            let ft = self.fail_times[g];
            let rsum = if self.has_delayed_entry {
                let mut acc = 0.0;
                for (k, &we) in w_exp.iter().enumerate() {
                    if self.t0[k] < ft && ft <= self.t[k] {
                        acc += we;
                    }
                }
                acc
            } else {
                suffix_we[self.risk_start[g]]
            };
            s0[g] = rsum.max(1e-300);
            let log_r = s0[g].ln() + max_eta;
            for &fi in &self.fail_groups[g] {
                neg_ll -= w_sorted[fi] * (eta_sorted[fi] - log_r);
            }
        }

        if !need_derivs {
            return (neg_ll, Vec::new(), Vec::new());
        }

        // Prefix sums of d_g / s0_g and d_g / s0_g^2 for fast O(n) no-delayed-entry derivatives
        let mut grad = vec![0.0; n];
        let mut hess = vec![0.0; n];
        if !self.has_delayed_entry {
            let mut risk_coeff1 = vec![0.0; n];
            let mut risk_coeff2 = vec![0.0; n];
            for ((&dj, &rs), &s0g) in self
                .fail_w_sum
                .iter()
                .zip(self.risk_start.iter())
                .zip(s0.iter())
            {
                let inv_s0 = dj / s0g;
                let inv_s02 = dj / (s0g * s0g);
                risk_coeff1[rs] += inv_s0;
                risk_coeff2[rs] += inv_s02;
            }
            for fg in &self.fail_groups {
                for &fi in fg {
                    grad[fi] += w_sorted[fi];
                }
            }
            let mut c1 = 0.0;
            let mut c2 = 0.0;
            for i in 0..n {
                c1 += risk_coeff1[i];
                c2 += risk_coeff2[i];
                let we = w_exp[i];
                grad[i] -= we * c1;
                hess[i] = (we * c1 - we * we * c2).max(1e-12);
            }
        } else {
            for ((&ft, &dj), (&s0g, fg)) in self
                .fail_times
                .iter()
                .zip(self.fail_w_sum.iter())
                .zip(s0.iter().zip(self.fail_groups.iter()))
            {
                let inv_s0 = dj / s0g;
                let inv_s02 = dj / (s0g * s0g);
                for &fi in fg {
                    grad[fi] += w_sorted[fi];
                }
                for k in 0..n {
                    if self.t0[k] < ft && ft <= self.t[k] {
                        let we = w_exp[k];
                        grad[k] -= we * inv_s0;
                        hess[k] += we * inv_s0 - we * we * inv_s02;
                    }
                }
            }
            for h in &mut hess {
                *h = (*h).max(1e-12);
            }
        }
        (neg_ll, grad, hess)
    }

    /// Compute Breslow baseline hazard, cumulative baseline hazard, and baseline survival.
    pub fn baseline_hazard(
        &self,
        eta_sorted: &[f64],
        w_sorted: &[f64],
    ) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = eta_sorted.len();
        let max_eta = eta_sorted
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
            .min(500.0);
        let w_exp: Vec<f64> = (0..n)
            .map(|i| w_sorted[i] * (eta_sorted[i] - max_eta).clamp(-500.0, 500.0).exp())
            .collect();
        let mut h0 = Vec::with_capacity(self.fail_times.len());
        let mut cum = Vec::with_capacity(self.fail_times.len());
        let mut s0 = Vec::with_capacity(self.fail_times.len());
        let mut running = 0.0;
        for (g, &ft) in self.fail_times.iter().enumerate() {
            let mut rsum = 0.0;
            if self.has_delayed_entry {
                for (k, &we) in w_exp.iter().enumerate() {
                    if self.t0[k] < ft && ft <= self.t[k] {
                        rsum += we;
                    }
                }
            } else {
                for &we in &w_exp[self.risk_start[g]..n] {
                    rsum += we;
                }
            }
            let h = if rsum > 0.0 {
                self.fail_w_sum[g] / (rsum * max_eta.exp())
            } else {
                0.0
            };
            running += h;
            h0.push(h);
            cum.push(running);
            s0.push((-running).exp());
        }
        (h0, cum, s0)
    }
}

/// Compute `lambda_gmax` for any model (at `alpha = 1.0`, or given `alpha > 0`).
#[allow(clippy::too_many_arguments)]
pub fn compute_lambda_gmax(
    model: LassoModel,
    is_sqrtlasso: bool,
    design: &StdDesign,
    y: &[f64],
    offset: &[f64],
    kappa: &[f64],
    alpha: f64,
    cox: Option<&CoxData>,
    n_eff: f64,
) -> f64 {
    let n = design.n;
    let p = design.p;
    let eff_alpha = if alpha <= 0.0 { 1.0 } else { alpha };

    let score_resid: Vec<f64> = match model {
        LassoModel::Linear => {
            if is_sqrtlasso {
                let q2: f64 = design
                    .y_centered
                    .iter()
                    .zip(offset.iter())
                    .zip(design.w_norm.iter())
                    .map(|((&yc, &off), &w)| {
                        let r = yc - off;
                        w * r * r
                    })
                    .sum();
                let q = q2.sqrt().max(1e-12);
                let scale = n_eff.max(1.0) / q;
                (0..n)
                    .map(|i| design.w_norm[i] * (design.y_centered[i] - offset[i]) * scale)
                    .collect()
            } else {
                (0..n)
                    .map(|i| design.w_norm[i] * (design.y_centered[i] - offset[i]))
                    .collect()
            }
        }
        LassoModel::Logit => {
            let b0 = fit_null_intercept_glm(model, y, offset, &design.w_norm, design.noconstant);
            (0..n)
                .map(|i| {
                    let p0 = invlogit(b0 + offset[i]);
                    design.w_norm[i] * (y[i] - p0)
                })
                .collect()
        }
        LassoModel::Probit => {
            let b0 = fit_null_intercept_glm(model, y, offset, &design.w_norm, design.noconstant);
            (0..n)
                .map(|i| {
                    let eta0 = b0 + offset[i];
                    let p0 = norm_cdf(eta0).clamp(1e-12, 1.0 - 1e-12);
                    let phi = norm_pdf(eta0);
                    design.w_norm[i] * (y[i] - p0) * phi / (p0 * (1.0 - p0))
                })
                .collect()
        }
        LassoModel::Poisson => {
            let b0 = fit_null_intercept_glm(model, y, offset, &design.w_norm, design.noconstant);
            (0..n)
                .map(|i| {
                    let mu0 = (b0 + offset[i]).clamp(-25.0, 25.0).exp();
                    design.w_norm[i] * (y[i] - mu0)
                })
                .collect()
        }
        LassoModel::Cox => {
            let cd = cox.expect("CoxData required for Cox model");
            let eta_s = cd.reorder_vec(offset);
            let w_s = cd.reorder_vec(&design.w_norm);
            let (_, g_s, _) = cd.partial_ll_grad_hess(&eta_s, &w_s, true);
            let mut g_orig = vec![0.0; n];
            for (si, &oi) in cd.sorted_to_orig.iter().enumerate() {
                g_orig[oi] = g_s[si];
            }
            g_orig
        }
    };

    let mut lmax = 0.0_f64;
    for (j, &kj) in kappa.iter().enumerate().take(p) {
        if !design.alive[j] || kj <= 0.0 {
            continue;
        }
        let col = design.col(j);
        let s: f64 = col
            .iter()
            .zip(score_resid.iter())
            .map(|(&c, &sr)| c * sr)
            .sum();
        let cand = s.abs() / (eff_alpha * kj);
        if cand > lmax {
            lmax = cand;
        }
    }
    if lmax <= 0.0 || !lmax.is_finite() {
        1.0
    } else {
        lmax
    }
}

#[inline]
pub fn invlogit(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

pub fn fit_null_intercept_glm(
    model: LassoModel,
    y: &[f64],
    offset: &[f64],
    w_norm: &[f64],
    noconstant: bool,
) -> f64 {
    if noconstant {
        return 0.0;
    }
    let has_off = offset.iter().any(|&v| v != 0.0);
    if !has_off {
        let ybar: f64 = y.iter().zip(w_norm.iter()).map(|(a, b)| a * b).sum();
        return match model {
            LassoModel::Linear => ybar,
            LassoModel::Logit => {
                let p = ybar.clamp(1e-7, 1.0 - 1e-7);
                (p / (1.0 - p)).ln()
            }
            LassoModel::Probit => norm_inv(ybar.clamp(1e-7, 1.0 - 1e-7)),
            LassoModel::Poisson => ybar.max(1e-8).ln(),
            LassoModel::Cox => 0.0,
        };
    }
    let mut b0 = 0.0;
    for _ in 0..30 {
        let mut g = 0.0;
        let mut h = 0.0;
        for i in 0..y.len() {
            let eta = b0 + offset[i];
            match model {
                LassoModel::Linear => {
                    g += w_norm[i] * (y[i] - eta);
                    h += w_norm[i];
                }
                LassoModel::Logit => {
                    let p = invlogit(eta);
                    g += w_norm[i] * (y[i] - p);
                    h += w_norm[i] * (p * (1.0 - p)).max(1e-10);
                }
                LassoModel::Probit => {
                    let p = norm_cdf(eta).clamp(1e-12, 1.0 - 1e-12);
                    let phi = norm_pdf(eta);
                    let pq = (p * (1.0 - p)).max(1e-12);
                    g += w_norm[i] * (y[i] - p) * phi / pq;
                    h += w_norm[i] * (phi * phi / pq).max(1e-10);
                }
                LassoModel::Poisson => {
                    let mu = eta.clamp(-25.0, 25.0).exp();
                    g += w_norm[i] * (y[i] - mu);
                    h += w_norm[i] * mu.max(1e-10);
                }
                LassoModel::Cox => return 0.0,
            }
        }
        if h <= 1e-14 {
            break;
        }
        let step = (g / h).clamp(-5.0, 5.0);
        b0 += step;
        if step.abs() < 1e-10 {
            break;
        }
    }
    b0
}

/// Compute deviance (mean deviance matching `[LASSO] lassogof`: MSE for linear,
/// `-2/N * sum w_i [y xb - ...]` for GLM, `2*(l_sat - l)` for Cox).
pub fn compute_deviance(
    model: LassoModel,
    y: &[f64],
    eta: &[f64],
    w_norm: &[f64],
    cox: Option<&CoxData>,
) -> f64 {
    let n = y.len();
    match model {
        LassoModel::Linear => {
            let mut mse = 0.0;
            for i in 0..n {
                let r = y[i] - eta[i];
                mse += w_norm[i] * r * r;
            }
            mse
        }
        LassoModel::Logit => {
            let mut d = 0.0;
            for i in 0..n {
                let yt = if y[i] > 0.0 { 1.0 } else { 0.0 };
                let e = eta[i];
                let softplus = if e > 0.0 {
                    e + (-e).exp().ln_1p()
                } else {
                    e.exp().ln_1p()
                };
                d += w_norm[i] * (yt * e - softplus);
            }
            (-2.0 * d).max(0.0)
        }
        LassoModel::Probit => {
            let mut d = 0.0;
            for i in 0..n {
                let yt = if y[i] > 0.0 { 1.0 } else { 0.0 };
                let p = norm_cdf(eta[i]).clamp(1e-15, 1.0 - 1e-15);
                d += w_norm[i] * (yt * p.ln() + (1.0 - yt) * (1.0 - p).ln());
            }
            (-2.0 * d).max(0.0)
        }
        LassoModel::Poisson => {
            let mut d = 0.0;
            for i in 0..n {
                let yi = y[i];
                let e = eta[i].clamp(-25.0, 25.0);
                let vi = if yi > 0.0 { yi * yi.ln() - yi } else { 0.0 };
                d += w_norm[i] * (yi * e - e.exp() - vi);
            }
            (-2.0 * d).max(0.0)
        }
        LassoModel::Cox => {
            let cd = cox.expect("CoxData required");
            let eta_s = cd.reorder_vec(eta);
            let w_s = cd.reorder_vec(w_norm);
            let (neg_ll, _, _) = cd.partial_ll_grad_hess(&eta_s, &w_s, false);
            (2.0 * (cd.l_sat + neg_ll)).max(0.0)
        }
    }
}

pub fn compute_null_deviance(
    model: LassoModel,
    y: &[f64],
    offset: &[f64],
    w_norm: &[f64],
    noconstant: bool,
    cox: Option<&CoxData>,
) -> f64 {
    if model == LassoModel::Cox {
        let cd = cox.expect("CoxData required");
        if offset.iter().all(|&v| v == 0.0) {
            return (2.0 * (cd.l_sat - cd.l_null)).max(0.0);
        }
        return compute_deviance(model, y, offset, w_norm, cox);
    }
    let b0 = fit_null_intercept_glm(model, y, offset, w_norm, noconstant);
    let eta: Vec<f64> = offset.iter().map(|&o| b0 + o).collect();
    compute_deviance(model, y, &eta, w_norm, cox)
}

/// Solve a linear elastic-net problem minimizing Stata eq. (2) directly (NO `/ sd(y)` on L2):
/// `0.5 * sum_i w_i (y_i - b0 - z_i' beta)^2 + lambda * sum_j kappa_j [(1-alpha)/2 * beta_j^2 + alpha * |beta_j|]`.
#[allow(clippy::too_many_arguments)]
pub fn solve_linear_cd(
    design: &StdDesign,
    offset: &[f64],
    kappa: &[f64],
    alpha: f64,
    lambda: f64,
    beta_init: &mut [f64],
    intercept_init: &mut f64,
    tol: f64,
    dtol: Option<f64>,
    max_iter: usize,
) -> (f64, f64) {
    let n = design.n;
    let p = design.p;
    let has_off = offset.iter().any(|&v| v != 0.0);

    // Closed-form ridge regression when alpha == 0
    if alpha == 0.0 && lambda >= 0.0 {
        return solve_linear_ridge(design, offset, kappa, lambda, beta_init, intercept_init);
    }

    let l1_scale = lambda * alpha;
    let l2_scale = lambda * (1.0 - alpha);

    // Initialize residual vector r = y - offset - (b0 - y_mean) - Z beta
    let init_shift = if design.noconstant || !has_off {
        0.0
    } else {
        *intercept_init - design.y_mean
    };
    let mut r = vec![0.0; n];
    for i in 0..n {
        r[i] = design.y_centered[i] - offset[i] - init_shift;
    }
    for (j, &bj) in beta_init.iter().enumerate().take(p) {
        if bj != 0.0 && design.alive[j] {
            let col = design.col(j);
            for (ri, &ci) in r.iter_mut().zip(col.iter()) {
                *ri -= ci * bj;
            }
        }
    }

    let mut active = vec![false; p];
    for j in 0..p {
        if design.alive[j] && (beta_init[j] != 0.0 || kappa[j] == 0.0) {
            active[j] = true;
        }
    }

    let update_coord = |j: usize, r: &mut [f64], beta: &mut [f64]| -> f64 {
        let col = design.col(j);
        let bj_old = beta[j];
        let mut g = 0.0;
        for i in 0..n {
            g += design.w_norm[i] * col[i] * r[i];
        }
        g += design.v[j] * bj_old;
        let denom = design.v[j] + l2_scale * kappa[j];
        let bj_new = if denom > 0.0 {
            soft_threshold(g, l1_scale * kappa[j]) / denom
        } else {
            0.0
        };
        let delta = bj_new - bj_old;
        if delta != 0.0 {
            beta[j] = bj_new;
            for i in 0..n {
                r[i] -= col[i] * delta;
            }
        }
        delta
    };

    let mut prev_obj = f64::INFINITY;
    let mut outer = 0usize;
    let mut full_sweep = true;

    while outer < max_iter {
        outer += 1;
        let mut max_rel = 0.0_f64;
        if full_sweep {
            let mut added = false;
            for j in 0..p {
                if !design.alive[j] {
                    continue;
                }
                let old = beta_init[j];
                let d = update_coord(j, &mut r, beta_init);
                if d != 0.0 {
                    if !active[j] && beta_init[j] != 0.0 {
                        active[j] = true;
                        added = true;
                    }
                    let rel = d.abs() / (1.0 + old.abs());
                    if rel > max_rel {
                        max_rel = rel;
                    }
                }
            }
            if has_off && !design.noconstant {
                let b0_delta: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| a * w).sum();
                *intercept_init += b0_delta;
                for ri in &mut r {
                    *ri -= b0_delta;
                }
                max_rel = max_rel.max(b0_delta.abs() / (1.0 + intercept_init.abs()));
            }
            if max_rel < tol && !added {
                break;
            }
            full_sweep = false;
        } else {
            for j in 0..p {
                if !active[j] {
                    continue;
                }
                let old = beta_init[j];
                let d = update_coord(j, &mut r, beta_init);
                if d != 0.0 {
                    let rel = d.abs() / (1.0 + old.abs());
                    if rel > max_rel {
                        max_rel = rel;
                    }
                }
            }
            if has_off && !design.noconstant {
                let b0_delta: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| a * w).sum();
                *intercept_init += b0_delta;
                for ri in &mut r {
                    *ri -= b0_delta;
                }
                max_rel = max_rel.max(b0_delta.abs() / (1.0 + intercept_init.abs()));
            }
            let converged = if let Some(dt) = dtol {
                let mse: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| w * a * a).sum();
                let rel_d = if prev_obj.is_finite() {
                    (prev_obj - mse).abs() / prev_obj.max(1e-12)
                } else {
                    1.0
                };
                prev_obj = mse;
                rel_d < dt
            } else {
                max_rel < tol
            };
            if converged {
                // Re-check full KKT
                let mut kkt_ok = true;
                for j in 0..p {
                    if !design.alive[j] || active[j] {
                        continue;
                    }
                    let col = design.col(j);
                    let mut g = 0.0;
                    for i in 0..n {
                        g += design.w_norm[i] * col[i] * r[i];
                    }
                    if g.abs() > l1_scale * kappa[j] + 1e-11 {
                        active[j] = true;
                        kkt_ok = false;
                    }
                }
                if kkt_ok {
                    break;
                }
            }
        }
    }

    // Threshold numerical dust to exact zero so nonzero counts match Stata 19
    let mut dirty = false;
    for b in beta_init.iter_mut().take(p) {
        if *b != 0.0 && b.abs() < 1e-12 {
            *b = 0.0;
            dirty = true;
        }
    }
    if dirty {
        let shift = if design.noconstant || !has_off {
            0.0
        } else {
            *intercept_init - design.y_mean
        };
        for i in 0..n {
            r[i] = design.y_centered[i] - offset[i] - shift;
        }
        for (j, &bj) in beta_init.iter().enumerate().take(p) {
            if bj != 0.0 && design.alive[j] {
                let col = design.col(j);
                for (ri, &ci) in r.iter_mut().zip(col.iter()) {
                    *ri -= ci * bj;
                }
            }
        }
    }

    let mse: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| w * a * a).sum();
    let b0 = if design.noconstant {
        0.0
    } else if has_off {
        *intercept_init
    } else {
        design.y_mean
    };
    *intercept_init = b0;
    (b0, mse)
}

/// Closed-form weighted linear ridge: `(Z' W Z + lambda diag(kappa)) b = Z' W (y - offset)`.
fn solve_linear_ridge(
    design: &StdDesign,
    offset: &[f64],
    kappa: &[f64],
    lambda: f64,
    beta_out: &mut [f64],
    intercept_out: &mut f64,
) -> (f64, f64) {
    let n = design.n;
    let p = design.p;
    let alive_idx: Vec<usize> = (0..p).filter(|&j| design.alive[j]).collect();
    let k = alive_idx.len();
    for b in beta_out.iter_mut() {
        *b = 0.0;
    }
    if k == 0 {
        let b0 = if design.noconstant {
            0.0
        } else {
            let m: f64 = (0..n)
                .map(|i| design.w_norm[i] * (design.y_centered[i] - offset[i]))
                .sum();
            design.y_mean + m
        };
        let r2: f64 = design
            .y_centered
            .iter()
            .zip(offset.iter())
            .zip(design.w_norm.iter())
            .map(|((&yc, &off), &w)| {
                let ri = design.y_mean + yc - off - b0;
                w * ri * ri
            })
            .sum();
        *intercept_out = b0;
        return (b0, r2);
    }

    let y_adj: Vec<f64> = if design.noconstant {
        (0..n).map(|i| design.y_centered[i] - offset[i]).collect()
    } else {
        let ym: f64 = (0..n)
            .map(|i| design.w_norm[i] * (design.y_centered[i] - offset[i]))
            .sum();
        (0..n)
            .map(|i| design.y_centered[i] - offset[i] - ym)
            .collect()
    };

    // Solve k x k linear system (Z' W Z + lambda * K) b = Z' W y_adj
    let mut a = vec![vec![0.0; k]; k];
    let mut rhs = vec![0.0; k];
    for ii in 0..k {
        let ji = alive_idx[ii];
        let ci = design.col(ji);
        let mut rh = 0.0;
        for row in 0..n {
            rh += design.w_norm[row] * ci[row] * y_adj[row];
        }
        rhs[ii] = rh;
        for jj in ii..k {
            let jj_col = alive_idx[jj];
            let cj = design.col(jj_col);
            let mut dot = 0.0;
            for row in 0..n {
                dot += design.w_norm[row] * ci[row] * cj[row];
            }
            a[ii][jj] = dot;
            a[jj][ii] = dot;
        }
        a[ii][ii] += (lambda * kappa[ji]).max(if kappa[ji] == 0.0 { 1e-12 } else { 0.0 });
    }
    let sol = solve_linear_system(&a, &rhs).unwrap_or_else(|| vec![0.0; k]);
    for (ii, &ji) in alive_idx.iter().enumerate() {
        beta_out[ji] = sol[ii];
    }

    let b0 = if design.noconstant {
        0.0
    } else {
        let ym: f64 = (0..n)
            .map(|i| design.w_norm[i] * (design.y_centered[i] - offset[i]))
            .sum();
        design.y_mean + ym
    };
    *intercept_out = b0;

    let mut mse = 0.0;
    for (i, &off_i) in offset.iter().enumerate().take(n) {
        let mut pred = b0 + off_i - design.y_mean;
        for (&ji, &sol_ii) in alive_idx.iter().zip(sol.iter()) {
            pred += design.col(ji)[i] * sol_ii;
        }
        let r = design.y_centered[i] - pred;
        mse += design.w_norm[i] * r * r;
    }
    (b0, mse)
}

/// Square-root lasso coordinate descent minimizing:
/// `sqrt(sum_i w_i (y_i - b0 - z_i' beta)^2) + (lambda / N) * sum_j kappa_j |beta_j|`.
#[allow(clippy::too_many_arguments)]
pub fn solve_sqrtlasso_cd(
    design: &StdDesign,
    offset: &[f64],
    kappa: &[f64],
    lambda: f64,
    beta_init: &mut [f64],
    intercept_init: &mut f64,
    tol: f64,
    max_iter: usize,
    n_eff: f64,
) -> (f64, f64) {
    let n = design.n;
    let p = design.p;
    let mu_base = lambda / n_eff.max(1.0);
    let has_off = offset.iter().any(|&v| v != 0.0);

    let init_shift = if design.noconstant || !has_off {
        0.0
    } else {
        *intercept_init - design.y_mean
    };
    let mut r = vec![0.0; n];
    for i in 0..n {
        r[i] = design.y_centered[i] - offset[i] - init_shift;
    }
    for (j, &bj) in beta_init.iter().enumerate().take(p) {
        if bj != 0.0 && design.alive[j] {
            let col = design.col(j);
            for (ri, &ci) in r.iter_mut().zip(col.iter()) {
                *ri -= ci * bj;
            }
        }
    }
    let mut rss: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| w * a * a).sum();
    let mut active = vec![false; p];
    for j in 0..p {
        if design.alive[j] && (beta_init[j] != 0.0 || kappa[j] == 0.0) {
            active[j] = true;
        }
    }

    let update_sq = |j: usize, r: &mut [f64], rss: &mut f64, beta: &mut [f64]| -> f64 {
        let col = design.col(j);
        let bj_old = beta[j];
        let vj = design.v[j];
        let mut s_jr = 0.0;
        for i in 0..n {
            s_jr += design.w_norm[i] * col[i] * r[i];
        }
        let s_j_excl = s_jr + vj * bj_old;
        let q2_excl = (*rss + 2.0 * bj_old * s_jr + vj * bj_old * bj_old).max(0.0);
        let mu = mu_base * kappa[j];
        let bj_new = if mu == 0.0 {
            s_j_excl / vj
        } else if s_j_excl.abs() <= mu * q2_excl.sqrt() {
            0.0
        } else {
            let a = (q2_excl - s_j_excl * s_j_excl / vj).max(0.0);
            let b = s_j_excl / vj;
            let denom = vj * (vj - mu * mu);
            if denom <= 0.0 {
                0.0
            } else {
                let shift = mu * (a / denom).sqrt();
                b.signum() * (b.abs() - shift).max(0.0)
            }
        };
        let delta = bj_new - bj_old;
        if delta != 0.0 {
            beta[j] = bj_new;
            let mut new_rss = 0.0;
            for i in 0..n {
                r[i] -= col[i] * delta;
                new_rss += design.w_norm[i] * r[i] * r[i];
            }
            *rss = new_rss;
        }
        delta
    };

    let mut full_sweep = true;
    for _ in 0..max_iter {
        let mut max_rel = 0.0_f64;
        if full_sweep {
            let mut added = false;
            for j in 0..p {
                if !design.alive[j] {
                    continue;
                }
                let old = beta_init[j];
                let d = update_sq(j, &mut r, &mut rss, beta_init);
                if d != 0.0 {
                    if !active[j] && beta_init[j] != 0.0 {
                        active[j] = true;
                        added = true;
                    }
                    max_rel = max_rel.max(d.abs() / (1.0 + old.abs()));
                }
            }
            if has_off && !design.noconstant {
                let b0_d: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| a * w).sum();
                *intercept_init += b0_d;
                let mut new_rss = 0.0;
                for (ri, &wi) in r.iter_mut().zip(design.w_norm.iter()) {
                    *ri -= b0_d;
                    new_rss += wi * *ri * *ri;
                }
                rss = new_rss;
                max_rel = max_rel.max(b0_d.abs() / (1.0 + intercept_init.abs()));
            }
            if max_rel < tol && !added {
                break;
            }
            full_sweep = false;
        } else {
            for j in 0..p {
                if !active[j] {
                    continue;
                }
                let old = beta_init[j];
                let d = update_sq(j, &mut r, &mut rss, beta_init);
                if d != 0.0 {
                    max_rel = max_rel.max(d.abs() / (1.0 + old.abs()));
                }
            }
            if has_off && !design.noconstant {
                let b0_d: f64 = r.iter().zip(design.w_norm.iter()).map(|(a, w)| a * w).sum();
                *intercept_init += b0_d;
                let mut new_rss = 0.0;
                for (ri, &wi) in r.iter_mut().zip(design.w_norm.iter()) {
                    *ri -= b0_d;
                    new_rss += wi * *ri * *ri;
                }
                rss = new_rss;
                max_rel = max_rel.max(b0_d.abs() / (1.0 + intercept_init.abs()));
            }
            if max_rel < tol {
                let q = rss.sqrt().max(1e-12);
                let mut kkt_ok = true;
                for j in 0..p {
                    if !design.alive[j] || active[j] {
                        continue;
                    }
                    let col = design.col(j);
                    let mut s_jr = 0.0;
                    for i in 0..n {
                        s_jr += design.w_norm[i] * col[i] * r[i];
                    }
                    if s_jr.abs() > mu_base * kappa[j] * q + 1e-11 {
                        active[j] = true;
                        kkt_ok = false;
                    }
                }
                if kkt_ok {
                    break;
                }
            }
        }
    }

    for b in beta_init.iter_mut().take(p) {
        if *b != 0.0 && b.abs() < 1e-12 {
            *b = 0.0;
        }
    }
    let b0 = if design.noconstant {
        0.0
    } else if has_off {
        *intercept_init
    } else {
        design.y_mean
    };
    *intercept_init = b0;
    (b0, rss)
}

/// Proximal Newton / IRLS + active-set coordinate descent for logit, probit, poisson, and Cox.
#[allow(clippy::too_many_arguments)]
pub fn solve_glm_or_cox_cd(
    model: LassoModel,
    design: &StdDesign,
    y: &[f64],
    offset: &[f64],
    kappa: &[f64],
    alpha: f64,
    lambda: f64,
    beta_init: &mut Vec<f64>,
    intercept_init: &mut f64,
    tol: f64,
    dtol: Option<f64>,
    cox: Option<&CoxData>,
    max_outer: usize,
) -> (f64, f64) {
    let n = design.n;
    let p = design.p;
    let is_cox = model == LassoModel::Cox;
    let l1_scale = lambda * alpha;
    let l2_scale = lambda * (1.0 - alpha);

    let obj_val = |beta: &[f64], b0: f64, eta: &[f64]| -> f64 {
        let loss = if is_cox {
            let cd = cox.unwrap();
            let eta_s = cd.reorder_vec(eta);
            let w_s = cd.reorder_vec(&design.w_norm);
            cd.partial_ll_grad_hess(&eta_s, &w_s, false).0
        } else {
            let mut l = 0.0;
            for i in 0..n {
                let ei = eta[i];
                let li = match model {
                    LassoModel::Logit => {
                        let sp = if ei > 0.0 {
                            ei + (-ei).exp().ln_1p()
                        } else {
                            ei.exp().ln_1p()
                        };
                        -y[i] * ei + sp
                    }
                    LassoModel::Probit => {
                        let pr = norm_cdf(ei).clamp(1e-15, 1.0 - 1e-15);
                        -y[i] * pr.ln() - (1.0 - y[i]) * (1.0 - pr).ln()
                    }
                    LassoModel::Poisson => {
                        let ec = ei.clamp(-25.0, 25.0);
                        -y[i] * ec + ec.exp()
                    }
                    _ => 0.0,
                };
                l += design.w_norm[i] * li;
            }
            l
        };
        let _ = b0;
        let mut pen = 0.0;
        for j in 0..p {
            let bj = beta[j];
            if bj != 0.0 {
                pen += kappa[j] * (0.5 * l2_scale * bj * bj + l1_scale * bj.abs());
            }
        }
        loss + pen
    };

    let compute_eta = |beta: &[f64], b0: f64| -> Vec<f64> {
        let mut eta: Vec<f64> = offset
            .iter()
            .map(|&o| o + if is_cox || design.noconstant { 0.0 } else { b0 })
            .collect();
        for (j, &bj) in beta.iter().enumerate().take(p) {
            if bj != 0.0 && design.alive[j] {
                let col = design.col(j);
                for (ei, &ci) in eta.iter_mut().zip(col.iter()) {
                    *ei += ci * bj;
                }
            }
        }
        eta
    };

    let mut b0 = if is_cox || design.noconstant {
        0.0
    } else {
        *intercept_init
    };
    let mut eta = compute_eta(beta_init, b0);
    let mut cur_obj = obj_val(beta_init, b0, &eta);
    let mut active = vec![false; p];
    for j in 0..p {
        if design.alive[j] && (beta_init[j] != 0.0 || kappa[j] == 0.0) {
            active[j] = true;
        }
    }

    for _outer in 0..max_outer {
        // Compute negative-log-likelihood gradient wrt eta (`grad_neg` = -score) and diagonal Hessian (`hess >= 0`)
        let (g_neg, h) = if is_cox {
            let cd = cox.unwrap();
            let eta_s = cd.reorder_vec(&eta);
            let w_s = cd.reorder_vec(&design.w_norm);
            let (_, g_s, h_s) = cd.partial_ll_grad_hess(&eta_s, &w_s, true);
            // note: g_s in CoxData is score (y - expected), so g_neg = -g_s
            let mut g_o = vec![0.0; n];
            let mut h_o = vec![0.0; n];
            for (si, &oi) in cd.sorted_to_orig.iter().enumerate() {
                g_o[oi] = -g_s[si];
                h_o[oi] = h_s[si];
            }
            (g_o, h_o)
        } else {
            let mut g_o = vec![0.0; n];
            let mut h_o = vec![0.0; n];
            for i in 0..n {
                let wi = design.w_norm[i];
                let ei = eta[i];
                match model {
                    LassoModel::Logit => {
                        let pr = invlogit(ei);
                        g_o[i] = wi * (pr - y[i]);
                        h_o[i] = wi * (pr * (1.0 - pr)).max(1e-8);
                    }
                    LassoModel::Probit => {
                        let pr = norm_cdf(ei).clamp(1e-12, 1.0 - 1e-12);
                        let phi = norm_pdf(ei);
                        let pq = (pr * (1.0 - pr)).max(1e-12);
                        g_o[i] = wi * (pr - y[i]) * phi / pq;
                        h_o[i] = wi * (phi * phi / pq).max(1e-8);
                    }
                    LassoModel::Poisson => {
                        let mu = ei.clamp(-25.0, 25.0).exp();
                        g_o[i] = wi * (mu - y[i]);
                        h_o[i] = wi * mu.max(1e-8);
                    }
                    _ => {}
                }
            }
            (g_o, h_o)
        };

        // Working residual u_i = -g_neg[i] - h[i] * d_eta[i], starting at d_eta = 0
        let mut u: Vec<f64> = g_neg.iter().map(|&g| -g).collect();
        let mut d_beta = vec![0.0; p];
        let mut d_b0 = 0.0;
        let h_sum: f64 = h.iter().sum();

        // Precompute weighted column norms h_v[j]
        let mut h_v = vec![0.0; p];
        for (j, hv) in h_v.iter_mut().enumerate().take(p) {
            if design.alive[j] {
                let col = design.col(j);
                *hv = h
                    .iter()
                    .zip(col.iter())
                    .map(|(&hi, &ci)| hi * ci * ci)
                    .sum();
            }
        }

        // Solve proximal quadratic subproblem for delta = (beta_new - beta_old)
        let mut inner_full = true;
        for _inner in 0..200 {
            let mut max_chg = 0.0_f64;
            if !is_cox && !design.noconstant && h_sum > 1e-14 {
                let du_sum: f64 = u.iter().sum();
                let step0 = du_sum / h_sum;
                if step0 != 0.0 {
                    d_b0 += step0;
                    for i in 0..n {
                        u[i] -= h[i] * step0;
                    }
                    max_chg = max_chg.max(step0.abs());
                }
            }
            let iter_range = 0..p;
            let mut added = false;
            for j in iter_range {
                if !design.alive[j] || (!inner_full && !active[j]) {
                    continue;
                }
                if h_v[j] <= 1e-14 {
                    continue;
                }
                let col = design.col(j);
                let old_tot = beta_init[j] + d_beta[j];
                let mut s = 0.0;
                for i in 0..n {
                    s += col[i] * u[i];
                }
                let g = s + h_v[j] * old_tot;
                let denom = h_v[j] + l2_scale * kappa[j];
                let new_tot = if denom > 0.0 {
                    soft_threshold(g, l1_scale * kappa[j]) / denom
                } else {
                    0.0
                };
                let step = new_tot - old_tot;
                if step != 0.0 {
                    d_beta[j] += step;
                    if !active[j] && new_tot != 0.0 {
                        active[j] = true;
                        added = true;
                    }
                    for i in 0..n {
                        u[i] -= h[i] * col[i] * step;
                    }
                    max_chg = max_chg.max(step.abs() / (1.0 + old_tot.abs()));
                }
            }
            if max_chg < tol.min(1e-7) {
                if inner_full || !added {
                    break;
                }
                inner_full = true;
            } else {
                inner_full = false;
            }
        }

        // Line search on exact penalized objective
        let mut step_size = 1.0;
        let mut accepted = false;
        let mut next_beta = beta_init.clone();
        let mut next_b0 = b0;
        let mut next_eta = eta.clone();
        let mut next_obj = cur_obj;
        let mut max_rel_outer = 0.0_f64;

        for _ls in 0..12 {
            max_rel_outer = d_b0.abs() * step_size / (1.0 + b0.abs());
            next_b0 = b0 + step_size * d_b0;
            for j in 0..p {
                let nb = beta_init[j] + step_size * d_beta[j];
                max_rel_outer = max_rel_outer.max((nb - beta_init[j]).abs() / (1.0 + beta_init[j].abs()));
                next_beta[j] = nb;
            }
            next_eta = compute_eta(&next_beta, next_b0);
            next_obj = obj_val(&next_beta, next_b0, &next_eta);
            if next_obj.is_finite() && next_obj <= cur_obj + 1e-10 * (1.0 + cur_obj.abs()) {
                accepted = true;
                break;
            }
            step_size *= 0.5;
        }
        if !accepted {
            break;
        }
        let rel_obj = (cur_obj - next_obj).abs() / cur_obj.abs().max(1e-12);
        *beta_init = next_beta;
        b0 = next_b0;
        eta = next_eta;
        cur_obj = next_obj;

        let converged = if let Some(dt) = dtol {
            rel_obj < dt
        } else {
            max_rel_outer < tol
        };
        if converged {
            break;
        }
    }

    for b in beta_init.iter_mut().take(p) {
        if *b != 0.0 && b.abs() < 1e-12 {
            *b = 0.0;
        }
    }
    *intercept_init = b0;
    let eta = compute_eta(beta_init, b0);
    let dev = compute_deviance(model, y, &eta, &design.w_norm, cox);
    (b0, dev)
}

/// Convert standardized coefficients + intercept back to original (unstandardized) scale.
pub fn unwind_standardization(
    beta_std: &[f64],
    intercept_std: f64,
    design: &StdDesign,
) -> (Vec<f64>, f64) {
    let p = beta_std.len();
    let mut beta_raw = vec![0.0; p];
    let mut b0_raw = if design.noconstant { 0.0 } else { intercept_std };
    for j in 0..p {
        if design.alive[j] && beta_std[j] != 0.0 {
            let br = beta_std[j] / design.sds[j];
            beta_raw[j] = br;
            if !design.noconstant {
                b0_raw -= design.means[j] * br;
            }
        }
    }
    (beta_raw, b0_raw)
}

/// Fit an unpenalized postselection model (OLS, logit, probit, poisson, or Cox) on `active` columns.
/// Returns `(beta_raw_on_active, intercept_raw)`.
#[allow(clippy::too_many_arguments)]
pub fn fit_postselection(
    model: LassoModel,
    x_cols: &[Vec<f64>],
    active: &[usize],
    y: &[f64],
    offset: &[f64],
    w_norm: &[f64],
    noconstant: bool,
    cox: Option<&CoxData>,
) -> (Vec<f64>, f64) {
    let k = active.len();
    if k == 0 {
        let b0 = if model == LassoModel::Cox || noconstant {
            0.0
        } else {
            fit_null_intercept_glm(model, y, offset, w_norm, false)
        };
        return (Vec::new(), b0);
    }
    let sub_cols: Vec<Vec<f64>> = active.iter().map(|&j| x_cols[j].clone()).collect();
    let (keep_local, _) = filter_collinear_always(&sub_cols, y.len(), noconstant);
    let kept_cols: Vec<Vec<f64>> = keep_local.iter().map(|&l| sub_cols[l].clone()).collect();
    let mut beta_out = vec![0.0; k];
    if kept_cols.is_empty() {
        let b0 = if model == LassoModel::Cox || noconstant {
            0.0
        } else {
            fit_null_intercept_glm(model, y, offset, w_norm, false)
        };
        return (beta_out, b0);
    }

    let d = StdDesign::build(&kept_cols, y, w_norm, noconstant, model == LassoModel::Linear);
    let kk = kept_cols.len();
    let zero_kappa = vec![0.0; kk];
    let mut b_std = vec![0.0; kk];
    let mut b0_std = if model == LassoModel::Cox || noconstant {
        0.0
    } else {
        fit_null_intercept_glm(model, y, offset, w_norm, false)
    };
    let b0_s = if model == LassoModel::Linear {
        solve_linear_ridge(&d, offset, &zero_kappa, 0.0, &mut b_std, &mut b0_std).0
    } else {
        solve_glm_or_cox_cd(
            model,
            &d,
            y,
            offset,
            &zero_kappa,
            0.0,
            0.0,
            &mut b_std,
            &mut b0_std,
            1e-9,
            None,
            cox,
            80,
        )
        .0
    };
    let (b_raw, b0_raw) = unwind_standardization(&b_std, b0_s, &d);
    for (pos, &loc) in keep_local.iter().enumerate() {
        beta_out[loc] = b_raw[pos];
    }
    (beta_out, b0_raw)
}

/// Gaussian elimination with partial pivoting for dense small-to-medium systems.
pub fn solve_linear_system(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = a.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let mut mat: Vec<Vec<f64>> = a.to_vec();
    let mut rhs: Vec<f64> = b.to_vec();
    for col in 0..n {
        let mut piv = col;
        let mut best = mat[col][col].abs();
        for (r, row_r) in mat.iter().enumerate().skip(col + 1) {
            let v = row_r[col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if best <= 1e-14 || !best.is_finite() {
            return None;
        }
        if piv != col {
            mat.swap(col, piv);
            rhs.swap(col, piv);
        }
        let diag = mat[col][col];
        let (head, tail) = mat.split_at_mut(col + 1);
        let piv_row = &head[col];
        for (offset_r, row_r) in tail.iter_mut().enumerate() {
            let r = col + 1 + offset_r;
            let factor = row_r[col] / diag;
            if factor == 0.0 {
                continue;
            }
            row_r[col] = 0.0;
            for (rc, &pc) in row_r[col + 1..n].iter_mut().zip(piv_row[col + 1..n].iter()) {
                *rc -= factor * pc;
            }
            rhs[r] -= factor * rhs[col];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = rhs[i];
        for j in (i + 1)..n {
            sum -= mat[i][j] * x[j];
        }
        x[i] = sum / mat[i][i];
    }
    Some(x)
}

pub fn invert_matrix(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut inv = vec![vec![0.0; n]; n];
    for col in 0..n {
        let mut e = vec![0.0; n];
        e[col] = 1.0;
        let sol = solve_linear_system(a, &e)?;
        for row in 0..n {
            inv[row][col] = sol[row];
        }
    }
    Some(inv)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sqrtlasso_matches_finite_difference_kkt() {
        let x1 = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
        let x2 = vec![2.0, 1.0, 0.0, 3.0, 1.0, 4.0, 2.0, 5.0];
        let y = vec![3.1, 4.9, 6.8, 10.2, 11.4, 15.1, 16.0, 19.5];
        let w = vec![0.125; 8];
        let off = vec![0.0; 8];
        let d = StdDesign::build(&[x1, x2], &y, &w, false, true);
        let kappa = vec![1.0, 1.0];
        let mut beta = vec![0.0, 0.0];
        let mut b0 = 0.0;
        let lam = 2.0;
        let (_, rss) = solve_sqrtlasso_cd(&d, &off, &kappa, lam, &mut beta, &mut b0, 1e-12, 500, 8.0);
        let q = rss.sqrt();
        // Verify KKT condition for each coordinate
        for j in 0..2 {
            let col = d.col(j);
            let grad: f64 = (0..8)
                .map(|i| {
                    let pred = beta[0] * d.col(0)[i] + beta[1] * d.col(1)[i];
                    -w[i] * col[i] * (d.y_centered[i] - pred) / q
                })
                .sum();
            let mu = lam / 8.0;
            if beta[j].abs() > 1e-9 {
                assert!(
                    (grad + mu * beta[j].signum()).abs() < 1e-6,
                    "j={j} grad={grad} mu={mu} b={}",
                    beta[j]
                );
            } else {
                assert!(grad.abs() <= mu + 1e-6);
            }
        }
    }

    #[test]
    fn ridge_closed_form_exact() {
        let x1 = vec![-1.0, 0.0, 1.0, 2.0];
        let x2 = vec![1.0, -1.0, 2.0, -2.0];
        let y = vec![1.0, 2.0, 5.0, 4.0];
        let w = vec![0.25; 4];
        let off = vec![0.0; 4];
        let d = StdDesign::build(&[x1, x2], &y, &w, false, true);
        let kappa = vec![1.0, 1.0];
        let mut beta = vec![0.0, 0.0];
        let mut b0 = 0.0;
        let lam = 0.5;
        let _ = solve_linear_ridge(&d, &off, &kappa, lam, &mut beta, &mut b0);
        // Check stationary equation: Z' W (y_c - Z b) = lam * b
        for j in 0..2 {
            let g: f64 = (0..4)
                .map(|i| {
                    let pred = beta[0] * d.col(0)[i] + beta[1] * d.col(1)[i];
                    w[i] * d.col(j)[i] * (d.y_centered[i] - pred)
                })
                .sum();
            assert!((g - lam * beta[j]).abs() < 1e-10);
        }
    }
}
