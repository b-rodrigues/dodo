use super::*;


/// Jacobi eigendecomposition of a symmetric `p x p` matrix.
/// Returns `(eigenvalues, eigenvectors_as_columns)` sorted in descending eigenvalue order.
#[allow(clippy::needless_range_loop)]
pub fn jacobi_eigen_symmetric(a_in: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let p = a_in.len();
    let mut a = a_in.to_vec();
    let mut v = vec![vec![0.0; p]; p];
    for (i, row) in v.iter_mut().enumerate().take(p) {
        row[i] = 1.0;
    }
    for _ in 0..100 * p.max(1) * p.max(1) {
        let mut max_off = 0.0;
        let mut ip = 0;
        let mut iq = 0;
        for i in 0..p {
            for j in (i + 1)..p {
                let val = a[i][j].abs();
                if val > max_off {
                    max_off = val;
                    ip = i;
                    iq = j;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        let app = a[ip][ip];
        let aqq = a[iq][iq];
        let apq = a[ip][iq];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;
        for k in 0..p {
            if k != ip && k != iq {
                let akp = a[k][ip];
                let akq = a[k][iq];
                a[k][ip] = c * akp - s * akq;
                a[ip][k] = a[k][ip];
                a[k][iq] = s * akp + c * akq;
                a[iq][k] = a[k][iq];
            }
        }
        a[ip][ip] = app - t * apq;
        a[iq][iq] = aqq + t * apq;
        a[ip][iq] = 0.0;
        a[iq][ip] = 0.0;
        for row in v.iter_mut().take(p) {
            let vip = row[ip];
            let viq = row[iq];
            row[ip] = c * vip - s * viq;
            row[iq] = s * vip + c * viq;
        }
    }
    let mut order: Vec<usize> = (0..p).collect();
    order.sort_by(|&i, &j| a[j][j].total_cmp(&a[i][i]));
    let evals: Vec<f64> = order.iter().map(|&i| a[i][i]).collect();
    let mut evecs = vec![vec![0.0; p]; p];
    for (col_new, &col_old) in order.iter().enumerate() {
        for r in 0..p {
            evecs[r][col_new] = v[r][col_old];
        }
    }
    (evals, evecs)
}

pub fn cell_key_string(cell: &Cell) -> String {
    match cell {
        Cell::Number(v) => format!("{v}"),
        Cell::String(s) => s.clone(),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(e) => e.to_string(),
    }
}

pub(super) fn scale_matrix(m: &[Vec<f64>], s: f64) -> Vec<Vec<f64>> {
    m.iter()
        .map(|row| row.iter().map(|&v| v * s).collect())
        .collect()
}

pub(super) fn diag_sqrt(m: &[Vec<f64>]) -> Vec<f64> {
    (0..m.len()).map(|i| m[i][i].max(0.0).sqrt()).collect()
}

pub fn sandwich_matrix(bread: &[Vec<f64>], meat: &[Vec<f64>], scale: f64) -> Vec<Vec<f64>> {
    let p = bread.len();
    let mut bm = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += bread[i][k] * meat[k][j];
            }
            bm[i][j] = s;
        }
    }
    let mut out = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += bm[i][k] * bread[k][j];
            }
            out[i][j] = scale * s;
        }
    }
    out
}

pub fn solve_linear_system(a: &[Vec<f64>], b: &[f64]) -> Result<Vec<f64>, String> {
    let n = a.len();
    let mut aug = vec![vec![0.0; n + 1]; n];
    for i in 0..n {
        for j in 0..n {
            aug[i][j] = a[i][j];
        }
        aug[i][n] = b[i];
    }
    for col in 0..n {
        let mut pivot = col;
        let mut max_val = aug[col][col].abs();
        for (r, row) in aug.iter().enumerate().skip(col + 1) {
            if row[col].abs() > max_val {
                max_val = row[col].abs();
                pivot = r;
            }
        }
        if max_val < 1e-14 {
            return Err("singular matrix in estimation/test".to_string());
        }
        aug.swap(col, pivot);
        let div = aug[col][col];
        for v in aug[col].iter_mut().skip(col) {
            *v /= div;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let factor = aug[r][col];
            if factor == 0.0 {
                continue;
            }
            #[allow(clippy::needless_range_loop)]
            for c in col..=n {
                aug[r][c] -= factor * aug[col][c];
            }
        }
    }
    Ok((0..n).map(|i| aug[i][n]).collect())
}

pub fn invert_matrix(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = a.len();
    // Diagonal preconditioning D^-1 A D^-1 improves accuracy dramatically for
    // ill-scaled Hessians (e.g. near-boundary Heckman MLE).
    let d: Vec<f64> = (0..n)
        .map(|i| {
            let ad = a[i][i].abs();
            if ad > 0.0 && ad.is_finite() {
                1.0 / ad.sqrt()
            } else {
                1.0
            }
        })
        .collect();
    let mut scaled = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            scaled[i][j] = d[i] * a[i][j] * d[j];
        }
    }
    let mut inv = vec![vec![0.0; n]; n];
    for col in 0..n {
        let mut e = vec![0.0; n];
        e[col] = 1.0;
        let sol = solve_linear_system(&scaled, &e)?;
        for row in 0..n {
            inv[row][col] = d[row] * sol[row] * d[col];
        }
    }
    Ok(inv)
}

pub(super) fn logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let ex = x.exp();
        ex / (1.0 + ex)
    }
}

pub(super) fn normal_pdf(x: f64) -> f64 {
    const INV_SQRT_2PI: f64 = 0.3989422804014327;
    INV_SQRT_2PI * (-0.5 * x * x).exp()
}

/// W. J. Cody's rational Chebyshev approximation for `erfc(x)` (`x >= 0`),
/// accurate to full IEEE-754 double precision (~1e-15) with zero loops.
#[inline]
#[allow(clippy::excessive_precision)]
fn erfc_cody(x: f64) -> f64 {
    const SQRTPI_INV: f64 = 0.56418958354775628695;
    const THRESH: f64 = 0.46875;
    if x <= THRESH {
        const A: [f64; 5] = [
            3.16112374387056560e0,
            1.13864154151050156e2,
            3.77485237685302021e2,
            3.20937758913846947e3,
            1.85777706184603153e-1,
        ];
        const B: [f64; 4] = [
            2.36012909523441209e1,
            2.44024637934444173e2,
            1.28261652607737228e3,
            2.84423683343917062e3,
        ];
        let ysq = x * x;
        let mut xnum = A[4] * ysq;
        let mut xden = ysq;
        for i in 0..3 {
            xnum = (xnum + A[i]) * ysq;
            xden = (xden + B[i]) * ysq;
        }
        let erf_x = x * (xnum + A[3]) / (xden + B[3]);
        return 1.0 - erf_x;
    }
    if x <= 4.0 {
        const C: [f64; 9] = [
            5.64188496988670089e-1,
            8.88314979438837594e0,
            6.61191906371416295e1,
            2.98635138197400131e2,
            8.81952221241769090e2,
            1.71204761263407058e3,
            2.05107837782607147e3,
            1.23033935479799725e3,
            2.15311535474403846e-8,
        ];
        const D: [f64; 8] = [
            1.57449261107098347e1,
            1.17693950891312499e2,
            5.37181101862009858e2,
            1.62138957456669019e3,
            3.29079923573345963e3,
            4.36261909014324716e3,
            3.43936767414372164e3,
            1.23033935480374942e3,
        ];
        let mut xnum = C[8] * x;
        let mut xden = x;
        for i in 0..7 {
            xnum = (xnum + C[i]) * x;
            xden = (xden + D[i]) * x;
        }
        let res = (xnum + C[7]) / (xden + D[7]);
        let ysq = (x * 16.0).trunc() / 16.0;
        let del = (x - ysq) * (x + ysq);
        return (-ysq * ysq).exp() * (-del).exp() * res;
    }
    const P: [f64; 6] = [
        3.05326634961232344e-1,
        3.60344899949804439e-1,
        1.25781726111229246e-1,
        1.60837851487422766e-2,
        6.58749161529837803e-4,
        1.63153871373020978e-2,
    ];
    const Q: [f64; 5] = [
        2.56852019228982242e0,
        1.87295284992346047e0,
        5.27905102951428412e-1,
        6.05183413124413191e-2,
        2.33520497626869185e-3,
    ];
    let ysq = 1.0 / (x * x);
    let mut xnum = P[5] * ysq;
    let mut xden = ysq;
    for i in 0..4 {
        xnum = (xnum + P[i]) * ysq;
        xden = (xden + Q[i]) * ysq;
    }
    let res = ysq * (xnum + P[4]) / (xden + Q[4]);
    let res = (SQRTPI_INV - res) / x;
    let ysq_t = (x * 16.0).trunc() / 16.0;
    let del = (x - ysq_t) * (x + ysq_t);
    (-ysq_t * ysq_t).exp() * (-del).exp() * res
}

#[inline]
pub fn normal_cdf(x: f64) -> f64 {
    // Double-precision standard normal CDF (~1e-15 absolute) via Cody's rational `erfc`.
    if x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        return 0.5;
    }
    let ax = x.abs();
    if ax > 38.0 {
        return if x > 0.0 { 1.0 } else { 0.0 };
    }
    let tail = 0.5 * erfc_cody(ax * std::f64::consts::FRAC_1_SQRT_2);
    if x > 0.0 {
        1.0 - tail
    } else {
        tail
    }
}

// Acklam's rational approximation for standard normal quantile.
pub fn normal_inv_cdf(p: f64) -> f64 {
    let p = p.clamp(1e-15, 1.0 - 1e-15);
    #[allow(clippy::excessive_precision)]
    const A: [f64; 6] = [
        -3.969683028665376e1,
        2.209460984245205e2,
        -2.759285104469687e2,
        1.383577518672690e2,
        -3.066479806614716e1,
        2.506628277459239e0,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e1,
        1.615858368580409e2,
        -1.556989798598866e2,
        6.680131188771972e1,
        -1.328068155288572e1,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-3,
        -3.223964580411365e-1,
        -2.400758277161838e0,
        -2.549732539343734e0,
        4.374664141464968e0,
        2.938163982698783e0,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-3,
        3.224671290700398e-1,
        2.445134137142996e0,
        3.754408661907416e0,
    ];
    let p_low = 0.02425;
    let p_high = 1.0 - p_low;
    let mut z = if p < p_low {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= p_high {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    // One Halley refinement step upgrades Acklam (~1e-9) to full IEEE-754 double precision (~1e-15).
    let pdf = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
    if pdf > 0.0 && pdf.is_finite() {
        let u = (normal_cdf(z) - p) / pdf;
        z -= u / (1.0 + 0.5 * z * u);
    }
    z
}

pub(crate) fn ln_gamma(z: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9).
    const COEFFS: [f64; 9] = [
        0.9999999999998099,
        676.5203681218851,
        -1259.1392167224028,
        771.3234287776531,
        -176.6150291621406,
        12.507343278686905,
        -0.13857109526572012,
        9.984369578019572e-6,
        1.5056327351493116e-7,
    ];
    if z < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * z).sin().ln() - ln_gamma(1.0 - z)
    } else {
        let zm = z - 1.0;
        let mut x = COEFFS[0];
        for (i, &c) in COEFFS.iter().enumerate().skip(1) {
            x += c / (zm + i as f64);
        }
        let t = zm + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (zm + 0.5) * t.ln() - t + x.ln()
    }
}

// Regularized incomplete beta I_x(a, b) via Lentz's continued fraction.
pub(crate) fn reg_incomplete_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(x, a, b) / a
    } else {
        1.0 - bt * betacf(1.0 - x, b, a) / b
    }
}

pub(super) fn betacf(x: f64, a: f64, b: f64) -> f64 {
    const EPS: f64 = 3e-12;
    const FPMIN: f64 = 1e-30;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=200 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

pub fn t_two_sided_p(abs_t: f64, df: f64) -> f64 {
    if !abs_t.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    let x = df / (df + abs_t * abs_t);
    reg_incomplete_beta(x, 0.5 * df, 0.5)
}

pub fn t_inv_two_sided(alpha: f64, df: f64) -> f64 {
    // Bisection on t_two_sided_p(t, df) == alpha.
    let mut lo = 0.0_f64;
    let mut hi = normal_inv_cdf(1.0 - alpha / 2.0).max(2.0);
    while t_two_sided_p(hi, df) > alpha {
        hi *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if t_two_sided_p(mid, df) > alpha {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub fn f_sf(f: f64, d1: f64, d2: f64) -> f64 {
    if !f.is_finite() || f < 0.0 || d1 <= 0.0 || d2 <= 0.0 {
        return f64::NAN;
    }
    if f == 0.0 {
        return 1.0;
    }
    let x = d2 / (d2 + d1 * f);
    reg_incomplete_beta(x, 0.5 * d2, 0.5 * d1)
}

/// Inverse CDF (lower-tail quantile `p`) of the F(`d1`, `d2`) distribution.
pub fn f_inv(d1: f64, d2: f64, p: f64) -> f64 {
    if !d1.is_finite() || !d2.is_finite() || d1 <= 0.0 || d2 <= 0.0 || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return 0.0;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    let target_sf = 1.0 - p;
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    while f_sf(hi, d1, d2) > target_sf && hi < 1e18 {
        hi *= 2.0;
    }
    for _ in 0..120 {
        let mid = 0.5 * (lo + hi);
        if f_sf(mid, d1, d2) > target_sf {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-12 * hi.max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

// Regularized upper incomplete gamma Q(a, x) for chi2 survival function.
pub fn chi2_sf(x: f64, df: f64) -> f64 {
    if !x.is_finite() || x < 0.0 || df <= 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return 1.0;
    }
    let a = 0.5 * df;
    let z = 0.5 * x;
    if z < a + 1.0 {
        // Series representation for P(a, z), return 1 - P.
        let mut ap = a;
        let mut sum = 1.0 / a;
        let mut del = sum;
        for _ in 0..200 {
            ap += 1.0;
            del *= z / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-12 {
                break;
            }
        }
        let p = sum * (-z + a * z.ln() - ln_gamma(a)).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Continued fraction for Q(a, z).
        const FPMIN: f64 = 1e-30;
        let mut b = z + 1.0 - a;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=200 {
            let an = -(i as f64) * ((i as f64) - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-12 {
                break;
            }
        }
        ((-z + a * z.ln() - ln_gamma(a)).exp() * h).clamp(0.0, 1.0)
    }
}

/// Noncentral chi-squared CDF `F(x; df, np)` via Poisson mixture of central chi2 CDFs.
pub fn nchi2_cdf(df: f64, np: f64, x: f64) -> f64 {
    if !df.is_finite() || !np.is_finite() || !x.is_finite() || df <= 0.0 || np < 0.0 {
        return f64::NAN;
    }
    if x <= 0.0 {
        return 0.0;
    }
    if np == 0.0 {
        return (1.0 - chi2_sf(x, df)).clamp(0.0, 1.0);
    }
    let lambda = 0.5 * np;
    let k0 = lambda.floor() as usize;
    let log_w0 = (k0 as f64) * lambda.ln() - lambda - ln_gamma((k0 as f64) + 1.0);
    let w0 = log_w0.exp();
    let cdf0 = (1.0 - chi2_sf(x, df + 2.0 * (k0 as f64))).clamp(0.0, 1.0);
    let mut sum = w0 * cdf0;

    // Sum upward from mode k0.
    let mut w = w0;
    let max_up = (10.0 * lambda.sqrt()).ceil().clamp(1000.0, 100_000.0) as usize;
    for j in 1..=max_up {
        let k = k0 + j;
        w *= lambda / (k as f64);
        let term = w * (1.0 - chi2_sf(x, df + 2.0 * (k as f64))).clamp(0.0, 1.0);
        sum += term;
        if w < 1e-15 && term <= 1e-15 * sum.max(1e-300) {
            break;
        }
    }
    // Sum downward from mode k0.
    let mut w_dn = w0;
    for k in (1..=k0).rev() {
        w_dn *= (k as f64) / lambda;
        let term = w_dn * (1.0 - chi2_sf(x, df + 2.0 * ((k - 1) as f64))).clamp(0.0, 1.0);
        sum += term;
        if w_dn < 1e-15 && term <= 1e-15 * sum.max(1e-300) {
            break;
        }
    }
    sum.clamp(0.0, 1.0)
}

/// Noncentral chi-squared upper tail `1 - F(x; df, np)`.
pub fn nchi2_sf(df: f64, np: f64, x: f64) -> f64 {
    if !df.is_finite() || !np.is_finite() || !x.is_finite() || df <= 0.0 || np < 0.0 {
        return f64::NAN;
    }
    if x <= 0.0 {
        return 1.0;
    }
    (1.0 - nchi2_cdf(df, np, x)).clamp(0.0, 1.0)
}

/// Inverse noncentral chi-squared CDF: finds `x` with `nchi2_cdf(df, np, x) == p`.
pub fn invnchi2(df: f64, np: f64, p: f64) -> f64 {
    if !df.is_finite() || !np.is_finite() || !p.is_finite() || df <= 0.0 || np < 0.0 || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return 0.0;
    }
    if p == 1.0 {
        return f64::NAN;
    }
    let mean = df + np;
    let sd = (2.0 * (df + 2.0 * np)).sqrt().max(1.0);
    let mut lo = 0.0_f64;
    let mut hi = (mean + 10.0 * sd).max(10.0);
    while nchi2_cdf(df, np, hi) < p && hi < 1e150 {
        hi *= 2.0;
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if nchi2_cdf(df, np, mid) < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-12 * hi.max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// Noncentral Student's t CDF `P(T <= t)` with `df > 0` and noncentrality `ncp`.
/// Uses the Poisson-weighted regularized incomplete beta series (Lenth 1989).
pub fn nct_cdf(df: f64, ncp: f64, t: f64) -> f64 {
    if !df.is_finite() || !ncp.is_finite() || !t.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    if t < 0.0 {
        return (1.0 - nct_cdf(df, -ncp, -t)).clamp(0.0, 1.0);
    }
    if t == 0.0 {
        return normal_cdf(-ncp);
    }
    let y = (t * t) / (t * t + df);
    let half_d2 = 0.5 * ncp * ncp;
    let mut sum = 0.0;
    let mut p_j = (-half_d2).exp();
    let mut q_j = ncp * (-half_d2).exp() * (2.0 / std::f64::consts::PI).sqrt();
    // Center around mode for large |ncp| to avoid underflow
    let mode = half_d2.floor() as usize;
    if half_d2 > 20.0 {
        let log_base_p = mode as f64 * half_d2.ln() - half_d2 - ln_gamma(mode as f64 + 1.0);
        let log_base_q =
            mode as f64 * half_d2.ln() - half_d2 - ln_gamma(mode as f64 + 1.5);
        let mut pw = log_base_p.exp();
        let mut qw = ncp * (2.0_f64).sqrt() * log_base_q.exp();
        // Forward from mode
        let mut fwd_p = pw;
        let mut fwd_q = qw;
        for j in mode..mode + 500 {
            let jf = j as f64;
            let tp = fwd_p * reg_incomplete_beta(y, jf + 0.5, 0.5 * df);
            let tq = fwd_q * reg_incomplete_beta(y, jf + 1.0, 0.5 * df);
            sum += tp + tq;
            if j > mode && tp.abs() + tq.abs() < 1e-15 * (sum.abs() + 1e-15) {
                break;
            }
            fwd_p *= half_d2 / (jf + 1.0);
            fwd_q *= half_d2 / (jf + 1.5);
        }
        // Backward from mode - 1
        for j in (0..mode).rev() {
            let jf = j as f64;
            pw *= (jf + 1.0) / half_d2;
            qw *= (jf + 1.5) / half_d2;
            let tp = pw * reg_incomplete_beta(y, jf + 0.5, 0.5 * df);
            let tq = qw * reg_incomplete_beta(y, jf + 1.0, 0.5 * df);
            sum += tp + tq;
            if tp.abs() + tq.abs() < 1e-15 * (sum.abs() + 1e-15) {
                break;
            }
        }
    } else {
        for j in 0..500 {
            let jf = j as f64;
            let tp = p_j * reg_incomplete_beta(y, jf + 0.5, 0.5 * df);
            let tq = q_j * reg_incomplete_beta(y, jf + 1.0, 0.5 * df);
            sum += tp + tq;
            if j > 2 && jf > half_d2 && tp.abs() + tq.abs() < 1e-15 * (sum.abs() + 1e-15) {
                break;
            }
            p_j *= half_d2 / (jf + 1.0);
            q_j *= half_d2 / (jf + 1.5);
        }
    }
    (normal_cdf(-ncp) + 0.5 * sum).clamp(0.0, 1.0)
}

/// Noncentrality parameter `ncp` such that `nct_cdf(df, ncp, t) == p`.
pub fn npnt(df: f64, t: f64, p: f64) -> f64 {
    if !df.is_finite() || !t.is_finite() || !p.is_finite() || df <= 0.0 || p <= 0.0 || p >= 1.0 {
        return f64::NAN;
    }
    let mut lo = t - 10.0;
    let mut hi = t + 10.0;
    // nct_cdf is strictly decreasing in ncp
    while nct_cdf(df, lo, t) < p && lo > -1e6 {
        lo = lo - (hi - lo).max(10.0);
    }
    while nct_cdf(df, hi, t) > p && hi < 1e6 {
        hi = hi + (hi - lo).max(10.0);
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if nct_cdf(df, mid, t) > p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-12 * hi.abs().max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// Noncentral F CDF `P(F <= f)` with degrees of freedom `d1, d2 > 0` and noncentrality `ncp >= 0`.
pub fn ncf_cdf(d1: f64, d2: f64, ncp: f64, f: f64) -> f64 {
    if !d1.is_finite() || !d2.is_finite() || !ncp.is_finite() || !f.is_finite() || d1 <= 0.0 || d2 <= 0.0 || ncp < 0.0 {
        return f64::NAN;
    }
    if f <= 0.0 {
        return 0.0;
    }
    let y = (d1 * f) / (d1 * f + d2);
    let half_lam = 0.5 * ncp;
    if half_lam == 0.0 {
        return reg_incomplete_beta(y, 0.5 * d1, 0.5 * d2);
    }
    let mode = half_lam.floor() as usize;
    let log_w0 = mode as f64 * half_lam.ln() - half_lam - ln_gamma(mode as f64 + 1.0);
    let w_mode = log_w0.exp();
    let mut sum = 0.0;
    let mut w = w_mode;
    let max_up = (10.0 * half_lam.sqrt()).ceil().clamp(500.0, 100_000.0) as usize;
    for j in mode..mode + max_up {
        let term = w * reg_incomplete_beta(y, 0.5 * d1 + j as f64, 0.5 * d2);
        sum += term;
        if j > mode && term < 1e-15 * (sum + 1e-15) {
            break;
        }
        w *= half_lam / (j as f64 + 1.0);
    }
    let mut w = w_mode;
    for j in (0..mode).rev() {
        w *= (j as f64 + 1.0) / half_lam;
        let term = w * reg_incomplete_beta(y, 0.5 * d1 + j as f64, 0.5 * d2);
        sum += term;
        if term < 1e-15 * (sum + 1e-15) {
            break;
        }
    }
    sum.clamp(0.0, 1.0)
}

/// Noncentrality parameter `ncp >= 0` such that `ncf_cdf(d1, d2, ncp, f) == p`.
pub fn npnf(d1: f64, d2: f64, f: f64, p: f64) -> f64 {
    if !d1.is_finite() || !d2.is_finite() || !f.is_finite() || !p.is_finite() || d1 <= 0.0 || d2 <= 0.0 || f < 0.0 || p <= 0.0 || p >= 1.0 {
        return f64::NAN;
    }
    if ncf_cdf(d1, d2, 0.0, f) <= p {
        return 0.0;
    }
    let mut lo = 0.0_f64;
    let mut hi = (d1 * f).max(10.0);
    while ncf_cdf(d1, d2, hi, f) > p && hi < 1e12 {
        hi *= 2.0;
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if ncf_cdf(d1, d2, mid, f) > p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-12 * hi.max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// Householder QR least-squares solver for `min ||A b - y||_2` with
/// left-to-right rank tracking so linearly dependent columns are omitted
/// cleanly without corrupting subsequent columns.
pub fn solve_ols_qr(a: Vec<Vec<f64>>, mut y: Vec<f64>) -> (Vec<f64>, Vec<Vec<f64>>, usize) {
    let n = a.len();
    let p = a[0].len();

    // Pack into contiguous column-major storage for cache-friendly Householder updates.
    let mut cols = vec![0.0; p * n];
    let mut col_norms = vec![0.0; p];
    for (i, row) in a.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            cols[j * n + i] = val;
            col_norms[j] += val * val;
        }
    }
    for norm in &mut col_norms {
        *norm = norm.sqrt();
    }

    let mut kept_cols: Vec<usize> = Vec::with_capacity(p);
    let mut rank_row = 0usize;

    for (col, &col_norm) in col_norms.iter().enumerate() {
        if rank_row >= n {
            break;
        }
        let col_start = col * n;
        let col_slice = &cols[col_start + rank_row..col_start + n];
        let norm_sq: f64 = col_slice.iter().map(|&x| x * x).sum();
        let norm = norm_sq.sqrt();
        let tol = (1e-10 * col_norm).max(1e-14);
        if col_norm == 0.0 || norm <= tol {
            continue;
        }

        kept_cols.push(col);
        let head = cols[col_start + rank_row];
        let sign = if head >= 0.0 { 1.0 } else { -1.0 };
        let u0 = head + sign * norm;
        let mut v = col_slice.to_vec();
        v[0] = u0;
        let v_norm_sq: f64 = v.iter().map(|&x| x * x).sum();
        if v_norm_sq < 1e-30 {
            rank_row += 1;
            continue;
        }
        let beta = 2.0 / v_norm_sq;

        for j in col..p {
            let j_slice = &mut cols[j * n + rank_row..(j + 1) * n];
            let dot: f64 = v.iter().zip(j_slice.iter()).map(|(&vi, &ai)| vi * ai).sum();
            let scale = beta * dot;
            if scale != 0.0 {
                for (ai, &vi) in j_slice.iter_mut().zip(v.iter()) {
                    *ai -= scale * vi;
                }
            }
        }

        let y_slice = &mut y[rank_row..n];
        let dot_y: f64 = v.iter().zip(y_slice.iter()).map(|(&vi, &yi)| vi * yi).sum();
        let scale_y = beta * dot_y;
        if scale_y != 0.0 {
            for (yi, &vi) in y_slice.iter_mut().zip(v.iter()) {
                *yi -= scale_y * vi;
            }
        }
        rank_row += 1;
    }

    let rank = kept_cols.len();
    let mut r_mat = vec![vec![0.0; p]; p];
    for (ri, &ci) in kept_cols.iter().enumerate() {
        for &cj in &kept_cols[ri..] {
            r_mat[ci][cj] = cols[cj * n + ri];
        }
    }

    let mut coefs = vec![0.0; p];
    for ri in (0..rank).rev() {
        let ci = kept_cols[ri];
        let mut sum = y[ri];
        for &cj in &kept_cols[(ri + 1)..] {
            sum -= r_mat[ci][cj] * coefs[cj];
        }
        coefs[ci] = sum / r_mat[ci][ci];
    }

    (coefs, r_mat, rank)
}

pub fn compute_xtx_inv_pub(r_mat: &[Vec<f64>], p: usize) -> Vec<Vec<f64>> {
    compute_xtx_inv(r_mat, p)
}

pub fn t_inv_cdf(p: f64, df: f64) -> f64 {
    if (p - 0.5).abs() < 1e-15 {
        0.0
    } else if p > 0.5 {
        t_inv_two_sided(2.0 * (1.0 - p), df)
    } else {
        -t_inv_two_sided(2.0 * p, df)
    }
}

pub fn compute_xtx_inv(r_mat: &[Vec<f64>], p: usize) -> Vec<Vec<f64>> {
    let mut r_inv = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for col in 0..p {
        if r_mat[col][col] == 0.0 {
            continue;
        }
        for i in (0..=col).rev() {
            if r_mat[i][i] == 0.0 {
                continue;
            }
            let mut sum = if i == col { 1.0 } else { 0.0 };
            for j in (i + 1)..=col {
                sum -= r_mat[i][j] * r_inv[j][col];
            }
            r_inv[i][col] = sum / r_mat[i][i];
        }
    }
    let mut xtx_inv = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut sum = 0.0;
            for k in 0..p {
                sum += r_inv[i][k] * r_inv[j][k];
            }
            xtx_inv[i][j] = sum;
        }
    }
    xtx_inv
}

/// Digamma function psi(x) = d/dx ln(Gamma(x)), accurate to ~1e-14 for x > 0.
pub(super) fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 7.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result
        + x.ln()
        - 0.5 * inv
        - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 / 240.0)))
}

/// Numerically stable log(Phi(z)) = ln(normal_cdf(z)) for all finite z.
pub fn ln_normal_cdf(z: f64) -> f64 {
    if z > -6.0 {
        normal_cdf(z).max(1e-300).ln()
    } else {
        // Asymptotic expansion: Phi(z) ≈ phi(z) / |z| * (1 - 1/z^2 + 3/z^4 - 15/z^6)
        let inv_z2 = 1.0 / (z * z);
        let series = 1.0 - inv_z2 + 3.0 * inv_z2 * inv_z2 - 15.0 * inv_z2 * inv_z2 * inv_z2;
        -0.5 * (2.0 * std::f64::consts::PI).ln() - 0.5 * z * z - (-z).ln() + series.max(1e-12).ln()
    }
}

/// Numerically stable inverse Mills ratio phi(z) / Phi(z) for all finite z.
pub(super) fn inv_mills(z: f64) -> f64 {
    if z > -6.0 {
        normal_pdf(z) / normal_cdf(z).max(1e-300)
    } else {
        // Asymptotic: phi(z)/Phi(z) ≈ -z - 1/z + 2/z^3
        -z - 1.0 / z + 2.0 / (z * z * z)
    }
}

pub(super) type MleOptResult = (Vec<f64>, f64, Vec<Vec<f64>>);

/// Generic damped Newton-Raphson optimizer using exact analytical gradient +
/// central-difference Jacobian of the analytical gradient (accurate to ~1e-10).
#[allow(clippy::needless_range_loop)]
pub(super) fn optimize_mle_nr<F, G>(
    init: Vec<f64>,
    eval_ll: &F,
    eval_grad: &G,
    max_iter: usize,
) -> Result<MleOptResult, String>
where
    F: Fn(&[f64]) -> f64,
    G: Fn(&[f64]) -> Vec<f64>,
{
    let d = init.len();
    let mut theta = init;
    let mut current_ll = eval_ll(&theta);
    if !current_ll.is_finite() {
        return Err("MLE initialization failed: non-finite log-likelihood".to_string());
    }

    let compute_neg_hess = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut h = vec![vec![0.0; d]; d];
        let mut t_plus = th.to_vec();
        let mut t_minus = th.to_vec();
        for j in 0..d {
            let eps = 1e-6 * th[j].abs().max(1.0);
            t_plus[j] = th[j] + eps;
            t_minus[j] = th[j] - eps;
            let gp = eval_grad(&t_plus);
            let gm = eval_grad(&t_minus);
            t_plus[j] = th[j];
            t_minus[j] = th[j];
            for i in 0..d {
                h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
            }
        }
        // Symmetrize
        for i in 0..d {
            for j in (i + 1)..d {
                let avg = 0.5 * (h[i][j] + h[j][i]);
                h[i][j] = avg;
                h[j][i] = avg;
            }
        }
        h
    };

    for _iter in 0..max_iter {
        let grad = eval_grad(&theta);
        let grad_norm = grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if grad_norm < 1e-9 {
            let neg_h = compute_neg_hess(&theta);
            return Ok((theta, current_ll, neg_h));
        }
        let neg_h = compute_neg_hess(&theta);
        // Solve with Levenberg-Marquardt damping if Hessian is not positive definite along grad
        let mut step = None;
        let mut damp = 0.0_f64;
        for _ in 0..10 {
            let mut h_try = neg_h.clone();
            if damp > 0.0 {
                for j in 0..d {
                    h_try[j][j] += damp * h_try[j][j].abs().max(1.0);
                }
            }
            if let Ok(s) = solve_linear_system(&h_try, &grad) {
                let directional: f64 = s.iter().zip(&grad).map(|(a, b)| a * b).sum();
                if directional > 0.0 && s.iter().all(|v| v.is_finite()) {
                    step = Some(s);
                    break;
                }
            }
            damp = if damp == 0.0 { 1e-4 } else { damp * 10.0 };
        }
        let step = step.unwrap_or_else(|| {
            let scale = 1.0 / grad_norm.max(1.0);
            grad.iter().map(|&g| g * scale).collect()
        });
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_theta = theta.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-8 {
            for j in 0..d {
                next_theta[j] = theta[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_theta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        theta = next_theta;
        current_ll = next_ll;
        if max_step * alpha < 1e-11 || (ll_diff < 1e-14 && grad_norm < 1e-7) {
            break;
        }
    }
    let neg_h = compute_neg_hess(&theta);
    Ok((theta, current_ll, neg_h))
}

pub(super) fn ln_gamma_lanczos(z: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9), accurate to ~1e-15 for z > 0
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

/// Normal range CDF W_k(w) = P(max_{1..k} Z_i - min_{1..k} Z_i <= w)
/// = \int_{-\infty}^{\infty} k * phi(z) * (Phi(z + w) - Phi(z))^{k - 1} dz.
fn normal_range_cdf(k: f64, w: f64) -> f64 {
    if w <= 0.0 {
        return 0.0;
    }
    // Center around z = -w/2 where the integrand peaks: let u = z + w/2, z = u - w/2.
    let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
    let half_w = 0.5 * w;
    let bound = (half_w + 9.5).min(20.0);
    let n_steps = 256usize;
    let h = (2.0 * bound) / (n_steps as f64);
    let mut sum = 0.0_f64;
    for i in 0..n_steps {
        let u = -bound + (i as f64 + 0.5) * h;
        let z = u - half_w;
        let phi = inv_sqrt_2pi * (-0.5 * z * z).exp();
        let diff = (normal_cdf(z + w) - normal_cdf(z)).max(0.0);
        if diff > 0.0 {
            sum += phi * diff.powf(k - 1.0);
        }
    }
    (k * sum * h).clamp(0.0, 1.0)
}

/// Studentized range cumulative distribution function `[FN] tukeyprob(k, df, q)`.
/// `df == None` (or `df >= 1e7`) computes the infinite-df normal range CDF.
pub fn tukeyprob(k: f64, df: Option<f64>, q: f64) -> Option<f64> {
    if !k.is_finite() || !q.is_finite() || k < 2.0 {
        return None;
    }
    if q <= 0.0 {
        return Some(0.0);
    }
    let Some(nu) = df else {
        return Some(normal_range_cdf(k, q));
    };
    if !nu.is_finite() || nu <= 0.0 {
        return None;
    }
    if nu >= 1e6 {
        return Some(normal_range_cdf(k, q));
    }
    // Integrate over t = ln(s) where S = sqrt(chi2_nu / nu):
    // ln(f_nu(e^t) * e^t) = ln(2) + (nu/2)*ln(nu/2) - ln_gamma(nu/2) + nu*t - (nu/2)*e^(2t).
    let half_nu = 0.5 * nu;
    let log_c = 2.0_f64.ln() + half_nu * half_nu.ln() - ln_gamma(half_nu);
    let sigma_t = 1.0 / (2.0 * nu).sqrt();
    let t_lo = -(10.0 * sigma_t).max(18.0 / nu).min(22.0);
    let t_hi = (9.0 * sigma_t).min(4.0);
    let n_steps = 256usize;
    let h = (t_hi - t_lo) / (n_steps as f64);
    let mut sum = 0.0_f64;
    for i in 0..n_steps {
        let t = t_lo + (i as f64 + 0.5) * h;
        let s = t.exp();
        let log_wt = log_c + nu * t - half_nu * s * s;
        if log_wt > -80.0 {
            sum += log_wt.exp() * normal_range_cdf(k, q * s);
        }
    }
    Some((sum * h).clamp(0.0, 1.0))
}

/// Inverse Studentized range CDF `[FN] invtukeyprob(k, df, p)`.
pub fn invtukeyprob(k: f64, df: Option<f64>, p: f64) -> Option<f64> {
    if !k.is_finite() || !p.is_finite() || k < 2.0 || p < 0.0 || p >= 1.0 {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    if let Some(nu) = df {
        if !nu.is_finite() || nu <= 0.0 {
            return None;
        }
    }
    let mut lo = 0.0_f64;
    let mut hi = 4.0_f64;
    while tukeyprob(k, df, hi)? < p {
        hi *= 2.0;
        if hi > 1e6 {
            return None;
        }
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if tukeyprob(k, df, mid)? < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-13 * hi.max(1.0) {
            break;
        }
    }
    Some(0.5 * (lo + hi))
}

#[cfg(test)]
mod nchi2_tests {
    use super::*;

    #[test]
    fn test_nchi2_and_invnchi2_roundtrip() {
        for &(df, x) in &[
            (1.0, 3.841458820694124),
            (5.0, 11.07049769351635),
            (19.0, 32.6887822346403),
        ] {
            let central = 1.0 - chi2_sf(x, df);
            let nc = nchi2_cdf(df, 0.0, x);
            assert!((nc - central).abs() < 1e-12, "df={df}: {nc} vs {central}");
        }
        for &p in &[0.025, 0.5, 0.975] {
            let x = invnchi2(19.0, 13.6887822346403, p);
            let back = nchi2_cdf(19.0, 13.6887822346403, x);
            assert!((back - p).abs() < 1e-9, "p={p}: x={x}, back={back}");
        }
    }
}
