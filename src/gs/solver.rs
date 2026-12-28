#![allow(clippy::type_complexity)]

use crate::gs::math::{brent_root, gauss_legendre_64, invnormal, norm_cdf, norm_pdf, norm_sf};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Direction {
    TwoSided,
    Upper,
    Lower,
}

impl Direction {
    pub fn is_two_sided(self) -> bool {
        matches!(self, Direction::TwoSided)
    }

    pub fn as_stata_str(self) -> &'static str {
        match self {
            Direction::TwoSided => "two-sided",
            Direction::Upper => "upper",
            Direction::Lower => "lower",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BoundarySpec {
    Pocock,
    ObFleming,
    WTsiatis(f64),
    ErrObFleming,
    ErrPocock,
    KDeMets(f64),
    HsDeCani(f64),
}

impl BoundarySpec {
    pub fn canonical_name(self) -> &'static str {
        match self {
            BoundarySpec::Pocock => "pocock",
            BoundarySpec::ObFleming => "obfleming",
            BoundarySpec::WTsiatis(_) => "wtsiatis",
            BoundarySpec::ErrObFleming => "errobfleming",
            BoundarySpec::ErrPocock => "errpocock",
            BoundarySpec::KDeMets(_) => "kdemets",
            BoundarySpec::HsDeCani(_) => "hsdecani",
        }
    }

    pub fn param(self) -> Option<f64> {
        match self {
            BoundarySpec::WTsiatis(d) => Some(d),
            BoundarySpec::KDeMets(r) => Some(r),
            BoundarySpec::HsDeCani(g) => Some(g),
            _ => None,
        }
    }

    pub fn classical_delta(self) -> Option<f64> {
        match self {
            BoundarySpec::Pocock => Some(0.5),
            BoundarySpec::ObFleming => Some(0.0),
            BoundarySpec::WTsiatis(d) => Some(d),
            _ => None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct StageProbs {
    pub eff: Vec<f64>,
    #[allow(dead_code)]
    pub eff_upper: Vec<f64>,
    pub fut: Vec<f64>,
    pub total_eff: f64,
    pub total_eff_upper: f64,
    #[allow(dead_code)]
    pub total_fut: f64,
}

fn quad_grid(mut a: f64, mut b: f64, center: f64) -> (Vec<f64>, Vec<f64>) {
    if !a.is_finite() { a = center - 12.0; }
    if !b.is_finite() { b = center + 12.0; }
    if b <= a {
        return (Vec::new(), Vec::new());
    }
    let (nodes, weights) = gauss_legendre_64();
    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    let xs = nodes.iter().map(|&u| mid + half * u).collect();
    let ws = weights.iter().map(|&w| half * w).collect();
    (xs, ws)
}

/// Recursive sub-density quadrature with independent increments.
pub fn gs_probs(
    t: &[f64],
    eff_lo: &[f64],
    eff_hi: &[f64],
    fut_lo: &[Option<f64>],
    fut_hi: &[Option<f64>],
    mu: f64,
    ignore_futility: bool,
) -> StageProbs {
    let k_len = t.len();
    let mut ceff = vec![0.0; k_len];
    let mut ceff_hi = vec![0.0; k_len];
    let mut cfut = vec![0.0; k_len];
    let mut prev_x: Vec<f64> = Vec::new();
    let mut prev_h: Vec<f64> = Vec::new();

    for k in 0..k_len {
        let e_lo = eff_lo[k];
        let e_hi = eff_hi[k];
        let mut clamped_fut: Option<(f64, f64)> = None;
        if !ignore_futility {
            if let (Some(fl), Some(fh)) = (fut_lo[k], fut_hi[k]) {
                let f_lo = fl.clamp(e_lo, e_hi);
                let f_hi = fh.clamp(e_lo, e_hi);
                if f_hi > f_lo {
                    clamped_fut = Some((f_lo, f_hi));
                }
            }
        }
        let mk = mu * t[k].sqrt();
        let cont_ints: Vec<(f64, f64)> = match clamped_fut {
            None => vec![(e_lo, e_hi)],
            Some((f_lo, f_hi)) => vec![(e_lo, f_lo), (f_hi, e_hi)],
        };

        if k == 0 {
            let p_lo = if e_lo.is_finite() { norm_cdf(e_lo - mk) } else { 0.0 };
            let p_hi = if e_hi.is_finite() { norm_sf(e_hi - mk) } else { 0.0 };
            ceff[0] = p_lo + p_hi;
            ceff_hi[0] = p_hi;
            cfut[0] = match clamped_fut {
                None => 0.0,
                Some((f_lo, f_hi)) => {
                    let hi = if f_hi.is_finite() { norm_cdf(f_hi - mk) } else { 1.0 };
                    let lo = if f_lo.is_finite() { norm_cdf(f_lo - mk) } else { 0.0 };
                    (hi - lo).max(0.0)
                }
            };
            let mut xs = Vec::new();
            let mut hs = Vec::new();
            for (ia, ib) in cont_ints {
                if ib > ia {
                    let (gx, gw) = quad_grid(ia, ib, mk);
                    for (x, w) in gx.into_iter().zip(gw) {
                        xs.push(x);
                        hs.push(norm_pdf(x - mk) * w);
                    }
                }
            }
            prev_x = xs;
            prev_h = hs;
        } else {
            if prev_x.is_empty() {
                continue;
            }
            let ratio = t[k - 1] / t[k];
            let c_fac = ratio.sqrt();
            let s = (1.0 - ratio).sqrt();
            let drift = mu * (t[k] - t[k - 1]) / t[k].sqrt();
            let mut eff_acc = 0.0;
            let mut eff_hi_acc = 0.0;
            let mut fut_acc = 0.0;
            let cond_ms: Vec<f64> = prev_x.iter().map(|&x| c_fac * x + drift).collect();
            for (&cm, &h) in cond_ms.iter().zip(&prev_h) {
                let p_lo = if e_lo.is_finite() { norm_cdf((e_lo - cm) / s) } else { 0.0 };
                let p_hi = if e_hi.is_finite() { norm_sf((e_hi - cm) / s) } else { 0.0 };
                eff_acc += h * (p_lo + p_hi);
                eff_hi_acc += h * p_hi;
                if let Some((f_lo, f_hi)) = clamped_fut {
                    let hi = if f_hi.is_finite() { norm_cdf((f_hi - cm) / s) } else { 1.0 };
                    let lo = if f_lo.is_finite() { norm_cdf((f_lo - cm) / s) } else { 0.0 };
                    fut_acc += h * (hi - lo).max(0.0);
                }
            }
            ceff[k] = eff_acc;
            ceff_hi[k] = eff_hi_acc;
            cfut[k] = fut_acc;

            if k + 1 < k_len {
                let mut zs = Vec::new();
                let mut ws = Vec::new();
                for (ia, ib) in cont_ints {
                    if ib > ia {
                        let (gx, gw) = quad_grid(ia, ib, mk);
                        zs.extend(gx);
                        ws.extend(gw);
                    }
                }
                let mut next_h = vec![0.0; zs.len()];
                let inv_s = 1.0 / s;
                for (zi, (&z, &w)) in zs.iter().zip(&ws).enumerate() {
                    let mut acc = 0.0;
                    for (&cm, &h) in cond_ms.iter().zip(&prev_h) {
                        acc += norm_pdf((z - cm) * inv_s) * inv_s * h;
                    }
                    next_h[zi] = acc * w;
                }
                prev_x = zs;
                prev_h = next_h;
            }
        }
    }

    let total_eff = ceff.iter().sum();
    let total_eff_upper = ceff_hi.iter().sum();
    let total_fut = cfut.iter().sum();
    StageProbs {
        eff: ceff,
        eff_upper: ceff_hi,
        fut: cfut,
        total_eff,
        total_eff_upper,
        total_fut,
    }
}

pub fn classical_futility_mag(t: f64, c_val: f64, max_info: f64, delta_f: f64) -> f64 {
    let p = t.powf(delta_f - 0.5);
    c_val * p + max_info.sqrt() * (t.sqrt() - p)
}

pub fn spending_value(spec: BoundarySpec, t: f64, total_err: f64, two_sided: bool) -> f64 {
    let val = match spec {
        BoundarySpec::ErrObFleming => {
            if two_sided {
                4.0 - 4.0 * norm_cdf(invnormal(1.0 - total_err / 4.0) / t.sqrt())
            } else {
                2.0 - 2.0 * norm_cdf(invnormal(1.0 - total_err / 2.0) / t.sqrt())
            }
        }
        BoundarySpec::ErrPocock => total_err * (1.0 + (std::f64::consts::E - 1.0) * t).ln(),
        BoundarySpec::KDeMets(rho) => total_err * t.powf(rho),
        BoundarySpec::HsDeCani(gamma) => {
            if gamma.abs() > 1e-12 {
                total_err * (1.0 - (-gamma * t).exp()) / (1.0 - (-gamma).exp())
            } else {
                total_err * t
            }
        }
        _ => unreachable!("Not an error-spending specification"),
    };
    val.clamp(0.0, total_err)
}

#[derive(Clone, Debug)]
pub struct SolvedBounds {
    pub t: Vec<f64>,
    pub info_levels: Option<Vec<f64>>,
    pub direction: Direction,
    pub alpha: f64,
    pub power: f64,
    pub binding: bool,
    pub eff_spec: Option<BoundarySpec>,
    pub fut_spec: Option<BoundarySpec>,
    /// Signed boundaries in Upper/TwoSided orientation before Lower negation.
    pub eff_upper: Vec<Option<f64>>,
    pub fut_upper: Vec<Option<f64>>,
    pub f_fixed_info: f64,
    #[allow(dead_code)]
    pub max_info: f64,
    pub info_ratio: f64,
    pub z_fixed: f64,
    pub aspent_nofstop: Vec<f64>,
    pub aspent_fstop: Vec<f64>,
    pub bspent: Option<Vec<f64>>,
}

impl SolvedBounds {
    pub fn stop_code(&self) -> i32 {
        match (self.eff_spec.is_some(), self.fut_spec.is_some()) {
            (true, false) => 1,
            (false, true) => 0,
            (true, true) => 2,
            (false, false) => 1,
        }
    }

    /// Intervals in canonical Upper/TwoSided space for probability integration.
    pub fn upper_intervals(&self) -> (Vec<f64>, Vec<f64>, Vec<Option<f64>>, Vec<Option<f64>>) {
        let two = self.direction.is_two_sided();
        let k = self.t.len();
        let mut elo = vec![f64::NEG_INFINITY; k];
        let mut ehi = vec![f64::INFINITY; k];
        let mut flo = vec![None; k];
        let mut fhi = vec![None; k];
        for i in 0..k {
            if let Some(e) = self.eff_upper[i] {
                ehi[i] = e;
                if two { elo[i] = -e; }
            }
            if let Some(f) = self.fut_upper[i] {
                if two {
                    if f > 0.0 {
                        flo[i] = Some(-f);
                        fhi[i] = Some(f);
                    }
                } else {
                    flo[i] = Some(f64::NEG_INFINITY);
                    fhi[i] = Some(f);
                }
            }
        }
        (elo, ehi, flo, fhi)
    }
}

#[allow(clippy::too_many_arguments)]
pub fn solve_bounds(
    t: Vec<f64>,
    info_levels: Option<Vec<f64>>,
    alpha: f64,
    power: f64,
    direction: Direction,
    eff_spec: Option<BoundarySpec>,
    fut_spec: Option<BoundarySpec>,
    binding: bool,
) -> Result<SolvedBounds, String> {
    let k_len = t.len();
    let two = direction.is_two_sided();
    let z_alpha = invnormal(if two { 1.0 - alpha / 2.0 } else { 1.0 - alpha });
    let z_fixed = match direction {
        Direction::Lower => -z_alpha,
        _ => z_alpha,
    };
    let f_info = (z_alpha + invnormal(power)).powi(2);

    let build_for_m = |c_eff: Option<f64>, m_val: f64| -> Result<(Vec<Option<f64>>, Vec<Option<f64>>, StageProbs), String> {
        let mut e_vec: Vec<Option<f64>> = vec![None; k_len];
        let mut f_vec: Vec<Option<f64>> = vec![None; k_len];
        let mut elo = vec![f64::NEG_INFINITY; k_len];
        let mut ehi = vec![f64::INFINITY; k_len];
        let mut flo: Vec<Option<f64>> = vec![None; k_len];
        let mut fhi: Vec<Option<f64>> = vec![None; k_len];

        if let Some(spec) = eff_spec {
            if let Some(de) = spec.classical_delta() {
                let c = c_eff.unwrap();
                for i in 0..k_len {
                    let ev = c * t[i].powf(de - 0.5);
                    e_vec[i] = Some(ev);
                    ehi[i] = ev;
                    if two { elo[i] = -ev; }
                }
            }
        } else if !binding {
            e_vec[k_len - 1] = Some(z_alpha);
            ehi[k_len - 1] = z_alpha;
            if two { elo[k_len - 1] = -z_alpha; }
        }

        if let Some(fspec) = fut_spec {
            if let Some(df) = fspec.classical_delta() {
                let c_anchor = e_vec[k_len - 1].unwrap_or(z_alpha);
                for i in 0..k_len {
                    let fv = classical_futility_mag(t[i], c_anchor, m_val, df);
                    if two {
                        if fv > 0.0 {
                            f_vec[i] = Some(fv);
                            flo[i] = Some(-fv);
                            fhi[i] = Some(fv);
                        }
                    } else {
                        f_vec[i] = Some(fv);
                        flo[i] = Some(f64::NEG_INFINITY);
                        fhi[i] = Some(fv);
                    }
                }
            }
        }

        let eff_is_es = eff_spec.is_some_and(|s| s.classical_delta().is_none());
        let fut_is_es = fut_spec.is_some_and(|s| s.classical_delta().is_none());

        for i in 0..k_len {
            if eff_is_es || (eff_spec.is_none() && binding && i + 1 == k_len) {
                let target_a = match eff_spec {
                    Some(s) => spending_value(s, t[i], alpha, two),
                    None => alpha,
                };
                let lo_e = if two { 1e-6 } else { -8.0 };
                let eval_e = |crit: f64| -> f64 {
                    let mut t_elo = elo[..=i].to_vec();
                    let mut t_ehi = ehi[..=i].to_vec();
                    t_ehi[i] = crit;
                    if two { t_elo[i] = -crit; }
                    gs_probs(&t[..=i], &t_elo, &t_ehi, &flo[..=i], &fhi[..=i], 0.0, !binding).total_eff - target_a
                };
                let crit = if !two && binding && eval_e(lo_e) <= 0.0 {
                    lo_e
                } else {
                    brent_root(eval_e, lo_e, 12.0, 1e-11)?
                };
                e_vec[i] = Some(crit);
                ehi[i] = crit;
                if two { elo[i] = -crit; }
            }

            if i + 1 == k_len && eff_is_es {
                if let Some(fspec) = fut_spec {
                    if let Some(df) = fspec.classical_delta() {
                        let c_anchor = e_vec[k_len - 1].unwrap();
                        for j in 0..k_len {
                            let fv = classical_futility_mag(t[j], c_anchor, m_val, df);
                            if two {
                                if fv > 0.0 {
                                    f_vec[j] = Some(fv);
                                    flo[j] = Some(-fv);
                                    fhi[j] = Some(fv);
                                } else {
                                    f_vec[j] = None;
                                    flo[j] = None;
                                    fhi[j] = None;
                                }
                            } else {
                                f_vec[j] = Some(fv);
                                flo[j] = Some(f64::NEG_INFINITY);
                                fhi[j] = Some(fv);
                            }
                        }
                    }
                }
            }

            if fut_is_es {
                let fspec = fut_spec.unwrap();
                if i + 1 < k_len {
                    let target_b = spending_value(fspec, t[i], 1.0 - power, false);
                    let lo_b = if two { 0.0 } else { -12.0 };
                    let hi_b = ehi[i].min(12.0);
                    let eval_f = |crit: f64| -> f64 {
                        let mut t_flo = flo[..=i].to_vec();
                        let mut t_fhi = fhi[..=i].to_vec();
                        if two {
                            if crit > 0.0 {
                                t_flo[i] = Some(-crit);
                                t_fhi[i] = Some(crit);
                            } else {
                                t_flo[i] = None;
                                t_fhi[i] = None;
                            }
                        } else {
                            t_flo[i] = Some(f64::NEG_INFINITY);
                            t_fhi[i] = Some(crit);
                        }
                        gs_probs(&t[..=i], &elo[..=i], &ehi[..=i], &t_flo, &t_fhi, m_val.sqrt(), false).total_fut - target_b
                    };
                    if eval_f(lo_b) >= 0.0 {
                        f_vec[i] = None;
                    } else if eval_f(hi_b) <= 0.0 {
                        f_vec[i] = Some(hi_b);
                        flo[i] = if two { Some(-hi_b) } else { Some(f64::NEG_INFINITY) };
                        fhi[i] = Some(hi_b);
                    } else {
                        let crit = brent_root(eval_f, lo_b, hi_b, 1e-11)?;
                        f_vec[i] = Some(crit);
                        flo[i] = if two { Some(-crit) } else { Some(f64::NEG_INFINITY) };
                        fhi[i] = Some(crit);
                    }
                } else {
                    let crit = e_vec[i].unwrap();
                    f_vec[i] = Some(crit);
                    flo[i] = if two { Some(-crit) } else { Some(f64::NEG_INFINITY) };
                    fhi[i] = Some(crit);
                }
            }
        }

        let probs = gs_probs(&t, &elo, &ehi, &flo, &fhi, m_val.sqrt(), fut_spec.is_none());
        Ok((e_vec, f_vec, probs))
    };

    let eff_is_classical = eff_spec.is_some_and(|s| s.classical_delta().is_some());
    let (c_final, m_final) = if eff_is_classical {
        let de = eff_spec.unwrap().classical_delta().unwrap();
        if fut_spec.is_none() || !binding {
            let c = brent_root(
                |c_try| {
                    let ehi: Vec<f64> = t.iter().map(|&ti| c_try * ti.powf(de - 0.5)).collect();
                    let elo: Vec<f64> = if two { ehi.iter().map(|&v| -v).collect() } else { vec![f64::NEG_INFINITY; k_len] };
                    let none = vec![None; k_len];
                    gs_probs(&t, &elo, &ehi, &none, &none, 0.0, true).total_eff - alpha
                },
                0.2,
                12.0,
                1e-11,
            )?;
            let m = brent_root(
                |m_try| build_for_m(Some(c), m_try).unwrap().2.total_eff_upper - power,
                f_info * 0.7,
                f_info * 5.0,
                1e-10,
            )?;
            (Some(c), m)
        } else {
            let solve_c_given_m = |m_try: f64| -> f64 {
                brent_root(
                    |c_try| {
                        let (ev, fv, _) = build_for_m(Some(c_try), m_try).unwrap();
                        let ehi: Vec<f64> = ev.iter().map(|v| v.unwrap()).collect();
                        let elo: Vec<f64> = if two { ehi.iter().map(|&v| -v).collect() } else { vec![f64::NEG_INFINITY; k_len] };
                        let flo: Vec<Option<f64>> = fv.iter().map(|&o| o.map(|v| if two { -v } else { f64::NEG_INFINITY })).collect();
                        let fhi: Vec<Option<f64>> = fv;
                        gs_probs(&t, &elo, &ehi, &flo, &fhi, 0.0, false).total_eff - alpha
                    },
                    0.2,
                    12.0,
                    1e-10,
                )
                .unwrap()
            };
            let m = brent_root(
                |m_try| {
                    let c = solve_c_given_m(m_try);
                    build_for_m(Some(c), m_try).unwrap().2.total_eff_upper - power
                },
                f_info * 0.7,
                f_info * 5.0,
                1e-9,
            )?;
            (Some(solve_c_given_m(m)), m)
        }
    } else {
        let m = brent_root(
            |m_try| build_for_m(None, m_try).unwrap().2.total_eff_upper - power,
            f_info * 0.7,
            f_info * 5.0,
            1e-9,
        )?;
        (None, m)
    };

    let (eff_upper, fut_upper, probs_ha) = build_for_m(c_final, m_final)?;
    let mut solved = SolvedBounds {
        t: t.clone(),
        info_levels,
        direction,
        alpha,
        power,
        binding,
        eff_spec,
        fut_spec,
        eff_upper,
        fut_upper,
        f_fixed_info: f_info,
        max_info: m_final,
        info_ratio: m_final / f_info,
        z_fixed,
        aspent_nofstop: Vec::new(),
        aspent_fstop: Vec::new(),
        bspent: None,
    };

    let (elo, ehi, flo, fhi) = solved.upper_intervals();
    let p0_nof = gs_probs(&t, &elo, &ehi, &flo, &fhi, 0.0, true);
    let p0_f = gs_probs(&t, &elo, &ehi, &flo, &fhi, 0.0, fut_spec.is_none());
    solved.aspent_nofstop = if eff_spec.is_none() && !binding {
        let mut v = vec![0.0; k_len];
        v[k_len - 1] = alpha;
        v
    } else {
        cumsum(&p0_nof.eff)
    };
    solved.aspent_fstop = cumsum(&p0_f.eff);
    if fut_spec.is_some() {
        solved.bspent = Some(cumsum(&probs_ha.fut));
    }
    Ok(solved)
}

fn cumsum(xs: &[f64]) -> Vec<f64> {
    let mut acc = 0.0;
    xs.iter().map(|&x| { acc += x; acc }).collect()
}
