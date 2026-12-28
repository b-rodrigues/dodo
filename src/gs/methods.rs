use crate::errors::rc_err;
use crate::gs::math::{brent_root, central_t_inv, invnormal, noncentral_t_cdf, norm_cdf, norm_sf};
use crate::gs::solver::{gs_probs, Direction, SolvedBounds};

#[derive(Clone, Debug)]
pub struct FixedStudyResult {
    pub method: String,
    pub title_suffix: String,
    pub subtitle: String,
    pub hypothesis_line: Option<String>,
    pub is_survival: bool,
    pub two_sample: bool,
    pub nratio: f64,
    pub n_fixed_frac: f64,
    pub n1_fixed_frac: Option<f64>,
    pub n2_fixed_frac: Option<f64>,
    pub n_fixed_disp: f64,
    pub e_fixed_frac: Option<f64>,
    pub e_fixed_disp: Option<f64>,
    pub pr_e: Option<f64>,
    pub pr_w: Option<f64>,
    pub s1: Option<f64>,
    pub s2: Option<f64>,
    pub show_censoring_header: bool,
    pub extra_scalars: Vec<(String, f64)>,
    pub extra_locals: Vec<(String, String)>,
    pub printed_params: Vec<(String, f64, Option<&'static str>)>,
}

#[allow(clippy::too_many_arguments)]
pub fn eval_onemean(
    m0: f64,
    ma: f64,
    diff_given: bool,
    sd: f64,
    knownsd: bool,
    alpha: f64,
    power: f64,
    direction: Direction,
    nfractional: bool,
) -> Result<FixedStudyResult, String> {
    if !(sd.is_finite() && sd > 0.0) {
        return Err(rc_err(411, "sd() must be positive"));
    }
    let diff = ma - m0;
    if !(m0.is_finite() && ma.is_finite() && diff.abs() > 0.0) {
        return Err(rc_err(198, "alternative mean must differ from null mean"));
    }
    let delta = diff / sd;
    let two = direction.is_two_sided();
    let z_a = invnormal(if two { 1.0 - alpha / 2.0 } else { 1.0 - alpha });
    let z_b = invnormal(power);
    let n_frac = if knownsd {
        ((z_a + z_b) / delta.abs()).powi(2)
    } else {
        brent_root(
            |n| {
                let df = n - 1.0;
                let ncp = delta.abs() * n.sqrt();
                if two {
                    let crit = central_t_inv(1.0 - alpha / 2.0, df);
                    noncentral_t_cdf(-crit, df, ncp) + (1.0 - noncentral_t_cdf(crit, df, ncp)) - power
                } else {
                    let crit = central_t_inv(1.0 - alpha, df);
                    (1.0 - noncentral_t_cdf(crit, df, ncp)) - power
                }
            },
            2.0001,
            1e7,
            1e-11,
        )?
    };
    let n_disp = if nfractional { n_frac } else { n_frac.ceil() };
    let hyp = match direction {
        Direction::TwoSided => "H0: m = m0 versus Ha: m != m0",
        Direction::Upper => "H0: m = m0 versus Ha: m > m0",
        Direction::Lower => "H0: m = m0 versus Ha: m < m0",
    };
    let mut params = vec![("delta".into(), delta, None), ("m0".into(), m0, None), ("ma".into(), ma, None)];
    if diff_given {
        params.push(("diff".into(), diff, None));
    }
    params.push(("sd".into(), sd, None));
    Ok(FixedStudyResult {
        method: "onemean".into(),
        title_suffix: "for a one-sample mean test".into(),
        subtitle: if knownsd { "z test".into() } else { "t test".into() },
        hypothesis_line: Some(hyp.into()),
        is_survival: false,
        two_sample: false,
        nratio: 1.0,
        n_fixed_frac: n_frac,
        n1_fixed_frac: None,
        n2_fixed_frac: None,
        n_fixed_disp: n_disp,
        e_fixed_frac: None,
        e_fixed_disp: None,
        pr_e: None,
        pr_w: None,
        s1: None,
        s2: None,
        show_censoring_header: false,
        extra_scalars: vec![
            ("m0".into(), m0), ("ma".into(), ma), ("diff".into(), diff),
            ("delta".into(), delta), ("sd".into(), sd),
            ("knownsd".into(), if knownsd { 1.0 } else { 0.0 }),
        ],
        extra_locals: Vec::new(),
        printed_params: params,
    })
}

#[allow(clippy::too_many_arguments)]
pub fn eval_twomeans(
    m1: f64,
    m2: f64,
    diff_given: bool,
    sd_common: Option<f64>,
    sd1_in: Option<f64>,
    sd2_in: Option<f64>,
    knownsds: bool,
    nratio: f64,
    nratio_given: bool,
    alpha: f64,
    power: f64,
    direction: Direction,
    nfractional: bool,
) -> Result<FixedStudyResult, String> {
    let unequal = sd_common.is_none();
    let (sd1, sd2) = match sd_common {
        Some(s) => (s, s),
        None => (sd1_in.unwrap_or(1.0), sd2_in.unwrap_or(1.0)),
    };
    if !(sd1.is_finite() && sd1 > 0.0 && sd2.is_finite() && sd2 > 0.0) {
        return Err(rc_err(411, "standard deviation must be positive"));
    }
    if !(nratio.is_finite() && nratio > 0.0) {
        return Err(rc_err(198, "nratio() must be positive"));
    }
    let diff = m2 - m1;
    if !(m1.is_finite() && m2.is_finite() && diff.abs() > 0.0) {
        return Err(rc_err(198, "m2 must differ from m1"));
    }
    let two = direction.is_two_sided();
    let z_a = invnormal(if two { 1.0 - alpha / 2.0 } else { 1.0 - alpha });
    let z_b = invnormal(power);

    let n1_frac = if knownsds {
        ((z_a + z_b) / diff.abs()).powi(2) * (sd1 * sd1 + sd2 * sd2 / nratio)
    } else if !unequal {
        let sd = sd1;
        brent_root(
            |n1| {
                let n2 = nratio * n1;
                let df = n1 + n2 - 2.0;
                let se = sd * (1.0 / n1 + 1.0 / n2).sqrt();
                let ncp = diff.abs() / se;
                if two {
                    let crit = central_t_inv(1.0 - alpha / 2.0, df);
                    noncentral_t_cdf(-crit, df, ncp) + (1.0 - noncentral_t_cdf(crit, df, ncp)) - power
                } else {
                    let crit = central_t_inv(1.0 - alpha, df);
                    (1.0 - noncentral_t_cdf(crit, df, ncp)) - power
                }
            },
            2.0001,
            1e7,
            1e-11,
        )?
    } else {
        brent_root(
            |n1| {
                let n2 = nratio * n1;
                let v1 = sd1 * sd1 / n1;
                let v2 = sd2 * sd2 / n2;
                let se = (v1 + v2).sqrt();
                let df = (v1 + v2).powi(2) / (v1 * v1 / (n1 - 1.0) + v2 * v2 / (n2 - 1.0));
                let ncp = diff.abs() / se;
                if two {
                    let crit = central_t_inv(1.0 - alpha / 2.0, df);
                    noncentral_t_cdf(-crit, df, ncp) + (1.0 - noncentral_t_cdf(crit, df, ncp)) - power
                } else {
                    let crit = central_t_inv(1.0 - alpha, df);
                    (1.0 - noncentral_t_cdf(crit, df, ncp)) - power
                }
            },
            2.0001,
            1e7,
            1e-11,
        )?
    };
    let n2_frac = nratio * n1_frac;
    let n_frac = n1_frac + n2_frac;
    let n_disp = if nfractional { n_frac } else { n1_frac.ceil() + n2_frac.ceil() };
    let subtitle = match (knownsds, unequal) {
        (true, false) => "z test assuming sd1 = sd2 = sd",
        (true, true) => "z test",
        (false, false) => "t test assuming sd1 = sd2 = sd",
        (false, true) => "Satterthwaite's t test assuming unequal variances",
    };
    let hyp = match direction {
        Direction::TwoSided => "H0: m2 = m1 versus Ha: m2 != m1",
        Direction::Upper => "H0: m2 = m1 versus Ha: m2 > m1",
        Direction::Lower => "H0: m2 = m1 versus Ha: m2 < m1",
    };
    let mut params = Vec::new();
    if nratio_given || (nratio - 1.0).abs() > 1e-12 {
        params.push(("nratio".into(), nratio, None));
    }
    params.extend([("delta".into(), diff, None), ("m1".into(), m1, None), ("m2".into(), m2, None)]);
    if diff_given {
        params.push(("diff".into(), diff, None));
    }
    let mut scalars = vec![
        ("m1".into(), m1), ("m2".into(), m2), ("diff".into(), diff), ("delta".into(), diff),
        ("nratio".into(), nratio),
        ("knownsds".into(), if knownsds { 1.0 } else { 0.0 }),
        ("unequal".into(), if unequal { 1.0 } else { 0.0 }),
    ];
    if let Some(sd) = sd_common {
        params.push(("sd".into(), sd, None));
        scalars.push(("sd".into(), sd));
    } else {
        params.push(("sd1".into(), sd1, None));
        params.push(("sd2".into(), sd2, None));
        scalars.push(("sd1".into(), sd1));
        scalars.push(("sd2".into(), sd2));
    }
    Ok(FixedStudyResult {
        method: "twomeans".into(),
        title_suffix: "for a two-sample means test".into(),
        subtitle: subtitle.into(),
        hypothesis_line: Some(hyp.into()),
        is_survival: false,
        two_sample: true,
        nratio,
        n_fixed_frac: n_frac,
        n1_fixed_frac: Some(n1_frac),
        n2_fixed_frac: Some(n2_frac),
        n_fixed_disp: n_disp,
        e_fixed_frac: None,
        e_fixed_disp: None,
        pr_e: None,
        pr_w: None,
        s1: None,
        s2: None,
        show_censoring_header: false,
        extra_scalars: scalars,
        extra_locals: Vec::new(),
        printed_params: params,
    })
}

pub fn eval_oneproportion(
    p0: f64,
    pa: f64,
    continuity: bool,
    alpha: f64,
    power: f64,
    direction: Direction,
    nfractional: bool,
) -> Result<FixedStudyResult, String> {
    if !(p0.is_finite() && p0 > 0.0 && p0 < 1.0 && pa.is_finite() && pa > 0.0 && pa < 1.0) {
        return Err(rc_err(198, "proportions must be strictly between 0 and 1"));
    }
    let diff = pa - p0;
    if diff.abs() == 0.0 {
        return Err(rc_err(198, "alternative proportion must differ from null proportion"));
    }
    let two = direction.is_two_sided();
    let z_a = invnormal(if two { 1.0 - alpha / 2.0 } else { 1.0 - alpha });
    let z_b = invnormal(power);
    let mut n_frac = ((z_a * (p0 * (1.0 - p0)).sqrt() + z_b * (pa * (1.0 - pa)).sqrt()) / diff.abs()).powi(2);
    if continuity {
        n_frac = 0.25 * n_frac * (1.0 + (1.0 + 2.0 / (n_frac * diff.abs())).sqrt()).powi(2);
    }
    let n_disp = if nfractional { n_frac } else { n_frac.ceil() };
    let hyp = match direction {
        Direction::TwoSided => "H0: p = p0 versus Ha: p != p0",
        Direction::Upper => "H0: p = p0 versus Ha: p > p0",
        Direction::Lower => "H0: p = p0 versus Ha: p < p0",
    };
    Ok(FixedStudyResult {
        method: "oneproportion".into(),
        title_suffix: "for a one-sample proportion test".into(),
        subtitle: "Score z test".into(),
        hypothesis_line: Some(hyp.into()),
        is_survival: false,
        two_sample: false,
        nratio: 1.0,
        n_fixed_frac: n_frac,
        n1_fixed_frac: None,
        n2_fixed_frac: None,
        n_fixed_disp: n_disp,
        e_fixed_frac: None,
        e_fixed_disp: None,
        pr_e: None,
        pr_w: None,
        s1: None,
        s2: None,
        show_censoring_header: false,
        extra_scalars: vec![
            ("p0".into(), p0), ("pa".into(), pa), ("diff".into(), diff), ("delta".into(), diff),
            ("continuity".into(), if continuity { 1.0 } else { 0.0 }),
        ],
        extra_locals: vec![("test".into(), "score".into())],
        printed_params: vec![("delta".into(), diff, None), ("p0".into(), p0, None), ("pa".into(), pa, None)],
    })
}

#[allow(clippy::too_many_arguments)]
pub fn eval_twoproportions(
    p1: f64,
    p2: f64,
    rrisk_opt: Option<f64>,
    continuity: bool,
    nratio: f64,
    alpha: f64,
    power: f64,
    direction: Direction,
    nfractional: bool,
) -> Result<FixedStudyResult, String> {
    if !(nratio.is_finite() && nratio > 0.0) {
        return Err(rc_err(198, "nratio() must be positive"));
    }
    if !(p1.is_finite() && p1 > 0.0 && p1 < 1.0 && p2.is_finite() && p2 > 0.0 && p2 < 1.0) {
        return Err(rc_err(198, "proportions must be strictly between 0 and 1"));
    }
    let diff = p2 - p1;
    if diff.abs() == 0.0 {
        return Err(rc_err(198, "p2 must differ from p1"));
    }
    let two = direction.is_two_sided();
    let z_a = invnormal(if two { 1.0 - alpha / 2.0 } else { 1.0 - alpha });
    let z_b = invnormal(power);
    let pbar = (p1 + nratio * p2) / (1.0 + nratio);
    let term0 = z_a * (pbar * (1.0 - pbar) * (1.0 + 1.0 / nratio)).sqrt();
    let term1 = z_b * (p1 * (1.0 - p1) + p2 * (1.0 - p2) / nratio).sqrt();
    let mut n1_frac = ((term0 + term1) / diff.abs()).powi(2);
    if continuity {
        let c_fac = (nratio + 1.0) / (nratio * diff.abs());
        n1_frac = 0.25 * n1_frac * (1.0 + (1.0 + 2.0 * c_fac / n1_frac).sqrt()).powi(2);
    }
    let n2_frac = nratio * n1_frac;
    let n_frac = n1_frac + n2_frac;
    let n_disp = if nfractional { n_frac } else { n1_frac.ceil() + n2_frac.ceil() };
    let (effect, delta, delta_label) = match rrisk_opt {
        Some(rr) => ("rrisk", rr, Some("(relative risk)")),
        None => ("diff", diff, Some("(difference)")),
    };
    let hyp = match direction {
        Direction::TwoSided => "H0: p2 = p1 versus Ha: p2 != p1",
        Direction::Upper => "H0: p2 = p1 versus Ha: p2 > p1",
        Direction::Lower => "H0: p2 = p1 versus Ha: p2 < p1",
    };
    let mut params = vec![("delta".into(), delta, delta_label), ("p1".into(), p1, None), ("p2".into(), p2, None)];
    let mut scalars = vec![
        ("p1".into(), p1), ("p2".into(), p2), ("diff".into(), diff), ("delta".into(), delta),
        ("nratio".into(), nratio), ("continuity".into(), if continuity { 1.0 } else { 0.0 }),
    ];
    if let Some(rr) = rrisk_opt {
        params.push(("rrisk".into(), rr, None));
        scalars.push(("rrisk".into(), rr));
    }
    Ok(FixedStudyResult {
        method: "twoproportions".into(),
        title_suffix: "for a two-sample proportions test".into(),
        subtitle: "Pearson's chi-squared test".into(),
        hypothesis_line: Some(hyp.into()),
        is_survival: false,
        two_sample: true,
        nratio,
        n_fixed_frac: n_frac,
        n1_fixed_frac: Some(n1_frac),
        n2_fixed_frac: Some(n2_frac),
        n_fixed_disp: n_disp,
        e_fixed_frac: None,
        e_fixed_disp: None,
        pr_e: None,
        pr_w: None,
        s1: None,
        s2: None,
        show_censoring_header: false,
        extra_scalars: scalars,
        extra_locals: vec![("test".into(), "chi2".into()), ("effect".into(), effect.into())],
        printed_params: params,
    })
}

#[allow(clippy::too_many_arguments)]
pub fn eval_logrank(
    s1_opt: Option<f64>,
    s2_opt: Option<f64>,
    hratio_opt: Option<f64>,
    simpson_opt: Option<[f64; 3]>,
    wdprob: f64,
    schoenfeld: bool,
    nratio: f64,
    alpha: f64,
    power: f64,
    direction: Direction,
    nfractional: bool,
) -> Result<FixedStudyResult, String> {
    if !(nratio.is_finite() && nratio > 0.0) {
        return Err(rc_err(198, "nratio() must be positive"));
    }
    if !(wdprob.is_finite() && (0.0..1.0).contains(&wdprob)) {
        return Err(rc_err(198, "wdprob() must be in [0, 1)"));
    }
    for s in [s1_opt, s2_opt].into_iter().flatten() {
        if !(s.is_finite() && s > 0.0 && s < 1.0) {
            return Err(rc_err(198, "survival probabilities must be strictly between 0 and 1"));
        }
    }
    if let Some(arr) = simpson_opt {
        for s in arr {
            if !(s.is_finite() && s > 0.0 && s < 1.0) {
                return Err(rc_err(198, "survival probabilities must be strictly between 0 and 1"));
            }
        }
    }
    let hratio = match (s1_opt, s2_opt, hratio_opt) {
        (Some(s1), Some(s2), _) => s2.ln() / s1.ln(),
        (_, _, Some(hr)) => hr,
        _ => 0.5,
    };
    if !(hratio.is_finite() && hratio > 0.0 && (hratio - 1.0).abs() >= 1e-12) {
        return Err(rc_err(198, "hazard ratio must be positive and not equal to 1"));
    }
    let two = direction.is_two_sided();
    let z_a = invnormal(if two { 1.0 - alpha / 2.0 } else { 1.0 - alpha });
    let z_b = invnormal(power);
    let lhs = (z_a + z_b).powi(2) / nratio;
    let rhs = if schoenfeld {
        ((nratio + 1.0) / hratio.ln()).powi(2)
    } else {
        ((nratio * hratio + 1.0) / (hratio - 1.0)).powi(2)
    };
    let e_frac = lhs * rhs;
    let (s1_ret, s2_ret, pr_e, show_cens) = if let Some([a, m, b]) = simpson_opt {
        let avg1 = (a + 4.0 * m + b) / 6.0;
        let avg2 = (a.powf(hratio) + 4.0 * m.powf(hratio) + b.powf(hratio)) / 6.0;
        (None, None, 1.0 - (avg1 + nratio * avg2) / (1.0 + nratio), true)
    } else if let Some(s1) = s1_opt {
        let s2 = s2_opt.unwrap_or_else(|| s1.powf(hratio));
        (
            Some(s1),
            Some(s2),
            ((1.0 - s1) + nratio * (1.0 - s2)) / (1.0 + nratio),
            true,
        )
    } else {
        (None, None, 1.0, wdprob > 0.0)
    };
    let n_frac = e_frac / (pr_e * (1.0 - wdprob));
    let n1_frac = n_frac / (1.0 + nratio);
    let n2_frac = n_frac * nratio / (1.0 + nratio);
    let e_disp = if nfractional { e_frac } else { e_frac.ceil() };
    let n_disp = if nfractional { n_frac } else { n1_frac.ceil() + n2_frac.ceil() };
    let test_name = if schoenfeld { "Schoenfeld" } else { "Freedman" };
    let hyp = match direction {
        Direction::TwoSided => "H0: HR = 1 versus Ha: HR != 1",
        Direction::Lower => "H0: HR = 1 versus Ha: HR < 1",
        Direction::Upper => "H0: HR = 1 versus Ha: HR > 1",
    };
    let mut scalars = vec![
        ("hratio".into(), hratio), ("delta".into(), hratio), ("nratio".into(), nratio),
        ("Pr_E".into(), pr_e), ("Pr_w".into(), wdprob),
    ];
    if let (Some(s1), Some(s2)) = (s1_ret, s2_ret) {
        scalars.push(("s1".into(), s1));
        scalars.push(("s2".into(), s2));
    }
    Ok(FixedStudyResult {
        method: "logrank".into(),
        title_suffix: "for two-sample comparison of survivor functions".into(),
        subtitle: format!("Log-rank test, {test_name} method"),
        hypothesis_line: Some(hyp.into()),
        is_survival: true,
        two_sample: true,
        nratio,
        n_fixed_frac: n_frac,
        n1_fixed_frac: Some(n1_frac),
        n2_fixed_frac: Some(n2_frac),
        n_fixed_disp: n_disp,
        e_fixed_frac: Some(e_frac),
        e_fixed_disp: Some(e_disp),
        pr_e: Some(pr_e),
        pr_w: if wdprob > 0.0 { Some(wdprob) } else { None },
        s1: s1_ret,
        s2: s2_ret,
        show_censoring_header: show_cens,
        extra_scalars: scalars,
        extra_locals: vec![("test".into(), test_name.into()), ("effect".into(), "hratio".into())],
        printed_params: vec![("delta".into(), hratio, Some("(hazard ratio)")), ("hratio".into(), hratio, None)],
    })
}

#[derive(Clone, Debug)]
pub struct DesignLookSizes {
    pub n_max: f64,
    pub n1_max: Option<f64>,
    pub n2_max: Option<f64>,
    pub e_max: Option<f64>,
    pub look_n: Vec<f64>,
    pub look_n1: Option<Vec<f64>>,
    pub look_n2: Option<Vec<f64>>,
    pub look_e: Option<Vec<f64>>,
    pub ess0: f64,
    pub ess1: f64,
    pub power_a: f64,
    pub fraction_attained: bool,
}

pub fn compute_look_sizes_and_ess(
    bounds: &SolvedBounds,
    fixed: &FixedStudyResult,
    nfractional: bool,
    equal_increments: bool,
) -> DesignLookSizes {
    let k_len = bounds.t.len();
    let ir = bounds.info_ratio;

    let (look_e, e_max) = if let Some(ef) = fixed.e_fixed_frac {
        let em_frac = ef * ir;
        let vec_e: Vec<f64> = bounds.t.iter().map(|&tk| {
            let v = em_frac * tk;
            if nfractional { v } else { v.ceil() }
        }).collect();
        let em = *vec_e.last().unwrap();
        (Some(vec_e), Some(em))
    } else {
        (None, None)
    };

    let (look_n1, look_n2, look_n, n1_max, n2_max, n_max) = if fixed.two_sample {
        let n1f = fixed.n1_fixed_frac.unwrap_or(fixed.n_fixed_frac / (1.0 + fixed.nratio));
        let n2f = fixed.n2_fixed_frac.unwrap_or(fixed.n_fixed_frac - n1f);
        let n1m_frac = n1f * ir;
        let n2m_frac = n2f * ir;
        let mut v1 = Vec::with_capacity(k_len);
        let mut v2 = Vec::with_capacity(k_len);
        let mut vn = Vec::with_capacity(k_len);
        if !nfractional && equal_increments {
            let inc1 = (n1m_frac / k_len as f64).ceil();
            let inc2 = (n2m_frac / k_len as f64).ceil();
            for i in 1..=k_len {
                let a = inc1 * i as f64;
                let b = inc2 * i as f64;
                v1.push(a);
                v2.push(b);
                vn.push(a + b);
            }
        } else {
            for &tk in &bounds.t {
                let a = if nfractional { n1m_frac * tk } else { (n1m_frac * tk).ceil() };
                let b = if nfractional { n2m_frac * tk } else { (n2m_frac * tk).ceil() };
                v1.push(a);
                v2.push(b);
                vn.push(a + b);
            }
        }
        let n1m = *v1.last().unwrap();
        let n2m = *v2.last().unwrap();
        let nm = *vn.last().unwrap();
        (Some(v1), Some(v2), vn, Some(n1m), Some(n2m), nm)
    } else {
        let nm_frac = fixed.n_fixed_frac * ir;
        let mut vn = Vec::with_capacity(k_len);
        if !nfractional && equal_increments {
            let inc = (nm_frac / k_len as f64).ceil();
            for i in 1..=k_len {
                vn.push(inc * i as f64);
            }
        } else {
            for &tk in &bounds.t {
                let v = nm_frac * tk;
                vn.push(if nfractional { v } else { v.ceil() });
            }
        }
        let nm = *vn.last().unwrap();
        (None, None, vn, None, None, nm)
    };

    let (info_units, fixed_unit_frac) = if fixed.is_survival {
        (look_e.as_ref().unwrap(), fixed.e_fixed_frac.unwrap())
    } else {
        (&look_n, fixed.n_fixed_frac)
    };
    let max_unit = *info_units.last().unwrap();
    let t_att: Vec<f64> = info_units.iter().map(|&u| u / max_unit).collect();
    let fraction_attained = nfractional
        || t_att.iter().zip(&bounds.t).all(|(a, r)| (a - r).abs() <= 1e-10);

    let (elo, ehi, flo, fhi) = bounds.upper_intervals();
    let ignore_fut = bounds.fut_spec.is_none();
    let m_att = bounds.f_fixed_info * (max_unit / fixed_unit_frac);
    let p0 = gs_probs(&t_att, &elo, &ehi, &flo, &fhi, 0.0, ignore_fut);
    let p1 = gs_probs(&t_att, &elo, &ehi, &flo, &fhi, m_att.sqrt(), ignore_fut);

    let expected = |probs_eff: &[f64], probs_fut: &[f64]| -> f64 {
        let mut stop: Vec<f64> = probs_eff.iter().zip(probs_fut).map(|(a, b)| a + b).collect();
        let pre_sum: f64 = stop[..k_len - 1].iter().sum();
        stop[k_len - 1] = (1.0 - pre_sum).max(0.0);
        info_units.iter().zip(stop).map(|(u, p)| u * p).sum()
    };
    // For nonbinding futility, Stata 19 intentionally combines p_nof_eff[k]
    // (efficacy stopping without futility stopping) with p_f_fut[k] (futility
    // stopping with both bounds active). This empirically matches Stata 19
    // across all 8 nonbinding manual examples (e.g., 124.55 / 132.66 in
    // [ADAPT] gsdesign Example 2a, vs. 122.83 / 117.95 from the joint stopping
    // distribution). Do not replace this with expected(&p0.eff, &p0.fut).
    let (ess0, ess1) = if bounds.fut_spec.is_some() && !bounds.binding {
        let (p0_nof_eff, p1_nof_eff) = if bounds.eff_spec.is_none() {
            let two = bounds.direction.is_two_sided();
            let z_alpha = invnormal(if two {
                1.0 - bounds.alpha / 2.0
            } else {
                1.0 - bounds.alpha
            });
            let mut e0 = vec![0.0; k_len];
            let mut e1 = vec![0.0; k_len];
            e0[k_len - 1] = bounds.alpha;
            let mu = m_att.sqrt();
            e1[k_len - 1] = norm_sf(z_alpha - mu) + if two { norm_cdf(-z_alpha - mu) } else { 0.0 };
            (e0, e1)
        } else {
            let p0_nof = gs_probs(&t_att, &elo, &ehi, &flo, &fhi, 0.0, true);
            let p1_nof = gs_probs(&t_att, &elo, &ehi, &flo, &fhi, m_att.sqrt(), true);
            (p0_nof.eff, p1_nof.eff)
        };
        let e0: f64 = info_units
            .iter()
            .zip(p0_nof_eff.iter().zip(&p0.fut))
            .map(|(u, (pe, pf))| u * (pe + pf))
            .sum();
        let e1: f64 = info_units
            .iter()
            .zip(p1_nof_eff.iter().zip(&p1.fut))
            .map(|(u, (pe, pf))| u * (pe + pf))
            .sum();
        (e0, e1)
    } else {
        (expected(&p0.eff, &p0.fut), expected(&p1.eff, &p1.fut))
    };

    DesignLookSizes {
        n_max,
        n1_max,
        n2_max,
        e_max,
        look_n,
        look_n1,
        look_n2,
        look_e,
        ess0,
        ess1,
        power_a: p1.total_eff,
        fraction_attained,
    }
}
