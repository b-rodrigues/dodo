//! Power analysis for logistic regression (Shieh / Self-Mauritsen-Ohara).

use std::collections::HashMap;

use crate::pss::common::*;
use crate::pss::parse::{
    expand_combos, find_opt, parse_numlist, split_opts, split_words_balanced, Opt,
};
use crate::pss::math::*;
use crate::pss::methods_basic::Mode;
use crate::pss::result::*;

fn mode_for_lg(c: &Common) -> Mode {
    crate::pss::methods_basic::mode_for(c)
}

fn h_and_log1pe(eta: f64) -> (f64, f64) {
    let l1p = if eta > 0.0 {
        eta + (-eta).exp().ln_1p()
    } else {
        eta.exp().ln_1p()
    };
    let h = 1.0 / (1.0 + (-eta).exp());
    (h, l1p)
}

fn lrt_crit(alpha: f64) -> f64 {
    chi2_inv(1.0 - alpha, 1.0)
}

fn lambda_needed(alpha: f64, power: f64) -> f64 {
    if power <= alpha {
        return 0.0;
    }
    let crit = lrt_crit(alpha);
    let target = 1.0 - power;
    let f = |lam: f64| nchi2_cdf(1.0, lam, crit) - target;
    let mut hi = 1.0;
    while f(hi) > 0.0 && hi < 1e8 {
        hi *= 2.0;
    }
    solve_root(f, 0.0, hi).unwrap_or(0.0)
}

fn power_for_n(n: f64, dstar: f64, adj: f64, alpha: f64) -> f64 {
    let lam = n * dstar * adj;
    (1.0 - nchi2_cdf(1.0, lam, lrt_crit(alpha))).clamp(0.0, 1.0)
}

// ---- General-case covariate specifications ----

#[derive(Clone)]
struct CovSpec {
    dist: String,
    mu: f64,       // normal mean / bernoulli p / poisson lambda / binomial n
    sd: f64,       // normal sd / binomial p
    sd_list: Vec<f64>,
    coef: Option<Vec<f64>>,
    oratio: Option<Vec<f64>>,
    unit_sd: bool,
}

fn parse_spec(raw: &str) -> Result<CovSpec, String> {
    let parts = split_opts(raw);
    let mut dist = "normal".to_string();
    let mut mu = 0.0;
    let mut sd = 1.0;
    let mut sd_list = vec![1.0];
    for p in &parts {
        if p.name == "distribution" {
            let inner = p.inner.as_deref().unwrap_or("");
            let toks = split_words_balanced(inner);
            if let Some(nm) = toks.first() {
                dist = nm.to_ascii_lowercase();
            }
            match dist.as_str() {
                "bernoulli" => {
                    if toks.len() > 1 { mu = parse_numlist(&toks[1])?[0]; }
                }
                "poisson" => {
                    if toks.len() > 1 { mu = parse_numlist(&toks[1])?[0]; }
                }
                "binomial" => {
                    if toks.len() > 1 { mu = parse_numlist(&toks[1])?[0]; }
                    if toks.len() > 2 { sd = parse_numlist(&toks[2])?[0]; }
                }
                _ => {
                    if toks.len() > 1 { mu = parse_numlist(&toks[1])?[0]; }
                    if toks.len() > 2 { sd_list = parse_numlist(&toks[2])?; sd = sd_list[0]; }
                }
            }
        }
    }
    let mut coef = None;
    let mut oratio = None;
    let mut unit_sd = false;
    for p in &parts {
        if p.name == "coefficient" {
            let v = parse_numlist(p.inner.as_deref().unwrap_or(""))?;
            coef = Some(v);
        } else if p.name == "oratio" || p.name == "or" {
            let inner = p.inner.as_deref().unwrap_or("");
            let first = inner.split(',').next().unwrap_or("").trim();
            let v = parse_numlist(first)?;
            oratio = Some(v);
            let low = inner.to_ascii_lowercase();
            if low.contains("unit(sd)") || low.contains("unit( sd") || low.contains("sd)") {
                unit_sd = true;
            }
        }
    }
    Ok(CovSpec { dist, mu, sd, sd_list, coef, oratio, unit_sd })
}

fn dist_mean(cov: &CovSpec, mu_override: f64) -> f64 {
    match cov.dist.as_str() {
        "bernoulli" => mu_override.max(0.0).min(1.0),
        "poisson" => mu_override.max(0.0),
        "binomial" => mu_override * cov.sd,
        _ => mu_override,
    }
}

fn poisson_quantile(p: f64, lam: f64) -> f64 {
    if p <= 0.0 { return 0.0; }
    let mut term = (-lam).exp();
    let mut cdf = term;
    let mut k = 0.0;
    while cdf < p && k < 1000.0 {
        k += 1.0;
        term *= lam / k;
        cdf += term;
    }
    k
}

fn dist_points(cov: &CovSpec, mu_override: f64, sd: f64, b: usize) -> Vec<(f64, f64)> {
    match cov.dist.as_str() {
        "bernoulli" => {
            let p = mu_override.clamp(0.0, 1.0);
            vec![(0.0, 1.0 - p), (1.0, p)]
        }
        "binomial" => {
            let n = mu_override.round().max(1.0);
            let p = cov.sd.clamp(0.0, 1.0);
            let mut out = vec![];
            for k in 0..=(n as i64) {
                out.push((k as f64, binom_pmf(k as f64, n, p)));
            }
            out
        }
        "poisson" => {
            let lam = mu_override.max(1e-12);
            let b = b.max(1);
            (0..b).map(|i| {
                let p = (i as f64 + 0.5) / b as f64;
                (poisson_quantile(p, lam), 1.0 / b as f64)
            }).collect()
        }
        _ => {
            let b = b.max(1);
            (0..b).map(|i| {
                let p = (i as f64 + 0.5) / b as f64;
                (mu_override + sd * inv_normal(p), 1.0 / b as f64)
            }).collect()
        }
    }
}

fn opt_list(opts: &[Opt], names: &[&str]) -> Result<Option<Vec<f64>>, String> {
    if let Some(o) = find_opt(opts, names) {
        Ok(Some(parse_numlist(o.inner.as_deref().unwrap_or(""))?))
    } else {
        Ok(None)
    }
}
fn opt_first(opts: &[Opt], names: &[&str]) -> Result<Option<f64>, String> {
    Ok(opt_list(opts, names)?.and_then(|v| v.first().copied()))
}
fn opt_text(opts: &[Opt], name: &str) -> Option<String> {
    opts.iter().find(|o| o.name == name).and_then(|o| o.inner.clone())
}

fn parse_nice(raw: &str) -> Result<Vec<f64>, String> {
    parse_numlist(&raw.replace(',', " "))
}

fn base_lg_result(mode: Mode, effect_coef: bool) -> PssResult {
    let mut res = base_result(
        "",
        "Likelihood-ratio test",
        if effect_coef { "H0: beta_X = 0 versus Ha: beta_X != 0" }
        else { "H0: OR_X = 1 versus Ha: OR_X != 1" },
        "logistic",
    );
    let kind = if effect_coef { "coefficient" } else { "odds-ratio" };
    res.title = match mode {
        Mode::SampleSize => format!("Estimated sample size for logistic regression {kind} test"),
        Mode::Power => format!("Estimated power for logistic regression {kind} test"),
        Mode::EffectSize => format!("Estimated {} for logistic regression {kind} test",
            if effect_coef { "coefficient" } else { "odds ratio" }),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and effect:".into(),
    };
    res
}

fn finish_row(res: &mut PssResult, row: PssRow) {
    res.rows.push(row);
}

fn fill_common_lg(
    row: &mut PssRow,
    alpha: f64,
    power: f64,
    mode: Mode,
    n: Option<f64>,
    beta_x: Option<f64>,
    effect_coef: bool,
    dstar: Option<f64>,
    adj: f64,
    c: &Common,
) -> Result<(), String> {
    row.put("alpha", alpha);
    row.put("power", power);
    row.put("beta", 1.0 - power);
    if let Some(b) = beta_x {
        row.put("coefx", b);
        row.put("oratio", b.exp());
        let dv = if effect_coef { b } else { b.exp() };
        row.put("delta", dv);
    }
    let mut study = vec![("alpha".into(), alpha), ("power".into(), power)];
    if let Some(nv) = n {
        row.put("N", nv);
    }
    match mode {
        Mode::SampleSize => {
            let d = dstar.unwrap_or(0.0);
            if d <= 0.0 {
                return Err("cannot compute positive effect".into());
            }
            let nf = lambda_needed(alpha, power) / (d * adj);
            let n_out = if c.nfractional { nf } else { nf.ceil() };
            row.put("N", n_out);
            if beta_x.is_some() {
                study.push(("delta".into(), beta_x.map(|b| if effect_coef { b } else { b.exp() }).unwrap_or(0.0)));
            }
            row.study = study;
            row.result = vec![("N".into(), n_out)];
            row.r_scalars = vec![("N".into(), n_out)];
        }
        Mode::Power => {
            let nv = n.ok_or("n() required")?;
            let pw = power_for_n(nv, dstar.unwrap_or(0.0), adj, alpha);
            row.put("power", pw);
            study.push(("N".into(), nv));
            row.study = study;
            row.result = vec![("power".into(), pw)];
            row.r_scalars = vec![("power".into(), pw), ("N".into(), nv)];
        }
        Mode::EffectSize => {}
    }
    if let Some(b) = beta_x {
        row.r_scalars.push(("delta".into(), if effect_coef { b } else { b.exp() }));
        row.r_scalars.push(("coefx".into(), b));
        row.r_scalars.push(("oratio".into(), b.exp()));
        row.r_scalars.push(("alpha".into(), alpha));
        row.r_scalars.push(("power".into(), power));
    }
    if let Some(nv) = n {
        row.r_scalars.push(("N".into(), nv));
    }
    Ok(())
}

fn solve_effect_beta<F: Fn(f64) -> f64>(power_at: F, target: f64, lower: bool) -> Result<f64, String> {
    let sign = if lower { -1.0 } else { 1.0 };
    let f = |mag: f64| power_at(sign * mag) - target;
    let mut hi = 0.05;
    while f(hi) < 0.0 && hi < 20.0 {
        hi *= 1.6;
    }
    if f(hi) < 0.0 {
        return Err("could not bracket effect size".into());
    }
    let root = solve_root(f, 0.0, hi)?;
    Ok(sign * root)
}

// ---- one binary covariate / two binary covariates ----

fn bin_joint(px: f64, pz: f64, corr: f64) -> Vec<(f64, f64, f64)> {
    let p11 = (px * pz + corr * (px * (1.0 - px) * pz * (1.0 - pz)).max(0.0).sqrt()).clamp(0.0, px.max(pz).min(1.0));
    let p10 = (px - p11).max(0.0);
    let p01 = (pz - p11).max(0.0);
    let p00 = (1.0 - p11 - p10 - p01).max(0.0);
    vec![(0.0, 0.0, p00), (1.0, 0.0, p10), (0.0, 1.0, p01), (1.0, 1.0, p11)]
}

fn solve_beta_from_py<F: Fn(f64) -> f64>(f: F, target: f64) -> Result<f64, String> {
    let g = |b: f64| f(b) - target;
    let g0 = g(0.0);
    if g0.abs() < 1e-12 { return Ok(0.0); }
    for dir in [1.0_f64, -1.0_f64] {
        let mut prev: f64 = 0.0;
        let mut step: f64 = 0.25;
        for _ in 0..40 {
            let x = dir * step;
            let gx = g(x);
            if gx.abs() < 1e-12 { return Ok(x); }
            if (gx > 0.0) != (g0 > 0.0) {
                let lo = prev.min(x);
                let hi = prev.max(x);
                return solve_root(g, lo, hi);
            }
            prev = x;
            step *= 1.8;
        }
    }
    Err("could not solve logistic parameters".into())
}

fn logistic_core(
    args: &str,
    opts: &[Opt],
    c: &Common,
    variant: &str,
) -> Result<PssResult, String> {
    let mode = mode_for_lg(c);
    let effect_opt = opt_text(opts, "effect").map(|s| s.to_ascii_lowercase());
    let alpha_list = c.alpha.clone();
    let power_list = c.power.clone();
    let n_list = c.n.clone();
    let corrxz_list = opt_list(opts, &["corrxz"])?.unwrap_or_else(|| vec![0.0]);
    let py_list = opt_list(opts, &["py"])?;
    let px_list = opt_list(opts, &["px"])?.unwrap_or_else(|| vec![0.5]);
    let pz_list = opt_list(opts, &["pz"])?.unwrap_or_else(|| vec![0.5]);
    let pc00 = opt_first(opts, &["pycondx0z0"])?;
    let pc10 = opt_first(opts, &["pycondx1z0"])?;
    let pc01 = opt_first(opts, &["pycondx0z1"])?;
    let pc11 = opt_first(opts, &["pycondx1z1"])?;
    let pcx0 = opt_first(opts, &["pycondx0"])?;
    let pcx1 = opt_first(opts, &["pycondx1"])?;
    let pcmzm = opt_list(opts, &["pycondxmzm", "pycondxmzm"])?;
    let pc0zm = opt_list(opts, &["pycondx0zm"])?;
    let intercept_list = opt_list(opts, &["intercept"])?;
    let main_or = if !args.trim().is_empty() {
        Some(parse_nice(args.trim())?[0])
    } else { None };

    // Parse covariate x/z specs for general case.
    let x_spec = if variant == "general" {
        Some(parse_spec(opt_text(opts, "x").ok_or("x() required for power logistic")?.as_str())?)
    } else { None };
    let mut z_specs: Vec<CovSpec> = Vec::new();
    if variant == "general" {
        for i in 1..=8 {
            if let Some(raw) = opt_text(opts, &format!("z{i}")) {
                z_specs.push(parse_spec(&raw)?);
            }
        }
    }

    // Scenario dimensions.
    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    let mut base: HashMap<String, f64> = HashMap::new();
    let mut add_dim = |dims: &mut Vec<(String, Vec<f64>)>, base: &mut HashMap<String, f64>, key: &str, v: &[f64]| {
        if v.len() > 1 { dims.push((key.to_string(), v.to_vec())); }
        if let Some(x) = v.first() { base.insert(key.to_string(), *x); }
    };
    add_dim(&mut dims, &mut base, "alpha", &alpha_list);
    if mode != Mode::Power { add_dim(&mut dims, &mut base, "power", &power_list); }
    if mode != Mode::SampleSize {
        if let Some(ref n) = n_list { add_dim(&mut dims, &mut base, "N", n); }
    }
    add_dim(&mut dims, &mut base, "corrxz", &corrxz_list);
    if variant != "general" {
        add_dim(&mut dims, &mut base, "px", &px_list);
        add_dim(&mut dims, &mut base, "pz", &pz_list);
    }
    if let Some(ref v) = pcmzm { add_dim(&mut dims, &mut base, "pycondxmzm", v); }
    if let Some(ref v) = pc0zm { add_dim(&mut dims, &mut base, "pycondx0zm", v); }
    if let Some(ref v) = py_list { add_dim(&mut dims, &mut base, "py", v); }
    if let Some(ref v) = intercept_list { add_dim(&mut dims, &mut base, "intercept", v); }
    if let Some(ref x) = x_spec {
        if x.sd_list.len() > 1 { add_dim(&mut dims, &mut base, "xsd", &x.sd_list); }
        else { base.insert("xsd".into(), x.sd); }
    }
    // nuisance coefficient lists
    for (i, z) in z_specs.iter().enumerate() {
        if let Some(ref v) = z.coef {
            if v.len() > 1 { add_dim(&mut dims, &mut base, &format!("z{}coef", i + 1), v); }
        } else if let Some(ref v) = z.oratio {
            if v.len() > 1 { add_dim(&mut dims, &mut base, &format!("z{}or", i + 1), v); }
        }
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    // Determine effect reporting mode.
    let coef_x_given = opts.iter().any(|o| o.name == "coefx")
        || x_spec.as_ref().and_then(|x| x.coef.as_ref()).is_some();
    let effect_coef = match effect_opt.as_deref() {
        Some("coefficient") | Some("coef") => true,
        Some("oratio") | Some("oddsratio") | Some("or") => false,
        _ => coef_x_given,
    };

    let mut res = base_lg_result(mode, effect_coef);
    res.supports_graph = true;

    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc.get("power").copied().unwrap_or(0.8);
        let n_in = sc.get("N").copied();
        let corrxz = sc.get("corrxz").copied().unwrap_or(0.0);
        let px = sc.get("px").copied().unwrap_or(0.5);
        let pz = sc.get("pz").copied().unwrap_or(0.5);
        let mut row = PssRow::default();
        row.put("alpha", alpha);
        row.put("power", power_t);
        row.put("corrxz", corrxz);
        row.put("px", px);
        if variant == "twobin" { row.put("pz", pz); }

        // Build design (points, beta_z, b0, known beta_x or unknown).
        let mut beta_x_known: Option<f64> = None;
        let mut b0: f64 = 0.0;
        let mut beta_z: Vec<f64> = Vec::new();
        let mut mu_x = px;
        let mut mu_z: Vec<f64> = Vec::new();
        let mut pts: Vec<(f64, Vec<f64>, f64)> = Vec::new();
        let mut adj = 1.0 - corrxz * corrxz;
        let mut need_b0_solve: Option<(f64, f64)> = None; // target py, beta_z unknown conditioning
        let mut free_beta_z = false;
        let mut zfree_target_beta_sum: Option<f64> = None;

        if variant == "general" {
            let xsp = x_spec.as_ref().unwrap();
            let sd_x = sc.get("xsd").copied().unwrap_or(xsp.sd);
            mu_x = xsp.mu;
            let beta_x_direct = if let Some(ref v) = xsp.coef {
                Some(v[0])
            } else if let Some(ref v) = xsp.oratio {
                let unit = if xsp.unit_sd { sd_x } else { 1.0 };
                Some(v[0].ln() / unit.max(1e-12))
            } else if let Some(m) = main_or {
                Some(m.ln())
            } else { None };
            beta_x_known = beta_x_direct;
            let mut mu_z_vec = Vec::new();
            let mut bz = Vec::new();
            for (i, z) in z_specs.iter().enumerate() {
                let mz = dist_mean(z, z.mu);
                mu_z_vec.push(mz);
                let zb = if let Some(ref v) = z.coef {
                    v[0]
                } else if let Some(ref v) = z.oratio {
                    let unit = if z.unit_sd { z.sd } else { 1.0 };
                    v[0].ln() / unit.max(1e-12)
                } else { 0.0 };
                let zb = sc.get(&format!("z{}coef", i + 1)).copied()
                    .or_else(|| sc.get(&format!("z{}or", i + 1)).map(|v| v.ln() / if z.unit_sd { z.sd } else { 1.0 }))
                    .unwrap_or(zb);
                bz.push(zb);
                row.put(&format!("coefz{}", i + 1), zb);
                row.put(&format!("oratioz{}", i + 1), zb.exp());
            }
            // intercept and beta_x from probabilities
            let pcm = sc.get("pycondxmzm").copied();
            let p0m = sc.get("pycondx0zm").copied();
            if let Some(intc) = sc.get("intercept").copied() {
                b0 = intc;
            } else if let Some(py) = pcm {
                if let Some(b) = beta_x_known {
                    let sum_bz: f64 = bz.iter().zip(&mu_z_vec).map(|(b, m)| b * m).sum();
                    b0 = logit(py) - mu_x * b - sum_bz;
                }
            } else if let Some(py0) = p0m {
                let sum_bz: f64 = bz.iter().zip(&mu_z_vec).map(|(b, m)| b * m).sum();
                b0 = logit(py0) - sum_bz;
            }
            if beta_x_known.is_none() {
                if let (Some(py), Some(py0)) = (pcm, p0m) {
                    beta_x_known = Some((logit(py) - logit(py0)) / mu_x.max(1e-12));
                }
            }
            if let Some(ref b) = beta_x_known {
                row.put("coefx", *b);
                row.put("oratio", b.exp());
                row.put("mux", mu_x);
                row.put("sigmax", sd_x);
            } else if mode != Mode::EffectSize {
                return Err("could not determine coefficient for X".into());
            }
            // discretization bins
            let continuous = 1 + z_specs.iter().filter(|z| !matches!(z.dist.as_str(), "bernoulli" | "binomial" | "ordinal")).count();
            let minbins = opt_list(opts, &["minbins"])?.map(|v| v[0] as usize).unwrap_or(if mode == Mode::EffectSize { 1000 } else { 10000 });
            let mut nbins = if continuous > 0 {
                let mut b = (minbins as f64).powf(1.0 / continuous as f64).ceil() as usize;
                b = b.max(1);
                while b.pow(continuous as u32) < minbins { b += 1; }
                b
            } else { 1 };
            nbins = nbins.min(2000);
            // expand independent combinations
            let xpts = dist_points(xsp, xsp.mu, sd_x, nbins);
            let mut combos: Vec<(Vec<f64>, f64)> = vec![(Vec::new(), 1.0)];
            for z in &z_specs {
                let zpts = dist_points(z, z.mu, z.sd, nbins);
                let mut next = Vec::new();
                for (zs, w) in &combos {
                    for (zv, pw) in &zpts {
                        let mut nz = zs.clone();
                        nz.push(*zv);
                        next.push((nz, w * pw));
                    }
                }
                combos = next;
            }
            for (x, pw) in &xpts {
                for (zs, wz) in &combos {
                    let mut zvec = Vec::new();
                    for (j, z) in z_specs.iter().enumerate() {
                        zvec.push(zs.get(j).copied().unwrap_or(dist_mean(z, z.mu)));
                    }
                    pts.push((*x, zvec, pw * wz));
                }
            }
            beta_z = bz;
            mu_z = mu_z_vec;
        } else if variant == "onebin" {
            mu_x = px;
            let p0 = pcx0;
            let p1 = pcx1;
            let py = sc.get("py").copied();
            let intc = sc.get("intercept").copied();
            b0 = if let Some(i) = intc { i } else if let Some(p) = p0 { logit(p) } else { 0.0 };
            let bx = if let Some(cx) = opt_first(opts, &["coefx"])? {
                Some(cx)
            } else if let Some(or) = opt_first(opts, &["oratio", "or"])? {
                Some(or.ln())
            } else if let Some(m) = main_or {
                Some(m.ln())
            } else if let (Some(a), Some(b)) = (p0, p1) {
                Some(logit(b) - logit(a))
            } else { None };
            beta_x_known = bx;
            if beta_x_known.is_none() {
                if let (Some(py), Some(_i)) = (py, intc) {
                    let pp0 = logistic(b0);
                    let pp1 = (py - (1.0 - px) * pp0) / px.max(1e-12);
                    if pp1 > 0.0 && pp1 < 1.0 {
                        beta_x_known = Some(logit(pp1) - b0);
                    }
                }
            }
            if let Some(ref b) = beta_x_known {
                row.put("coefx", *b); row.put("oratio", b.exp());
            }
            row.put("px", px);
            if let Some(p) = p0 { row.put("pycondx0", p); }
            if let Some(i) = intc { row.put("intercept", i); }
            if let Some(py) = py { row.put("py", py); }
            for (x, w) in [(0.0, 1.0 - px), (1.0, px)] {
                pts.push((x, Vec::new(), w));
            }
            beta_z = vec![];
            mu_z = vec![];
            adj = 1.0;
        } else {
            // twobin
            mu_x = px;
            let q = vec![
                (0.0, 0.0, (1.0 - px) * (1.0 - pz)),
                (1.0, 0.0, px * (1.0 - pz)),
                (0.0, 1.0, (1.0 - px) * pz),
                (1.0, 1.0, px * pz),
            ];
            let p00_in = pc00;
            let p10_in = pc10;
            let p01_in = pc01;
            let p11_in = pc11;
            let intc = sc.get("intercept").copied();
            b0 = if let Some(i) = intc { i } else if let Some(p) = p00_in { logit(p) } else { 0.0 };
            let bz = if let Some(cz) = opt_first(opts, &["coefz"])? {
                Some(cz)
            } else if let Some(oz) = opt_first(opts, &["oratioz"])? {
                Some(oz.ln())
            } else if let (Some(p00), Some(p01)) = (p00_in, p01_in) {
                Some(logit(p01) - logit(p00))
            } else { None };
            let bx = if let Some(cx) = opt_first(opts, &["coefx"])? {
                Some(cx)
            } else if let Some(or) = opt_first(opts, &["oratio", "or"])? {
                Some(or.ln())
            } else if let Some(m) = main_or {
                Some(m.ln())
            } else if let (Some(p11), Some(p00), Some(z)) = (p11_in, p00_in, bz) {
                Some(logit(p11) - logit(p00) - z)
            } else { None };
            beta_z = vec![bz.unwrap_or(0.0)];
            mu_z = vec![pz];
            let mut bz_final = beta_z[0];
            let mut bx_final = bx;
            // if only pycondx1z1 and py given, solve beta_z with sum beta_x+beta_z fixed
            if bx_final.is_none() {
                if let (Some(p11), Some(py)) = (p11_in, sc.get("py").copied()) {
                    let sum = logit(p11) - b0;
                    let target_py = py;
                    let pp = q.clone();
                    let f = |z: f64| -> f64 {
                        let x = sum - z;
                        let mut tot = 0.0;
                        for (xi, zi, w) in &pp {
                            tot += w * logistic(x * xi + b0 + z * zi);
                        }
                        tot - target_py
                    };
                    bz_final = solve_beta_from_py(f, 0.0)?;
                    bx_final = Some(sum - bz_final);
                }
            }
            beta_z[0] = bz_final;
            beta_x_known = bx_final;
            if let Some(ref b) = beta_x_known { row.put("coefx", *b); row.put("oratio", b.exp()); }
            row.put("coefz", bz_final);
            row.put("oratioz", bz_final.exp());
            if let Some(p) = p00_in { row.put("pycondx0z0", p); }
            if let Some(p) = p11_in { row.put("pycondx1z1", p); }
            if let Some(i) = intc { row.put("intercept", i); }
            if let Some(py) = sc.get("py").copied() { row.put("py", py); }
            row.put("pz", pz);
            for (xi, zi, w) in q {
                pts.push((xi, vec![zi], w));
            }
            adj = 1.0 - corrxz * corrxz;
            if beta_x_known.is_none() && mode != Mode::EffectSize {
                return Err("could not determine coefficient for X".into());
            }
        }

        let dstar_of = |bx: f64| -> f64 {
            let mut d = 0.0;
            let (_, _) = (mu_z.len(), 0);
            for (x, z, w) in &pts {
                let mut eta = bx * *x + b0;
                let mut eta_star = b0 + bx * mu_x;
                for j in 0..beta_z.len() {
                    let zv = z.get(j).copied().unwrap_or(0.0);
                    eta += beta_z[j] * zv;
                    eta_star += beta_z[j] * zv;
                }
                let (h, lp) = h_and_log1pe(eta);
                let (_, lp_star) = h_and_log1pe(eta_star);
                d += w * (h * (eta - eta_star) - lp + lp_star);
            }
            2.0 * d
        };

        match mode {
            Mode::SampleSize => {
                let bx = beta_x_known.ok_or("coefficient for X could not be determined")?;
                let ds = dstar_of(bx);
                {
                    let mut r2 = row;
                    if fill_common_lg(&mut r2, alpha, power_t, mode, None, Some(bx), effect_coef, Some(ds), adj, c).is_err() {
                        return Err("invalid logistic sample size specification".into());
                    }
                    // add study parameters for covariates
                    if variant == "general" {
                        if let Some(ref x) = x_spec {
                            for j in 0..z_specs.len() {
                                r2.study.push((format!("coefz{}", j + 1), beta_z.get(j).copied().unwrap_or(0.0)));
                            }
                            r2.study.push(("intercept".into(), b0));
                            if let Some(s) = r2.val("sigmax") {
                                r2.study.push(("sigmax".into(), s));
                            }
                            let _ = x;
                        }
                    }
                    if variant == "twobin" {
                        r2.study.push(("coefz".into(), beta_z[0]));
                        r2.study.push(("pz".into(), pz));
                        r2.study.push(("intercept".into(), b0));
                    }
                    if variant == "onebin" {
                        if let Some(v) = r2.val("pycondx0") { r2.study.push(("pycondx0".into(), v)); }
                        if let Some(v) = r2.val("intercept") { r2.study.push(("intercept".into(), v)); }
                        if let Some(v) = r2.val("py") { r2.study.push(("py".into(), v)); }
                    }
                    finish_row(&mut res, r2);
                }
            }
            Mode::Power => {
                let bx = beta_x_known.ok_or("coefficient for X could not be determined")?;
                let n = n_in.ok_or("n() required")?;
                let ds = dstar_of(bx);
                let pw = power_for_n(n, ds, adj, alpha);
                let mut r2 = PssRow::default();
                r2.put("alpha", alpha);
                r2.put("power", pw);
                r2.put("beta", 1.0 - pw);
                r2.put("N", n);
                r2.put("coefx", bx);
                r2.put("oratio", bx.exp());
                r2.put("delta", if effect_coef { bx } else { bx.exp() });
                r2.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n),
                    ("delta".into(), if effect_coef { bx } else { bx.exp() }),
                ];
                if let Some(ref v) = row.val("sigmax") { r2.put("sigmax", *v); r2.study.push(("sigmax".into(), *v)); }
                if variant == "twobin" {
                    r2.put("pz", pz);
                    r2.put("coefz", beta_z[0]);
                    r2.put("oratioz", beta_z[0].exp());
                    r2.study.push(("coefz".into(), beta_z[0]));
                    r2.study.push(("pz".into(), pz));
                }
                for (k, v) in &row.vals {
                    r2.put(k, *v);
                }
                r2.put("power", pw);
                if mode == Mode::Power {
                    if let Some(ref nlist) = n_list {
                        if nlist.len() > 1 {
                            r2.study.insert(1, ("N".into(), n));
                        }
                    }
                }
                r2.result = vec![("power".into(), pw)];
                r2.r_scalars = vec![
                    ("power".into(), pw), ("N".into(), n),
                    ("delta".into(), if effect_coef { bx } else { bx.exp() }),
                    ("coefx".into(), bx), ("oratio".into(), bx.exp()),
                    ("alpha".into(), alpha),
                ];
                finish_row(&mut res, r2);
            }
            Mode::EffectSize => {
                let n = n_in.ok_or("n() required")?;
                let lower = c.direction == "lower";
                let power_at = |bx: f64| power_for_n(n, dstar_of(bx), adj, alpha);
                let bx_out = solve_effect_beta(power_at, power_t, lower)?;
                let dv = if effect_coef { bx_out } else { bx_out.exp() };
                let mut r2 = PssRow::default();
                r2.put("alpha", alpha);
                r2.put("power", power_t);
                r2.put("N", n);
                r2.put("delta", dv);
                r2.put("coefx", bx_out);
                r2.put("oratio", bx_out.exp());
                r2.study = vec![("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n)];
                if variant == "twobin" {
                    if let Some(v) = row.val("coefz") { r2.put("coefz", v); r2.study.push(("coefz".into(), v)); }
                    r2.put("pz", pz);
                    r2.study.push(("pz".into(), pz));
                }
                for (k, v) in &row.vals {
                    r2.put(k, *v);
                }
                r2.put("delta", dv);
                r2.put("coefx", bx_out);
                r2.put("oratio", bx_out.exp());
                r2.result = if effect_coef {
                    vec![("delta".into(), bx_out), ("coefx".into(), bx_out)]
                } else {
                    vec![("delta".into(), bx_out.exp()), ("oratio".into(), bx_out.exp())]
                };
                r2.r_scalars = vec![
                    ("delta".into(), dv), ("coefx".into(), bx_out), ("oratio".into(), bx_out.exp()),
                    ("N".into(), n), ("alpha".into(), alpha), ("power".into(), power_t),
                ];
                finish_row(&mut res, r2);
            }
        }
    }
    c.apply_common(&mut res);
    res.default_columns = if mode == Mode::EffectSize {
        vec!["alpha", "power", "N", "delta", "coefx", "oratio"].into_iter().map(String::from).collect()
    } else {
        vec!["alpha", "power", "N", "delta", "coefx", "oratio"].into_iter().map(String::from).collect()
    };
    res.supports_graph = true;
    res.macros.push(("test".into(), "lrtest".into()));
    Ok(res)
}

pub fn eval_logistic(args: &str, opts: &[Opt], c: &Common, variant: &str) -> Result<PssResult, String> {
    let var = match variant {
        "onebin" => "onebin",
        "twobin" => "twobin",
        _ => "general",
    };
    // If x() is specified, always use the general-case engine.
    let var = if opts.iter().any(|o| o.name == "x") { "general" } else { var };
    logistic_core(args, opts, c, var)
}
