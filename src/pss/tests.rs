//! Unit and regression tests for the PSS subsystem.

use std::collections::HashMap;

use crate::matrix::StataMatrix;
use crate::pss::dispatch::{dispatch_ciwidth, dispatch_power};
use crate::pss::math::{binom_pmf, nchi2_cdf, nchi2_inv, nct_inv_cdf_upper};
use crate::pss::methods_basic::fisher_power;
use crate::pss::parse::{find_opt_spec, parse_numlist, split_opts};
use crate::pss::result::build_r_returns;
use crate::regression::nct_cdf;

fn empty_mats() -> HashMap<String, StataMatrix> {
    HashMap::new()
}

fn mat_from_rows(rows: &[&[f64]]) -> StataMatrix {
    let r = rows.len();
    let c = rows[0].len();
    let mut data = Vec::with_capacity(r * c);
    for row in rows {
        data.extend_from_slice(row);
    }
    StataMatrix {
        rows: r,
        cols: c,
        data,
        row_names: (1..=r).map(|i| i.to_string()).collect(),
        row_eqs: vec!["_".into(); r],
        col_names: (1..=c).map(|i| i.to_string()).collect(),
        col_eqs: vec!["_".into(); c],
    }
}

#[test]
fn numlist_ieee754_and_ranges() {
    let v = parse_numlist("0.1(0.1)0.7").unwrap();
    assert_eq!(v.len(), 7);
    assert!((v[0] - 0.1).abs() < 1e-12);
    assert!((v[6] - 0.7).abs() < 1e-12);

    let desc = parse_numlist("1(-0.2)0.1").unwrap();
    assert_eq!(desc.len(), 5);
    assert!((desc[4] - 0.2).abs() < 1e-12);

    let slash = parse_numlist("1/5").unwrap();
    assert_eq!(slash, vec![1.0, 2.0, 3.0, 4.0, 5.0]);

    let to_step = parse_numlist("2 4 to 10").unwrap();
    assert_eq!(to_step, vec![2.0, 4.0, 6.0, 8.0, 10.0]);

    assert!(parse_numlist("5(1)1").is_err());
}

#[test]
fn option_prefix_collisions_resolved() {
    let opts = split_opts("oratio(1.8) pycondx0z0(0.1) corrxz(0.2)");
    assert!(find_opt_spec(&opts, &[("oratioz", 7)]).is_none());
    assert!(find_opt_spec(&opts, &[("oratio", 2)]).is_some());
    assert!(find_opt_spec(&opts, &[("pycondx0", 8)]).is_none());
    assert!(find_opt_spec(&opts, &[("corr", 4)]).is_none());
    assert!(find_opt_spec(&opts, &[("corrxz", 6)]).is_some());

    let res = dispatch_power("mcc", "0.2, oratio(2) comp", &empty_mats()).unwrap();
    assert!(res.rows[0].val("N").unwrap() > 0.0);

    let tw = dispatch_power("twoway", ", nrows(2) ncols(3) varrowcol(0.5) varerror(1)", &empty_mats()).unwrap();
    assert!(tw.subtitle.contains("row-by-column"));
    assert_eq!(tw.rows[0].val("Var_rc"), Some(0.5));
}

#[test]
fn math_helpers_quantiles_and_boundary_pmf() {
    let q = nchi2_inv(0.8, 3.0, 5.0);
    assert!((nchi2_cdf(3.0, 5.0, q) - 0.8).abs() < 1e-8);

    let ncp = nct_inv_cdf_upper(20.0, 1.725, 0.2);
    assert!((nct_cdf(20.0, ncp, 1.725) - 0.2).abs() < 1e-8);

    assert_eq!(binom_pmf(0.0, 10.0, 0.0), 1.0);
    assert_eq!(binom_pmf(1.0, 10.0, 0.0), 0.0);
    assert_eq!(binom_pmf(10.0, 10.0, 1.0), 1.0);
    assert_eq!(binom_pmf(9.0, 10.0, 1.0), 0.0);
}

#[test]
fn negative_effect_onesided_power_and_sample_size() {
    let m = empty_mats();

    let om_n = dispatch_power("onemean", "10 8, sd(4) onesided", &m).unwrap();
    let n = om_n.rows[0].val("N").unwrap();
    assert!(n > 20.0 && n < 35.0, "onemean N={n}");
    let om_p = dispatch_power("onemean", &format!("10 8, sd(4) n({n}) onesided"), &m).unwrap();
    assert!(om_p.rows[0].val("power").unwrap() >= 0.8);

    let tm_n = dispatch_power("twomeans", "10 8, sd(4) onesided", &m).unwrap();
    let tm_nt = tm_n.rows[0].val("N").unwrap();
    let tm_p = dispatch_power("twomeans", &format!("10 8, sd(4) n({tm_nt}) onesided"), &m).unwrap();
    assert!(tm_p.rows[0].val("power").unwrap() >= 0.8);

    let pm_p = dispatch_power("pairedmeans", "10 8, sddiff(4) n(30) onesided", &m).unwrap();
    assert!(pm_p.rows[0].val("power").unwrap() > 0.8);

    let op_p = dispatch_power("oneproportion", "0.5 0.3, n(50) onesided", &m).unwrap();
    assert!(op_p.rows[0].val("power").unwrap() > 0.8);

    let tp_p = dispatch_power("twoproportions", "0.6 0.4, n(200) onesided", &m).unwrap();
    assert!(tp_p.rows[0].val("power").unwrap() > 0.8);

    let os_p = dispatch_power("oneslope", "0 -0.5, sdx(1) sderror(1) n(40) onesided", &m).unwrap();
    assert!(os_p.rows[0].val("power").unwrap() > 0.8);

    // power cox default HR = 0.5 (beta < 0)
    let cx_n = dispatch_power("cox", ", onesided", &m).unwrap();
    let cx_nval = cx_n.rows[0].val("N").unwrap();
    let cx_p = dispatch_power("cox", &format!(", n({cx_nval}) onesided"), &m).unwrap();
    assert!(cx_p.rows[0].val("power").unwrap() >= 0.8);
    // Check no duplicate N in study params
    let n_count = cx_p.rows[0].study.iter().filter(|(k, _)| k == "N").count();
    assert_eq!(n_count, 1);

    // cluster negative effect
    let clm = dispatch_power("twomeans", "10 8, sd(4) m1(10) k1(10) rho(0.05) onesided", &m).unwrap();
    assert!(clm.rows[0].val("power").unwrap() > 0.8);
    let clp = dispatch_power("twoproportions", "0.6 0.3, m1(10) k1(10) rho(0.05) onesided", &m).unwrap();
    assert!(clp.rows[0].val("power").unwrap() > 0.8);
}

#[test]
fn ciwidth_no_cartesian_level_alpha_and_ascii_subtitle() {
    let res = dispatch_ciwidth("onemean", ", width(1) level(90 95 99)").unwrap();
    assert_eq!(res.rows.len(), 3);
    assert!((res.rows[0].val("level").unwrap() - 90.0).abs() < 1e-12);
    assert!((res.rows[0].val("alpha").unwrap() - 0.10).abs() < 1e-12);
    assert!((res.rows[2].val("level").unwrap() - 99.0).abs() < 1e-12);
    assert!((res.rows[2].val("alpha").unwrap() - 0.01).abs() < 1e-12);
    assert!(res.subtitle.contains("Student's t"));
    assert!(dispatch_ciwidth("onemean", ", width(1) level(95) alpha(0.05)").is_err());
    assert!(dispatch_ciwidth("onemean", ", width(1) lower upper").is_err());
}

#[test]
fn repeated_alpha_and_gg_epsilon() {
    let mut mats = empty_mats();
    mats.insert(
        "s".into(),
        mat_from_rows(&[
            &[1.0, 0.8, 0.64],
            &[0.8, 1.0, 0.8],
            &[0.64, 0.8, 1.0],
        ]),
    );
    let r05 = dispatch_power("repeated", "1 1.15 1.3, covmatrix(s) factor(within) n(25) alpha(0.05)", &mats).unwrap();
    let r01 = dispatch_power("repeated", "1 1.15 1.3, covmatrix(s) factor(within) n(25) alpha(0.01)", &mats).unwrap();
    let p05 = r05.rows[0].val("power").unwrap();
    let p01 = r01.rows[0].val("power").unwrap();
    assert!(p01 < p05, "expected power(alpha=0.01)={p01} < power(alpha=0.05)={p05}");
    let eps = r05.rows[0].val("epsilon").unwrap();
    assert!(eps > 0.5 && eps < 1.0, "expected non-spherical GG epsilon in (0.5, 1), got {eps}");
}

#[test]
fn pcorr_high_effect_size_does_not_fail() {
    let res = dispatch_power("pcorr", ", n(7) ntested(2) ncontrol(1) power(0.95)", &empty_mats()).unwrap();
    let r2 = res.rows[0].val("rho2_p").unwrap();
    assert!(r2 > 0.8 && r2 < 1.0, "expected high rho2_p > 0.8, got {r2}");
}

#[test]
fn fisher_exact_power_boundary_and_effect_size() {
    let pw0 = fisher_power(10, 10, 0.0, 0.5, 0.05, false, true);
    assert!(pw0.is_finite() && pw0 > 0.0 && pw0 < 1.0);
    let es = dispatch_power("twoproportions", "0.2, test(fisher) n(40) power(0.8)", &empty_mats()).unwrap();
    let p2 = es.rows[0].val("p2").unwrap();
    assert!(p2 > 0.5 && p2 < 1.0, "expected Fisher effect size p2 in (0.5, 1), got {p2}");
}

#[test]
fn cmh_arbitrary_strata_and_logistic_twobin_corrxz() {
    let m = empty_mats();
    let cmh4 = dispatch_power("cmh", "0.2 0.3 0.4 0.5, oratio(2) power(0.8)", &m).unwrap();
    assert!(cmh4.rows[0].val("p4").is_some());
    assert!(cmh4.rows[0].val("N").unwrap() > 100.0);

    let cmh_multi = dispatch_power("cmh", "0.2 0.4, oratio(1.5 2.0 2.5)", &m).unwrap();
    assert_eq!(cmh_multi.rows.len(), 3);

    let lg = dispatch_power(
        "logistic",
        ", px(0.4) pz(0.5) pycondx0z0(0.1) pycondx0z1(0.25) oratio(1.8 2.2) corrxz(0.2)",
        &m,
    )
    .unwrap();
    assert_eq!(lg.rows.len(), 2);
    // oratio() must NOT overwrite oratioz (derived from pycondx0z0=0.1, pycondx0z1=0.25)
    let oz = lg.rows[0].val("oratioz").unwrap();
    let expected_oz = (0.25 / 0.75) / (0.1 / 0.9);
    assert!((oz - expected_oz).abs() < 1e-6, "oz={oz}, expected={expected_oz}");
}

#[test]
fn validation_errors_and_no_panic_on_simpson() {
    let m = empty_mats();
    assert!(dispatch_power("logrank", ", hratio(0.5) simpson(0.5 0.7)", &m).is_err());
    assert!(dispatch_power("onemean", "0 1, sdd(2)", &m).is_err());
    assert!(dispatch_power("onemean", "0 1, power(0.8) beta(0.2)", &m).is_err());
    assert!(dispatch_power("onemean", "0 1, saving(foo)", &m).is_err());
    assert!(dispatch_power("twoway", ", nrows(2) ncols(2) varrow(1) cellweights(1 1 1 1)", &m).is_err());

    let res = dispatch_power("onemean", "0 1, sd(2)", &m).unwrap();
    let (_, mats) = build_r_returns(&res);
    assert_eq!(mats[0].0, "pss_table");
}

#[test]
fn direction_preserved_and_mixed_sign_neutral() {
    let m = empty_mats();
    let res = dispatch_power("onemean", "10 8, sd(4) onesided", &m).unwrap();
    assert_eq!(res.direction, "lower");
    assert!(res.hypothesis.contains("m < m0"));
    let (sc, _) = build_r_returns(&res);
    assert!(sc.iter().any(|(k, _)| k == "N"));
    assert!(res.macros.iter().any(|(k, v)| k == "direction" && v == "lower"));

    let mixed = dispatch_power("onemean", "10 (8 12), sd(4) onesided", &m).unwrap();
    assert_eq!(mixed.rows.len(), 2);
    assert!(mixed.hypothesis.contains("!="), "got hypothesis: {}", mixed.hypothesis);
}

#[test]
fn ciwidth_abbreviations_work() {
    let cw_k = dispatch_ciwidth("twomeans", ", width(1) knownsd").unwrap();
    assert!(cw_k.subtitle.contains("Normal"), "got {}", cw_k.subtitle);
    let cw_ks = dispatch_ciwidth("twomeans", ", width(1) knowns").unwrap();
    assert!(cw_ks.subtitle.contains("Normal"), "got {}", cw_ks.subtitle);
    let cw_low = dispatch_ciwidth("onemean", ", width(1) low").unwrap();
    assert!(cw_low.subtitle.contains("lower"), "got {}", cw_low.subtitle);
    let cw_alp = dispatch_ciwidth("onemean", ", width(1) alp(0.1)").unwrap();
    assert!((cw_alp.rows[0].val("level").unwrap() - 90.0).abs() < 1e-12);
}

#[test]
fn logistic_onesided_binomial_mean_and_b0() {
    let m = empty_mats();
    let two = dispatch_power("logistic", ", px(0.3) py(0.2) oratio(1.8)", &m).unwrap();
    let one = dispatch_power("logistic", ", px(0.3) py(0.2) oratio(1.8) onesided", &m).unwrap();
    assert!(
        one.rows[0].val("N").unwrap() < two.rows[0].val("N").unwrap(),
        "onesided N should be smaller than twosided N"
    );

    let bin = dispatch_power(
        "logistic",
        ", x(distr(binomial 10 0.3) coeff(0.5)) pycondxmzm(0.2) eff(coef)",
        &m,
    )
    .unwrap();
    let mu_x = bin.rows[0].val("mux").unwrap();
    assert!((mu_x - 3.0).abs() < 1e-12, "expected binomial mean 3.0, got {mu_x}");
    assert_eq!(bin.rows[0].study.iter().find(|(k, _)| k == "delta").unwrap().1, 0.5);

    assert!(dispatch_power("logistic", ", x(foo(1) coeff(0.5)) intercept(-1)", &m).is_err());

    let gen_es = dispatch_power(
        "logistic",
        ", x(dist(normal 0 1)) pycondxmzm(0.2) n(200) power(0.8)",
        &m,
    )
    .unwrap();
    assert!(gen_es.rows[0].val("oratio").unwrap() > 1.0);
}

#[test]
fn survival_null_and_direction_validation() {
    let m = empty_mats();
    assert!(dispatch_power("cox", "0", &m).is_err());
    assert!(dispatch_power("exponential", "0.5 0.5", &m).is_err());
    assert!(dispatch_power("logrank", ", hratio(1)", &m).is_err());
    assert!(dispatch_power("logrank", ", hratio(0.5) onesided direction(upper)", &m).is_err());
    assert!(dispatch_power("cox", ", hratio(0.5) onesided direction(upper)", &m).is_err());
}

#[test]
fn two_sample_study_n_oneway_dynamic_n_cluster_and_iterate() {
    let m = empty_mats();
    let tm = dispatch_power("twomeans", "0 1, n(101) sd(2)", &m).unwrap();
    let r = &tm.rows[0];
    assert_eq!(r.study.iter().find(|(k, _)| k == "N").unwrap().1, 101.0);
    assert!(r.study.iter().all(|(k, _)| k != "N per group"));
    assert_eq!(r.val("N"), Some(100.0));
    assert!(!r.actual.is_empty());

    let tm_rat = dispatch_power("twomeans", "0 1, n1(10) nratio(1.37) sd(2)", &m).unwrap();
    assert_eq!(tm_rat.rows[0].val("N2"), Some(13.0));

    let ow6 = dispatch_power("oneway", "1 2 3 4 5 6, n1(10) n2(10) n3(10) n4(10) n5(10) n6(10)", &m).unwrap();
    assert_eq!(ow6.rows[0].val("N"), Some(60.0));
    assert_eq!(ow6.rows[0].val("N6"), Some(10.0));

    assert!(dispatch_power("twomeans", "0 1, m1(20) k2(10) cluster", &m).is_err());
    assert!(dispatch_power("twomeans", "0 1, m2(20) k1(10) cluster", &m).is_err());

    assert!(dispatch_power("onemean", "0 1, sd(2) iterate(2)", &m).is_err());

    let cv = dispatch_power("twomeans", "0 1, m1(10) k1(10) cvcluster(0 0.5) table(cvcluster, add) cluster", &m).unwrap();
    assert!(cv.default_columns.iter().any(|c| c == "cvcluster"));
}

#[test]
fn defensive_edge_cases_pass3() {
    let m = empty_mats();

    // 1. oneway / twoway 0-group guards and dynamic inference
    assert!(dispatch_power("oneway", ", varmeans(0.5)", &m).is_err());
    assert!(dispatch_power("oneway", ", ngroups(0) varmeans(0.5)", &m).is_err());
    let ow_infer = dispatch_power("oneway", ", varmeans(0.5) n1(10) n2(10) n3(10)", &m).unwrap();
    assert_eq!(ow_infer.rows[0].val("N"), Some(30.0));
    assert_eq!(ow_infer.rows[0].val("N_g"), Some(3.0));
    assert!(dispatch_power("twoway", ", nrows(0) ncols(2) varrow(1)", &m).is_err());
    assert!(dispatch_power("twoway", ", nrows(2) ncols(0) varrow(1)", &m).is_err());

    // 2. Null / wrong-tail discrete searches error immediately
    assert!(dispatch_power("oneproportion", "0.5 0.5, test(binomial)", &m).is_err());
    assert!(dispatch_power("oneproportion", "0.5 0.3, test(binomial) onesided direction(upper)", &m).is_err());
    assert!(dispatch_power("twoproportions", "0.5 0.5, test(fisher)", &m).is_err());
    assert!(dispatch_power("twoproportions", "0.6 0.4, test(fisher) onesided direction(upper)", &m).is_err());
    assert!(dispatch_power("onemean", "10 10, m(10) cluster", &m).is_err());
    assert!(dispatch_power("onemean", "10 10.01, n(10) rho(0.5) cluster", &m).is_err());

    // 3. Survival n1() / n2() support matches n()
    let exp_n = dispatch_power("exponential", "0.1 0.2, n(100)", &m).unwrap();
    let exp_n12 = dispatch_power("exponential", "0.1 0.2, n1(50) n2(50)", &m).unwrap();
    assert!((exp_n.rows[0].val("power").unwrap() - exp_n12.rows[0].val("power").unwrap()).abs() < 1e-12);
    let exp_un = dispatch_power("exponential", "0.1 0.2, n1(40) n2(60)", &m).unwrap();
    assert_eq!(exp_un.rows[0].val("N"), Some(100.0));
    assert_eq!(exp_un.rows[0].val("N1"), Some(40.0));
    assert_eq!(exp_un.rows[0].val("N2"), Some(60.0));

    let exp_es = dispatch_power("exponential", "0.1, n(100 200) power(0.8)", &m).unwrap();
    assert_eq!(exp_es.rows[0].val("N1"), Some(50.0));
    assert_eq!(exp_es.rows[0].val("N2"), Some(50.0));
    assert_eq!(exp_es.rows[1].val("N1"), Some(100.0));
    assert_eq!(exp_es.rows[1].val("N2"), Some(100.0));
    let exp_es_un = dispatch_power("exponential", "0.1, n1(40) n2(60) power(0.8)", &m).unwrap();
    assert_eq!(exp_es_un.rows[0].val("N1"), Some(40.0));
    assert_eq!(exp_es_un.rows[0].val("N2"), Some(60.0));

    let lr_n = dispatch_power("logrank", ", hratio(0.5) n(100)", &m).unwrap();
    let lr_n12 = dispatch_power("logrank", ", hratio(0.5) n1(50) n2(50)", &m).unwrap();
    assert!((lr_n.rows[0].val("power").unwrap() - lr_n12.rows[0].val("power").unwrap()).abs() < 1e-12);
    let lr_un = dispatch_power("logrank", ", hratio(0.5) n1(40) n2(60)", &m).unwrap();
    assert_eq!(lr_un.rows[0].val("N"), Some(100.0));
    assert_eq!(lr_un.rows[0].val("N1"), Some(40.0));
    assert_eq!(lr_un.rows[0].val("N2"), Some(60.0));

    // 4. n1() + fractional nratio() prints N1 and N2/N1 instead of synthesized N = 24
    let tm_rat = dispatch_power("twomeans", "0 1, n1(10) nratio(1.37) sd(2)", &m).unwrap();
    let study = &tm_rat.rows[0].study;
    assert!(study.iter().all(|(k, _)| k != "N"));
    assert_eq!(study.iter().find(|(k, _)| k == "N1").unwrap().1, 10.0);
    assert_eq!(study.iter().find(|(k, _)| k == "N2/N1").unwrap().1, 1.37);
    assert_eq!(tm_rat.rows[0].actual, vec![("N".into(), 23.0), ("N1".into(), 10.0), ("N2".into(), 13.0)]);
}

#[test]
fn final_audit_matrix_case_exp_effect_and_polish() {
    let mut mats = empty_mats();
    mats.insert(
        "S".into(),
        mat_from_rows(&[
            &[1.0, 0.5, 0.25],
            &[0.5, 1.0, 0.5],
            &[0.25, 0.5, 1.0],
        ]),
    );
    mats.insert("M".into(), mat_from_rows(&[&[1.0, 2.0, 3.0]]));
    mats.insert("TW".into(), mat_from_rows(&[&[1.0, 2.0], &[3.0, 5.0]]));
    mats.insert("TR".into(), mat_from_rows(&[&[0.1, 0.2, 0.4]]));
    mats.insert("SP".into(), mat_from_rows(&[&[0.9, 0.7, 0.5]]));

    assert!(dispatch_power("repeated", "1 1.2 1.4, covmatrix(S) factor(within) n(25)", &mats).is_ok());
    assert!(dispatch_power("oneway", "M", &mats).is_ok());
    assert!(dispatch_power("twoway", "TW", &mats).is_ok());
    assert!(dispatch_power("trend", "TR, n(90)", &mats).is_ok());
    assert!(dispatch_power("logrank", ", hratio(0.5) simpson(SP)", &mats).is_ok());

    // power exponential EffectSize round-trip (hazard-diff + censoring)
    let es1 = dispatch_power("exponential", "0.2, n(100) power(0.8)", &mats).unwrap();
    let h2_1 = es1.rows[0].val("h2").unwrap();
    let pw1 = dispatch_power("exponential", &format!("0.2 {h2_1}, n(100)"), &mats).unwrap();
    assert!((pw1.rows[0].val("power").unwrap() - 0.8).abs() < 1e-6);

    let es2 = dispatch_power("exponential", "0.2, n(100) power(0.8) aperiod(2) fperiod(3)", &mats).unwrap();
    let h2_2 = es2.rows[0].val("h2").unwrap();
    let pw2 = dispatch_power("exponential", &format!("0.2 {h2_2}, n(100) aperiod(2) fperiod(3)"), &mats).unwrap();
    assert!((pw2.rows[0].val("power").unwrap() - 0.8).abs() < 1e-6);

    // infeasible one-sided twocorrelations compute(n2)
    assert!(dispatch_power("twocorrelations", "0.5 0.6, n1(10) compute(n2) onesided", &mats).is_err());

    // DirectionTracker on remaining methods
    let ov = dispatch_power("onevariance", "2 1, onesided", &mats).unwrap();
    assert_eq!(ov.direction, "lower");
    assert!(ov.hypothesis.contains("v < v0"));

    let tv = dispatch_power("twovariances", "2 1, onesided", &mats).unwrap();
    assert_eq!(tv.direction, "lower");
    assert!(tv.hypothesis.contains("v2 < v1"));

    let oc = dispatch_power("onecorrelation", "0.5 0.2, onesided", &mats).unwrap();
    assert_eq!(oc.direction, "lower");
    assert!(oc.hypothesis.contains("r < r0"));

    let tc = dispatch_power("twocorrelations", "0.5 0.2, onesided", &mats).unwrap();
    assert_eq!(tc.direction, "lower");
    assert!(tc.hypothesis.contains("r2 < r1"));

    let pp = dispatch_power("pairedproportions", "0.3 0.1, onesided", &mats).unwrap();
    assert_eq!(pp.direction, "lower");
    assert!(pp.hypothesis.contains("<"));

    let ex = dispatch_power("exponential", "0.2 0.1, onesided", &mats).unwrap();
    assert_eq!(ex.direction, "lower");
    assert!(ex.hypothesis.contains("h2 < h1"));

    // ciwidth omits r(power)
    let cw = dispatch_ciwidth("onemean", ", width(1)").unwrap();
    let (cw_sc, _) = build_r_returns(&cw);
    assert!(cw_sc.iter().all(|(k, _)| k != "power" && k != "beta"));

    // pairedproportions diff() numlist expansion
    let pp_m = dispatch_power("pairedproportions", "0.1, diff(0.1 0.2) prdiscordant(0.5)", &mats).unwrap();
    assert_eq!(pp_m.rows.len(), 2);
}
