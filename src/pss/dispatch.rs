//! Dispatch for `power` and `ciwidth` subcommands.

use std::collections::HashMap;

use crate::matrix::StataMatrix;
use crate::pss::common::Common;
use crate::pss::methods_basic::*;
use crate::pss::methods_extra::*;
use crate::pss::parse::{split_main_opts, split_opts};
use crate::pss::result::PssResult;

pub fn dispatch_power(sub: &str, after: &str, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let (main, opts_str) = split_main_opts(after.trim());
    let opts = split_opts(opts_str);
    let mut c = Common::parse(&opts, false)?;
    let s = sub.to_ascii_lowercase();
    if matches!(s.as_str(), "onemean" | "twomeans" | "oneproportion" | "twoproportions") {
        if !c.cluster && opts.iter().any(|o| matches!(o.name.as_str(), "m" | "m1" | "m2" | "k" | "k1" | "k2" | "rho" | "cvcluster")) {
            c.cluster = true;
        }
    }
    match s.as_str() {
        "onemean" => eval_onemean(main, &opts, &c, c.cluster),
        "twomeans" => if c.cluster { eval_twomeans_cluster(main, &opts, &c) } else { eval_twomeans(main, &opts, &c, false) },
        "pairedmeans" => eval_pairedmeans(main, &opts, &c),
        "oneproportion" => eval_oneproportion(main, &opts, &c, c.cluster),
        "twoproportions" => if c.cluster { eval_twoproportions_cluster(main, &opts, &c) } else { eval_twoproportions(main, &opts, &c, false) },
        "pairedproportions" => eval_pairedproportions(main, &opts, &c),
        "onevariance" => eval_onevariance(main, &opts, &c),
        "twovariance" | "twovariances" => eval_twovariances(main, &opts, &c),
        "onecorrelation" => eval_onecorrelation(main, &opts, &c),
        "twocorrelation" | "twocorrelations" => eval_twocorrelations(main, &opts, &c),
        "oneslope" => eval_oneslope(main, &opts, &c),
        "pcorr" => eval_pcorr(main, &opts, &c),
        "rsquared" => eval_rsquared(main, &opts, &c),
        "oneway" => eval_oneway(main, &opts, &c, matrices),
        "twoway" => eval_twoway(main, &opts, &c, matrices),
        "repeated" => eval_repeated(main, &opts, &c, matrices),
        "trend" => eval_trend(main, &opts, &c, matrices),
        "mcc" => eval_mcc(main, &opts, &c),
        "cmh" => eval_cmh(main, &opts, &c),
        "cox" => eval_cox(main, &opts, &c),
        "exponential" => eval_exponential(main, &opts, &c),
        "logrank" => eval_logrank(main, &opts, &c),
        "logistic" => {
            // choose variant from options
            let mut variant = "general";
            if opts.iter().any(|o| o.name.starts_with("px") || o.name.starts_with("pycond") || o.name.starts_with("py") || o.name.starts_with("intercept")) {
                variant = "onebin";
            }
            if opts.iter().any(|o| o.name.starts_with("pz") || o.name.starts_with("corrxz") || o.name.starts_with("oratioz") || o.name.starts_with("pycondx0z")) {
                variant = "twobin";
            }
            if opts.iter().any(|o| o.name == "x") { variant = "general"; }
            crate::pss::logistic::eval_logistic(main, &opts, &c, variant)
        }
        _ => Err(format!("power command '{sub}' is not implemented yet")),
    }
}

pub fn dispatch_ciwidth(sub: &str, after: &str) -> Result<PssResult, String> {
    let (main, opts_str) = split_main_opts(after.trim());
    let opts = split_opts(opts_str);
    let c = Common::parse(&opts, false)?;
    match sub.to_ascii_lowercase().as_str() {
        "onemean" | "twomeans" | "pairedmeans" | "onevariance" => {
            // level is passed as level(#) in ciwidth
            eval_ciwidth(&sub.to_ascii_lowercase(), main, &opts, &c)
        }
        _ => Err(format!("ciwidth command '{sub}' is not implemented yet")),
    }
}
