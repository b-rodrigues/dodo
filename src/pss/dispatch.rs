//! Dispatch for `power` and `ciwidth` subcommands.

use std::collections::HashMap;

use crate::matrix::StataMatrix;
use crate::pss::common::Common;
use crate::pss::methods_basic::*;
use crate::pss::methods_extra::*;
use crate::pss::parse::{opt_matches, split_main_opts, split_opts, Opt};
use crate::pss::result::{apply_table_options, PssResult};

const COMMON_OPTS: &[(&str, usize)] = &[
    ("alpha", 1),
    ("power", 1),
    ("beta", 3),
    ("n", 1),
    ("n1", 2),
    ("n2", 2),
    ("nratio", 4),
    ("compute", 5),
    ("nfractional", 5),
    ("onesided", 3),
    ("direction", 3),
    ("parallel", 3),
    ("graph", 3),
    ("table", 3),
    ("notable", 4),
    ("saving", 3),
    ("cluster", 4),
    ("init", 4),
    ("iterate", 4),
    ("tolerance", 3),
    ("ftolerance", 4),
];

fn validate_opts(opts: &[Opt], allowed: &[(&str, usize)], allow_dynamic: impl Fn(&str) -> bool) -> Result<(), String> {
    for opt in opts {
        let n = opt.name.as_str();
        let ok = COMMON_OPTS.iter().any(|(c, m)| opt_matches(n, c, *m))
            || allowed.iter().any(|(c, m)| opt_matches(n, c, *m))
            || allow_dynamic(n);
        if !ok {
            return Err(format!("option {n} not allowed"));
        }
    }
    Ok(())
}

fn allowed_power_opts(sub: &str) -> &'static [(&'static str, usize)] {
    match sub {
        "onemean" => &[
            ("sd", 2), ("knownsd", 5), ("diff", 4), ("fpc", 3),
            ("m", 1), ("m1", 2), ("m2", 2), ("k", 1), ("k1", 2), ("k2", 2),
            ("rho", 3), ("cvcluster", 2),
        ],
        "twomeans" => &[
            ("sd", 2), ("sd1", 3), ("sd2", 3), ("knownsds", 6), ("knownsd", 5), ("diff", 4),
            ("m", 1), ("m1", 2), ("m2", 2), ("k", 1), ("k1", 2), ("k2", 2),
            ("mratio", 4), ("kratio", 4), ("rho", 3), ("cvcluster", 2),
        ],
        "pairedmeans" => &[
            ("altdiff", 4), ("nulldiff", 4), ("sddiff", 3), ("sd", 2), ("sd1", 3), ("sd2", 3),
            ("corr", 4), ("knownsd", 5),
        ],
        "oneproportion" => &[
            ("diff", 4), ("test", 4), ("continuity", 4), ("critvalues", 4),
            ("m", 1), ("m1", 2), ("m2", 2), ("k", 1), ("k1", 2), ("k2", 2),
            ("rho", 3), ("cvcluster", 2),
        ],
        "twoproportions" => &[
            ("diff", 4), ("rdiff", 5), ("rrisk", 2), ("ratio", 3), ("oratio", 2),
            ("effect", 3), ("test", 4), ("continuity", 4),
            ("m", 1), ("m1", 2), ("m2", 2), ("k", 1), ("k1", 2), ("k2", 2),
            ("mratio", 4), ("kratio", 4), ("rho", 3), ("cvcluster", 2),
        ],
        "pairedproportions" => &[
            ("corr", 4), ("oratio", 2), ("prdiscordant", 3), ("diff", 4), ("ratio", 3), ("effect", 3),
        ],
        "onevariance" | "twovariance" | "twovariances" => &[
            ("sd", 2), ("ratio", 3),
        ],
        "onecorrelation" => &[("diff", 4)],
        "twocorrelation" | "twocorrelations" => &[],
        "oneslope" => &[
            ("diff", 4), ("sdx", 3), ("sdy", 3), ("sderror", 4), ("corr", 4),
        ],
        "pcorr" => &[("ntested", 4), ("ncontrol", 4)],
        "rsquared" => &[("diff", 4), ("ntested", 4), ("ncontrol", 4)],
        "oneway" => &[
            ("ngroups", 3), ("varmeans", 4), ("delta", 3), ("varerror", 4),
            ("grweights", 3), ("contrast", 4), ("npergroup", 4),
        ],
        "twoway" => &[
            ("factor", 3), ("varerror", 4), ("vareffect", 4), ("varrow", 4),
            ("varcolumn", 6), ("varrowcol", 7), ("nrows", 4), ("ncols", 4),
            ("npercell", 4), ("cellweights", 4),
        ],
        "repeated" => &[
            ("factor", 3), ("varerror", 4), ("corr", 4), ("covmatrix", 4), ("covmat", 6),
            ("ngroups", 3), ("nrepeated", 4), ("varbetween", 4), ("varwithin", 4),
            ("varbwithin", 5), ("grweights", 3),
        ],
        "trend" => &[("exposure", 3), ("grweights", 3)],
        "mcc" => &[("oratio", 2), ("or", 2), ("corr", 4), ("m", 1), ("compare", 4)],
        "cmh" => &[
            ("oratio", 2), ("or", 2), ("strweights", 4), ("grweights", 3),
            ("nperstratum", 4), ("continuity", 4),
        ],
        "cox" => &[
            ("hratio", 2), ("hr", 2), ("effect", 3), ("sd", 2), ("r2", 2), ("eventprob", 4),
        ],
        "exponential" => &[
            ("hratio", 2), ("hr", 2), ("hdifference", 4), ("time", 1), ("t", 1),
            ("studytime", 4), ("aperiod", 3), ("fperiod", 3), ("loghazard", 4),
            ("unconditional", 5), ("effect", 3),
        ],
        "logrank" => &[
            ("hratio", 2), ("hr", 2), ("lnhratio", 4), ("effect", 3),
            ("schoenfeld", 4), ("wdprob", 3), ("simpson", 4),
        ],
        "logistic" => &[
            ("x", 1), ("px", 2), ("pz", 2), ("py", 2), ("intercept", 3),
            ("oratio", 2), ("or", 2), ("oratioz", 7), ("coefx", 5), ("coefz", 5),
            ("corrxz", 6), ("pycondx0z0", 10), ("pycondx1z0", 10),
            ("pycondx0z1", 10), ("pycondx1z1", 10), ("pycondx0zm", 10),
            ("pycondxmzm", 10), ("pycondx0", 8), ("pycondx1", 8),
            ("effect", 3), ("minbins", 4),
        ],
        _ => &[],
    }
}

fn allowed_ciwidth_opts(sub: &str) -> &'static [(&'static str, usize)] {
    match sub {
        "onemean" => &[
            ("level", 3), ("probwidth", 4), ("width", 3), ("knownsd", 5),
            ("sd", 2), ("lower", 3), ("upper", 3), ("fpc", 3),
        ],
        "twomeans" => &[
            ("level", 3), ("probwidth", 4), ("width", 3), ("knownsds", 6),
            ("knownsd", 5), ("sd", 2), ("sd1", 3), ("sd2", 3),
            ("lower", 3), ("upper", 3), ("fpc", 3),
        ],
        "pairedmeans" => &[
            ("level", 3), ("probwidth", 4), ("width", 3), ("knownsd", 5),
            ("sd", 2), ("sd1", 3), ("sd2", 3), ("sddiff", 3), ("corr", 4),
            ("lower", 3), ("upper", 3), ("fpc", 3),
        ],
        "onevariance" => &[
            ("level", 3), ("probwidth", 4), ("width", 3), ("sd", 2),
            ("lower", 3), ("upper", 3), ("fpc", 3),
        ],
        _ => &[],
    }
}

pub fn dispatch_power(sub: &str, after: &str, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let (main, opts_str) = split_main_opts(after.trim());
    let opts = split_opts(opts_str);
    let s = sub.to_ascii_lowercase();
    let allowed = allowed_power_opts(&s);
    if !allowed.is_empty() || matches!(s.as_str(), "twocorrelation" | "twocorrelations") {
        validate_opts(&opts, allowed, |name| {
            if s == "logistic" {
                matches!(name, "z1" | "z2" | "z3" | "z4" | "z5" | "z6" | "z7" | "z8")
            } else if s == "oneway" {
                name.starts_with('n')
                    && name.len() > 1
                    && name[1..].chars().all(|ch| ch.is_ascii_digit())
            } else {
                false
            }
        })?;
    }
    let mut c = Common::parse(&opts, false)?;
    if matches!(s.as_str(), "onemean" | "twomeans" | "oneproportion" | "twoproportions")
        && !c.cluster
        && opts.iter().any(|o| {
            matches!(
                o.name.as_str(),
                "m" | "m1" | "m2" | "k" | "k1" | "k2" | "rho" | "cvcluster" | "mratio" | "kratio"
            ) || opt_matches(&o.name, "mratio", 4)
                || opt_matches(&o.name, "kratio", 4)
                || opt_matches(&o.name, "cvcluster", 2)
        })
    {
        c.cluster = true;
    }
    let mut res = match s.as_str() {
        "onemean" => eval_onemean(main, &opts, &c, c.cluster)?,
        "twomeans" => {
            if c.cluster {
                eval_twomeans_cluster(main, &opts, &c)?
            } else {
                eval_twomeans(main, &opts, &c)?
            }
        }
        "pairedmeans" => eval_pairedmeans(main, &opts, &c)?,
        "oneproportion" => eval_oneproportion(main, &opts, &c, c.cluster)?,
        "twoproportions" => {
            if c.cluster {
                eval_twoproportions_cluster(main, &opts, &c)?
            } else {
                eval_twoproportions(main, &opts, &c)?
            }
        }
        "pairedproportions" => eval_pairedproportions(main, &opts, &c)?,
        "onevariance" => eval_onevariance(main, &opts, &c)?,
        "twovariance" | "twovariances" => eval_twovariances(main, &opts, &c)?,
        "onecorrelation" => eval_onecorrelation(main, &opts, &c)?,
        "twocorrelation" | "twocorrelations" => eval_twocorrelations(main, &opts, &c)?,
        "oneslope" => eval_oneslope(main, &opts, &c)?,
        "pcorr" => eval_pcorr(main, &opts, &c)?,
        "rsquared" => eval_rsquared(main, &opts, &c)?,
        "oneway" => eval_oneway(main, &opts, &c, matrices)?,
        "twoway" => eval_twoway(main, &opts, &c, matrices)?,
        "repeated" => eval_repeated(main, &opts, &c, matrices)?,
        "trend" => eval_trend(main, &opts, &c, matrices)?,
        "mcc" => eval_mcc(main, &opts, &c)?,
        "cmh" => eval_cmh(main, &opts, &c)?,
        "cox" => eval_cox(main, &opts, &c)?,
        "exponential" => eval_exponential(main, &opts, &c)?,
        "logrank" => eval_logrank(main, &opts, &c, matrices)?,
        "logistic" => {
            let mut variant = "general";
            if opts.iter().any(|o| {
                matches!(o.name.as_str(), "px" | "py" | "pycondx0" | "pycondx1")
                    || opt_matches(&o.name, "intercept", 3)
            }) {
                variant = "onebin";
            }
            if opts.iter().any(|o| {
                matches!(
                    o.name.as_str(),
                    "pz" | "corrxz" | "oratioz" | "coefz"
                        | "pycondx0z0" | "pycondx1z0" | "pycondx0z1" | "pycondx1z1"
                )
            }) {
                variant = "twobin";
            }
            if opts.iter().any(|o| o.name == "x") {
                variant = "general";
            }
            crate::pss::logistic::eval_logistic(main, &opts, &c, variant)?
        }
        _ => return Err(format!("power command '{sub}' is not implemented yet")),
    };
    apply_table_options(&mut res);
    Ok(res)
}

pub fn dispatch_ciwidth(sub: &str, after: &str) -> Result<PssResult, String> {
    let (main, opts_str) = split_main_opts(after.trim());
    let opts = split_opts(opts_str);
    let s = sub.to_ascii_lowercase();
    if matches!(s.as_str(), "onemean" | "twomeans" | "pairedmeans" | "onevariance") {
        validate_opts(&opts, allowed_ciwidth_opts(&s), |_| false)?;
        let c = Common::parse(&opts, false)?;
        let mut res = eval_ciwidth(&s, main, &opts, &c)?;
        apply_table_options(&mut res);
        Ok(res)
    } else {
        Err(format!("ciwidth command '{sub}' is not implemented yet"))
    }
}
