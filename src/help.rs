use std::process::Command;

pub struct HelpEntry {
    pub name: &'static str,
    pub aliases: &'static [&'static str],
    pub section: &'static str,
    pub summary: &'static str,
    pub syntax: &'static str,
    pub manual_slug: &'static str,
}

const HELP_ENTRIES: &[HelpEntry] = &[
    // --- Panel & Multilevel ---
    HelpEntry {
        name: "xtreg",
        aliases: &[],
        section: "[XT] xtreg",
        summary: "Fixed-effects, between-effects, random-effects (GLS/MLE), and population-averaged linear panel regression",
        syntax: "xtreg depvar [indepvars] [if] [in], fe|be|re|pa|mle [vce(robust|cluster clustvar)]",
        manual_slug: "xtxtreg",
    },
    HelpEntry {
        name: "xtregar",
        aliases: &[],
        section: "[XT] xtregar",
        summary: "Fixed- and random-effects linear panel regression with AR(1) disturbances",
        syntax: "xtregar depvar [indepvars] [if] [in], fe|re [rhotype(type) lbi twostep]",
        manual_slug: "xtxtregar",
    },
    HelpEntry {
        name: "xtgls",
        aliases: &[],
        section: "[XT] xtgls",
        summary: "Fit panel-data linear models by using feasible generalized least squares",
        syntax: "xtgls depvar [indepvars] [if] [in] [, panels(iid|het|corr) corr(ind|ar1|psar1) igls]",
        manual_slug: "xtxtgls",
    },
    HelpEntry {
        name: "xtpcse",
        aliases: &[],
        section: "[XT] xtpcse",
        summary: "Linear regression with panel-corrected standard errors",
        syntax: "xtpcse depvar [indepvars] [if] [in] [, correlation(ind|ar1|psar1) hetonly pairwise]",
        manual_slug: "xtxtpcse",
    },
    HelpEntry {
        name: "xtrc",
        aliases: &[],
        section: "[XT] xtrc",
        summary: "Swamy random-coefficients linear panel model",
        syntax: "xtrc depvar [indepvars] [if] [in] [, betas noconstant]",
        manual_slug: "xtxtrc",
    },
    HelpEntry {
        name: "xtivreg",
        aliases: &[],
        section: "[XT] xtivreg",
        summary: "Instrumental-variables and two-stage least-squares panel regression",
        syntax: "xtivreg depvar [exog] (endog = instruments) [if] [in], fe|re|be|fd|ec2sls",
        manual_slug: "xtxtivreg",
    },
    HelpEntry {
        name: "xthtaylor",
        aliases: &[],
        section: "[XT] xthtaylor",
        summary: "Hausman-Taylor and Amemiya-MaCurdy estimation for error-components models",
        syntax: "xthtaylor depvar indepvars [if] [in], endog(varlist) [amacurdy constant(varlist)]",
        manual_slug: "xtxthtaylor",
    },
    HelpEntry {
        name: "xtfrontier",
        aliases: &[],
        section: "[XT] xtfrontier",
        summary: "Stochastic frontier models for panel data (time-invariant and time-varying decay)",
        syntax: "xtfrontier depvar [indepvars] [if] [in], ti|tvd [cost]",
        manual_slug: "xtxtfrontier",
    },
    HelpEntry {
        name: "xtabond",
        aliases: &[],
        section: "[XT] xtabond",
        summary: "Arellano-Bond dynamic panel-data difference-GMM estimation",
        syntax: "xtabond depvar [indepvars] [if] [in] [, lags(#) twostep vce(robust)]",
        manual_slug: "xtxtabond",
    },
    HelpEntry {
        name: "xtdpd",
        aliases: &[],
        section: "[XT] xtdpd",
        summary: "Linear dynamic panel-data GMM estimation with explicit instrument blocks",
        syntax: "xtdpd depvar [indepvars] [if] [in] [, dgmmiv(...) lgmmiv(...) div(...) liv(...) twostep]",
        manual_slug: "xtxtdpd",
    },
    HelpEntry {
        name: "xtdpdsys",
        aliases: &[],
        section: "[XT] xtdpdsys",
        summary: "Arellano-Bover/Blundell-Bond dynamic panel-data system-GMM estimation",
        syntax: "xtdpdsys depvar [indepvars] [if] [in] [, lags(#) twostep vce(robust)]",
        manual_slug: "xtxtdpdsys",
    },
    HelpEntry {
        name: "xtvar",
        aliases: &[],
        section: "[XT] xtvar",
        summary: "Panel vector autoregression estimation via GMM",
        syntax: "xtvar depvarlist [if] [in] [, lags(#) exogenous(varlist) endogenous(varlist) predetermined(varlist) fodeviation fd onestep vce(robust)]",
        manual_slug: "xtxtvar",
    },
    HelpEntry {
        name: "xtvarsoc",
        aliases: &[],
        section: "[XT] xtvar postestimation",
        summary: "Lag-order selection criteria (MMSC-BIC/AIC/HQIC) for panel VAR models",
        syntax: "xtvarsoc [namelist] [, minlag(#) maxlag(#)]",
        manual_slug: "xtxtvarpostestimation",
    },
    HelpEntry {
        name: "xtunitroot",
        aliases: &[],
        section: "[XT] xtunitroot",
        summary: "Panel-data unit-root tests (LLC, HT, Breitung, IPS, Fisher, Hadri)",
        syntax: "xtunitroot llc|ht|breitung|ips|fisher|hadri varname [if] [in] [, trend demean lags(#)]",
        manual_slug: "xtxtunitroot",
    },
    HelpEntry {
        name: "xtcointtest",
        aliases: &[],
        section: "[XT] xtcointtest",
        summary: "Panel-data cointegration tests (Kao, Pedroni, Westerlund)",
        syntax: "xtcointtest kao|pedroni|westerlund depvar indepvars [if] [in] [, trend demean]",
        manual_slug: "xtxtcointtest",
    },
    HelpEntry {
        name: "xtgee",
        aliases: &[],
        section: "[XT] xtgee",
        summary: "Generalized estimating equations for population-averaged panel models",
        syntax: "xtgee depvar [indepvars] [if] [in] [, family(fam) link(lnk) corr(corr) eform vce(robust)]",
        manual_slug: "xtxtgee",
    },
    HelpEntry {
        name: "xtlogit",
        aliases: &[],
        section: "[XT] xtlogit",
        summary: "Fixed-effects, random-effects, and population-averaged panel logistic regression",
        syntax: "xtlogit depvar [indepvars] [if] [in], fe|re|pa [or intpoints(#)]",
        manual_slug: "xtxtlogit",
    },
    HelpEntry {
        name: "xtprobit",
        aliases: &[],
        section: "[XT] xtprobit",
        summary: "Random-effects and population-averaged panel probit regression",
        syntax: "xtprobit depvar [indepvars] [if] [in] [, re|pa intpoints(#)]",
        manual_slug: "xtxtprobit",
    },
    HelpEntry {
        name: "xtcloglog",
        aliases: &[],
        section: "[XT] xtcloglog",
        summary: "Random-effects and population-averaged panel complementary log-log regression",
        syntax: "xtcloglog depvar [indepvars] [if] [in] [, re|pa intpoints(#)]",
        manual_slug: "xtxtcloglog",
    },
    HelpEntry {
        name: "xtologit",
        aliases: &[],
        section: "[XT] xtologit",
        summary: "Random-effects ordered logistic regression",
        syntax: "xtologit depvar [indepvars] [if] [in] [, or intpoints(#)]",
        manual_slug: "xtxtologit",
    },
    HelpEntry {
        name: "xtoprobit",
        aliases: &[],
        section: "[XT] xtoprobit",
        summary: "Random-effects ordered probit regression",
        syntax: "xtoprobit depvar [indepvars] [if] [in] [, intpoints(#)]",
        manual_slug: "xtxtoprobit",
    },
    HelpEntry {
        name: "xtmlogit",
        aliases: &[],
        section: "[XT] xtmlogit",
        summary: "Fixed-effects and random-effects multinomial logistic regression",
        syntax: "xtmlogit depvar [indepvars] [if] [in] [, fe|re rrr covariance(struct) rsample(pct)]",
        manual_slug: "xtxtmlogit",
    },
    HelpEntry {
        name: "xtnbreg",
        aliases: &[],
        section: "[XT] xtnbreg",
        summary: "Fixed-effects, random-effects, and population-averaged negative binomial panel regression",
        syntax: "xtnbreg depvar [indepvars] [if] [in] [, fe|re|pa exposure(var) irr]",
        manual_slug: "xtxtnbreg",
    },
    HelpEntry {
        name: "xtpoisson",
        aliases: &[],
        section: "[XT] xtpoisson",
        summary: "Fixed-effects, random-effects (Gamma/Gaussian), and PA panel Poisson regression",
        syntax: "xtpoisson depvar [indepvars] [if] [in] [, fe|re|pa normal exposure(var) irr]",
        manual_slug: "xtxtpoisson",
    },
    HelpEntry {
        name: "xttobit",
        aliases: &[],
        section: "[XT] xttobit",
        summary: "Random-effects tobit censored panel regression",
        syntax: "xttobit depvar [indepvars] [if] [in] [, ll(#) ul(#) intpoints(#)]",
        manual_slug: "xtxttobit",
    },
    HelpEntry {
        name: "xtintreg",
        aliases: &[],
        section: "[XT] xtintreg",
        summary: "Random-effects interval-data panel regression",
        syntax: "xtintreg depvar1 depvar2 [indepvars] [if] [in] [, intreg intpoints(#)]",
        manual_slug: "xtxtintreg",
    },
    HelpEntry {
        name: "xtstreg",
        aliases: &[],
        section: "[XT] xtstreg",
        summary: "Random-effects parametric survival models for panel data",
        syntax: "xtstreg [indepvars] [if] [in], distribution(exp|weibull|lognormal|loglogistic|gamma|ggamma) [nohr time]",
        manual_slug: "xtxtstreg",
    },
    HelpEntry {
        name: "xtheckman",
        aliases: &[],
        section: "[XT] xtheckman",
        summary: "Random-effects linear regression with endogenous sample selection",
        syntax: "xtheckman depvar [indepvars] [if] [in], select(depvar_s = varlist_s) [norecorrelation]",
        manual_slug: "xtxtheckman",
    },
    HelpEntry {
        name: "stcurve",
        aliases: &[],
        section: "[ST] stcurve",
        summary: "Plot survivor, failure, hazard, or cumulative hazard curves after survival models",
        syntax: "stcurve, survival|failure|hazard|cumhaz [at1(...) at2(...) unconditional]",
        manual_slug: "ststcurve",
    },
    HelpEntry {
        name: "xtdescribe",
        aliases: &[],
        section: "[XT] xtdescribe",
        summary: "Describe pattern of panel-data participation",
        syntax: "xtdescribe [if] [in] [, patterns(#) width(#)]",
        manual_slug: "xtxtdescribe",
    },
    HelpEntry {
        name: "xtsum",
        aliases: &[],
        section: "[XT] xtsum",
        summary: "Summarize panel data with overall, between, and within decompositions",
        syntax: "xtsum [varlist] [if] [in]",
        manual_slug: "xtxtsum",
    },
    HelpEntry {
        name: "xttab",
        aliases: &["xttrans"],
        section: "[XT] xttab",
        summary: "Tabulate panel-data frequencies (overall/between/within) and Markov transition probabilities",
        syntax: "xttab varname [if] [in]  |  xttrans varname [if] [in] [, freq]",
        manual_slug: "xtxttab",
    },
    HelpEntry {
        name: "xtdata",
        aliases: &[],
        section: "[XT] xtdata",
        summary: "Faster specification searches with panel-data transformations",
        syntax: "xtdata [varlist] [if] [in] [, be fe re ratio(#) clear]",
        manual_slug: "xtxtdata",
    },
    HelpEntry {
        name: "xtline",
        aliases: &[],
        section: "[XT] xtline",
        summary: "Panel-data line plots (grid or overlaid)",
        syntax: "xtline varlist [if] [in] [, overlay saving(file.svg, replace)]",
        manual_slug: "xtxtline",
    },
    HelpEntry {
        name: "quadchk",
        aliases: &[],
        section: "[XT] quadchk",
        summary: "Check sensitivity of Gauss-Hermite quadrature approximation in RE panel models",
        syntax: "quadchk [#1 #2] [, nooutput nofrom]",
        manual_slug: "xtquadchk",
    },
    HelpEntry {
        name: "xtset",
        aliases: &["tsset"],
        section: "[XT] xtset / [TS] tsset",
        summary: "Declare panel and/or time-series structure for L./F./D./S. operators and xt*/ts* commands",
        syntax: "xtset panelvar [timevar]  |  tsset timevar",
        manual_slug: "xtxtset",
    },
    HelpEntry {
        name: "mixed",
        aliases: &["xtmixed"],
        section: "[ME] mixed",
        summary: "Multilevel mixed-effects linear regression (ML/REML, structured covariances, Satterthwaite/KR DF)",
        syntax: "mixed depvar [fe_equation] [|| re_equation ...] [, reml mle dfmethod(...) residuals(...) cov(...) vce(...)]",
        manual_slug: "memixed",
    },
    HelpEntry {
        name: "meglm",
        aliases: &[],
        section: "[ME] meglm",
        summary: "Multilevel mixed-effects generalized linear model (MV-AGHQ / Laplace quadrature)",
        syntax: "meglm depvar [fe_equation] [|| re_equation ...] [, family(...) link(...) intmethod(...) intpoints(#) vce(...)]",
        manual_slug: "memeglm",
    },
    HelpEntry {
        name: "melogit",
        aliases: &[],
        section: "[ME] melogit",
        summary: "Multilevel mixed-effects logistic regression (MV-AGHQ / Laplace quadrature)",
        syntax: "melogit depvar [fe_equation] [|| re_equation ...] [, or intmethod(...) intpoints(#) vce(...)]",
        manual_slug: "memelogit",
    },
    HelpEntry {
        name: "meprobit",
        aliases: &[],
        section: "[ME] meprobit",
        summary: "Multilevel mixed-effects probit regression (MV-AGHQ / Laplace quadrature)",
        syntax: "meprobit depvar [fe_equation] [|| re_equation ...] [, intmethod(...) intpoints(#) vce(...)]",
        manual_slug: "memeprobit",
    },
    HelpEntry {
        name: "mecloglog",
        aliases: &[],
        section: "[ME] mecloglog",
        summary: "Multilevel mixed-effects complementary log-log regression (MV-AGHQ / Laplace quadrature)",
        syntax: "mecloglog depvar [fe_equation] [|| re_equation ...] [, eform intmethod(...) intpoints(#) vce(...)]",
        manual_slug: "memecloglog",
    },
    HelpEntry {
        name: "meologit",
        aliases: &[],
        section: "[ME] meologit",
        summary: "Multilevel mixed-effects ordered logistic regression (MV-AGHQ / Laplace quadrature)",
        syntax: "meologit depvar [fe_equation] [|| re_equation ...] [, or intmethod(...) intpoints(#) vce(...)]",
        manual_slug: "memeologit",
    },
    HelpEntry {
        name: "meoprobit",
        aliases: &[],
        section: "[ME] meoprobit",
        summary: "Multilevel mixed-effects ordered probit regression (MV-AGHQ / Laplace quadrature)",
        syntax: "meoprobit depvar [fe_equation] [|| re_equation ...] [, intmethod(...) intpoints(#) vce(...)]",
        manual_slug: "memeoprobit",
    },
    HelpEntry {
        name: "mepoisson",
        aliases: &[],
        section: "[ME] mepoisson",
        summary: "Multilevel mixed-effects Poisson regression (MV-AGHQ / Laplace quadrature)",
        syntax: "mepoisson depvar [fe_equation] [|| re_equation ...] [, irr exposure(var) offset(var) vce(...)]",
        manual_slug: "memepoisson",
    },
    HelpEntry {
        name: "menbreg",
        aliases: &[],
        section: "[ME] menbreg",
        summary: "Multilevel mixed-effects negative binomial regression (MV-AGHQ / Laplace quadrature)",
        syntax: "menbreg depvar [fe_equation] [|| re_equation ...] [, irr exposure(var) offset(var) vce(...)]",
        manual_slug: "memenbreg",
    },
    HelpEntry {
        name: "metobit",
        aliases: &[],
        section: "[ME] metobit",
        summary: "Multilevel mixed-effects tobit (censored Gaussian) regression",
        syntax: "metobit depvar [fe_equation] [|| re_equation ...] [, ll[(var|#)] ul[(var|#)] intpoints(#) vce(...)]",
        manual_slug: "memetobit",
    },
    HelpEntry {
        name: "meintreg",
        aliases: &[],
        section: "[ME] meintreg",
        summary: "Multilevel mixed-effects interval regression",
        syntax: "meintreg depvar1 depvar2 [fe_equation] [|| re_equation ...] [, intpoints(#) vce(...)]",
        manual_slug: "memeintreg",
    },
    HelpEntry {
        name: "mestreg",
        aliases: &[],
        section: "[ME] mestreg",
        summary: "Multilevel mixed-effects parametric survival regression (PH and AFT)",
        syntax: "mestreg [fe_equation] || re_equation ..., distribution(exp|weib|lnorm|llog|gamma) [nohr tr time]",
        manual_slug: "memestreg",
    },
    HelpEntry {
        name: "menl",
        aliases: &[],
        section: "[ME] menl",
        summary: "Nonlinear mixed-effects regression (Lindstrom-Bates alternating PNLS/LME)",
        syntax: "menl depvar = <expr> [, define(...) cov(...) resvariance(...) rescorrelation(...) tsinit(...) tsorder(...) tsmissing reml]",
        manual_slug: "memenl",
    },
    HelpEntry {
        name: "estat df",
        aliases: &["estat group", "estat icc", "estat recovariance", "estat sd", "estat wcorrelation"],
        section: "[ME] estat",
        summary: "Multilevel mixed-effects postestimation (DF, group counts, ICC, RE/residual covariance, SD/corr)",
        syntax: "estat df|group|icc|recovariance|sd|wcorrelation [, options]",
        manual_slug: "meestatdf",
    },
    // --- Causal & Survey ---
    HelpEntry {
        name: "teffects",
        aliases: &["teffects ra", "teffects ipw", "teffects aipw"],
        section: "[CAUSAL] teffects",
        summary: "Treatment-effects estimation (RA, IPW, doubly-robust AIPW) with stacked GMM robust VCE",
        syntax: "teffects (ra|ipw|aipw) (ovar [omvars] [, linear|logit|probit|poisson]) (tvar [tmvars] [, logit|probit]) [, ate atet pomeans]",
        manual_slug: "causalteffects",
    },
    HelpEntry {
        name: "didregress",
        aliases: &["xtdidregress"],
        section: "[CAUSAL] didregress",
        summary: "Two-way fixed-effects difference-in-differences estimation with group-clustered SEs",
        syntax: "didregress (ovar [covars]) (tvar), group(groupvar) time(timevar)",
        manual_slug: "causaldidregress",
    },
    HelpEntry {
        name: "eregress",
        aliases: &["xteregress", "eintreg", "xteintreg", "eprobit", "xteprobit", "eoprobit", "xteoprobit"],
        section: "[ERM] eregress",
        summary: "Extended regression models with endogenous covariates, treatment, selection, and random effects",
        syntax: "(eregress|eintreg|eprobit|eoprobit) depvar [indepvars] [, endogenous(...) entreat(...) extreat(...) select(...) tobitselect(...)]",
        manual_slug: "ermeregress",
    },
    HelpEntry {
        name: "svyset",
        aliases: &[],
        section: "[SVY] svyset",
        summary: "Declare survey design (PSU, strata, sampling weights) for svy: estimation",
        syntax: "svyset [psu] [pweight=pwvar] [, strata(stratvar)]",
        manual_slug: "svysvyset",
    },
    HelpEntry {
        name: "svy",
        aliases: &["svy:"],
        section: "[SVY] svy",
        summary: "Survey estimation prefix with Taylor-linearized stratified PSU variance and subpop()",
        syntax: "svy [, subpop(var [if exp])]: regress|logit|logistic|probit|poisson|mean|total|proportion ...",
        manual_slug: "svysvy",
    },
    // --- Core Estimation ---
    HelpEntry {
        name: "print",
        aliases: &[],
        section: "[R] translate",
        summary: "Print and translate a file (text or SMCL log) to output",
        syntax: "print filename [, like(txt|smcl)]",
        manual_slug: "rtranslate",
    },
    HelpEntry {
        name: "regress",
        aliases: &["reg", "regr", "regre", "regres"],
        section: "[R] regress",
        summary: "Ordinary and weighted least-squares linear regression (Householder QR, factor/interaction terms)",
        syntax: "regress depvar [indepvars] [if] [in] [weight] [, noconstant vce(ols|robust|cluster varlist|bootstrap)]",
        manual_slug: "rregress",
    },
    HelpEntry {
        name: "areg",
        aliases: &[],
        section: "[R] areg",
        summary: "Linear regression with a large dummy-variable set absorbed",
        syntax: "areg depvar [indepvars] [if] [in] [weight], absorb(varname) [vce(ols|robust|cluster var)]",
        manual_slug: "rareg",
    },
    HelpEntry {
        name: "ivregress",
        aliases: &[],
        section: "[R] ivregress",
        summary: "Single-equation instrumental-variables (2SLS) regression",
        syntax: "ivregress 2sls depvar [exog] (endog = instruments) [if] [in] [, small vce(unadjusted|robust|cluster var)]",
        manual_slug: "rivregress",
    },
    HelpEntry {
        name: "logit",
        aliases: &["logistic"],
        section: "[R] logit / [R] logistic",
        summary: "Binary logistic regression (MLE, OIM/robust/cluster VCE, odds ratios)",
        syntax: "logit depvar [indepvars] [if] [in] [, or noconstant vce(oim|robust|cluster var)]",
        manual_slug: "rlogit",
    },
    HelpEntry {
        name: "probit",
        aliases: &[],
        section: "[R] probit",
        summary: "Binary probit regression (MLE, OIM/robust/cluster VCE)",
        syntax: "probit depvar [indepvars] [if] [in] [, noconstant vce(oim|robust|cluster var)]",
        manual_slug: "rprobit",
    },
    HelpEntry {
        name: "poisson",
        aliases: &["pois"],
        section: "[R] poisson",
        summary: "Poisson count regression (MLE, exposure/offset, IRR, robust/cluster VCE)",
        syntax: "poisson depvar [indepvars] [if] [in] [, exposure(var) offset(var) irr vce(...)]",
        manual_slug: "rpoisson",
    },
    HelpEntry {
        name: "nbreg",
        aliases: &[],
        section: "[R] nbreg",
        summary: "Negative binomial (NB2) count regression",
        syntax: "nbreg depvar [indepvars] [if] [in] [, exposure(var) offset(var) irr vce(...)]",
        manual_slug: "rnbreg",
    },
    HelpEntry {
        name: "zip",
        aliases: &[],
        section: "[R] zip",
        summary: "Zero-inflated Poisson regression",
        syntax: "zip depvar [indepvars] [if] [in], inflate(varlist) [vce(...)]",
        manual_slug: "rzip",
    },
    HelpEntry {
        name: "zinb",
        aliases: &[],
        section: "[R] zinb",
        summary: "Zero-inflated negative binomial regression",
        syntax: "zinb depvar [indepvars] [if] [in], inflate(varlist) [vce(...)]",
        manual_slug: "rzinb",
    },
    HelpEntry {
        name: "ologit",
        aliases: &["oprobit"],
        section: "[R] ologit / [R] oprobit",
        summary: "Ordered logistic and ordered probit regression",
        syntax: "ologit|oprobit depvar [indepvars] [if] [in] [, vce(...)]",
        manual_slug: "rologit",
    },
    HelpEntry {
        name: "mlogit",
        aliases: &[],
        section: "[R] mlogit",
        summary: "Multinomial (polytomous) logistic regression",
        syntax: "mlogit depvar [indepvars] [if] [in] [, baseoutcome(#) rrr vce(...)]",
        manual_slug: "rmlogit",
    },
    HelpEntry {
        name: "clogit",
        aliases: &[],
        section: "[R] clogit",
        summary: "Conditional (fixed-effects) logistic regression",
        syntax: "clogit depvar [indepvars] [if] [in], group(varname) [or vce(...)]",
        manual_slug: "rclogit",
    },
    HelpEntry {
        name: "cloglog",
        aliases: &[],
        section: "[R] cloglog",
        summary: "Complementary log-log binary regression",
        syntax: "cloglog depvar [indepvars] [if] [in] [, eform vce(...)]",
        manual_slug: "rcloglog",
    },
    HelpEntry {
        name: "tobit",
        aliases: &[],
        section: "[R] tobit",
        summary: "Censored linear regression (Tobit MLE)",
        syntax: "tobit depvar [indepvars] [if] [in], ll[(#)] ul[(#)] [vce(...)]",
        manual_slug: "rtobit",
    },
    HelpEntry {
        name: "truncreg",
        aliases: &[],
        section: "[R] truncreg",
        summary: "Truncated linear regression (MLE)",
        syntax: "truncreg depvar [indepvars] [if] [in] [, ll(#) ul(#) vce(...)]",
        manual_slug: "rtruncreg",
    },
    HelpEntry {
        name: "heckman",
        aliases: &[],
        section: "[R] heckman",
        summary: "Heckman sample-selection model (full MLE and two-step)",
        syntax: "heckman depvar [indepvars], select([depvar_s =] varlist_s) [twostep vce(...)]",
        manual_slug: "rheckman",
    },
    HelpEntry {
        name: "glm",
        aliases: &[],
        section: "[R] glm",
        summary: "Generalized linear models (Gaussian, binomial, Poisson, gamma; canonical & custom links)",
        syntax: "glm depvar [indepvars] [if] [in] [, family(name) link(name) vce(...)]",
        manual_slug: "rglm",
    },
    HelpEntry {
        name: "qreg",
        aliases: &["rreg"],
        section: "[R] qreg / [R] rreg",
        summary: "Quantile regression (IRLS) and robust regression (Huber/biweight)",
        syntax: "qreg depvar [indepvars] [if] [in] [, quantile(#)]  |  rreg depvar [indepvars]",
        manual_slug: "rqreg",
    },
    HelpEntry {
        name: "sureg",
        aliases: &["mvreg"],
        section: "[R] sureg / [MV] mvreg",
        summary: "Seemingly unrelated regression (FGLS) and multivariate linear regression",
        syntax: "sureg (y1 x1) (y2 x2) [, isure]  |  mvreg y1 y2 = x1 x2",
        manual_slug: "rsureg",
    },
    // --- Time Series ---
    HelpEntry {
        name: "dfuller",
        aliases: &[],
        section: "[TS] dfuller",
        summary: "Augmented Dickey-Fuller unit-root test with MacKinnon approximate p-values",
        syntax: "dfuller varname [if] [in] [, lags(#) trend noconstant drift]",
        manual_slug: "tsdfuller",
    },
    HelpEntry {
        name: "pperron",
        aliases: &[],
        section: "[TS] pperron",
        summary: "Phillips-Perron unit-root test (Newey-West long-run variance, Z(rho), Z(t))",
        syntax: "pperron varname [if] [in] [, lags(#) trend noconstant]",
        manual_slug: "tspperron",
    },
    HelpEntry {
        name: "varsoc",
        aliases: &[],
        section: "[TS] varsoc",
        summary: "Lag-order selection statistics for vector autoregressions (LL, LR, FPE, AIC, HQIC, SBIC)",
        syntax: "varsoc varlist [if] [in] [, maxlag(#) lutstats]",
        manual_slug: "tsvarsoc",
    },
    HelpEntry {
        name: "var",
        aliases: &[],
        section: "[TS] var",
        summary: "Vector autoregressive (VAR) model estimation",
        syntax: "var depvarlist [if] [in] [, lags(numlist)]",
        manual_slug: "tsvar",
    },
    HelpEntry {
        name: "arima",
        aliases: &["arimasoc"],
        section: "[TS] arima / [TS] arimasoc",
        summary: "ARIMA, ARMAX, and autoregressive moving-average model estimation and lag selection",
        syntax: "arima depvar [indepvars] [if] [in] [, ar(numlist) ma(numlist) arima(p,d,q)]",
        manual_slug: "tsarima",
    },
    HelpEntry {
        name: "arch",
        aliases: &[],
        section: "[TS] arch",
        summary: "Autoregressive conditional heteroskedasticity (ARCH/GARCH) models",
        syntax: "arch depvar [indepvars] [if] [in] [, arch(numlist) garch(numlist) distribution(dist)]",
        manual_slug: "tsarch",
    },
    HelpEntry {
        name: "finreturns",
        aliases: &[],
        section: "[FIN] finreturns",
        summary: "Generate simple, log, annualized, and forward-differenced financial returns",
        syntax: "finreturns varlist [if] [in] [, simple[(...)] log[(...)] annual[(...)] logannual[(...)] ratio[(...)] fdiff[(...)] replace]",
        manual_slug: "finfinreturns",
    },
    HelpEntry {
        name: "finportfolio",
        aliases: &[],
        section: "[FIN] finportfolio",
        summary: "Construct equal-weight, minimum-variance, and maximum-Sharpe portfolios",
        syntax: "finportfolio {equal|fixed|minvariance|maxsharpe} varlist [if] [in] [, rfrate(var) target(#) noshort at(...) generate(newvar)]",
        manual_slug: "finfinportfolio",
    },
    HelpEntry {
        name: "finsummarize",
        aliases: &[],
        section: "[FIN] finsummarize",
        summary: "Summarize financial return statistics (mean, SD, Sharpe, Treynor, alpha, beta)",
        syntax: "finsummarize varlist [if] [in] [weight] [, rfrate(var) benchmark(var[, adjust]) statistics(stats) detail post vce(vcetype)]",
        manual_slug: "finfinsummarize",
    },
    HelpEntry {
        name: "finregress",
        aliases: &[],
        section: "[FIN] finregress",
        summary: "Asset pricing regressions: CAPM time-series and Fama-MacBeth two-pass models",
        syntax: "finregress capm depvars [= [indepvars]] [if] [in] [weight] [, rfrate(var) adjust[(varlist)] vce(vcetype)]  |  finregress fmb depvars = indepvars [if] [in] [, rfrate(var) adjust[(varlist)] gls shanken]",
        manual_slug: "finfinregresscapm",
    },
    HelpEntry {
        name: "finvalrisk",
        aliases: &[],
        section: "[FIN] finvalrisk",
        summary: "Value at risk (VaR) estimation via historical, normal, EWMA, ARIMA, and ARCH/GARCH",
        syntax: "finvalrisk varlist [if] [in] [, percentiles(numlist)|levels(numlist) model(arima|ewma|arch[, opts]) altdef]",
        manual_slug: "finfinvalrisk",
    },
    HelpEntry {
        name: "newey",
        aliases: &["prais"],
        section: "[TS] newey / [TS] prais",
        summary: "Newey-West HAC standard errors and Prais-Winsten / Cochrane-Orcutt AR(1) regression",
        syntax: "newey depvar [indepvars], lag(#)  |  prais depvar [indepvars] [, corc]",
        manual_slug: "tsnewey",
    },
    // --- Survival, Multivariate & Multiple Imputation ---
    HelpEntry {
        name: "stcox",
        aliases: &["stset", "sts"],
        section: "[ST] stcox / [ST] stset / [ST] sts test",
        summary: "Survival setup, Cox proportional hazards (Breslow/Efron), and log-rank/Wilcoxon/Tarone-Ware tests",
        syntax: "stset timevar, failure(failvar)  |  stcox indepvars [, breslow efron nohr]  |  sts test var",
        manual_slug: "ststcox",
    },
    HelpEntry {
        name: "factor",
        aliases: &["alpha"],
        section: "[MV] factor / [MV] alpha",
        summary: "Principal-component factor analysis (with predict scores) and Cronbach's alpha reliability",
        syntax: "factor varlist [, pcf factors(#) mineigen(#)]  |  alpha varlist [, std item gen(var)]",
        manual_slug: "mvfactor",
    },
    HelpEntry {
        name: "mi",
        aliases: &["mi set", "mi impute", "mi estimate"],
        section: "[MI] mi",
        summary: "Multiple imputation (wide/mlong/flong/flongsep, regress/pmm/truncreg/intreg/logit/ologit/mlogit/poisson/nbreg/mvn/monotone/chained/usermethod, Rubin's Rules, mi test/predict/ptrace)",
        syntax: "mi set|register|impute|estimate|passive|convert|extract|test|testtransform|predict|predictnl|ptrace|xeq|describe|query ...",
        manual_slug: "mimi",
    },
    // --- Postestimation & Resampling ---
    HelpEntry {
        name: "margins",
        aliases: &[],
        section: "[R] margins",
        summary: "Average & at-means marginal effects (dydx) and predictive margins with delta-method SEs",
        syntax: "margins [marginlist] [, dydx(varlist) at(...) atmeans]",
        manual_slug: "rmargins",
    },
    HelpEntry {
        name: "predict",
        aliases: &[],
        section: "[R] predict",
        summary: "Postestimation predictions (xb, pr/p/n/ir, residuals, outcome(#), factor scores)",
        syntax: "predict [type] newvar [if] [in] [, xb pr residuals outcome(#)]",
        manual_slug: "rpredict",
    },
    HelpEntry {
        name: "test",
        aliases: &["lincom", "nlcom", "testnl", "hausman"],
        section: "[R] test / [R] lincom / [R] nlcom",
        summary: "Linear/nonlinear Wald hypothesis tests, linear/delta-method combinations, and Hausman test",
        syntax: "test exp = exp  |  lincom exp  |  nlcom (name: exp)  |  testnl exp1 = exp2",
        manual_slug: "rtest",
    },
    HelpEntry {
        name: "estat",
        aliases: &[],
        section: "[R] estat",
        summary: "Postestimation diagnostics (hettest, vif, dwatson, bgodfrey, durbina, gof, icc)",
        syntax: "estat hettest|vif|dwatson|bgodfrey|durbina|gof|icc",
        manual_slug: "restat",
    },
    HelpEntry {
        name: "bootstrap",
        aliases: &["simulate", "statsby", "rolling", "bsample"],
        section: "[R] bootstrap / [R] simulate",
        summary: "Nonparametric/clustered/stratified bootstrap, Monte Carlo simulation, statsby, and rolling estimation",
        syntax: "bootstrap [exp_list], reps(#) [cluster(var) strata(var) seed(#)]: command",
        manual_slug: "rbootstrap",
    },
    // --- Summary, Tests & Graphics ---
    HelpEntry {
        name: "summarize",
        aliases: &["su", "sum", "summ"],
        section: "[R] summarize",
        summary: "Summary statistics (mean, SD, min, max, percentiles/skewness/kurtosis with detail)",
        syntax: "summarize [varlist] [if] [in] [weight] [, detail meanonly]",
        manual_slug: "rsummarize",
    },
    HelpEntry {
        name: "tabulate",
        aliases: &["ta", "tab"],
        section: "[R] tabulate",
        summary: "One-way and two-way frequency tables, Pearson chi2, generate() indicators, summarize()",
        syntax: "tabulate var1 [var2] [if] [in] [, missing chi2 generate(stub) summarize(var)]",
        manual_slug: "rtabulateoneway",
    },
    HelpEntry {
        name: "ttest",
        aliases: &["prtest", "ranksum", "signrank", "kwallis", "oneway", "sdtest", "robvar", "sktest", "swilk", "sfrancia", "ksmirnov"],
        section: "[R] ttest",
        summary: "Parametric and nonparametric hypothesis tests (t-test, proportion, Wilcoxon, Kruskal-Wallis, normality, variance)",
        syntax: "ttest var == #  |  ttest var, by(groupvar) [unequal welch]",
        manual_slug: "rttest",
    },
    HelpEntry {
        name: "histogram",
        aliases: &["hist"],
        section: "[R] histogram",
        summary: "Headless SVG histogram renderer (export via `graph export file.svg, replace` or `saving(file.svg, replace)`)",
        syntax: "histogram varname [if] [in] [, bin(#) frequency density percent fraction title(...) saving(file.svg, replace)]",
        manual_slug: "rhistogram",
    },
    HelpEntry {
        name: "twoway",
        aliases: &["tw", "scatter", "sc", "line", "tsline", "graph", "gr"],
        section: "[G-2] graph twoway",
        summary: "Headless SVG scatter, line, connected, bar, and time-series plots with `graph export file.svg, replace`",
        syntax: "twoway (scatter y x) (line y2 x), title(...)  |  graph export file.svg, replace",
        manual_slug: "g-2graphtwoway",
    },
    // --- Data Management ---
    HelpEntry {
        name: "generate",
        aliases: &["g", "ge", "gen", "replace"],
        section: "[D] generate",
        summary: "Create or modify variables (supports by/bysort, auto string inference/widening, running sum(), row-wise regexm/regexs)",
        syntax: "generate [type] newvar = exp [if] [in]  |  replace oldvar = exp [if] [in]",
        manual_slug: "dgenerate",
    },
    HelpEntry {
        name: "egen",
        aliases: &[],
        section: "[D] egen",
        summary: "Extensions to generate (mean, total, sum, sd, min, max, median, pctile, count, group, tag, rank, rowtotal, rowmean, ...)",
        syntax: "[by varlist:] egen [type] newvar = fcn(arguments) [if] [in] [, options]",
        manual_slug: "degen",
    },
    HelpEntry {
        name: "merge",
        aliases: &["append", "joinby"],
        section: "[D] merge",
        summary: "Merge datasets (1:1, m:1, 1:m, legacy merge with uniqusing/uniqmaster, keep/assert/update/replace)",
        syntax: "merge 1:1|m:1|1:m varlist using filename [, keep(...) assert(...) nogenerate]",
        manual_slug: "dmerge",
    },
    HelpEntry {
        name: "collapse",
        aliases: &["contract"],
        section: "[D] collapse",
        summary: "Make dataset of summary statistics (mean, sd, sum, count, median, min, max, first, last, by())",
        syntax: "collapse (stat) target=var ... [if] [in] [weight] [, by(varlist) fast]",
        manual_slug: "dcollapse",
    },
    HelpEntry {
        name: "reshape",
        aliases: &[],
        section: "[D] reshape",
        summary: "Convert data between wide and long panel layouts (numeric and string j())",
        syntax: "reshape wide|long stubnames, i(varlist) j(varname) [string]",
        manual_slug: "dreshape",
    },
    HelpEntry {
        name: "import",
        aliases: &["export", "insheet", "outsheet"],
        section: "[D] import",
        summary: "Import/export delimited CSV/TSV and Excel (.xlsx/.xls/.ods) files",
        syntax: "import delimited|excel filename [, clear]  |  export delimited / outsheet using filename [, replace]",
        manual_slug: "dimport",
    },
    HelpEntry {
        name: "frame",
        aliases: &["frames", "cwf", "pwf"],
        section: "[D] frames",
        summary: "Manage multiple datasets simultaneously in memory",
        syntax: "frame create|change|post|copy|drop|dir|reset ...  |  frame name: command",
        manual_slug: "dframes",
    },
    // --- Programming, Matrix & Mata ---
    HelpEntry {
        name: "program",
        aliases: &["syntax", "return", "ereturn", "sreturn"],
        section: "[P] program / [P] syntax",
        summary: "Define ado/do programs with Stata syntax parsing, r()/e()/s() stored results, and unmodified SSC package execution",
        syntax: "program define name [, rclass eclass sclass] ... end",
        manual_slug: "pprogram",
    },
    HelpEntry {
        name: "matrix",
        aliases: &["mat", "svmat"],
        section: "[P] matrix",
        summary: "Matrix algebra (J, I, diag, syminv, transpose, slicing, hcat/vcat, svmat, rownames/colnames)",
        syntax: "matrix [define] A = mat_exp  |  svmat A [, names(col)]",
        manual_slug: "pmatrix",
    },
    HelpEntry {
        name: "mata",
        aliases: &["mata:"],
        section: "[M-0] Mata",
        summary: "Embedded Mata matrix programming engine (st_data, st_matrix, cross, invsym, luinv, elementwise ops)",
        syntax: "mata: expr  |  mata ... end",
        manual_slug: "m-0intro",
    },
    HelpEntry {
        name: "filefilter",
        aliases: &["file"],
        section: "[D] filefilter / [P] file",
        summary: "Stream/pattern file filtering and text/binary file I/O",
        syntax: "filefilter oldfile newfile, from(pat) to(rep) [replace]  |  file open|read|write|close ...",
        manual_slug: "dfilefilter",
    },
    HelpEntry {
        name: "irt",
        aliases: &[],
        section: "[IRT] irt",
        summary: "Item response theory models (1pl, 2pl, 3pl, grm, nrm, pcm, gpcm, rsm, hybrid, group())",
        syntax: "irt model varlist [if] [in] [weight] [, group(var) cns(...) intpoints(#) ...]",
        manual_slug: "irtirt",
    },
    HelpEntry {
        name: "irtgraph",
        aliases: &[],
        section: "[IRT] irtgraph",
        summary: "IRT postestimation plots (icc, tcc, iif, tif) with SVG export",
        syntax: "irtgraph icc|tcc|iif|tif [varlist] [, options]",
        manual_slug: "irtirtgraphicc",
    },
    HelpEntry {
        name: "diflogistic",
        aliases: &[],
        section: "[IRT] diflogistic",
        summary: "Logistic regression test for uniform and nonuniform differential item functioning",
        syntax: "diflogistic varlist [if] [in], group(varname) [maxp(#) items(varlist) ...]",
        manual_slug: "irtdiflogistic",
    },
    HelpEntry {
        name: "difmh",
        aliases: &[],
        section: "[IRT] difmh",
        summary: "Mantel-Haenszel test for uniform differential item functioning",
        syntax: "difmh varlist [if] [in], group(varname) [noyates maxp(#) items(varlist) level(#) ...]",
        manual_slug: "irtdifmh",
    },
    HelpEntry {
        name: "log",
        aliases: &[],
        section: "[R] log",
        summary: "Echo session commands and output to a plain-text (or SMCL-banner) log file",
        syntax: "log [query [name|_all]] | log using file [, replace append text smcl name(n) nomsg msg] | log off|on|close [name|_all]",
        manual_slug: "rlog",
    },
    HelpEntry {
        name: "cmdlog",
        aliases: &[],
        section: "[R] log",
        summary: "Record only typed top-level commands to a plain-text file",
        syntax: "cmdlog [query] | cmdlog using file [, replace append] | cmdlog off|on|close",
        manual_slug: "rlog",
    },
    HelpEntry {
        name: "pca",
        aliases: &["pcamat"],
        section: "[MV] pca",
        summary: "Principal component analysis (correlation or covariance, optional Anderson/Girshick VCE)",
        syntax: "pca varlist [if] [in] [, correlation|covariance components(#) mineigen(#) vce(normal)]",
        manual_slug: "mvpca",
    },
    HelpEntry {
        name: "factor",
        aliases: &["factormat"],
        section: "[MV] factor",
        summary: "Factor analysis (pf, pcf, ipf, ml with Joreskog discrepancy)",
        syntax: "factor varlist [if] [in] [, pf|pcf|ipf|ml factors(#) mineigen(#) altdivisor]",
        manual_slug: "mvfactor",
    },
    HelpEntry {
        name: "rotate",
        aliases: &["rotatemat"],
        section: "[MV] rotate",
        summary: "Orthogonal and oblique rotation of factor/PCA loadings or matrices",
        syntax: "rotate [, varimax|quartimax|equamax|oblimin(#)|promax(#)|cf(#)|target(M) kaiser clear]",
        manual_slug: "mvrotate",
    },
    HelpEntry {
        name: "canon",
        aliases: &["cancor"],
        section: "[MV] canon",
        summary: "Canonical correlation analysis with sequential Wilks/Pillai/LH/Roy tests",
        syntax: "canon (varlist1) (varlist2) [if] [in] [, lc(#) first(#) stderr]",
        manual_slug: "mvcanon",
    },
    HelpEntry {
        name: "manova",
        aliases: &["manovatest"],
        section: "[MV] manova",
        summary: "Multivariate analysis of variance and covariance with nested error strata",
        syntax: "manova depvarlist = termlist [if] [in] [, noconstant]",
        manual_slug: "mvmanova",
    },
    HelpEntry {
        name: "procrustes",
        aliases: &[],
        section: "[MV] procrustes",
        summary: "Procrustes transformation (orthogonal, oblique, or unrestricted)",
        syntax: "procrustes (varlist_y) (varlist_x) [if] [in] [, orthogonal|oblique|unrestricted norho noconstant]",
        manual_slug: "mvprocrustes",
    },
    HelpEntry {
        name: "ca",
        aliases: &["camat"],
        section: "[MV] ca",
        summary: "Simple correspondence analysis with optional supplementary rows/columns",
        syntax: "ca rowspec colspec [if] [in] [weight] [, dimensions(#) normalize(opt) rowsupp(M) colsupp(M) plot]",
        manual_slug: "mvca",
    },
    HelpEntry {
        name: "mca",
        aliases: &[],
        section: "[MV] mca",
        summary: "Multiple and joint correspondence analysis (Burt, indicator, or JCA ALS)",
        syntax: "mca spec [if] [in] [weight] [, method(burt|indicator|joint) dimensions(#) normalize(standard|principal) noadjust plot]",
        manual_slug: "mvmca",
    },
    HelpEntry {
        name: "mds",
        aliases: &["mdslong", "mdsmat"],
        section: "[MV] mds",
        summary: "Multidimensional scaling (classical, modern SMACOF, and nonmetric isotonic)",
        syntax: "mds varlist [if] [in], id(varname) [method(classical|modern|nonmetric) loss(opt) transform(opt) dimension(#) noplot]",
        manual_slug: "mvmds",
    },
    HelpEntry {
        name: "cluster",
        aliases: &["clustermat"],
        section: "[MV] cluster",
        summary: "Hierarchical linkage, k-means/k-medians, stopping rules, dendrograms, and utilities",
        syntax: "cluster subcommand ...",
        manual_slug: "mvclusterlinkage",
    },
    HelpEntry {
        name: "discrim",
        aliases: &["candisc"],
        section: "[MV] discrim",
        summary: "Discriminant analysis (lda, qda, logistic, knn, and canonical discriminant analysis)",
        syntax: "discrim lda|qda|logistic|knn varlist [if] [in], group(varname) [priors(opt) ties(opt) lootable notable]",
        manual_slug: "mvdiscrimlda",
    },
    HelpEntry {
        name: "mvtest",
        aliases: &["hotelling"],
        section: "[MV] mvtest",
        summary: "Multivariate tests of means, covariances, correlations, and normality",
        syntax: "mvtest means|covariances|correlations|normality varlist [if] [in] [, options]",
        manual_slug: "mvmvtestmeans",
    },
    HelpEntry {
        name: "alpha",
        aliases: &[],
        section: "[MV] alpha",
        summary: "Compute interitem correlations/covariances and Cronbach's alpha",
        syntax: "alpha varlist [if] [in] [, std item asis generate(newvar)]",
        manual_slug: "mvalpha",
    },
    HelpEntry {
        name: "screeplot",
        aliases: &["scree", "loadingplot", "scoreplot", "biplot", "cabiplot", "caprojection", "mcaplot", "mcaprojection", "mdsconfig", "mdsshepard", "procoverlay"],
        section: "[MV] screeplot",
        summary: "Multivariate postestimation plots rendered as headless SVG",
        syntax: "screeplot [matname] [, mean neigen(#) saving(file[, replace]) name(gname)]",
        manual_slug: "mvscreeplot",
    },
];

pub fn lookup(topic: &str) -> Option<&'static HelpEntry> {
    let key = topic.trim().trim_end_matches(':').to_ascii_lowercase();
    if key.is_empty() {
        return None;
    }
    HELP_ENTRIES
        .iter()
        .find(|entry| entry.name == key || entry.aliases.contains(&key.as_str()))
}

pub fn manual_url_for(topic: &str) -> String {
    if let Some(entry) = lookup(topic) {
        format!("https://www.stata.com/manuals/{}.pdf", entry.manual_slug)
    } else {
        format!("https://www.stata.com/help.cgi?{}", topic.trim())
    }
}

pub fn all_topic_names() -> Vec<&'static str> {
    let mut names: Vec<&'static str> = HELP_ENTRIES.iter().map(|e| e.name).collect();
    names.sort();
    names.dedup();
    names
}

/// Canonical subcommand lists shared by REPL tab completion and `errors::subcommand_err`.
pub fn subcommands_for(cmd: &str) -> Option<&'static [&'static str]> {
    match cmd.trim().to_ascii_lowercase().as_str() {
        "estat" => Some(&[
            "bgodfrey", "classification", "dualci", "durbina", "dwatson", "elasticities",
            "endogenous", "endogeffects", "firststage", "gof", "hettest", "ic", "icc", "lroc",
            "lsens", "nproc", "overid", "predict", "se", "summarize", "vce", "vif",
        ]),
        "frame" | "frames" => Some(&[
            "change", "copy", "create", "cwf", "describe", "dir", "drop", "list", "mkf", "modify",
            "post", "put", "putlabel", "pwf", "rename", "reset", "save", "use",
        ]),
        "frlink" => Some(&["1:1", "m:1"]),
        "label" | "lab" | "la" => Some(&[
            "copy", "data", "define", "dir", "drop", "language", "list", "rename", "save",
            "values", "variable",
        ]),
        "mi" => Some(&[
            "add", "append", "cmset", "convert", "copy", "describe", "erase", "estimate",
            "expand", "export", "extract", "fvset", "import", "impute", "merge", "misstable",
            "passive", "predict", "predictnl", "ptrace", "query", "register", "rename",
            "replace0", "reset", "reshape", "select", "set", "st", "stjoin", "streset",
            "stset", "stsplit", "svyset", "test", "testtransform", "tsset", "unregister",
            "unset", "update", "varying", "xeq", "xtset",
        ]),
        "ml" => Some(&[
            "check", "clear", "count", "display", "graph", "init", "maximize", "model", "plot",
            "query", "report", "search", "trace",
        ]),
        "estimates" | "esti" | "est" => Some(&[
            "change", "clear", "describe", "dir", "drop", "hold", "notes", "query", "replay",
            "restore", "save", "stats", "store", "table", "title", "unhold", "use",
        ]),
        "duplicates" => Some(&["drop", "examples", "list", "report", "tag"]),
        "reshape" => Some(&["long", "wide"]),
        "cluster" => Some(&[
            "average", "centroid", "complete", "delete", "dendrogram", "dir", "drop",
            "generate", "kmeans", "kmedians", "list", "measures", "median", "note", "notes",
            "parsedistance", "query", "rename", "renamevar", "set", "single", "stop", "tree",
            "use", "ward", "waverage",
        ]),
        "fvset" => Some(&["base", "clear", "design", "report"]),
        "npregress" => Some(&["kernel", "series"]),
        "finportfolio" => Some(&["equal", "fixed", "maxsharpe", "minvariance"]),
        "finregress" => Some(&["capm", "fmb"]),
        "collect" => Some(&[
            "addtags", "clear", "combine", "composite", "copy", "create", "dims", "dir", "drop",
            "export", "fromframe", "get", "keep", "label", "layout", "levelsof", "notes",
            "preview", "query", "recode", "remap", "rename", "save", "set", "stars", "style",
            "title", "unget", "use",
        ]),
        "import" => Some(&["dbase", "delimited", "excel", "sasxport5"]),
        "export" => Some(&["delimited", "excel"]),
        "graph" | "gr" => Some(&[
            "combine", "describe", "dir", "display", "drop", "export", "query", "rename", "save",
            "use",
        ]),
        "set" => Some(&[
            "cformat", "checksum", "collect", "dp", "emptycells", "fvlabel", "fvwrap", "fvwrapon",
            "graphics", "level", "linesize", "logmsg", "logtype", "matafavor", "matadebug", "matalnum", "mataoptimize",
            "matastrict", "matsize", "maxiter", "mem", "more", "niceness", "obs", "pagesize",
            "pformat", "processors", "rmsg", "rng", "rngstate", "rngstream", "scheme", "seed",
            "sformat", "showbaselevels", "showemptycells", "showomitted", "sortseed", "trace",
            "type", "varabbrev",
        ]),
        "clear" => Some(&[
            "all", "frames", "label", "mata", "matrix", "programs", "results", "rngstream",
        ]),
        "confirm" | "confir" | "confi" | "conf" | "con" => Some(&[
            "existence", "file", "frame", "int", "integer", "matrix", "name", "new", "number",
            "numeric", "scalar", "str", "string", "variable",
        ]),
        "macro" | "mac" => Some(&["dir", "drop", "list", "shift"]),
        "matrix" | "mat" => Some(&[
            "accumulate", "coleq", "colnames", "define", "dir", "drop", "eigenvalues", "input",
            "list", "rename", "roweq", "rownames", "score", "svd", "symeigen", "vecaccum",
        ]),
        "program" | "prog" => Some(&["define", "dir", "drop", "list"]),
        "return" | "ret" | "ereturn" | "eret" | "sreturn" | "sret" => {
            Some(&["add", "clear", "display", "list", "local", "matrix", "post", "scalar"])
        }
        "_return" => Some(&["drop", "hold", "restore"]),
        "datasignature" | "datasig" => Some(&["clear", "confirm", "report", "set"]),
        "misstable" => Some(&["nested", "patterns", "summarize", "tree"]),
        "file" => Some(&["close", "open", "read", "seek", "write"]),
        "putexcel" => Some(&["clear", "close", "describe", "save", "set"]),
        "transmap" => Some(&["define", "query"]),
        "translator" => Some(&["query", "reset", "set"]),
        "printer" => Some(&["define", "query"]),
        "timer" => Some(&["clear", "list", "off", "on"]),
        "notes" | "note" => Some(&["drop", "list", "renumber", "replace", "search"]),
        "snapshot" => Some(&["erase", "label", "list", "restore", "save"]),
        "bcal" => Some(&["check", "create", "describe", "dir", "load", "webcopy"]),
        "vl" => Some(&[
            "clear", "create", "dir", "drop", "label", "list", "modify", "move", "rebuild", "set",
            "substitute",
        ]),
        "fralias" => Some(&["add", "describe"]),
        "power" => Some(&["onemean", "oneproportion", "twomeans", "twoproportions"]),
        "teffects" => Some(&["aipw", "ipw", "ipwra", "nnmatch", "psmatch", "ra"]),
        "sts" => Some(&["generate", "graph", "list", "test"]),
        "log" => Some(&["close", "off", "on", "query", "using"]),
        "cmdlog" => Some(&["close", "off", "on", "query", "using"]),
        "adopath" => Some(&["+", "++", "-", "describe"]),
        _ => None,
    }
}

pub fn format_list() -> String {
    let mut out = String::from("Built-in Dodo help topics (run `dodo help <topic>` for syntax & manual URL):\n\n");
    for entry in HELP_ENTRIES {
        let alias_note = if entry.aliases.is_empty() {
            String::new()
        } else {
            format!(" ({})", entry.aliases.join(", "))
        };
        out.push_str(&format!(
            "  {:<12} {:<26} {}{}\n",
            entry.name, entry.section, entry.summary, alias_note
        ));
    }
    out.push_str(&format!(
        "\nTotal: {} documented topics. Full command list: docs/implemented.md",
        HELP_ENTRIES.len()
    ));
    out
}

pub fn format_search(query: &str) -> String {
    let q = query.trim().to_ascii_lowercase();
    if q.is_empty() {
        return format_list();
    }
    let matches: Vec<&HelpEntry> = HELP_ENTRIES
        .iter()
        .filter(|e| {
            e.name.to_ascii_lowercase().contains(&q)
                || e.section.to_ascii_lowercase().contains(&q)
                || e.summary.to_ascii_lowercase().contains(&q)
                || e.syntax.to_ascii_lowercase().contains(&q)
                || e.aliases
                    .iter()
                    .any(|a| a.to_ascii_lowercase().contains(&q))
        })
        .collect();
    if matches.is_empty() {
        let mut msg = format!("No built-in help entries matched '{query}'.");
        let suggestions = suggest_topics(&q, 5);
        if !suggestions.is_empty() {
            msg.push_str(&format!("\nDid you mean: {}?", suggestions.join(", ")));
        }
        return msg;
    }
    let mut out = format!("Help entries matching '{query}':\n\n");
    for e in matches {
        out.push_str(&format!(
            "  {:<12} {:<26} {}\n    {}\n",
            e.name, e.section, e.summary, e.syntax
        ));
    }
    out.trim_end().to_string()
}

pub fn edit_distance(a: &str, b: &str) -> usize {
    let a_chars: Vec<char> = a.chars().collect();
    let b_chars: Vec<char> = b.chars().collect();
    let m = a_chars.len();
    let n = b_chars.len();
    if m == 0 {
        return n;
    }
    if n == 0 {
        return m;
    }
    let mut prev: Vec<usize> = (0..=n).collect();
    let mut curr = vec![0usize; n + 1];
    for i in 1..=m {
        curr[0] = i;
        for j in 1..=n {
            let cost = usize::from(a_chars[i - 1] != b_chars[j - 1]);
            curr[j] = (prev[j] + 1)
                .min(curr[j - 1] + 1)
                .min(prev[j - 1] + cost);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev[n]
}

pub fn suggest_topics(query: &str, max_suggestions: usize) -> Vec<&'static str> {
    let q = query.trim().trim_end_matches(':').to_ascii_lowercase();
    if q.is_empty() {
        return Vec::new();
    }
    let max_dist = match q.len() {
        0..=2 => 1,
        3..=5 => 2,
        _ => 3,
    };
    let mut scored: Vec<(usize, &'static str)> = HELP_ENTRIES
        .iter()
        .filter_map(|e| {
            let mut best = edit_distance(&q, e.name);
            for alias in e.aliases {
                best = best.min(edit_distance(&q, alias));
            }
            if e.name.starts_with(&q) || e.name.contains(&q) {
                best = best.min(1);
            }
            (best <= max_dist).then_some((best, e.name))
        })
        .collect();
    scored.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(b.1)));
    scored.dedup_by(|a, b| a.1 == b.1);
    scored
        .into_iter()
        .take(max_suggestions)
        .map(|(_, name)| name)
        .collect()
}

pub fn format_help(topic: &str) -> String {
    let clean = topic.trim();
    let help_cgi = format!("https://www.stata.com/help.cgi?{clean}");
    if let Some(entry) = lookup(clean) {
        let manual_pdf = format!("https://www.stata.com/manuals/{}.pdf", entry.manual_slug);
        format!(
            "{}  ({})\n  {}\n\n  Syntax in Dodo:\n    {}\n\n  Stata 19 manual (PDF): {manual_pdf}\n  Stata web help:        {help_cgi}\n  Tip: pass `--open` to open the manual page in your browser.",
            entry.name, entry.section, entry.summary, entry.syntax
        )
    } else {
        let suggestions = suggest_topics(clean, 5);
        let did_you_mean = if suggestions.is_empty() {
            String::new()
        } else {
            format!("\n  Did you mean: {}?\n", suggestions.join(", "))
        };
        format!(
            "No built-in Dodo help entry for '{clean}'.{did_you_mean}\n  Stata web help: {help_cgi}\n  Full command list: docs/implemented.md\n  Tip: pass `--open` to open the Stata web help page in your browser."
        )
    }
}

pub fn open_in_browser(url: &str) -> Result<(), String> {
    #[cfg(target_os = "macos")]
    let mut cmd = {
        let mut c = Command::new("open");
        c.arg(url);
        c
    };
    #[cfg(target_os = "windows")]
    let mut cmd = {
        let mut c = Command::new("cmd");
        c.args(["/C", "start", "", url]);
        c
    };
    #[cfg(all(unix, not(target_os = "macos")))]
    let mut cmd = {
        let mut c = Command::new("xdg-open");
        c.arg(url);
        c
    };

    cmd.spawn()
        .map(|_| ())
        .map_err(|err| format!("could not launch browser for {url}: {err}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_known_commands_and_aliases() {
        assert_eq!(lookup("xtreg").unwrap().manual_slug, "xtxtreg");
        assert_eq!(lookup("reg").unwrap().name, "regress");
        assert_eq!(lookup("teffects").unwrap().manual_slug, "causalteffects");
        assert_eq!(lookup("svy:").unwrap().manual_slug, "svysvy");
        assert_eq!(
            manual_url_for("xtreg"),
            "https://www.stata.com/manuals/xtxtreg.pdf"
        );
        assert_eq!(
            manual_url_for("someunknowncmd"),
            "https://www.stata.com/help.cgi?someunknowncmd"
        );
    }
}
