{smcl}
{* *! version 1.0.10 15oct2026}{...}
{vieweralsosee "[R] summarize" "help summarize"}{...}
{viewerjumpto "Syntax" "ineqrif##syntax"}{...}
{viewerjumpto "Description" "ineqrif##description"}{...}
{viewerjumpto "Inequality measures" "ineqrif##measures"}{...}
{viewerjumpto "Options" "ineqrif##options"}{...}
{viewerjumpto "Stored results" "ineqrif##results"}{...}
{viewerjumpto "Examples" "ineqrif##examples"}{...}
{viewerjumpto "Remarks" "ineqrif##remarks"}{...}

{title:Title}

{phang}
{bf:ineqrif} {hline 2} Recentered influence-function inequality statistics (Gini, GE, Theil, Atkinson, MLD, variance, S-Gini, and more)

{marker syntax}{title:Syntax}

{p 8 17 2}
{cmd:ineqrif} {it:varname} {ifin} [{it:weight}]
{cmd:,} [{opt stat:istics(spec)}] [{opt v(#)}] [{opt rif(varlist)} {opt gen:erate(varlist)} {opt lev:el(#)} {opt noheader} {opt notable} {cmd:*}]

{p 8 17 2}
where {it:weight} may be

{p 12 17 2}
{cmd:[aweight=}{it:exp}{cmd:]} {cmd:[fweight=}{it:exp}{cmd:]} {cmd:[iweight=}{it:exp}{cmd:]} or {cmd:[pweight=}{it:exp}{cmd:]}

{pstd}
Abbreviations such as {cmd:[aw=...]}, {cmd:[fw=...]}, {cmd:[iw=...]}, and {cmd:[pw=...]} also work.

{marker description}{title:Description}

{pstd}
{cmd:ineqrif} computes a variety of inequality statistics using recentered influence functions (RIFs).  A RIF is the influence function plus the statistic itself, and averaging the RIF yields the statistic.  By using RIFs, {cmd:ineqrif} provides both point estimates and analytic standard errors for a suite of popular inequality measures.

{pstd}
The command supports unweighted analyses and basic weighted analyses via {cmd:aweights}, {cmd:fweights}, {cmd:iweights}, or {cmd:pweights}.  Weighted estimators use the weighted empirical distribution.  For the S-Gini, analytic standard errors are computed from a weighted variance of the recentered influence function combined with a Kish effective sample size.

{pstd}
You may request multiple inequality measures simultaneously by listing them in the {cmd:statistics()} option.  When multiple measures are requested, they should be separated by spaces.  To save the recentered influence functions for each measure, supply one or more variable names via {cmd:rif()} or {cmd:generate()}.  The number of variable names must match the number of measures requested.

{pstd}
The S-Gini ({cmd:sgini}) cannot be combined with other measures in the same call.  For {cmd:v = 1}, the relative S-Gini is identically zero and its analytic standard error is zero.  Analytic linearization for {cmd:0 < v < 1} is not implemented; use resampling methods instead.

{marker measures}{title:Inequality measures}

{pstd}
The following inequality measures are available via the {cmd:statistics()} option.  Unless stated otherwise, optional parameters appear in parentheses.  The default measure is {cmd:statistics(sgini)}.

{synoptset 20 tabbed}{...}
{synopt:{cmd:hoover}}
Hoover (Robin Hood) index: sum of absolute deviations from the mean divided by twice the mean; also known as the Ricci–Schütz or Pietra index{p_end}

{synopt:{cmd:gini[(df)]}}
Gini coefficient; {it:df} applies a small-sample adjustment.  The default is {cmd:df=0}.  Specify {cmd:agini} to obtain the absolute Gini coefficient (multiplied by the mean){p_end}

{synopt:{cmd:mld}}
Mean log deviation; equal to {cmd:ge(0)} (generalized entropy with parameter 0){p_end}

{synopt:{cmd:theil[(nozero)]}}
Theil index (generalized entropy with parameter 1).  The argument {cmd:nozero} controls the treatment of zero outcomes.  The default excludes zeros; specify {cmd:theil(0)} to include zeros{p_end}

{synopt:{cmd:ge[(alpha)]}}
Generalized entropy measure (Shorrocks 1980) with parameter {it:alpha}.  The default is {it:alpha}=1 (equivalent to the Theil index).  Use {cmd:ge(0)} for the mean log deviation and {cmd:ge(2)} for half the squared coefficient of variation{p_end}

{synopt:{cmd:atkinson[(epsilon)]}}
Atkinson index with parameter {it:epsilon} ≥ 0.  The default is {it:epsilon}=1.  Higher values of {it:epsilon} place more weight on differences at the lower end of the distribution{p_end}

{synopt:{cmd:cv[(df)]}}
Coefficient of variation; {it:df} specifies the degrees of freedom used in the variance.  The default is {cmd:df=1}.  Setting {cmd:df=0} yields {cmd:cv(0) = sqrt(2 × ge(2))}{p_end}

{synopt:{cmd:lvar[(df)]}}
Logarithmic variance; {it:df} specifies the degrees of freedom.  The default is {cmd:df=1}{p_end}

{synopt:{cmd:vlog[(df)]}}
Variance of the logarithm; the default is {cmd:df=1}{p_end}

{synopt:{cmd:sdlog[(df)]}}
Standard deviation of the logarithm; the default is {cmd:df=1}{p_end}

{synopt:{cmd:top[(p)]}}
Outcome share of the top {it:p} percent of the distribution.  The default is {it:p}=10, corresponding to the share received by the richest decile{p_end}

{synopt:{cmd:bottom[(p)]}}
Outcome share of the bottom {it:p} percent of the distribution.  The default is {it:p}=40, corresponding to the share received by the poorest two quintiles{p_end}

{synopt:{cmd:mid[(p1,p2)]}}
Outcome share of the distribution between percentiles {it:p1} and {it:p2}.  The default is {cmd:mid(40,90)}, corresponding to the share received by the middle 40–90 percent{p_end}

{synopt:{cmd:palma}}
Palma ratio: ratio of the share of the top 10 percent to the share of the bottom 40 percent.  Equal to {cmd:top(10)}/{cmd:bottom(40)} or {cmd:sratio(40,90)}{p_end}

{synopt:{cmd:qratio[(p1,p2)]}}
Quantile ratio {it:q(p2)/q(p1)}; the default is {cmd:qratio(10,90)}, the 90th percentile divided by the 10th percentile{p_end}

{synopt:{cmd:sratio[(l1,u1,l2,u2)]}}
Percentile share ratio: share of the interval [l2,u2] divided by the share of the interval [l1,u1].  The default is {cmd:sratio(0,10,90,100)}, equivalent to the Palma ratio.  A shorter form {cmd:sratio(u1,u2)} uses {it:l1}=0 and {it:l2}=100–{it:u1}{p_end}

{synopt:{cmd:lorenz[(p)]}}
Lorenz ordinate at percentile {it:p} in [0,100].  Optional prefixes modify the type: no prefix for the relative Lorenz curve; {cmd:g} for generalized Lorenz (scaled by the mean); {cmd:t} for total Lorenz (scaled by the sum); {cmd:a} for absolute Lorenz (scaled by the population); {cmd:e} for the equality gap (1 – Lorenz){p_end}

{synopt:{cmd:share[(p1,p2)]}}
Percentile share between {it:p1} and {it:p2}.  Optional prefixes modify the type: no prefix for relative shares; {cmd:d} for density shares (share per unit percentile); {cmd:g} for generalized shares (scaled by the mean); {cmd:t} for total shares (scaled by the sum); {cmd:a} for average shares (scaled by the population){p_end}

{synopt:{cmd:sgini[(v)]}}
Relative S-Gini index with parameter {it:v}>0; default {it:v}=2.  For {it:v}=1, the relative S-Gini is zero.  Analytic linearization is implemented for {it:v}=1 and {it:v}>1{p_end}

{synoptline}

{pstd}
To specify multiple measures, list them separated by spaces inside {cmd:statistics()}.  For measures that accept parameters, supply parameters in parentheses.  For example, {cmd:statistics(gini ge(2) top(5))} requests the Gini coefficient, generalized entropy with {it:alpha}=2, and the share of the top 5 percent.

{marker options}{title:Options}

{phang}
{opt statistics(spec)} specifies one or more inequality measures to compute.  If omitted, the default is {cmd:statistics(sgini)}.  Measures may appear with optional parameters as described above.  List multiple measures separated by spaces.  The S-Gini measure may not be combined with other measures.

{phang}
{opt v(#)} sets the S-Gini parameter when {cmd:statistics(sgini)} is requested.  You may also specify the parameter within the statistics option, for example {cmd:statistics(sgini(3.5))}.  The parameter must be strictly positive.  For {cmd:v=1}, the relative S-Gini is zero; for {cmd:0 < v < 1} analytic linearization is not implemented.

{phang}
{opt rif(varlist)} specifies one or more new variables to receive the recentered influence functions for the requested measures.  When multiple measures are requested, the number of names in {it:varlist} must equal the number of measures.  Only one of {cmd:rif()} or {cmd:generate()} may be specified.

{phang}
{opt generate(varlist)} is a synonym for {cmd:rif()}.  Only one of {cmd:rif()} or {cmd:generate()} may be specified.

{phang}
{opt level(#)} sets the confidence level, in percent, for confidence intervals reported by {cmd:ereturn display}.  The default is {cmd:level(95)}.

{phang}
{opt noheader} suppresses the header lines of the output; {opt notable} suppresses the estimation table.

{phang}
{cmd:*} represents any additional options passed to the underlying estimation routine for non–S-Gini measures.  Additional options are not allowed when {cmd:statistics(sgini)} is specified.

{marker results}{title:Stored results}

{pstd}
When {cmd:statistics(sgini)} is specified, {cmd:ineqrif} returns the following in {cmd:e()}:

{synoptset 20 tabbed}{...}
{synopt:{cmd:e(N)}}number of observations used{p_end}
{synopt:{cmd:e(sum_w)}}sum of weights{p_end}
{synopt:{cmd:e(neff)}}effective sample size used for standard errors{p_end}
{synopt:{cmd:e(mean)}}weighted mean of {it:varname}{p_end}
{synopt:{cmd:e(sgini)}}relative S-Gini estimate{p_end}
{synopt:{cmd:e(abs_sgini)}}absolute S-Gini (weighted mean × relative S-Gini){p_end}
{synopt:{cmd:e(v)}}value of {cmd:v()}{p_end}
{synopt:{cmd:e(level)}}confidence level{p_end}
{synopt:{cmd:e(se)}}analytic standard error of relative S-Gini{p_end}
{synopt:{cmd:e(wtype)}}weight type, if any{p_end}
{synopt:{cmd:e(wexp)}}weight expression, if any{p_end}
{synopt:{cmd:e(ineqrif_rif)}}name(s) of generated RIF variable(s), if any{p_end}
{synopt:{cmd:e(ineqrif_stats)}}list of statistics requested{p_end}
{synopt:{cmd:e(cmd)}}{cmd:ineqrif}{p_end}
{synopt:{cmd:e(cmd2)}}{cmd:ineqrif}{p_end}
{synopt:{cmd:e(subcmd)}}{cmd:sgini}, when applicable{p_end}
{synopt:{cmd:e(stat)}}primary statistic name{p_end}
{synopt:{cmd:e(vcetype)}}{cmd:Analytic}{p_end}
{synoptline}

{pstd}
When measures other than {cmd:sgini} are specified, {cmd:ineqrif} returns the usual eclass results: coefficient vector {cmd:e(b)}, variance–covariance matrix {cmd:e(V)}, and associated macros.  It also sets {cmd:e(cmd2)} to {cmd:ineqrif} and records the list of requested measures in {cmd:e(ineqrif_stats)}.  If recentered influence functions were saved, their variable names are returned in {cmd:e(ineqrif_rif)}.

{pstd}
Measures other than {cmd:sgini} require the community-contributed {cmd:dstat} package and its {cmd:moremata} dependency.  Install or update them with {cmd:ssc install moremata, replace} followed by {cmd:ssc install dstat, replace}.

{marker examples}{title:Examples}

{phang2}{cmd:. sysuse auto, clear}

{phang2}{cmd:. * default: S-Gini with v = 2}

{phang2}{cmd:. ineqrif price}

{phang2}{cmd:. * request Gini, Theil, and top-10 share}

{phang2}{cmd:. ineqrif price, statistics(gini theil top(10)) rif(rif_g rif_t rif_top)}

{phang2}{cmd:. * compute generalized entropy with alpha=2 and Atkinson with epsilon=0.5}

{phang2}{cmd:. ineqrif price [pw=weight], statistics(ge(2) atkinson(0.5)) generate(rif_ge rif_atk)}

{phang2}{cmd:. * obtain the Palma ratio and qratio(20,80)}

{phang2}{cmd:. ineqrif price, statistics(palma qratio(20,80))}

{phang2}{cmd:. return list}

{marker remarks}{title:Remarks}

{pstd}
{cmd:ineqrif} generalizes the recentered influence-function approach for inequality measurement.  It includes a custom analytic linearization for the relative S-Gini index and a broad set of other inequality measures.  For measures not covered by analytic linearization (for example, S-Gini with {cmd:0 < v < 1}), users should employ resampling methods such as the bootstrap or jackknife for variance estimation.

{pstd}
When weights are used, point estimates are computed from the weighted empirical distribution.  Standard errors for the S-Gini rely on a Kish effective sample size, which provides a practical approximation but does not account for complex survey design.  For design-based inference, resampling methods are recommended.

{pstd}
Because multiple measures may be computed in one call, {cmd:ineqrif} is a convenient tool for generating a suite of inequality indices and their corresponding RIFs for use in regression-based decomposition or distributional analysis.

{title:Authors}

{pstd}
Marko Ledić (mledic@eizg.hr), Ivica Rubil (irubil@eizg.hr), and Ivica Urban (ivica.urban@ijf.hr)
