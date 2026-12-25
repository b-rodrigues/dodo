{smcl}
{* *! version 1.0.0  13mar2026}{...}
{viewerjumpto "Disclaimer" "contdid##disclaimer"}{...}
{viewerjumpto "Syntax" "contdid##syntax"}{...}
{viewerjumpto "Description" "contdid##description"}{...}
{viewerjumpto "Options" "contdid##options"}{...}
{viewerjumpto "Stored results" "contdid##results"}{...}
{viewerjumpto "Post-estimation commands" "contdid##postestimation"}{...}
{viewerjumpto "Examples" "contdid##examples"}{...}
{viewerjumpto "References" "contdid##references"}{...}
{viewerjumpto "Author" "contdid##author"}{...}
{title:Title}

{p2colset 5 18 20 2}{...}
{p2col:{bf:contdid} {hline 2}}Continuous Treatment Difference-in-Differences{p_end}
{p2colreset}{...}


{marker disclaimer}{...}
{title:Disclaimer}

{pstd}
{bf:IMPORTANT:} This is an {bf:UNOFFICIAL} Stata translation of the R package
{browse "https://github.com/bcallaway11/contdid":contdid} by Callaway,
Goodman-Bacon, and Sant'Anna (2024). This package is {bf:NOT} authored by or
endorsed by the original authors.

{pstd}
The R-to-Stata translation was done with the assistance of Claude (Anthropic AI).

{pstd}
Users should verify results against the official R package and report any
discrepancies. The official R implementation is available at:
{browse "https://github.com/bcallaway11/contdid"}


{marker syntax}{...}
{title:Syntax}

{pstd}
{bf:Main estimation command}

{p 8 16 2}
{cmd:contdid} {it:depvar}{cmd:,}
{cmdab:d:ose(}{it:varname}{cmd:)}
{cmdab:t:ime(}{it:varname}{cmd:)}
{cmdab:i:d(}{it:varname}{cmd:)}
[{cmdab:g:roup(}{it:varname}{cmd:)}
{cmdab:deg:ree(}{it:#}{cmd:)}
{cmdab:nk:nots(}{it:#}{cmd:)}
{cmdab:bi:ters(}{it:#}{cmd:)}
{cmdab:bas:eperiod(}{it:#}{cmd:)}
{cmdab:nd:vals(}{it:#}{cmd:)}
{cmdab:alp:ha(}{it:#}{cmd:)}
{cmdab:nocomp:arison}
{cmdab:compp:ctile(}{it:#}{cmd:)}]

{pstd}
{bf:ATT dose-response plot}

{p 8 16 2}
{cmd:contdid_plot_att}
[{cmd:,}
{cmdab:ti:tle(}{it:string}{cmd:)}
{cmdab:sav:ing(}{it:filename}{cmd:)}
{cmdab:sch:eme(}{it:schemename}{cmd:)}
{cmdab:lc:olor(}{it:colorstyle}{cmd:)}
{cmdab:lw:idth(}{it:linewidthstyle}{cmd:)}
{cmdab:lp:attern(}{it:linepatternstyle}{cmd:)}
{cmdab:cic:olor(}{it:colorstyle}{cmd:)}
{cmdab:ubc:olor(}{it:colorstyle}{cmd:)}
{cmdab:cit:ype(}{it:string}{cmd:)}
{cmdab:nou:band}
{cmdab:noci}
{cmdab:xt:itle(}{it:string}{cmd:)}
{cmdab:yt:itle(}{it:string}{cmd:)}
{cmdab:yl:ine(}{it:string}{cmd:)}
{cmdab:noy:line}
{cmdab:leg:end(}{it:string}{cmd:)}
{cmdab:gr:aphopts(}{it:string}{cmd:)}]

{pstd}
{bf:ACRT dose-response plot}

{p 8 16 2}
{cmd:contdid_plot_acrt}
[{cmd:,} {it:same options as contdid_plot_att}]

{pstd}
{bf:Event study plot}

{p 8 16 2}
{cmd:contdid_plot_es}
[{cmd:,}
{cmdab:att}
{cmdab:acrt}
{cmdab:ti:tle(}{it:string}{cmd:)}
{cmdab:sav:ing(}{it:filename}{cmd:)}
{cmdab:sch:eme(}{it:schemename}{cmd:)}
{cmdab:mc:olor(}{it:colorstyle}{cmd:)}
{cmdab:ms:ymbol(}{it:symbolstyle}{cmd:)}
{cmdab:msi:ze(}{it:markersizestyle}{cmd:)}
{cmdab:cic:olor(}{it:colorstyle}{cmd:)}
{cmdab:ciw:idth(}{it:linewidthstyle}{cmd:)}
{cmdab:xt:itle(}{it:string}{cmd:)}
{cmdab:yt:itle(}{it:string}{cmd:)}
{cmdab:noy:line}
{cmdab:nox:line}
{cmdab:leg:end(}{it:string}{cmd:)}
{cmdab:gr:aphopts(}{it:string}{cmd:)}]

{pstd}
{bf:Export results to datasets}

{p 8 16 2}
{cmd:contdid_export}{cmd:,}
{cmdab:pre:fix(}{it:string}{cmd:)}
[{cmdab:re:place}]

{pstd}
{bf:Simulate data}

{p 8 16 2}
{cmd:contdid_simulate}{cmd:,}
{cmdab:n(}{it:#}{cmd:)}
[{cmdab:tm:in(}{it:#}{cmd:)}
{cmdab:tma:x(}{it:#}{cmd:)}
{cmdab:gv:al(}{it:#}{cmd:)}
{cmdab:sh:are_treated(}{it:#}{cmd:)}
{cmdab:dose_l:inear(}{it:#}{cmd:)}
{cmdab:dose_q:uadratic(}{it:#}{cmd:)}
{cmdab:se:ed(}{it:#}{cmd:)}]


{marker description}{...}
{title:Description}

{pstd}
{cmd:contdid} implements the continuous treatment difference-in-differences
estimator proposed by Callaway, Goodman-Bacon, and Sant'Anna (2024). The
estimator recovers the Average Treatment Effect on the Treated as a function
of dose, ATT(d), and the Average Causal Response on the Treated, ACRT(d),
using B-spline regression on first-differenced outcomes.

{pstd}
The method uses a multiplier bootstrap for inference, producing both pointwise
confidence intervals and uniform confidence bands (sup-t bands).

{pstd}
The data must be a balanced panel with variables for the outcome, treatment
dose, time period, and unit identifier. A group variable indicates treatment
cohort timing (0 for never-treated).


{marker options}{...}
{title:Options for contdid}

{dlgtab:Required}

{phang}
{opt dose(varname)} specifies the continuous treatment dose variable.
Must be 0 for never-treated units and positive for treated units.

{phang}
{opt time(varname)} specifies the time period variable.

{phang}
{opt id(varname)} specifies the panel unit identifier.

{dlgtab:Group specification (one required)}

{phang}
{opt group(varname)} specifies the treatment group variable. Must be 0 for
never-treated units and a single positive value indicating the treatment
cohort period for treated units.

{phang}
{opt nocomparison} estimates without a comparison group. ATT(d) is reported
relative to the minimum dose. Requires {opt baseperiod()}.

{phang}
{opt comppctile(#)} uses the bottom {it:#}% of the dose distribution as
the comparison group. Requires {opt baseperiod()}.

{dlgtab:Estimation}

{phang}
{opt degree(#)} sets the B-spline degree. Default is 3 (cubic).

{phang}
{opt nknots(#)} sets the number of interior knots for the B-spline.
Default is 0.

{phang}
{opt biters(#)} sets the number of multiplier bootstrap iterations.
Default is 1000.

{phang}
{opt baseperiod(#)} sets the base (reference) period. Default is gval - 1
where gval is the treatment cohort period.

{phang}
{opt ndvals(#)} sets the number of dose evaluation points. Default is 50.

{phang}
{opt alpha(#)} sets the significance level. Default is 0.05.


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:contdid} stores the following in {cmd:e()}:

{synoptset 25 tabbed}{...}
{p2col 5 25 29 2: Scalars}{p_end}
{synopt:{cmd:e(overall_att)}}overall ATT (averaged over post-periods){p_end}
{synopt:{cmd:e(overall_acrt)}}overall ACRT (averaged over post-periods){p_end}
{synopt:{cmd:e(se_overall_att)}}bootstrap SE of overall ATT{p_end}
{synopt:{cmd:e(se_overall_acrt)}}bootstrap SE of overall ACRT{p_end}
{synopt:{cmd:e(crit_att)}}sup-t critical value for ATT uniform band{p_end}
{synopt:{cmd:e(crit_acrt)}}sup-t critical value for ACRT uniform band{p_end}
{synopt:{cmd:e(N)}}number of observations (cross-section){p_end}
{synopt:{cmd:e(N_treated)}}number of treated units{p_end}
{synopt:{cmd:e(N_comparison)}}number of comparison units{p_end}
{synopt:{cmd:e(n_post)}}number of post-treatment periods{p_end}
{synopt:{cmd:e(ndvals)}}number of dose evaluation points{p_end}
{synopt:{cmd:e(nocomp)}}1 if no-comparison mode, 0 otherwise{p_end}
{synopt:{cmd:e(comppctile)}}comparison percentile cutoff (0 if not used){p_end}
{synopt:{cmd:e(baseperiod)}}base period{p_end}
{synopt:{cmd:e(gval)}}treatment cohort period{p_end}

{p2col 5 25 29 2: Matrices}{p_end}
{synopt:{cmd:e(att_dose)}}ATT(d) results: dose, att, se, ci_lo, ci_hi, ub_lo, ub_hi{p_end}
{synopt:{cmd:e(acrt_dose)}}ACRT(d) results: dose, acrt, se, ci_lo, ci_hi, ub_lo, ub_hi{p_end}
{synopt:{cmd:e(period_results)}}per-period results: period, att, se_att, ci_lo_att, ci_hi_att, acrt, se_acrt, ci_lo_acrt, ci_hi_acrt{p_end}

{p2col 5 25 29 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}"contdid"{p_end}
{synopt:{cmd:e(yvar)}}outcome variable name{p_end}
{synopt:{cmd:e(dose)}}dose variable name{p_end}
{synopt:{cmd:e(group)}}group variable name{p_end}
{synopt:{cmd:e(depvar)}}outcome variable name{p_end}


{marker postestimation}{...}
{title:Post-estimation commands}

{pstd}
After running {cmd:contdid}, the following commands are available:

{synoptset 25}{...}
{synopt:{cmd:contdid_plot_att}}Plot the ATT(d) dose-response curve with confidence intervals and uniform bands{p_end}
{synopt:{cmd:contdid_plot_acrt}}Plot the ACRT(d) dose-response curve with confidence intervals and uniform bands{p_end}
{synopt:{cmd:contdid_plot_es}}Plot the event study (overall ATT or ACRT by period){p_end}
{synopt:{cmd:contdid_export}}Export all results to Stata datasets for custom analysis{p_end}


{marker examples}{...}
{title:Examples}

{pstd}
{bf:1. Simulate data and estimate}

{phang2}{cmd:. contdid_simulate, n(5000) seed(42)}{p_end}
{phang2}{cmd:. contdid Y, dose(dose) group(group) time(time) id(id) biters(500)}{p_end}

{pstd}
{bf:2. Plot dose-response curves}

{phang2}{cmd:. contdid_plot_att}{p_end}
{phang2}{cmd:. contdid_plot_acrt}{p_end}

{pstd}
{bf:3. Event study plot}

{phang2}{cmd:. contdid_plot_es}{p_end}
{phang2}{cmd:. contdid_plot_es, acrt}{p_end}

{pstd}
{bf:4. Export results}

{phang2}{cmd:. contdid_export, prefix("results/myproject") replace}{p_end}

{pstd}
{bf:5. No-comparison mode}

{phang2}{cmd:. contdid Y, dose(dose) time(time) id(id) nocomparison baseperiod(2012)}{p_end}

{pstd}
{bf:6. Use bottom 25% of dose as comparison}

{phang2}{cmd:. contdid Y, dose(dose) time(time) id(id) comppctile(25) baseperiod(2012)}{p_end}


{marker references}{...}
{title:References}

{phang}
Callaway, B., Goodman-Bacon, A., and Sant'Anna, P. H. C. (2024).
"Difference-in-Differences with a Continuous Treatment."
{it:arXiv preprint arXiv:2107.02637}.
{browse "https://arxiv.org/abs/2107.02637"}

{phang}
Official R package: {browse "https://github.com/bcallaway11/contdid"}


{marker author}{...}
{title:Author}

{pstd}
Unofficial Stata translation by Sebastian F. Johansson, BI Norwegian Business School.{p_end}
{pstd}
R-to-Stata translation done with the assistance of Claude (Anthropic AI).{p_end}
{pstd}
Bug reports: {browse "https://github.com/Seb-f-Johansson/contdid-stata/issues"}{p_end}
{p_end}
