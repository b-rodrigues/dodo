{smcl}
{* *! version 1.0.2  11dec2026}{...}
{vieweralsosee "etsauto" "help etsauto"}{...}
{vieweralsosee "[TS] tssmooth" "help tssmooth"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "xtarimau" "help xtarimau"}{...}
{vieweralsosee "xtrevu" "help xtrevu"}{...}
{viewerjumpto "Syntax" "xtetsu##syntax"}{...}
{viewerjumpto "Description" "xtetsu##description"}{...}
{viewerjumpto "Methods" "xtetsu##methods"}{...}
{viewerjumpto "Postestimation" "xtetsu##postestimation"}{...}
{viewerjumpto "Remarks" "xtetsu##remarks"}{...}
{viewerjumpto "Examples" "xtetsu##examples"}{...}
{viewerjumpto "Stored results" "xtetsu##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "xtetsu##warnings"}{...}
{viewerjumpto "Limitations" "xtetsu##limitations"}{...}
{viewerjumpto "What's new" "xtetsu##whatsnew"}{...}
{viewerjumpto "References" "xtetsu##references"}{...}

{title:Title}

{phang}
{cmd:xtetsu} {hline 2} Best exponential smoothing state space model
ETS({it:E,T,S}) in every panel of a heterogeneous panel, selected by
{helpb etsauto}

{title:Requirements}

{phang}
Stata 16 or later and {helpb etsauto} 1.0.0 or later
({net search etsauto:SSC} or the conda channel {bf:ilyabolotov}). No other
packages are needed.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:xtetsu}
{varname}
{ifin}
[{cmd:,} {it:options}]

{p 8 17 2}
{cmdab:xtetsu}

{pstd}
The second form replays the results of the last {cmd:xtetsu}.

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Panel wrapper}
{synopt :{opt pre:estimation(string)}}Command or program (defined with
        {cmd:program define}, possibly running several commands) run before
        the estimation of each series.{p_end}
{synopt :{opt post:estimation(string)}}Command or program run after the
        estimation of each series, e.g. {cmd:predict}.{p_end}
{synopt :{opt export(filename)}}Append the estimates of every panel to the
        file {it:filename}{cmd:.ster} (otherwise they are stored as
        {bf:ets_}{it:#}).{p_end}
{synopt :{opt on:error(string)}}A panel whose estimation fails: {bf:stop}
        (the default) stops with its error, {bf:warn} displays a warning and
        keeps a row of missing values with the return code in
        {cmd:r(models)}, {bf:skip} leaves the panel out.{p_end}
{synopt :{opt gap:s(string)}}Gaps in the time variable of a panel:
        {bf:warn} (the default) displays a warning and treats the series as
        equally spaced, {bf:stop} stops; {bf:fill} is not available, as
        {helpb etsauto} needs a series without missing values.{p_end}
{synopt :{opt rev:erse}}Estimate every series in reverse time order, so
        that the forecasts are backcasts (see {helpb xtrevu}).{p_end}

{syntab:Forecasts}
{synopt :{opt for:ecast(#)}}Forecast every best model {it:#} periods ahead,
        with prediction intervals, in {cmd:r(forecasts)}.{p_end}
{synopt :{opt fl:evel(#)}}Level of the prediction intervals (default
        {helpb clevel:c(level)}).{p_end}
{synopt :{opt het:erogeneity}}Display the dispersion of the selected
        components across the panels, in {cmd:r(heterogeneity)}.{p_end}

{syntab:Model selection (options of {helpb etsauto})}
{synopt :{opt ic(string)}}Selection criterion: {bf:aicc}, {bf:aic} or
        {bf:bic} (default {bf:aicc}).{p_end}
{synopt :{opt m:odel(string)}}Three letters of the error, trend and season,
        each fixed ({bf:A}, {bf:M} or {bf:N}) or selected ({bf:Z}) (default
        {bf:ZZZ}).{p_end}
{synopt :{opt damp:ed(true|false)}}Only damped or only undamped trends
        (default: both).{p_end}
{synopt :{opt add:itive}}Only additive models.{p_end}
{synopt :{opt mtr:end}}Also multiplicative trends.{p_end}
{synopt :{opt norest:rict}}Also models with infinite variance.{p_end}
{synopt :{opt per:iod(#)}}Seasonal period (default {bf:4} for quarterly,
        {bf:12} for monthly, {bf:2} for half-yearly and {bf:1} for other
        data).{p_end}

{syntab:Estimation (options of {helpb etsauto})}
{synopt :{opt bound:s(string)}}Parameter space: {bf:both}, {bf:usual} or
        {bf:admissible} (default {bf:both}).{p_end}
{synopt :{opt low:er(# # # #)}}Lower bounds of alpha, beta, gamma and phi
        (default {bf:1e-4 1e-4 1e-4 0.8}).{p_end}
{synopt :{opt upp:er(# # # #)}}Upper bounds of alpha, beta, gamma and phi
        (default {bf:0.9999 0.9999 0.9999 0.98}).{p_end}
{synopt :{opt nmse(#)}}Number of steps of the average multistep mean
        squared error (default {bf:3}).{p_end}

{syntab:Reporting}
{synopt :{opt trace}}Display the output of {helpb etsauto} for each
        panel.{p_end}
{synoptline}
{p2colreset}{...}
{p 4 6 2}
The data must be {helpb xtset} (or {helpb tsset}) with a panel variable.
{p_end}
{p 4 6 2}
{cmd:by}, {cmd:collect}, {cmd:rolling} and {cmd:statsby} are not allowed;
see {help prefix}.{p_end}
{p 4 6 2}
See {ul:{bf:{help xtetsu##postestimation:Postestimation}}} for features
available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:xtetsu} selects the best exponential smoothing state space model
ETS({it:E,T,S}) of Hyndman et al. (2002, 2008) in every panel of a panel
dataset. Each series is a separate time series: {cmd:xtetsu} runs
{helpb etsauto} in each panel, collects the best models in one table,
forecasts them and describes how much the selected components differ across
the panels. The panels are heterogeneous: nothing is pooled.

{pstd}
{helpb etsauto} is a port of {cmd:ets()} of the R package {bf:forecast}, so
{cmd:xtetsu} corresponds to {cmd:panelauto()} of the R package
{bf:rpanelauto} 1.1.0 with {cmd:estimate = forecast::ets}.

{pstd}
{cmd:xtetsu} is an estimation command: the estimates of every panel are
stored as {bf:ets_}{it:#} ({it:#} being the position of the panel) or
appended to a {cmd:.ster} file. Its sister programs are {helpb xtarimau}
([S]ARIMA[X] models in every panel) and {helpb xtrevu} (reverse
regressions).

{marker methods}{...}
{title:Methods}

{pstd}
{bf:Procedure.} For each panel, in the order of the panel variable,
{cmd:xtetsu}:

{phang2}{c -} keeps the observations of the panel selected by {cmd:if} and
{cmd:in} (a panel without observations is left out);{p_end}
{phang2}{c -} checks the time variable for gaps, as set by {opt gaps()},
and with {opt reverse} reverses the time order;{p_end}
{phang2}{c -} runs {opt preestimation()}, {helpb etsauto} with the options
given, and {opt postestimation()};{p_end}
{phang2}{c -} stores the estimates ({bf:ets_}{it:#} or {opt export()}), adds
a row to {cmd:r(models)} and, with {opt forecast()}, the forecasts of
{helpb etsauto} to {cmd:r(forecasts)};{p_end}
{phang2}{c -} merges the new variables created by the commands back into
the dataset.{p_end}

{pstd}
A failure of {helpb etsauto} in a panel is handled by {opt onerror()}; the
break key always stops.

{pstd}
{bf:Model selection.} In every panel, {helpb etsauto} estimates each model
of the model space by maximum likelihood and selects the one with the
smallest criterion (see {help etsauto##methods:{it:Methods}} there). The
components are coded in {cmd:r(models)} as {bf:error} 1 (A) or 2 (M),
{bf:trend} and {bf:season} 0 (N), 1 (A) or 2 (M), and {bf:damped} 0 or 1.

{pstd}
{bf:Forecasts.} With {opt forecast(#)}, the forecasts and prediction
intervals are those of {helpb etsauto} ({cmd:forecast()} in R). With
{opt reverse}, they are backcasts, the values before the first observation,
and their time is missing.

{pstd}
{bf:Heterogeneity.} The selected components are discrete, so their
dispersion across the panels is described without a test: for each
component, the number of series, of distinct values, the most frequent
value (the smallest if several), its share, the mean and the standard
deviation.

{pstd}
{bf:Comparison with R.} {cmd:xtetsu} corresponds to {cmd:panelauto()} of
{bf:rpanelauto} 1.1.0:

{p2colset 9 32 34 2}{...}
{p2col:{it:xtetsu}}{it:R's rpanelauto}{p_end}
{p2line}
{p2col:{cmd:xtetsu} {it:varname}}{cmd:panelauto(d, var, c(id, time),}
{cmd:estimate = forecast::ets)}{p_end}
{p2col:{cmd:r(models)}}{cmd:as.data.frame()} (R gives the letters of
{bf:error_type}, {bf:trend}, {bf:season} and a logical {bf:damped}){p_end}
{p2col:{cmd:r(heterogeneity)}}{cmd:panelauto_heterogeneity()}{p_end}
{p2col:{opt forecast()}, {opt flevel()}}{cmd:panelauto_forecast(r, h,}
{cmd:level)}{p_end}
{p2col:{opt onerror()}, {opt gaps()}}{cmd:on_error}, {cmd:gaps}{p_end}
{p2col:{opt reverse}}{cmd:reverse = TRUE}{p_end}
{p2col:{opt period(#)}}{cmd:frequency}{p_end}
{p2colreset}{...}

{marker postestimation}{...}
{title:Postestimation}

{pstd}
The estimates of each panel are those of {helpb etsauto}. After
{cmd:estimates restore ets_}{it:#} (or {cmd:estimates use}), {cmd:predict}
gives fitted values, residuals and forecasts (see
{help etsauto##postestimation:{it:etsauto}}). Commands to run in every panel
are given in {opt postestimation()}; the variables they create are merged
into the dataset, e.g.
{break}
{cmd:. xtetsu calories, postestimation(predict double fit)}

{pstd}
{bf:Replay.} {cmd:xtetsu} without arguments displays the table of the last
{cmd:xtetsu} again.

{marker remarks}{...}
{title:Remarks}

{pstd}
{bf:Agreement with R.} The selected models, criteria, forecasts and
prediction intervals agree with {cmd:panelauto()} of {bf:rpanelauto} 1.1.0:
on the Grunfeld data, all models are identical, the AICc agree within
2.1e-5 and the forecasts within 1.5e-5 (relative), and
{cmd:r(heterogeneity)} is identical.

{pstd}
{bf:Equivalents in other languages.} The same panel wrapper is available in
R ({browse "https://github.com/econcz/rpanelauto":rpanelauto}; version
1.1.0 is needed, which is on GitHub while CRAN has 1.0.0), Python
({browse "https://github.com/econcz/pypanelauto":pypanelauto}) and Julia
({browse "https://github.com/econcz/PanelAuto.jl":PanelAuto.jl}, a port of
rpanelauto). They give the same models, criteria and forecasts, e.g. for
Example 6:

{p 8 8 2}
R: {cmd:r <- panelauto(d, "invest", c("company", "year"),}
{cmd:estimate = forecast::ets); as.data.frame(r);}
{cmd:panelauto_forecast(r, h = 2)}
{break}Python: {cmd:r = pa.panelauto(d, ["invest"], ["company", "year"],}
{cmd:estimate=pa.ets); pa.as_data_frame(r); pa.panelauto_forecast(r, h=2)}
{break}Julia: {cmd:r = panelauto(d, ["invest"], ["company", "year"];}
{cmd:estimate=ets); PanelAuto.as_data_frame(r);}
{cmd:panelauto_forecast(r, 2)}

{pstd}
Their READMEs contain similar examples with their output.

{marker examples}{...}
{title:Examples}

{pstd}
Examples 1 to 4 show the use of {cmd:xtetsu} with Stata data, including its
Stata-specific features (pre- and postestimation commands, stored
estimates). Examples 5 and 6 reproduce {cmd:panelauto()} of {bf:rpanelauto}
1.1.0; the lines {cmd:* in R:} show the call that gives the same models, and
the comments below them the result of R ({bf:forecast} 9.0.2) and of
{cmd:xtetsu}.

        * Example 1: the best model in every panel
        * sample (calories of 3 persons, daily, 2002)
        {cmd:. sysuse xtline1, clear}

        * model: one etsauto search per person
        {cmd:. xtetsu calories}
        * best models: ETS(M,N,N), ETS(M,Ad,N) and ETS(M,Ad,N)

        * another criterion and the dispersion of the components
        {cmd:. xtetsu calories, ic(bic) heterogeneity}
        * best models: ETS(M,N,N) in all three panels

        * a fixed model and a restricted model space
        {cmd:. xtetsu calories, model(ANN)}
        {cmd:. xtetsu calories, damped(false) additive}
        * best models: ETS(A,N,N) in all three panels

        * Example 2: estimates and postestimation
        * the estimates saved to a file
        {cmd:. capture erase xtetsu_test.ster}
        {cmd:. xtetsu calories, export(xtetsu_test)}
        {cmd:. estimates describe using xtetsu_test, number(1)}

        * fitted values of every panel, then the estimates of panel 1
        {cmd:. xtetsu calories, postestimation(predict double fit)}
        {cmd:. summarize fit}
        {cmd:. estimates restore ets_1}
        {cmd:. estimates replay ets_1}

        * Example 3: forecasts and backcasts
        {cmd:. xtetsu calories, forecast(5) flevel(80) heterogeneity}
        {cmd:. matrix list r(forecasts)}
        * panel 1, 1 January 2003: 3726.41 [3710.05, 3742.77]
        {cmd:. matrix list r(heterogeneity)}
        {cmd:. xtetsu calories, reverse forecast(2)}
        * panel 1, the day before the sample: 3700.54 [3675.69, 3725.38]

        * Example 4: gaps and failing panels
        {cmd:. drop if person == 1 & inrange(_n, 10, 11)}

        * a warning by default, an error with gaps(stop)
        {cmd:. xtetsu calories}
        {cmd:. capture noisily xtetsu calories, gaps(stop)}

        * a panel with 3 observations fails (r(2001))
        {cmd:. sysuse xtline1, clear}
        {cmd:. drop if person == 2 & day > day[1] + 2}
        {cmd:. capture noisily xtetsu calories}
        {cmd:. xtetsu calories, onerror(warn)}
        {cmd:. xtetsu calories, onerror(skip)}

        * Example 5: ets() of R in every panel
        * sample (Grunfeld investment data, 10 companies, 1935-1954)
        {cmd:. webuse grunfeld, clear}

        * in R: panelauto_heterogeneity(panelauto(d, "invest",
        *            c("company", "year"), estimate = forecast::ets))
        {cmd:. xtetsu invest, heterogeneity}
        * R and xtetsu: multiplicative errors in 6 panels (share 0.6), an
        * additive trend in panels 6 to 8 (no trend: share 0.7)

        * Example 6: forecasts and backcasts as in R
        * in R: r <- panelauto(d[d$company <= 3, ], "invest",
        *            c("company", "year"), estimate = forecast::ets)
        *       as.data.frame(r); panelauto_forecast(r, h = 2)
        {cmd:. xtetsu invest if company <= 3, forecast(2) heterogeneity}
        * R and xtetsu: ETS(M,N,N), ETS(A,N,N) and ETS(A,N,N); AICc 254.632,
        * 254.170 and 202.200; panel 1 in 1955: 1486.68 [836.90, 2136.46]

        * backcasts: reverse = TRUE in R
        {cmd:. xtetsu invest if company <= 3, reverse forecast(2)}
        * R and xtetsu: panel 1, the year before the sample:
        * 322.42 [187.10, 457.74]

        * options of etsauto (ets() in R): the BIC, no seasonal component
        {cmd:. xtetsu mvalue, ic(bic) model(ZZN)}

        * results and the replay
        {cmd:. return list}
        {cmd:. matrix list r(models)}
        {cmd:. xtetsu}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:xtetsu} stores the following in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:r(ic)}}criterion of the model selection{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:r(models)}}best model of each panel: one row per panel (row
names: the panel values) with {bf:error}, {bf:trend}, {bf:damped},
{bf:season}, the period {bf:m}, {bf:alpha beta gamma phi}, the selection
criterion, {bf:llf aic aicc bic sigma2}, {bf:N}, the number of coefficients
{bf:k} (smoothing parameters and initial states, R's {bf:ncoef}) and the
return code {bf:rc}{p_end}
{synopt:{cmd:r(heterogeneity)}}for the components {bf:error_type},
{bf:trend}, {bf:damped} and {bf:season}: {bf:series}, {bf:distinct},
{bf:mode}, {bf:modal_share}, {bf:mean} and {bf:sd} (with
{opt heterogeneity}){p_end}
{synopt:{cmd:r(forecasts)}}one row per panel and step: {bf:panel step time
mean lower upper} (with {opt forecast()}){p_end}
{p2colreset}{...}

{pstd}
The estimates of each panel are stored as {bf:ets_}{it:#} ({it:#} being the
position of the panel) or appended to the file of {opt export()}.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:xtetsu} stops with an error message in the following cases:

{phang2}{c -} {it:etsauto not found} (r(499)): install {helpb etsauto}
1.0.0 or later;{p_end}
{phang2}{c -} {it:command requires panel data} (r(459)): {helpb xtset} the
data with a panel variable;{p_end}
{phang2}{c -} {it:gaps() must be warn or stop} (r(198)): {opt gaps(fill)}
is not available;{p_end}
{phang2}{c -} {it:onerror() must be stop, warn or skip} and
{it:forecast() must be a positive integer} (r(198)): correct the
option;{p_end}
{phang2}{c -} {it:operation will exceed system limit} (r(1000)): more than
300 panels; add {opt export()};{p_end}
{phang2}{c -} {it:panel} {it:#}{it:: # gap(s) in} {it:timevar} (r(459)):
with {opt gaps(stop)}; use {opt gaps(warn)};{p_end}
{phang2}{c -} {it:panel} {it:#}{it:: etsauto failed} (the error of
{helpb etsauto}): with {opt onerror(stop)}; see the message of
{helpb etsauto} (e.g. too few observations), or use {opt onerror(warn)} or
{opt onerror(skip)}.{p_end}

{pstd}
With {opt onerror(warn)}, {cmd:xtetsu} displays {it:warning: panel #:}
{it:etsauto failed with r(#)}, and the column {bf:rc} of {cmd:r(models)}
holds the return code; the number of failures is displayed below the table.
With {opt gaps(warn)}, it displays {it:warning: panel #: # gap(s) in}
{it:timevar}{it:; the series is treated as equally spaced}.

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:Gaps.} {helpb etsauto} needs series without missing
values, so {opt gaps(fill)} is not available, and {opt gaps(warn)} treats
the series as equally spaced.{p_end}

{phang}{c -} {bf:Short panels.} A panel too short for {helpb etsauto}
fails (e.g. r(2001)); use {opt onerror(warn)} or {opt onerror(skip)}.{p_end}

{phang}{c -} {bf:Number of panels.} Stata keeps at most 300 stored
estimates; with more panels, {opt export()} is required.{p_end}

{phang}{c -} {bf:Simulated intervals.} Where R simulates the prediction
intervals (multiplicative trends, some models of {opt norestrict}),
{helpb etsauto} gives none (see {help etsauto##limitations:{it:etsauto}}).
{p_end}

{phang}{c -} {bf:Precision.} Data read from text files in single precision
({cmd:float}) differ slightly from R's doubles.{p_end}

{marker whatsnew}{...}
{title:What's new in version 1.0.2}

{pstd}
Version 1.0.2 changes the documentation only: the citation below points to
the entry of {cmd:xtetsu} in RePEc, and the R package {bf:rpanelauto} is
referred to by its current version, 1.1.0. The results are those of
version 1.0.0.

{title:What's new in version 1.0.0}

{pstd}
Version 1.0.0 is the first release. {cmd:xtetsu} runs {helpb etsauto} in
every panel and corresponds to {cmd:panelauto()} of the R package
{bf:rpanelauto} 1.1.0 with {cmd:estimate = forecast::ets} (and to the Python
package {bf:pypanelauto} and the Julia package {bf:PanelAuto.jl}):

{p 8 10 2}
- the same models, criteria, forecasts and prediction intervals in every
panel;{p_end}
{p 8 10 2}
- {cmd:r(models)}, {cmd:r(heterogeneity)} (with the rows of R, e.g.
{bf:error_type}) and {cmd:r(forecasts)};{p_end}
{p 8 10 2}
- the options {opt onerror()}, {opt gaps()} and {opt reverse};{p_end}
{p 8 10 2}
- the {cmd:if} and {cmd:in} sample subsets every panel before the
estimation, and the estimates of every panel are kept ({bf:ets_}{it:#} or
{opt export()}).{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
{cmd:xtetsu} was prepared with the assistance of Claude (Anthropic), an AI
assistant.

{pstd}
    Thanks for citing this software and my works on the topic:

{p 8 8 2}
    Bolotov, I. (2026). XTETSU: Stata module to find the best exponential
    smoothing state space models in heterogeneous panels with the help of
    etsauto. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s460086.html"}.

{marker references}{...}
{title:References}

{phang}
Hyndman, R. J., A. B. Koehler, J. K. Ord, and R. D. Snyder. 2008.
{it:Forecasting with Exponential Smoothing: The State Space Approach}.
Berlin: Springer.

{phang}
Hyndman, R. J., A. B. Koehler, R. D. Snyder, and S. Grose. 2002. A state
space framework for automatic forecasting using exponential smoothing
methods. {it:International Journal of Forecasting} 18: 439–454.

{phang}
Hyndman, R. J., and Y. Khandakar. 2008. Automatic time series forecasting:
The forecast package for R. {it:Journal of Statistical Software} 27(3):
1–22.
