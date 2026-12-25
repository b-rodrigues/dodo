{smcl}
{* *! version 1.0.2  11dec2026}{...}
{vieweralsosee "arimaauto" "help arimaauto"}{...}
{vieweralsosee "xtetsu" "help xtetsu"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "[TS] tssmooth" "help tssmooth"}{...}
{viewerjumpto "Syntax" "etsauto##syntax"}{...}
{viewerjumpto "Description" "etsauto##description"}{...}
{viewerjumpto "Methods" "etsauto##methods"}{...}
{viewerjumpto "Postestimation" "etsauto##postestimation"}{...}
{viewerjumpto "Remarks" "etsauto##remarks"}{...}
{viewerjumpto "Examples" "etsauto##examples"}{...}
{viewerjumpto "Stored results" "etsauto##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "etsauto##warnings"}{...}
{viewerjumpto "Limitations" "etsauto##limitations"}{...}
{viewerjumpto "What's new" "etsauto##whatsnew"}{...}
{viewerjumpto "References" "etsauto##references"}{...}

{title:Title}
{phang}
{cmd:etsauto} {hline 2} Automatic selection of the best exponential
smoothing state space model ETS({it:E},{it:T},{it:S}) of a time series by an
information criterion, as {cmd:ets()} of the R package {bf:forecast}

{title:Requirements}

{phang}
Stata 16 or later. No other packages are needed: the initial states, the
likelihood, the Nelder-Mead optimization and the forecast variances are
computed in Mata, in functions private to {bf:etsauto.ado}.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:etsauto}
{varname}
{ifin}
[{cmd:,} {it:options}]

{p 8 17 2}
{cmdab:etsauto}
[{cmd:,} {opt nomod:els}]

{pstd}
The second form replays the results of the last {cmd:etsauto}.

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Model selection}
{synopt :{opt ic(string)}}Selection criterion: {bf:aicc}, {bf:aic} or
        {bf:bic} ({bf:sic} is a synonym, as in {helpb arimaauto}) (default
        {bf:aicc}).{p_end}
{synopt :{opt m:odel(string)}}Three letters: the error ({bf:A}dditive,
        {bf:M}ultiplicative or {bf:Z}, both), the trend ({bf:N}one, {bf:A},
        {bf:M} or {bf:Z}) and the season ({bf:N}, {bf:A}, {bf:M} or {bf:Z});
        a {bf:Z} lets the command choose that component (default
        {bf:ZZZ}).{p_end}
{synopt :{opt damp:ed(true|false)}}Damped trends only ({bf:true}) or no damped
        trends ({bf:false}) (default: both are tried).{p_end}
{synopt :{opt add:itive}}Limit the model space to additive models (R's
        {cmd:additive.only}).{p_end}
{synopt :{opt mtr:end}}Add the multiplicative trends to the model space (R's
        {cmd:allow.multiplicative.trend}).{p_end}
{synopt :{opt norest:rict}}Add the models with infinite forecast variance to
        the model space (R's {cmd:restrict = FALSE}).{p_end}
{synopt :{opt per:iod(#)}}Seasonal period {it:m}, R's {cmd:frequency()}
        (default {bf:4} for quarterly, {bf:12} for monthly, {bf:2} for
        half-yearly, {bf:52} for weekly and {bf:1} for other data, as
        {cmd:arimaauto, r}).{p_end}

{syntab:Estimation}
{synopt :{opt bound:s(string)}}Parameter space: {bf:usual}, {bf:admissible}
        or {bf:both} (default {bf:both}).{p_end}
{synopt :{opt low:er(# # # #)}}Lower bounds of alpha, beta, gamma and phi
        (default {bf:1e-4 1e-4 1e-4 0.8}).{p_end}
{synopt :{opt upp:er(# # # #)}}Upper bounds of alpha, beta, gamma and phi
        (default {bf:0.9999 0.9999 0.9999 0.98}).{p_end}
{synopt :{opt nmse(#)}}Number of steps of the average multistep mean squared
        error {cmd:e(amse)}, from 1 to 30 (default {bf:3}).{p_end}

{syntab:Forecasts}
{synopt :{opth for:ecast(#)}}Forecast the best model {it:#} periods ahead,
        with prediction intervals, in {cmd:e(forecasts)} (default
        {bf:0}).{p_end}
{synopt :{opt fl:evel(#)}}Level of the prediction intervals (default
        {helpb clevel:c(level)}).{p_end}

{syntab:Reporting}
{synopt :{opth trace(#)}}{bf:1} {hline 1} list each model with its criterion
        as it is fitted ({bf:Inf} if it cannot be estimated), as R's
        {cmd:trace = TRUE} and {opt trace()} of {cmd:arimaauto, r} (default
        {bf:0}).{p_end}
{synopt :{opt nomod:els}}Do not display the table of all estimated models;
        they are still returned in {cmd:e(models)}. Also allowed on
        replay.{p_end}

{synoptline}
{p2colreset}{...}
{p 4 6 2}
The data must be declared as time series with {helpb tsset}; for panel data,
see {helpb xtetsu}. The sample must be a contiguous series without gaps or
missing values.{p_end}
{p 4 6 2}
{it:varname} may contain time-series operators; see {help tsvarlist}.{p_end}
{p 4 6 2}
{opt by} is allowed; see {help prefix}.{p_end}
{p 4 6 2}
See {ul:{bf:Postestimation}} for features available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:etsauto} finds the best exponential smoothing state space model
ETS({it:E},{it:T},{it:S}) of Hyndman et al. (2002, 2008) for a time series:
an additive or multiplicative error {it:E}, a trend {it:T} (none, additive or
additive damped and, with {opt mtrend}, multiplicative or multiplicative
damped) and a season {it:S} (none, additive or multiplicative). The best
model is selected by the AICc, AIC or BIC.

{pstd}
The command ports the logic of {cmd:ets()} of the R package {bf:forecast}
(Hyndman and Khandakar 2008) to Mata: the model space, the initial states,
the Nelder-Mead estimation of the likelihood, the admissibility conditions
and the analytical prediction intervals. Its options are the arguments of
{cmd:ets()}: {opt model()}, {opt damped()}, {opt ic()}, {opt additive},
{opt mtrend}, {opt norestrict}, {opt bounds()}, {opt lower()},
{opt upper()} and {opt nmse()} correspond to {cmd:model}, {cmd:damped},
{cmd:ic}, {cmd:additive.only}, {cmd:allow.multiplicative.trend},
{cmd:restrict}, {cmd:bounds}, {cmd:lower}, {cmd:upper} and {cmd:nmse}.

{pstd}
{cmd:etsauto} is an estimation command: the best model is posted in
{cmd:e()}, with its smoothing parameters and initial states in {cmd:e(b)},
and all estimated models are returned in {cmd:e(models)}, with the row of
the best model in {cmd:e(bestmodel)}. It is the exponential smoothing sister
program of {helpb arimaauto}, and its panel wrapper is {helpb xtetsu}.

{marker methods}{...}
{title:Methods}

{pstd}
{bf:The model.} Exponential smoothing forecasts a series from a level
{it:l}, a trend {it:b} and a season {it:s}, which are updated by every new
observation; the smoothing parameters alpha, beta and gamma determine how
strongly, and phi damps the trend. The state space form adds an error that
is additive (y = mu + e) or proportional to the one-step forecast
(y = mu(1 + e)), which gives a likelihood, information criteria and
prediction intervals.

{pstd}
{bf:Model space.} By default, it includes the errors A and M, the trends N,
A and Ad and the seasons N, A and M:

{phang2}{c -} models with infinite forecast variance are excluded unless
{opt norestrict} is specified: an additive error with a multiplicative trend
or season, and a multiplicative error with a multiplicative trend and an
additive season;{p_end}
{phang2}{c -} multiplicative errors and seasons are estimated only for
positive data;{p_end}
{phang2}{c -} seasonal models are estimated only for a period from 2 to 24
and more observations than the period; with a period above 24 (e.g. weekly
data) and a season {bf:Z}, the season is ignored with a note, as in
R.{p_end}

{pstd}
The default model space has 6 non-seasonal or 15 seasonal models. As in R,
{opt additive} acts only with the restriction: with {opt norestrict}, the
model space also includes multiplicative models.

{pstd}
{bf:Initial states.} As in R's {cmd:initstate()}, the seasonal states are
taken from a classical decomposition of the first years of data (for fewer
than three seasons, from a regression on a linear trend and one pair of
Fourier terms), and the level and the trend from a regression on the first
max(10, 2{it:m}) values of the seasonally adjusted series.

{pstd}
{bf:Estimation.} The smoothing parameters start at R's values, with {it:l}
and {it:u} the lower and upper bounds:

{p 8 8 2}
alpha = {it:l} + 0.2({it:u} − {it:l})/{it:m},{space 3}
beta = {it:l} + 0.1(min({it:u}, alpha) − {it:l}),{break}
gamma = {it:l} + 0.05(min({it:u}, 1 − alpha) − {it:l}),{space 3}
phi = {it:l} + 0.99({it:u} − {it:l}).{p_end}

{pstd}
The criterion

{p 8 8 2}
L* = {it:n} log(sum e_{it:t}^2) [+ 2 sum log|yhat_{it:t}| for multiplicative
errors]{p_end}

{pstd}
is minimized over the parameters and the initial states by the Nelder-Mead
algorithm of R's {cmd:optim()} (at most 2,000 evaluations). Parameters
outside the space of {opt bounds()} give an infinite L*:

{phang2}{c -} {bf:usual}: the bounds of {opt lower()} and {opt upper()},
with 0 < beta < alpha and 0 < gamma < 1 − alpha;{p_end}
{phang2}{c -} {bf:admissible}: the admissible (forecastable) region of the
state space model;{p_end}
{phang2}{c -} {bf:both}: both conditions.{p_end}

{pstd}
{bf:Information criteria.} With {it:k} the number of parameters and initial
states plus one (for sigma^2),

{p 8 8 2}
llf = −0.5 L*,{space 3}AIC = L* + 2{it:k},{space 3}
AICc = AIC + 2{it:k}({it:k}+1)/({it:n}−{it:k}−1),{space 3}
BIC = AIC + {it:k}(log {it:n} − 2),{p_end}

{pstd}
and sigma^2 = sum e_{it:t}^2/({it:n} − {it:k} + 1). The model with the
smallest criterion of {opt ic()} is selected. A perfect fit (a sum of
squared errors of 0, R's criterion −Inf) is selected as in R; its log
likelihood and criteria are stored as missing.

{pstd}
{bf:Forecasts.} The point forecasts are computed from the last state. The
forecast variances are analytical, for the model classes 1 to 3 of Hyndman
et al. (2008), as in R's {cmd:forecast.ets()}; as in R's {cmd:class1()}, the
variance of the ANA and MNA models applies gamma to the third state, which
affects only the intervals more than one season ahead. The other models,
those with a multiplicative trend or with an additive error and a
multiplicative season, have point forecasts only (R simulates their
intervals).

{pstd}
{bf:Comparison with R.} The differences from {cmd:ets()} are:

{p2colset 9 32 34 2}{...}
{p2col:{it:step}}{it:R's ets()} / {it:etsauto}{p_end}
{p2line}
{p2col:model space}the same, with the same arguments{p_end}
{p2col:initial states}{cmd:initstate()} / its Mata port{p_end}
{p2col:optimizer}{cmd:optim(method = "Nelder-Mead")} / its Mata port{p_end}
{p2col:criteria}the same formulas{p_end}
{p2col:too short series}falls back to {cmd:HoltWinters()} / stops with an
error if {it:n} ≤ #parameters + 4{p_end}
{p2col:constant series}an ETS(A,N,N) model / an error{p_end}
{p2col:not available}{cmd:alpha}, {cmd:beta}, {cmd:gamma} and {cmd:phi}
fixed by the user, {cmd:lambda} (Box-Cox), {cmd:opt.crit} other than
{bf:"lik"}{p_end}
{p2colreset}{...}

{marker postestimation}{...}
{title:Postestimation}

{pstd}
Fitted values, forecasts, residuals and prediction intervals:
{break}
{cmd:. predict} [{it:type}] {newvar} {ifin} [{cmd:,} {it:statistic}
{opt l:evel(#)}]

{synoptset 35 tabbed}{...}
{synopthdr:statistic}
{synoptline}

{synopt :{opt xb}}One-step fitted values in the sample and point forecasts
        after it (the default).{p_end}
{synopt :{opt r:esiduals}}Residuals in the sample (relative errors for models
        with a multiplicative error).{p_end}
{synopt :{opt stdf}}Standard errors of the forecasts after the
        sample.{p_end}
{synopt :{opt l:ower}}Lower limits of the {opt level(#)}% prediction
        intervals after the sample.{p_end}
{synopt :{opt u:pper}}Upper limits of the {opt level(#)}% prediction
        intervals after the sample.{p_end}
{synopt :{opt l:evel(#)}}Level of the prediction intervals (default
        {helpb clevel:c(level)}).{p_end}

{synoptline}
{p2colreset}{...}

{pstd}
Add the forecast periods with {helpb tsappend}. {opt stdf}, {opt lower} and
{opt upper} are the values of {cmd:e(forecasts)}; they are missing in the
sample and, with a note, for models with a multiplicative trend or with an
additive error and a multiplicative season. The storage
type of {it:newvar} is honored (e.g. {cmd:predict float z}).

{pstd}
If observations of the estimation sample have been deleted, {cmd:predict}
gives the fitted values and residuals up to the first missing observation,
and no forecasts; if the first observation of the sample is missing, the
recursions cannot start, and {cmd:predict} stops with an error.

{pstd}
{bf:Replay.} {cmd:etsauto} without arguments redisplays the last results
(with {opt nomodels}, without the table of the model space).

{marker remarks}{...}
{title:Remarks}

{pstd}
{bf:Agreement with R.} {cmd:etsauto} selects the same model as
{cmd:forecast::ets()} (forecast 9.0.2) on the R datasets AirPassengers,
log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage, nottem,
sunspot.year, austres, ldeaths, uspop, Nile, LakeHuron, co2,
JohnsonJohnson, nhtemp, BJsales, wineind and woolyrnq. The log likelihood,
AICc, forecasts and 80% and 95% intervals agree to at least eight
significant digits; the differences in the last digits come from
floating-point arithmetic in the optimizer.

{pstd}
On short seasonal series with many initial states (e.g. a period of 24 with
{cmd:bounds(admissible)}), the Nelder-Mead path can end at a slightly
different point, with forecasts that differ by about 0.05%.

{pstd}
{bf:Scale.} As in R, the selected model and the forecasts are nearly but not
exactly invariant to the units of the series: the Nelder-Mead path depends
on them (a series multiplied by 1,000 can give forecasts that differ in the
fifth digit, in R and in {cmd:etsauto} alike).

{pstd}
{bf:Mata functions.} The Mata functions of {cmd:etsauto} are private to
{bf:etsauto.ado}; {bf:etsauto_p.ado}, the {cmd:predict} program, calls them
through {cmd:etsauto}.

{marker examples}{...}
{title:Examples}

{pstd}
Examples 1 to 3 show the use of {cmd:etsauto} with Stata data. Examples 4
and 5 reproduce {cmd:ets()} of R; the lines {cmd:* in R:} show the call of
{cmd:ets()} that gives the same model, and the comments below them the
result of R ({bf:forecast} 9.0.2) and of {cmd:etsauto}.

        * Example 1: annual data, the best model and forecasts
        * sample (life expectancy in the U.S., 1900-1999)
        {cmd:. sysuse uslifeexp, clear}
        {cmd:. tsset year}

        * model: all models without a season (annual data)
        {cmd:. etsauto le}
        * best model: ETS(A,A,N), AICc 625.608

        * a subsample and forecasts of 10 years with 95% intervals
        {cmd:. etsauto le if year >= 1950, forecast(10) nomodels}
        {cmd:. matrix list e(forecasts)}

        * Example 2: quarterly data, a restricted model space
        * sample (U.S. GNP, 1967q1-2002q2)
        {cmd:. sysuse gnp96, clear}

        * model
        {cmd:. etsauto gnp96}
        * best model: ETS(A,Ad,N), AICc 1800.257

        * the additive damped trend only, and models without a season with
        * an undamped trend
        {cmd:. etsauto gnp96, model(AAN) damped(true) nomodels}
        {cmd:. etsauto gnp96, model(ZZN) damped(false) nomodels}

        * additive models by the BIC, multiplicative trends allowed, and the
        * trace of the search
        {cmd:. etsauto gnp96, additive ic(bic) nomodels}
        {cmd:. etsauto gnp96, mtrend nomodels}
        {cmd:. etsauto gnp96, trace(1) nomodels}

        * Example 3: seasonal data with the period of the time variable
        * sample (Turkish sales, quarterly)
        {cmd:. webuse turksales, clear}

        * model: the period 4 is taken from tsset
        {cmd:. etsauto sales}
        * best model: ETS(M,Ad,M), AICc 203.060

        * Example 4: ets() of R
        * sample (AirPassengers; the time variable of air2 is not monthly,
        * so that period(12) gives R's frequency)
        {cmd:. webuse air2, clear}

        * in R: ets(AirPassengers)
        {cmd:. etsauto air, period(12)}
        * R and etsauto: ETS(M,Ad,M), AICc 1400.638

        * in R: ets(log(AirPassengers))
        {cmd:. generate double lair = ln(air)}
        {cmd:. etsauto lair, period(12) nomodels}
        * R and etsauto: ETS(M,A,M), AICc -203.483

        * in R: ets(AirPassengers, model = "MMM", damped = TRUE)
        {cmd:. etsauto air, period(12) model(MMM) damped(true) nomodels}
        * R and etsauto: ETS(M,Md,M), AICc 1398.709

        * in R: ets(AirPassengers, model = "MAM")
        {cmd:. etsauto air, period(12) model(MAM) nomodels}
        * R and etsauto: ETS(M,Ad,M) (the damping is chosen by the AICc)

        * in R: ets(AirPassengers, additive.only = TRUE, ic = "bic")
        {cmd:. etsauto air, period(12) additive ic(bic) nomodels}
        * R and etsauto: ETS(A,N,A), AICc 1568.609

        * in R: ets(AirPassengers, allow.multiplicative.trend = TRUE)
        {cmd:. etsauto air, period(12) mtrend nomodels}
        * R and etsauto: ETS(M,Md,M), AICc 1398.709

        * in R: ets(AirPassengers, ic = "aic"), ets(AirPassengers,
        *       restrict = FALSE) and ets(AirPassengers, bounds = "usual")
        {cmd:. etsauto air, period(12) ic(aic) nomodels}
        {cmd:. etsauto air, period(12) norestrict nomodels}
        {cmd:. etsauto air, period(12) bounds(usual) nomodels}
        * R and etsauto: ETS(M,Ad,M) in all three

        * in R: ets(AirPassengers, bounds = "admissible")
        {cmd:. etsauto air, period(12) bounds(admissible) nomodels}
        * R and etsauto: ETS(M,A,M), AICc 1394.192

        * in R: ets(AirPassengers, lower = c(.001, .001, .001, .85),
        *       upper = c(.99, .99, .99, .95))
        {cmd:. etsauto air, period(12) lower(.001 .001 .001 .85) }{...}
{cmd:upper(.99 .99 .99 .95) nomodels}
        * R and etsauto: ETS(M,A,M), AICc 1403.051

        * in R: ets(AirPassengers, model = "AAN", nmse = 6)
        {cmd:. etsauto air, period(12) model(AAN) nmse(6) nomodels}
        * R and etsauto: ETS(A,A,N), AICc 1737.729

        * in R: ets(window(AirPassengers, end = c(1958, 12)))
        {cmd:. etsauto air in 1/120, period(12) nomodels}
        * R and etsauto: ETS(M,Ad,M), AICc 1117.222

        * Example 5: forecasts and predict
        * in R: forecast(ets(AirPassengers), h = 12, level = 80)
        {cmd:. etsauto air, period(12) forecast(12) flevel(80) nomodels}
        {cmd:. matrix list e(forecasts)}
        * R and etsauto: h = 1, 441.802 [419.626, 463.978];
        *                h = 12, 451.969 [386.775, 517.164]

        * the same with predict on 12 added periods
        {cmd:. tsappend, add(12)}
        {cmd:. predict double air_hat}
        {cmd:. predict double air_res, residuals}
        {cmd:. predict double air_se, stdf}
        {cmd:. predict double air_lo, lower level(80)}
        {cmd:. predict double air_up, upper level(80)}
        {cmd:. list t air air_hat air_lo air_up in -14/-10}

        * results and the replay
        {cmd:. ereturn list}
        {cmd:. matrix list e(models)}
        {cmd:. display "best: `e(method)', row " e(bestmodel)}
        {cmd:. etsauto, nomodels}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:etsauto} stores the following in {cmd:e()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(ll)}}log likelihood{p_end}
{synopt:{cmd:e(aic)}}AIC{p_end}
{synopt:{cmd:e(aicc)}}corrected AIC{p_end}
{synopt:{cmd:e(bic)}}BIC{p_end}
{synopt:{cmd:e(sigma2)}}innovation variance{p_end}
{synopt:{cmd:e(mse)}}one-step mean squared error{p_end}
{synopt:{cmd:e(amse)}}average multistep mean squared error over
       {opt nmse()} steps{p_end}
{synopt:{cmd:e(k)}}number of parameters and initial states plus one{p_end}
{synopt:{cmd:e(period)}}seasonal period, R's {cmd:$m}{p_end}
{synopt:{cmd:e(bestmodel)}}row of the best model in {cmd:e(models)}{p_end}
{synopt:{cmd:e(maxllf)}}row of the model with the largest LLF{p_end}
{synopt:{cmd:e(minaic)}}row of the model with the smallest AIC{p_end}
{synopt:{cmd:e(minsic)}}row of the model with the smallest SIC (BIC){p_end}
{synopt:{cmd:e(minaicc)}}row of the model with the smallest AICc{p_end}
{synopt:{cmd:e(alpha)}}smoothing parameter of the level{p_end}
{synopt:{cmd:e(beta)}}smoothing parameter of the trend (missing if
       none){p_end}
{synopt:{cmd:e(gamma)}}smoothing parameter of the season (missing if
       none){p_end}
{synopt:{cmd:e(phi)}}damping parameter (missing if not damped){p_end}
{synopt:{cmd:e(tmin)}}first time of the sample{p_end}
{synopt:{cmd:e(tmax)}}last time of the sample{p_end}
{synopt:{cmd:e(tdelta)}}time delta{p_end}
{synopt:{cmd:e(flevel)}}level of the prediction intervals (with
       {opt forecast()}){p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:etsauto}{p_end}
{synopt:{cmd:e(method)}}the best model, e.g. {bf:ETS(M,Ad,M)}{p_end}
{synopt:{cmd:e(error)}}error: {bf:A} or {bf:M}{p_end}
{synopt:{cmd:e(trend)}}trend: {bf:N}, {bf:A} or {bf:M}{p_end}
{synopt:{cmd:e(season)}}season: {bf:N}, {bf:A} or {bf:M}{p_end}
{synopt:{cmd:e(damped)}}{bf:true} or {bf:false}{p_end}
{synopt:{cmd:e(ic)}}selection criterion{p_end}
{synopt:{cmd:e(bounds)}}parameter space{p_end}
{synopt:{cmd:e(depvar)}}name of the dependent variable{p_end}
{synopt:{cmd:e(timevar)}}name of the time variable{p_end}
{synopt:{cmd:e(title)}}title in the output{p_end}
{synopt:{cmd:e(predict)}}{cmd:etsauto_p}{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}smoothing parameters and initial states (R's
       {cmd:$par}){p_end}
{synopt:{cmd:e(initstate)}}full initial state: {it:l}, {it:b}, {it:s}1, ...,
       {it:s}{it:m}{p_end}
{synopt:{cmd:e(laststate)}}state after the last observation{p_end}
{synopt:{cmd:e(models)}}all estimated models: error ({bf:1} A, {bf:2} M),
       trend and season ({bf:0} N, {bf:1} A, {bf:2} M), damped, alpha, beta,
       gamma, phi, LLF, AIC, SIC, AICc, sigma2 and {it:k}{p_end}
{synopt:{cmd:e(forecasts)}}step, time, mean, lower and upper (with
       {opt forecast()}){p_end}

{p2col 5 23 26 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}
{p2colreset}{...}

{pstd}
The criteria of {cmd:e(models)} have the order and the names of
{cmd:r(models)} of {helpb arimaauto}: LLF, AIC, SIC and AICc. The hidden
scalar {cmd:e(m)}, listed by {cmd:ereturn list, all}, repeats
{cmd:e(period)} (R's {cmd:$m}, used by {helpb xtetsu}).

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:etsauto} skips the models that cannot be estimated ({bf:Inf} with
{opt trace(1)}). It stops with an error message in the following cases:

{phang2}{c -} {it:command may not be used with panel data; see xtetsu}
(r(459)): use {helpb xtetsu};{p_end}
{phang2}{c -} {it:the sample of ... must be a contiguous time series without}
{it:gaps or missing values} (r(459)): restrict the sample with {cmd:if} or
{cmd:in} or fill the gaps;{p_end}
{phang2}{c -} {it:model() must be three letters ...}, {it:ic() must be aicc,}
{it:aic or bic (sic)}, {it:bounds() must be both, usual or admissible},
{it:damped() must be true or false}, {it:nmse() must be between 1 and 30}
and {it:lower limits must be less than upper limits} (r(198)): invalid
options;{p_end}
{phang2}{c -} {it:not enough observations} (r(2001)): {it:n} ≤ the number of
parameters + 4 (R falls back to {cmd:HoltWinters()}); restrict
{opt model()};{p_end}
{phang2}{c -} {it:nonseasonal data} or {it:frequency too high} (r(459)): a
seasonal {opt model()} with a period of 1 or above 24;{p_end}
{phang2}{c -} {it:forbidden model combination} (r(459)): a model with
infinite variance (e.g. {cmd:model(AAM)}) or a damped model without a trend;
use {opt norestrict} or another model;{p_end}
{phang2}{c -} {it:inappropriate model for data with negative or zero values}
(r(459)): multiplicative components need positive data;{p_end}
{phang2}{c -} {it:the series is constant} (r(459)) and {it:no model able to}
{it:be fitted} (r(430)): there is nothing to fit;{p_end}
{phang2}{c -} {it:only one of xb, residuals, stdf, lower and upper is}
{it:allowed} (r(198), {cmd:predict}): choose one statistic;{p_end}
{phang2}{c -} {it:the estimation sample has changed: its first observation}
{it:is missing} (r(459), {cmd:predict}): restore the data or refit the
model.{p_end}

{pstd}
With a period above 24 and a season {bf:Z}, a note says that the season is
ignored; {cmd:predict} with {opt stdf}, {opt lower} or {opt upper} after a
model with a multiplicative trend, or with an additive error and a
multiplicative season, notes that there are no analytical intervals.

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:Short and constant series.} A series with too few
observations for the model space ({it:n} ≤ #parameters + 4) and a constant
series stop with an error, whereas R falls back to {cmd:HoltWinters()} or
fits ETS(A,N,N).{p_end}
{phang}{c -} {bf:Fixed parameters and transformations.} Smoothing
parameters fixed by the user, Box-Cox transformations ({cmd:lambda}) and
optimization criteria other than the likelihood are not available.{p_end}
{phang}{c -} {bf:Simulated intervals.} Models with a multiplicative trend
and models with an additive error and a multiplicative season (with
{opt norestrict}) have point forecasts only (R simulates their
intervals).{p_end}
{phang}{c -} {bf:Contiguous sample.} The sample must be a contiguous series
without gaps or missing values.{p_end}
{phang}{c -} {bf:Optimizer path.} On short seasonal series with many initial
states, the Nelder-Mead path can end at a slightly different point than in
R (forecasts within about 0.05%).{p_end}

{marker whatsnew}{...}
{title:What's new in version 1.0.2}

{pstd}
Version 1.0.2 changes the documentation only: the citation below points to
the entry of {cmd:etsauto} in RePEc. The results are those of version 1.0.0.

{title:What's new in version 1.0.0}

{pstd}
Version 1.0.0 is the first release. It ports {cmd:ets()} of the R package
{bf:forecast} to Mata and is aligned with {helpb arimaauto}:

{p 8 10 2}
- the model space, initial states, Nelder-Mead estimation, admissibility
conditions and analytical prediction intervals of R, with the arguments of
{cmd:ets()} as options;{p_end}
{p 8 10 2}
- {cmd:e(models)} with the criteria in the order and with the names of
{cmd:r(models)} of {helpb arimaauto}, and the rows of the best models by
each criterion ({cmd:e(bestmodel)}, {cmd:e(maxllf)}, {cmd:e(minaic)},
{cmd:e(minsic)} and {cmd:e(minaicc)});{p_end}
{p 8 10 2}
- {cmd:e(period)}, the period 52 for weekly data and {cmd:ic(sic)} as a
synonym of {cmd:ic(bic)}, as in {cmd:arimaauto, r};{p_end}
{p 8 10 2}
- options {opt forecast()}, {opt flevel()}, {opt trace()} and
{opt nomodels} (also on replay);{p_end}
{p 8 10 2}
- {cmd:predict} with fitted values, forecasts, residuals, standard errors
of the forecasts and prediction limits;{p_end}
{p 8 10 2}
- a perfect fit is selected as in R, with its log likelihood and criteria
stored as missing;{p_end}
{p 8 10 2}
- detailed examples, with the calls of {cmd:ets()} of R that give the same
models, and the certification file {bf:etsauto_certification.do}, which
checks the model, the likelihood, the criteria and the forecasts against
R.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
The Mata port of the {bf:ets()} logic of the R package {bf:forecast} was
prepared with the assistance of Claude (Anthropic), an AI assistant.

{pstd}
    Thanks for citing this software and my works on the topic:

{p 8 8 2}
    Bolotov, I. (2026). ETSAUTO: Stata module to find the best exponential
    smoothing state space model, as the ets() function of the R package
    forecast. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s460085.html"}.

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
