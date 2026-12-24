{smcl}
{* *! version 0.3.0  2026-12-19}{...}
{viewerjumpto "Syntax" "rateshrink##syntax"}{...}
{viewerjumpto "Description" "rateshrink##description"}{...}
{viewerjumpto "Options" "rateshrink##options"}{...}
{viewerjumpto "Methods" "rateshrink##methods"}{...}
{viewerjumpto "Stored results" "rateshrink##results"}{...}
{viewerjumpto "Examples" "rateshrink##examples"}{...}
{viewerjumpto "Remarks" "rateshrink##remarks"}{...}
{viewerjumpto "Citation" "rateshrink##citation"}{...}

{title:Title}

{p2colset 5 19 21 2}{...}
{p2col :{cmd:rateshrink} {hline 2}}Empirical-Bayes shrinkage for noisy small-denominator rates{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 16 2}
{cmd:rateshrink} {ifin}{cmd:,} {opth s:uccess(varname)} {opth d:enominator(varname)}
{opth gen:erate(newvar)} [{it:options}]

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab :Required}
{synopt :{opth s:uccess(varname)}}numerator: successes (counts) per unit{p_end}
{synopt :{opth d:enominator(varname)}}denominator: trials ({cmd:ebbeta}) or exposure ({cmd:ebgamma}){p_end}
{synopt :{opth gen:erate(newvar)}}new variable for the shrunken rates{p_end}

{syntab :Optional}
{synopt :{cmd:type(}{it:ebbeta}|{it:ebgamma}{cmd:)}}shrinkage model; default is {cmd:ebbeta}{p_end}
{synopt :{cmd:method(}{it:mm}|{it:ml}{cmd:)}}how the prior is fit: method of moments (the default) or maximum likelihood{p_end}
{synopt :{opt pri:or(# #)}}use this alpha and beta as the prior instead of fitting one{p_end}
{synopt :{opt ci(#)}}also generate {it:newvar}{cmd:_lb} and {it:newvar}{cmd:_ub}, the {it:#}% equal-tailed posterior interval{p_end}
{synopt :{opth id(varname)}}unit identifier used to label, in the summary line, the unit whose rate moved most{p_end}
{synopt :{opth rel(newvar)}}also generate each unit's Beta-binomial reliability, {it:n}/({it:n} + alpha + beta); {cmd:type(ebbeta)} only{p_end}
{synopt :{opth adams(newvar)}}also generate the Adams (2009) signal-to-noise reliability, for comparison; {cmd:type(ebbeta)} only{p_end}
{synopt :{opt thr:eshold(#)}}a rate between 0 and 1; use with {cmd:pbelow()}{p_end}
{synopt :{opth pbel:ow(newvar)}}also generate each unit's posterior probability that its true rate is below {cmd:threshold()}; {cmd:type(ebbeta)} only{p_end}
{synopt :{opt minr:el(#)}}report the caseload a unit needs to reach reliability {it:#}; {cmd:type(ebbeta)} only{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:rateshrink} stabilizes rates computed on small denominators.  Each
unit (a site, clinic, county, or program) has a rate: a count divided by a
denominator, such as the share of a site's enrolled clients who complete a
program (completers out of enrollees) or the number of incidents per
person-year in a county.  Raw rates from units with few cases are noisy by
construction: a single event at a five-person site can send its rate to the
top or bottom of a ranking even though one event among five people is weak
evidence about the site's true rate.  {cmd:rateshrink} pulls each unit's raw
rate toward the overall mean, and the fewer cases a unit has, the stronger
the pull: the rate of a unit with 5 cases is pulled hard toward the average,
while the rate of a unit with 500 barely moves.  The result is a set of
rates stable enough for dashboards, rankings, and benchmarking.

{pstd}
The reliability options ({cmd:rel()}, {cmd:adams()}, {cmd:threshold()} with
{cmd:pbelow()}, and {cmd:minrel()}) implement the methods in Field, Malone,
Dong, {bf:Booth}, and Hastings (2026), {it:Health Services and Outcomes Research}
{it:Methodology}; see {help rateshrink##methods:Methods} and
{help rateshrink##citation:Citation}.

{pstd}
Two models are available.  {cmd:type(ebbeta)} (the default) is Beta-binomial
shrinkage for proportions, where {cmd:success()} out of {cmd:denominator()}
trials is a fraction between 0 and 1.  {cmd:type(ebgamma)} is Poisson-gamma
shrinkage for event rates with exposure denominators (events per
person-year, per 1,000 residents, and so on), where {cmd:success()} may
exceed {cmd:denominator()}.  In both cases the prior is estimated from the
data, by the method of moments (the default) or by maximum likelihood with
{cmd:method(ml)}, or supplied with {cmd:prior()}, and each shrunken rate is
the posterior mean:
an exact precision-weighted blend of the unit's own raw rate and the grand
mean.

{pstd}
After running, {cmd:rateshrink} prints the estimated prior and a one-line
summary of the largest move (max |raw − shrunken|) and the unit whose rate
moved most.  The largest moves tend to occur at units with small
denominators, which is what shrinkage is designed to do.  The rate of a
mid-size unit with an extreme raw rate can also move far.


{marker options}{...}
{title:Options}

{phang}{opth success(varname)} and {opth denominator(varname)} name the
numerator and denominator.  Both must be nonnegative and the denominator
strictly positive.  Under {cmd:type(ebbeta)}, {cmd:success()} must not
exceed {cmd:denominator()}; if your data are event counts against exposure,
use {cmd:type(ebgamma)} instead.  If every count is zero, or under
{cmd:type(ebbeta)} every count equals its denominator, there is nothing to
shrink and the command exits with error 459.{p_end}

{phang}{opth generate(newvar)} names the new variable for the shrunken
rates.  It must not already exist.  With {cmd:ci()}, {it:newvar}{cmd:_lb}
and {it:newvar}{cmd:_ub} must also be new.{p_end}

{phang}{cmd:type(ebbeta)} fits a Beta(alpha, beta) prior to the observed
proportions and returns the Beta-binomial posterior mean
(y + alpha)/(n + alpha + beta).
{cmd:type(ebgamma)} fits a Gamma(alpha, beta) prior (rate
parameterization) to the observed rates and returns the Poisson-gamma
posterior mean (y + alpha)/(E + beta), with E the exposure.{p_end}

{phang}{cmd:method(mm)} (the default) fits the prior by the method of
moments described under {help rateshrink##methods:Methods}.
{cmd:method(ml)} fits it by maximum likelihood: of the beta-binomial
distribution under {cmd:type(ebbeta)}, and of the negative binomial
distribution (the Poisson-gamma marginal, with the denominator as exposure)
under {cmd:type(ebgamma)}.  The paper's R code fits the prior by maximum
likelihood, so {cmd:method(ml)} reproduces the paper's prior and every
result built from it; see {help rateshrink##methods:Methods}.  The
log likelihood at the reported prior is stored in {cmd:r(ll)}.{p_end}

{phang}{opt prior(# #)} supplies alpha and beta directly, both greater than
0, and skips estimation: Beta(alpha, beta) under {cmd:type(ebbeta)} and
Gamma(alpha, rate beta) under {cmd:type(ebgamma)}.  Use it to reproduce a
published prior, for example {cmd:prior(31.53 47.53)} from Field, Malone,
Dong, {bf:Booth}, and Hastings (2026), or to apply a prior fit on an earlier year or a reference
population to new data.  Because nothing is estimated, {cmd:prior()} works
with any number of units, even one, and with data in which every count is
zero.  It may not be combined with {cmd:method()}.{p_end}

{phang}{opt ci(#)} generates the equal-tailed {it:#}% posterior interval
for each unit.  For {cmd:ebbeta} the posterior is
Beta(y + alpha, n − y + beta) and quantiles come from {helpb invibeta()};
for {cmd:ebgamma} the posterior is Gamma(y + alpha, rate E + beta) and
quantiles come from {helpb invgammap()}.  {it:#} is a level such as 90 or
95 and must be strictly between 0 and 100; {cmd:ci(0)} and {cmd:ci(100)}
are errors.  Omit {cmd:ci()} for no interval.{p_end}

{phang}{opth id(varname)} labels the unit whose rate moved most in the
summary line with that variable's value (string or numeric) instead of the observation
number.  Whole-number values print in full, so a 10-digit provider number
appears as typed.{p_end}

{phang}{opth rel(newvar)} generates each unit's Beta-binomial reliability,
{it:n}/({it:n} + alpha + beta), using the estimated prior.  It equals the
weight on the unit's own raw rate in the posterior mean, so it lies in
(0, 1) and rises with the denominator.  Available only with
{cmd:type(ebbeta)}; with {cmd:type(ebgamma)}, {cmd:rel()} exits with
error 198 because this reliability statistic is defined under the
Beta-binomial model.  The name must differ from {cmd:generate()} and,
with {cmd:ci()}, from its {cmd:_lb} and {cmd:_ub} names.  The mean
reliability is stored in {cmd:r(meanrel)}.{p_end}

{phang}{opth adams(newvar)} generates the reliability of Adams (2009),
var(p)/(var(p) + p-hat(1 − p-hat)/n), where var(p) =
alpha·beta/((alpha + beta)^2(alpha + beta + 1)) is the variance of the
fitted prior and p-hat is the unit's own raw rate.  It is provided so you
can compare the two statistics on your data, as Field, Malone, Dong, {bf:Booth}, and Hastings (2026) do.
Because its error term uses the unit's own rate, a unit with a raw rate of
0 or 1 gets an Adams reliability of 1 at any caseload, and units with rates
far from the middle get higher values than their caseload supports.  The
mean is stored in {cmd:r(meanadams)}.{p_end}

{phang}{opt threshold(#)} and {opth pbelow(newvar)} go together.
{cmd:pbelow()} generates, for each unit, the posterior probability that its
true rate is below the rate {it:#} set in {cmd:threshold()}, computed from
the unit's posterior Beta(y + alpha, n − y + beta) with {helpb ibeta()}.
Use it to ask whether a site's true rate is below a benchmark, for example
{cmd:threshold(0.2)}, instead of comparing a noisy raw rate with the
benchmark.  The threshold is stored in {cmd:r(threshold)}.{p_end}

{phang}{opt minrel(#)} reports the smallest whole caseload {it:n} at which
the reliability {it:n}/({it:n} + alpha + beta) reaches {it:#}, that is,
{it:n} ≥ M·{it:#}/(1 − {it:#}) with M = alpha + beta.  A reliability of 0.5
needs a caseload equal to the prior sample size M.  Use it to set a minimum
caseload for reporting.  The target and the caseload are stored in
{cmd:r(minrel)} and {cmd:r(minn)}.{p_end}

{phang}The names in {cmd:generate()}, {cmd:rel()}, {cmd:adams()},
{cmd:pbelow()}, and the {cmd:_lb} and {cmd:_ub} bounds must all differ.{p_end}


{marker methods}{...}
{title:Methods}

{pstd}
{bf:Beta-binomial (type(ebbeta)).}  Let p-bar and s2 be the unweighted mean
and variance of the raw proportions, and let v-bar be the average binomial
sampling variance p-bar(1 − p-bar)/n across units.  The between-unit
variance is estimated as tau2 = s2 − v-bar, the prior sample
size as M = p-bar(1 − p-bar)/tau2 − 1, and the prior parameters as
alpha = M·p-bar and beta = M·(1 − p-bar).  In effect, the prior adds M
cases at the grand mean to each unit's own cases.  If tau2 is below
1e−6·p-bar(1 − p-bar), no between-unit variance is detectable:
tau2 is set to that floor, so M = 999,999 and every rate shrinks almost
fully to the grand mean, and a note is printed.  The floor is relative to
p-bar(1 − p-bar), so a small but real variance of a rare-event rate is
used as estimated.  If M is not positive
(the observed variance is at or beyond the binomial ceiling),
{cmd:rateshrink} falls back to a uniform prior (alpha = beta = 1) and
prints a note.

{pstd}
{bf:Poisson-gamma (type(ebgamma)).}  The grand rate r-bar is
exposure-weighted (total events / total exposure).  The between-unit
variance is the Marshall (1991) moment estimator: the exposure-weighted
variance of the raw rates minus the expected Poisson sampling variance
r-bar/E-bar, where E-bar is the mean exposure.  The prior is then
beta = r-bar/tau2 and alpha = r-bar·beta, so the prior mean is r-bar and,
in effect, the prior adds beta units of exposure at the grand rate to each
unit's own exposure.  If tau2 is below 1e−6·r-bar^2, no between-unit variance
is detectable: tau2 is set to that floor, so alpha = 1e6, rates shrink
almost fully to the grand rate, and a note is printed.  Because the floor
scales with r-bar^2, rescaling the exposure (person-years to 1,000
person-years) rescales the results exactly.

{pstd}
In both models the posterior mean is a weighted average of the unit's raw
rate and the prior mean, with weight n/(n + M) (or E/(E + beta)) on the raw
rate.

{pstd}
{bf:Maximum likelihood (method(ml)).}  Under {cmd:type(ebbeta)} the counts
follow a beta-binomial distribution with parameters alpha and beta; under
{cmd:type(ebgamma)} they follow a negative binomial distribution with
shape alpha and mean E·alpha/beta.  {cmd:rateshrink} first computes the
score for between-unit variance at "no between-unit variance" (Tarone's
statistic, the sum of (y − n·p)^2 − n·p(1 − p) at the pooled rate p, for
{cmd:ebbeta}; the sum of (y − E·r)^2 − y for {cmd:ebgamma}).  If the score
is positive, it searches the profile log likelihood over the prior size
(M under {cmd:ebbeta}, alpha under {cmd:ebgamma}) from 0.001 to the floor
size, on a grid and then by golden section, solving for the prior mean at
each size.  Newton-Raphson steps with exact first and second derivatives
then finish the fit.  If the score is not positive, or the profile is
highest at the floor size, the maximum is at the boundary: the prior is set
at the floor around the pooled rate (M = 999,999 for {cmd:ebbeta},
alpha = 1e6 for {cmd:ebgamma}), a note is printed, and {cmd:r(floor)} is 1.
If under {cmd:ebbeta} the profile is highest at a prior size of 0.001
(rates near 0 and 1 only), the command falls back to Beta(1, 1), as
{cmd:method(mm)} does, and {cmd:r(fallback)} is 1.  If the final Newton
steps do not reach a maximum, the command exits with error 430.

{pstd}
{bf:Which estimator.}  The R code that accompanies Field, Malone, Dong,
{bf:Booth}, and Hastings (2026) fits the Beta prior by maximum likelihood ({cmd:vglm()} with the
{cmd:betabinomial} family from the R package VGAM), and {cmd:method(ml)}
reproduces it.  On the paper's 99-county Most-Mod data, {cmd:method(ml)}
gives alpha = 31.53 and beta = 47.53 (M = 79.06), the values in the paper,
and {cmd:minrel(0.7)} gives a caseload of 185.  The default
{cmd:method(mm)} gives M = 65.4 on the same data, reliabilities that differ
by up to 0.05, and a caseload of 153.  In simulations with 50 units and
true M = 40, the typical error in M was a factor of about 1.3 with
{cmd:method(ml)} and about 2 with {cmd:method(mm)}, and 95% intervals
covered the true rates 95% of the time with {cmd:method(ml)} and 90% with
{cmd:method(mm)}.  Use {cmd:method(ml)} to report reliabilities or
caseload floors next to the paper's.  {cmd:method(mm)} stays the default so
that results from earlier versions do not change.

{pstd}
{bf:Methods and references.}  Under the Beta-binomial model, the weight a
unit's own data receives, n/(n + alpha + beta), is the same number as a
CTT-coherent reliability statistic for that unit, so the shrinkage factor
{cmd:rateshrink} applies and the reliability {cmd:rel()} reports are one
and the same quantity.  This identity, and the case for it as a more stable
alternative to the Adams (2009) signal-to-noise approach used in provider
profiling, is developed in Field, S., Malone, P., Dong, F., {bf:Booth, E.}, and
Hastings, P. (2026), "Rethinking 'signal-to-noise': a coherent
beta-binomial reliability formulation for assessing quality measures,"
{it:Health Services and Outcomes Research Methodology},
{browse "https://doi.org/10.1007/s10742-026-00403-x"}.  Their result: the
reliability depends only on the caseload, so a minimum caseload is a sound
reporting rule, while the Adams reliability ({cmd:adams()}) diverges from it
for small units and for rates near 0 or 1.  Replication materials:
{browse "https://github.com/ericabooth/BetaBinomialPaperMaterials"}.


{marker results}{...}
{title:Stored results}

{pstd}{cmd:rateshrink} stores in {cmd:r()}:{p_end}
{synoptset 16 tabbed}{...}
{synopt :{cmd:r(N)}}number of units used{p_end}
{synopt :{cmd:r(alpha)}}prior alpha (estimated, or as given in {cmd:prior()}){p_end}
{synopt :{cmd:r(beta)}}prior beta (estimated, or as given in {cmd:prior()}){p_end}
{synopt :{cmd:r(mean)}}prior mean (the shrinkage target){p_end}
{synopt :{cmd:r(M)}}prior size: the prior sample size alpha + beta ({cmd:ebbeta}) or the prior exposure beta ({cmd:ebgamma}){p_end}
{synopt :{cmd:r(sd)}}standard deviation of the true rates under the prior{p_end}
{synopt :{cmd:r(maxmove)}}max |raw − shrunken| across units{p_end}
{synopt :{cmd:r(floor)}}1 if no between-unit variance was detectable and the prior was set at the floor, else 0{p_end}
{synopt :{cmd:r(fallback)}}1 if {cmd:ebbeta} fell back to the uniform prior Beta(1, 1), else 0{p_end}
{synopt :{cmd:r(ll)}}log likelihood at the reported prior (only with {cmd:method(ml)}){p_end}
{synopt :{cmd:r(converged)}}1 if maximum likelihood found an interior maximum, 0 if a boundary rule set the prior (only with {cmd:method(ml)}){p_end}
{synopt :{cmd:r(meanrel)}}mean Beta-binomial reliability (only with {cmd:rel()}){p_end}
{synopt :{cmd:r(meanadams)}}mean Adams (2009) reliability (only with {cmd:adams()}){p_end}
{synopt :{cmd:r(threshold)}}the {cmd:threshold()} rate (only with {cmd:pbelow()}){p_end}
{synopt :{cmd:r(minrel)}}target reliability (only with {cmd:minrel()}){p_end}
{synopt :{cmd:r(minn)}}caseload that reaches {cmd:r(minrel)} (only with {cmd:minrel()}){p_end}
{synopt :{cmd:r(type)}}shrinkage model used: {cmd:ebbeta} or {cmd:ebgamma}{p_end}
{synopt :{cmd:r(method)}}how the prior was obtained: {cmd:mm}, {cmd:ml}, or {cmd:prior}{p_end}
{synopt :{cmd:r(maxunit)}}label of the unit whose rate moved most{p_end}
{synopt :{cmd:r(generate)}}name of the generated variable{p_end}
{p2colreset}{...}


{marker examples}{...}
{title:Examples}

{pstd}Proportions: 50 simulated sites, caseloads 5 to 500, completion rates
(completers {cmd:y} out of enrollees {cmd:n}) near 0.20{p_end}

{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set seed 20260706}{p_end}
{phang2}{cmd:. set obs 50}{p_end}
{phang2}{cmd:. gen site  = _n}{p_end}
{phang2}{cmd:. gen n     = 5 + int(495*runiform()^2)}{p_end}
{phang2}{cmd:. gen ptrue = rbeta(8, 32)}{p_end}
{phang2}{cmd:. gen y     = rbinomial(n, ptrue)}{p_end}
{phang2}{cmd:. rateshrink, success(y) denominator(n) generate(pshrunk) id(site)}{p_end}
{phang2}{cmd:. return list}{p_end}

{pstd}Add a 95% posterior interval{p_end}

{phang2}{cmd:. rateshrink, success(y) denominator(n) generate(pshrunk2) ci(95)}{p_end}

{pstd}Also report each site's Beta-binomial reliability{p_end}

{phang2}{cmd:. rateshrink, success(y) denominator(n) generate(pshrunk3) rel(reliab)}{p_end}
{phang2}{cmd:. display r(meanrel)}{p_end}

{pstd}Compare with the Adams (2009) reliability, ask how likely each site's
true completion rate is to be below 0.15, and find the caseload for
reliability 0.7{p_end}

{phang2}{cmd:. rateshrink, success(y) denominator(n) generate(pshrunk4) rel(rel4) adams(adams4) threshold(0.15) pbelow(pbelow4) minrel(0.7)}{p_end}
{phang2}{cmd:. display r(minn)}{p_end}
{phang2}{cmd:. list site n y rel4 adams4 pbelow4 if adams4 > rel4 + 0.2}{p_end}

{pstd}Fit the prior by maximum likelihood, as the paper's R code does, and
compare the prior size and caseload with the moment fit above{p_end}

{phang2}{cmd:. rateshrink, success(y) denominator(n) generate(pshrunk5) method(ml) rel(rel5) minrel(0.7)}{p_end}
{phang2}{cmd:. display r(M) "  " r(minn) "  " r(ll)}{p_end}

{pstd}Apply a prior fit earlier, here alpha = 8 and beta = 32, to the same
sites without estimating one{p_end}

{phang2}{cmd:. rateshrink, success(y) denominator(n) generate(pshrunk6) prior(8 32) rel(rel6)}{p_end}

{pstd}Plot raw versus shrunken; points off the 45-degree line are sites
with small denominators, whose rates are pulled toward the mean{p_end}

{phang2}{cmd:. gen praw = y/n}{p_end}
{phang2}{cmd:. twoway (function y = x, range(0 .6) lpattern(dash)) (scatter pshrunk praw [aweight=n], msymbol(Oh))}{p_end}

{pstd}Event rates with exposure: county incidents per person-year{p_end}

{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set obs 30}{p_end}
{phang2}{cmd:. gen county = _n}{p_end}
{phang2}{cmd:. gen pyears = 20 + int(2000*runiform()^2)}{p_end}
{phang2}{cmd:. gen mu     = rgamma(4, .05)}{p_end}
{phang2}{cmd:. gen events = rpoisson(pyears*mu)}{p_end}
{phang2}{cmd:. rateshrink, success(events) denominator(pyears) generate(rshrunk) type(ebgamma) ci(90) id(county)}{p_end}
{phang2}{cmd:. rateshrink, success(events) denominator(pyears) generate(rshrunk2) type(ebgamma) method(ml)}{p_end}


{marker remarks}{...}
{title:Remarks}

{pstd}
In these remarks, a unit's raw rate is its count divided by its
denominator: y successes out of n cases under {cmd:type(ebbeta)}, or
y events over exposure E under {cmd:type(ebgamma)}.  Its true rate is the
rate it would show over a very large number of cases or a very large
exposure.  Shrinkage matters most for the small units: it keeps one or two
chance events from putting a five-person program at the top or bottom of a
ranking.  It is not a substitute for modeling known structure; if true
rates differ systematically between groups of units (by region, program
type), consider shrinking within groups by running {cmd:rateshrink}
with {cmd:if} on each group, or a full multilevel model
({helpb melogit}, {helpb mepoisson}) when covariates matter.

{pstd}
{bf:Assumptions.}  The model treats the units as exchangeable: each unit's
true rate is a draw from one common prior, and nothing known in advance
makes one unit's rate higher than another's.  Within a unit,
{cmd:type(ebbeta)} assumes independent trials with a common probability
(binomial counts) and {cmd:type(ebgamma)} assumes Poisson counts.  The
prior is fit to the units in the estimation sample, after {cmd:if},
{cmd:in}, and missing values are applied, so a unit's shrunken rate depends
on which other units are in the run.  Counts need not be whole numbers;
non-integer counts are used as given.

{pstd}
{bf:Few units.}  The prior is estimated from the same units whose rates it
shrinks, and the posterior intervals are computed as if it were known.  With many units this
matters little: in simulations with 100 units, 95% intervals covered the
true rates about 95% of the time.  With few units it matters a great deal:
with 12 units of 5 to 49 cases each, about a quarter of samples showed no
detectable between-unit variance, so every rate shrank to the grand mean,
and 95% intervals covered the true rates about 65% of the time.  A
maximum-likelihood fit of the prior did about as badly in that design.
With fewer than about 20 units, report the shrunken rates and intervals
with that caution; {cmd:rateshrink} prints a note when fewer than 20 units
enter the estimate.

{pstd}
{bf:Flagging units.}  Shrinkage pulls the rates of truly extreme units
toward the mean as well as noisy ones, so to flag units, use {cmd:pbelow()} with a stated threshold
and probability instead of ranking the shrunken rates alone.

{pstd}
A denominator of zero is an error.  The paper's R code drops such units
before fitting; {cmd:if} {it:denominator} {cmd:> 0} does the same here.
Weights and the {cmd:by} prefix are not supported; to shrink within groups,
run the command once per group with {cmd:if}.


{marker citation}{...}
{title:Citation}

{pstd}
If you use {cmd:rateshrink}, please cite the methods paper and the package:{p_end}

{phang}
Field, S., P. Malone, F. Dong, {bf:E. Booth}, and P. Hastings. 2026.
Rethinking "signal-to-noise": a coherent beta-binomial reliability
formulation for assessing quality measures.
{it:Health Services and Outcomes Research Methodology}.
{browse "https://doi.org/10.1007/s10742-026-00403-x"}.{p_end}

{phang}
{bf:Booth, E. A.} 2026. rateshrink: Stata module for empirical-Bayes shrinkage of
noisy small-denominator rates. Version 0.3.0.
{browse "https://github.com/ericabooth/rateshrink-stata-public"}.{p_end}


{title:Companion book}

{pstd}
{cmd:rateshrink} is used in Chapters 7 and 15 of:{p_end}

{phang}
Booth, E. A., and E. Teas.  January 2027.
{it:Applied Program Evaluation Using Stata: A Practical Workflow from Data to}
{it:Deliverables}.  Austin, TX: Applied Evidence Press.
{browse "https://ericabooth.github.io/applied-evaluation-stata/"}{p_end}


{title:Author}

{pstd}
Eric A. Booth, Sr Researcher, Texas 2036{break}
Support: eric.a.booth@gmail.com
