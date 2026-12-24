{smcl}
{* *! version 0.3.0  24dec2026  Eric A. Booth, Sr Researcher, Texas 2036}{...}
{vieweralsosee "[R] regress" "help regress"}{...}
{vieweralsosee "[R] logit" "help logit"}{...}
{vieweralsosee "[MV] cluster kmeans" "help cluster kmeans"}{...}
{vieweralsosee "[D] xtile" "help xtile"}{...}
{viewerjumpto "Quick start" "peerpick##quickstart"}{...}
{viewerjumpto "Installation" "peerpick##install"}{...}
{viewerjumpto "Syntax" "peerpick##syntax"}{...}
{viewerjumpto "Description" "peerpick##description"}{...}
{viewerjumpto "Three choices" "peerpick##choices"}{...}
{viewerjumpto "When nothing names the group" "peerpick##rationale"}{...}
{viewerjumpto "Methods" "peerpick##methods"}{...}
{viewerjumpto "Options" "peerpick##options"}{...}
{viewerjumpto "What peerpick leaves behind" "peerpick##output"}{...}
{viewerjumpto "Pruning rules and checks" "peerpick##pruning"}{...}
{viewerjumpto "Comparing methods" "peerpick##compare"}{...}
{viewerjumpto "The matches as data" "peerpick##matches"}{...}
{viewerjumpto "Do the peers predict the outcome?" "peerpick##validate"}{...}
{viewerjumpto "Checking the choice" "peerpick##checks"}{...}
{viewerjumpto "Examples" "peerpick##examples"}{...}
{viewerjumpto "The simulator" "peerpick##simulator"}{...}
{viewerjumpto "Limitations" "peerpick##limits"}{...}
{viewerjumpto "Stored results" "peerpick##results"}{...}
{viewerjumpto "Related commands" "peerpick##related"}{...}
{viewerjumpto "References" "peerpick##refs"}{...}
{viewerjumpto "Author" "peerpick##author"}{...}

{title:Title}

{phang}
{bf:peerpick} {hline 2} Choose a comparison group for one unit, and check how much the choice matters


{marker quickstart}{...}
{title:Quick start}

{pstd}
Ten Texas counties most like Webb County on poverty, population, and share
Hispanic, drawn from counties of the same metro status, with the uninsured rate
(percent of adults 18 to 64 without health insurance, CDC PLACES 2025 release)
compared:{p_end}

{phang2}{cmd:. use tx_counties, clear}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp, id(fips5) focal(48479) strata(metro) k(10) outcome(unins)}{p_end}

{pstd}
If you are not sure which method fits, leave out {opt outcome()} and put the
methods side by side. {cmd:peerpick compare} takes the candidates and factors
of the last call, runs each method it has the information for, and shows how
close each group is to Webb County:{p_end}

{phang2}{cmd:. peerpick pov lpop hisp, id(fips5) focal(48479) strata(metro) k(10) replace}{p_end}
{phang2}{cmd:. peerpick compare, grid}{p_end}
{phang2}{cmd:. peerpick peers}{p_end}

{pstd}
{opt grid} lists the units and marks which methods picked each one.
{cmd:peerpick peers} lists the peers of the call one by one, with their distance
from Webb County and the factor on which each differs most.{p_end}

{pstd}
The first call again, then the three checks on the gap (Webb's uninsured rate minus
the comparison group's mean): does it keep its size and sign under other
reasonable specifications, is it unusual next to every other county's gap, and
does it depend on any one comparison county or any one factor?{p_end}

{phang2}{cmd:. peerpick pov lpop hisp, id(fips5) focal(48479) strata(metro) k(10) outcome(unins) replace}{p_end}
{phang2}{cmd:. peerpick spec, k(5 10 15) distance(all) dropone}{p_end}
{phang2}{cmd:. peerpick placebo}{p_end}
{phang2}{cmd:. peerpick stability}{p_end}

{pstd}
The comparison units are flagged in {cmd:pp_peer} with weights in {cmd:pp_w},
and listed in {cmd:r(peers)}. Every unit gets a status in {cmd:pp_status}
(peer, candidate not picked, outside the stratum, or pruned and why), and the
counts are in {cmd:r(status)} and {cmd:r(prune)}.{p_end}

{pstd}
Drop small counties and multivariate outliers before picking, and write one
row per county, with its status and the reason, to a file a dashboard can
read:{p_end}

{phang2}{cmd:. peerpick pov lpop hisp, id(fips5) focal(48479) strata(metro) k(10) outcome(unins) prune(size(pop 10000) outliers) ledger(webb_peers.csv, replace) replace}{p_end}


{marker install}{...}
{title:Installation}

{pstd}
From GitHub:{p_end}

{phang2}{cmd:. net install peerpick, from("https://raw.githubusercontent.com/ericabooth/peerpick-stata-public/main/") replace}{p_end}

{pstd}
The example datasets and the test battery are ancillary files:{p_end}

{phang2}{cmd:. net get peerpick, from("https://raw.githubusercontent.com/ericabooth/peerpick-stata-public/main/")}{p_end}

{pstd}
{cmd:peerpick} is base Stata and Mata, with no dependencies. Stata 16 or later.{p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 16 2}
{cmd:peerpick} [{varlist}] {ifin}{cmd:,} {opt id(varname)} {opt foc:al(value)}
[{it:options}]

{p 8 16 2}
{cmd:peerpick compare} [{cmd:,} {opt meth:ods(names)} {opt with(varlist)} {opt pri:or(varname)} {opt gr:oup(varname)} {opt bin:s(#)} {opt ncl:usters(#)} {opt bal:ance} {opt grid} {opt keep} {opt mat:ches(filename[, replace])} {opt graph} {opt sav:ing(filename)} {opt nodisp:lay}]

{p 8 16 2}
{cmd:peerpick peers} [{cmd:,} {opt val:ues} {opt mut:ual} {opt nodisp:lay}]

{p 8 16 2}
{cmd:peerpick validate} [{cmd:,} {opt out:come(varname)} {opt k(numlist)} {opt meth:ods(names)} {opt pri:or(varname)} {opt gr:oup(varname)} {opt bin:s(#)} {opt ncl:usters(#)} {opt max:units(#)} {opt nodisp:lay}]

{p 8 16 2}
{cmd:peerpick spec} [{cmd:,} {opt k(numlist)} {opt dist:ance(all)} {opt drop:one} {opt nostr:ata} {opt graph} {opt sav:ing(filename)} {opt nodisp:lay}]

{p 8 16 2}
{cmd:peerpick placebo} [{cmd:,} {opt graph} {opt sav:ing(filename)} {opt nodisp:lay}]

{p 8 16 2}
{cmd:peerpick stability} [{cmd:,} {opt nodisp:lay}]

{pstd}
{it:varlist} names the {bf:factors}: the numeric variables on which comparison
units should resemble the focal unit. Some methods need none (a typology, a
hand-picked list, a trajectory, a synthetic control fitted on the outcome
alone). The dataset has one row per unit, or one row per unit and period when
{opt time()} is given.{p_end}

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab :Required}
{synopt :{opt id(varname)}}unit identifier, string or numeric{p_end}
{synopt :{opt foc:al(value)}}the focal unit: an {it:id} value, or a value of {opt name()}{p_end}

{syntab :Method}
{synopt :{opt m:ethod(name)}}{cmd:knn} (default), {cmd:cem}, {cmd:typology}, {cmd:pscore}, {cmd:predicted}, {cmd:cluster}, {cmd:entropy}, {cmd:list}, {cmd:trajectory}, {cmd:synth}; see {help peerpick##methods:Methods}{p_end}
{synopt :{opt k(#)}}number of comparison units; default {cmd:k(10)}{p_end}
{synopt :{opt dist:ance(name)}}{cmd:mahalanobis} (default) or {cmd:euclidean} on standardized factors{p_end}
{synopt :{opt w:eights(numlist)}}one weight per factor for the Euclidean distance{p_end}
{synopt :{opt str:ata(varlist)}}candidates must match the focal unit exactly on these{p_end}
{synopt :{opt cal:iper(#)}}drop candidates farther than this, in the method's distance units; for the methods that keep the {it:k} nearest{p_end}
{synopt :{opt cov:ariance(name)}}{cmd:sample} (default) or {cmd:pool}: where the Mahalanobis covariance and the Euclidean SDs are computed{p_end}
{synopt :{opt path(varlist)}}pre-period outcome columns (wide data) whose path enters the {cmd:knn} distance{p_end}
{synopt :{opt pathw:eight(#)}}weight on the path part of the distance; default {cmd:pathweight(1)}{p_end}
{synopt :{opt bin:s(#)}}quantile bins per factor for {cmd:cem}; default {cmd:bins(4)}{p_end}
{synopt :{opt gr:oup(varname)}}0/1 variable for {cmd:pscore}; the focal unit is in group 1{p_end}
{synopt :{opt ncl:usters(#)}}number of k-means clusters for {cmd:cluster}; default {cmd:nclusters(5)}{p_end}
{synopt :{opt seed(#)}}seed for the k-means start; default {cmd:seed(20361)}{p_end}
{synopt :{opt peers(list)}}the comparison units for {cmd:list}{p_end}

{syntab :Pool, pruning, and checks}
{synopt :{opt pru:ne(rules)}}drop units before picking: {cmd:outliers}[{cmd:(}{it:#}{cmd:)}], {cmd:size(}{it:varname #}{cmd:)}, {cmd:flag(}{it:varname}{cmd:)}; see {help peerpick##pruning:Pruning rules}{p_end}
{synopt :{opt minc:ell(#)}}a stratum or pool with fewer candidates is reported as sparse; default {cmd:mincell(5)}{p_end}
{synopt :{opt excl:ude(list)}}ids that may not be peers{p_end}
{synopt :{opt dropf:actor(varlist)}}remove these from the factors (used by {cmd:peerpick stability}){p_end}
{synopt :{opt led:ger(filename[, replace])}}write one row per unit with its status and reason ({cmd:.dta} or {cmd:.csv}){p_end}
{synopt :{opt nochecks}}skip the default outlier test and the {cmd:sparse} check{p_end}

{syntab :Panel methods}
{synopt :{opt ti:me(varname)}}period variable; marks the data as a panel{p_end}
{synopt :{opt pre(# #)}}first and last period of the matching window{p_end}
{synopt :{opt post(# #)}}first and last period to follow after the window ({cmd:synth}); default is the rest of the panel{p_end}
{synopt :{opt grow:th}}match on change since the first window period rather than levels ({cmd:trajectory}){p_end}
{synopt :{opt factorso:nly}}{cmd:trajectory} on the factors alone, among units with a complete path{p_end}

{syntab :Outcome and reporting}
{synopt :{opt out:come(varname)}}the measure being compared; gives the gap, its interval, and the graph{p_end}
{synopt :{opt na:me(varname)}}a string label for units, used to find the focal unit and in listings{p_end}
{synopt :{opt lev:el(#)}}confidence level for the gap interval; default is {cmd:c(level)}{p_end}
{synopt :{opt gen:erate(stub)}}stub for the five new variables; default {cmd:generate(pp)}{p_end}
{synopt :{opt replace}}overwrite the generated variables{p_end}
{synopt :{opt nodisp:lay}}compute quietly{p_end}
{synopt :{opt graph}}dot plot of the focal unit and its comparison group on the outcome{p_end}
{synopt :{opt sav:ing(filename)}}save the graph{p_end}
{synopt :{opt tol:erance(#)}} and {opt iter:ate(#)}: convergence settings for {cmd:entropy} and {cmd:synth}{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
Saying how a county, a city, a school, a hospital, a firm, a region, or a
country is doing usually means comparing it with a group. {cmd:peerpick} builds
that group from a dataset of candidate units of any kind, reports how well the
group resembles the focal unit on the factors you chose, reports the gap on an
outcome (the focal unit's value minus the group's weighted mean), and then lets
you test whether the gap depends on the choices you made
along the way.{p_end}

{pstd}
Every method takes the same inputs (an id, a focal unit, factors, an optional
stratum and outcome) and leaves the same things behind (a flag, a weight, a
distance, a rank, a balance table, and a list of ids in {cmd:r(peers)}), so you
can switch the method and keep the rest of your do-file.{p_end}


{marker choices}{...}
{title:Three choices}

{pstd}
Three decisions separate "compare this unit" from a comparison a reader can
check, and {cmd:peerpick} keeps them apart so each can be stated and defended.{p_end}

{phang}{bf:The pool}: which units are candidates at all. Use {ifin} to restrict
the dataset and {opt strata()} to require an exact match on a few variables
(metro status, a sector, a size class, an ownership type). Setting a stratum
is a strong restriction: no unit outside it can be a peer, however similar.{p_end}

{phang}{bf:The factors}: the variables on which "similar" is measured. These
are the {it:varlist}. They should describe conditions the unit cannot easily
change and that plausibly drive the outcome, and they should not include the
outcome itself unless the method calls for it ({cmd:predicted},
{cmd:trajectory}, {cmd:synth}).{p_end}

{phang}{bf:The method}: how similarity on the factors is turned into a group.
That is {opt method()}, below.{p_end}


{marker rationale}{...}
{title:When nothing names the comparison group}

{pstd}
Sometimes the group is given. A law or a program rule may define it, a study
design may fix it, or an agreement may name the districts to use. Then use that
group ({cmd:method(list)} or {cmd:method(typology)}) and let {cmd:peerpick}
report how close it is. Otherwise the choice is yours, and a reader will want
your reason. Four things about the study narrow it:{p_end}

{phang}{bf:The question} points to the method. "Which units are most like this
one?" is {cmd:knn}. "Is it above what we would expect from its factors?" is
{cmd:predicted}. "Did units on the same path move the same way?" is
{cmd:trajectory} or {cmd:synth}. "What do similar units outside this category
do?" is {cmd:pscore}.{p_end}

{phang}{bf:The unit and its level} set the pool. With 50 states there are few
candidates, so use few factors and wide bins, and expect distant peers. With
thousands of schools, {opt strata()} and {opt caliper()} can be strict. If a
policy was assigned to schools, choose comparison schools rather than
comparison students (Page, Lenard, and Keele 2020). Small units have noisy
outcomes, so a minimum size ({cmd:prune(size())}) may be needed.{p_end}

{phang}{bf:The design} says whether to match on earlier values of the outcome.
Synthetic control needs them. In difference-in-differences they can add bias
when the groups differ in stable levels (Daw and Hatfield 2018). For a
description of this year's level, matching on last year's level removes much of
the gap you want to describe.{p_end}

{phang}{bf:The outcome} says which factors matter: those that plausibly drive
it and that it does not affect. A group chosen for test scores may be a poor one
for insurance coverage.{p_end}

{pstd}
These four may still leave more than one reasonable method. In that case we
suggest this order: call {cmd:peerpick} without {opt outcome()}, run
{help peerpick##compare:peerpick compare}, choose the method that fits the
question and gives close peers, save the choice with {opt ledger()}, and only
then add {opt outcome()}. {cmd:peerpick} cannot supply the reason for a factor
or a pool. It shows what each choice does to the group.{p_end}


{marker methods}{...}
{title:Methods}

{pstd}
{bf:knn} (the default). The {it:k} candidates closest to the focal unit.
With {cmd:distance(mahalanobis)} the distance uses the factors' covariance
over the sample (see {opt covariance()}), so correlated factors are not double
counted and no factor dominates by having a larger scale. With
{cmd:distance(euclidean)} each factor is standardized by its standard deviation
over the same units and {opt weights()} can emphasize some factors. With
{opt path()} the distance also counts how closely each candidate's
pre-period outcome path follows the focal unit's: the two parts are added in
quadrature, {it:d} = sqrt({it:d_factors}^2 + {it:pathweight} {it:d_path}^2),
where {it:d_path} is the Euclidean distance on the path columns, each
standardized by its SD.
{opt caliper()} drops candidates beyond a maximum distance, so fewer than {it:k}
may be returned. In every method that keeps the {it:k} nearest, candidates tied
at the same distance are taken in order of {it:id}, so the group does not
depend on how the data happen to be sorted.{p_end}

{pstd}
{bf:cem}. Coarsened cells: each factor is cut into {opt bins()} quantile bins
over the pool, and only candidates in the focal unit's bin on every factor are
eligible; within the cell the {it:k} nearest are kept. With {opt strata()} and
no factors it is the stratum itself: every unit in the cell is a peer and
{opt k()} is ignored, as in {bf:typology}. A small cell is a finding: the focal unit
has few close matches on those factors at that resolution.{p_end}

{pstd}
{bf:typology}. The comparison group is the cell of {opt strata()}: every unit
with the same type. Give factors as well and {it:k} nearest within the cell are
kept. This is the convention of dashboards and league tables (all rural
counties, all large urban districts, all teaching hospitals).{p_end}

{pstd}
{bf:pscore}. A logit of {opt group()} on the factors gives each unit a
propensity score, its fitted probability of being in group 1; the {it:k} units
in group 0 nearest the focal unit on that score are the comparison group. Use it when the
focal unit belongs to a category (border counties, charter districts) and the
question is "what do units that look like they could be in this category, but
are not, do?". The category can be anything recorded as 0/1: border counties,
charter schools, firms that export, cities with a transit system.{p_end}

{pstd}
{bf:predicted}. Regress {opt outcome()} on the factors over the sample; the
comparison units are the {it:k} whose fitted values are nearest the focal
unit's fitted value. These are units with the same expected outcome, whatever
mix of factors produces it. The residuals (the focal unit's and the peers' mean)
are returned, which is the "residual band" reading: is the focal unit above or
below the value the regression predicts from its factors, and by more than units
in the same band?{p_end}

{pstd}
{bf:cluster}. k-means on the standardized factors with {opt nclusters()}
groups; every other member of the focal unit's cluster is a peer. Group sizes
are uneven by construction, and the result depends on the seed, so {opt seed()}
is fixed by default and reported.{p_end}

{pstd}
{bf:entropy}. Entropy balancing (Hainmueller 2012): nonnegative weights over
every candidate, as close to uniform as possible, such that the weighted mean of
each factor equals the focal unit's value. Every candidate gets a weight; the
effective number of comparison units, {cmd:r(ess)}, shows how concentrated the
weights are. If the focal unit lies outside the convex hull of the pool on the factors
(an extreme on some factor, or an unusual combination) exact balance is
impossible: {cmd:r(converged)} is 0 and {cmd:r(maximb)} reports the remaining
imbalance in standard deviations.{p_end}

{pstd}
{bf:list}. A hand-picked group given in {opt peers()}, so that an existing
convention (the eleven peer states, the comparison districts in a contract) gets
the same balance table, gap, and checks as the model-based groups.{p_end}

{pstd}
{bf:trajectory} (panel). Distance on the path of {opt outcome()} over the
{opt pre()} window: each period is standardized across units and the Euclidean
distance between paths is taken. {opt growth} matches on change since the first
window period, so units that started at different levels but moved together
are peers. Factors, if given, are read at the last window period and enter
the distance as in {bf:knn} with {opt path()}: {it:d} = sqrt({it:d_factors}^2 +
{it:pathweight} {it:d_path}^2). On the same units this gives the same peers as
{bf:knn} with {opt path()} on wide data. The balance table lists the
factors and then the outcome at each window period (rows such as
{cmd:pov2010}), as {bf:knn} lists the {opt path()} columns.
{opt factorsonly} drops the path from the distance and matches on the
factors alone, among the units with a complete path; {cmd:peerpick stability}
uses it for its {cmd:covariates_only} row.{p_end}

{pstd}
{bf:synth} (panel). A synthetic control (Abadie, Diamond, and Hainmueller
2010): nonnegative donor weights summing to one, fitted by least squares to the
focal unit's outcome path over {opt pre()}. The weights are solved by the
Lawson-Hanson active-set algorithm with the sum-to-one constraint, so most
donors get exactly zero. {cmd:r(path)} contains the focal and synthetic paths and
the gap in every period, {cmd:r(rmspe_pre)} the fit over the window,
{cmd:r(gap_post)} the mean gap after it. No covariates enter the fit; collapse
them into the outcome path, or use them in a first-stage pool restriction with
{opt strata()} or {ifin}.{p_end}


{marker options}{...}
{title:Options}

{dlgtab:Required}

{phang}
{opt id(varname)} identifies the unit. It must be unique across the rows
{ifin} selects, or across rows within {opt time()} in a panel, so one period
of a panel can be used with {cmd:if year == 2019}.

{phang}
{opt focal(value)} names the focal unit: an {it:id} value (string or numeric), or,
when {opt name()} is given, a value of the name variable. A name that matches
exactly one unit as a substring also works, so {cmd:focal(Webb)} finds
"Webb County".

{dlgtab:Method}

{phang}
{opt method(name)} chooses the method; see above. The default is {cmd:knn}.

{phang}
{opt k(#)} is the number of comparison units for {cmd:knn}, {cmd:cem},
{cmd:pscore}, {cmd:predicted}, {cmd:trajectory}, and for {cmd:typology} with
factors. Default 10.

{phang}
{opt distance(name)} is {cmd:mahalanobis} (default) or {cmd:euclidean}. The
Mahalanobis distance needs at least two more units than factors among the units
that set the scale (see {opt covariance()}): the whole sample by default, or the
candidates and the focal unit with {cmd:covariance(pool)}. With fewer it falls
back to the standardized Euclidean distance. The fallback is reported:
{cmd:r(distance)} then contains {cmd:euclidean} and {cmd:r(note)} (shown in the
output) gives the reason.

{phang}
{opt weights(numlist)} gives one positive weight per factor for the Euclidean
distance. Ignored by the Mahalanobis distance.

{phang}
{opt strata(varlist)} restricts candidates to units with the focal unit's exact
values on these variables. String and numeric variables are allowed.

{phang}
{opt covariance(sample|pool)} says which units set the scale of the distance.
{cmd:sample} (the default) uses every unit left after {ifin}, missing values,
and pruning, including units outside the focal unit's stratum, so the
distance scale is the same for every focal unit and does not shrink when a
stratum is small. {cmd:pool} uses only the candidates in the focal unit's
stratum (and, for {cmd:cem}, in its cell) plus the focal unit, which is what
{cmd:peerpick} 0.1.x did. Without {opt strata()} the two are the same for
every method except {cmd:cem} and {cmd:list} (where {cmd:pool} uses the listed
units and the focal unit).

{phang}
{opt path(varlist)} names wide pre-period outcome columns (for example
{cmd:y2015-y2019}) whose path enters the {cmd:knn} distance next to the
factors. {opt growth} measures the path as change since the first column.
{opt pathweight(#)} (positive, default 1) weights the path part. {opt path()}
with no factors matches on the path alone.

{phang}
{opt caliper(#)} is a positive maximum distance; candidates beyond it are
given status 9 (pruned: distance) even if fewer than {it:k} remain, and the
note names the nearest candidate's distance so you can see how far the
caliper would have to move. In Mahalanobis units a caliper of 2 or 3 is loose; in
standardized Euclidean units it scales with the number of factors. {opt caliper()}
works in every method that keeps the {it:k} nearest, on that method's own
distance: {cmd:knn}, {cmd:cem}, and {cmd:typology} (with factors) on the factor
distance, {cmd:trajectory} on the path (and factor) distance, {cmd:pscore} on the
logit index in SD units, and {cmd:predicted} in units of the outcome. The other
methods ({cmd:cluster}, {cmd:entropy}, {cmd:list}, {cmd:synth}) stop with error 198.
Before version 0.2.1 {opt caliper()} was ignored except in {cmd:knn} and {cmd:pscore}.

{phang}
{opt bins(#)} sets the quantile bins per factor for {cmd:cem}. Default 4.

{phang}
{opt group(varname)} is the 0/1 variable for {cmd:pscore}. The focal unit must
have the value 1 and the comparison units are drawn from the 0s.

{phang}
{opt nclusters(#)} and {opt seed(#)} control {cmd:cluster}: the number of k-means
groups (default 5) and the random start (default 20361).

{phang}
{opt peers(list)} gives the comparison units for {cmd:list}, as {it:id} values
separated by spaces. Values not in the pool are reported and ignored.

{dlgtab:Pool, pruning, and checks}

{phang}
{opt prune(rules)} drops units from the sample before anything is picked. The
rules, which may be combined, are:{p_end}
{phang2}{cmd:outliers} or {cmd:outliers(}{it:#}{cmd:)}: drop units that
the multivariate outlier test (below) flags on the factors
at significance level {it:#} (default .05). Cross-sectional data only.{p_end}
{phang2}{cmd:size(}{it:varname #}{cmd:)}: drop units whose value of
{it:varname} (its mean over periods, in a panel) is below {it:#}. Give
{cmd:size()} more than once for several minimums.{p_end}
{phang2}{cmd:flag(}{it:varname}{cmd:)}: drop units where {it:varname} is
nonzero and not missing, such as units hit by their own policy change or a
known data problem.{p_end}
{pmore}The focal unit is never dropped; when it meets a rule, a check line
says so. See {help peerpick##pruning:Pruning rules and checks}.

{phang}
{opt mincell(#)} is the smallest pool that is not reported as sparse; default 5.

{phang}
{opt exclude(list)} gives ids that may not be peers (status 10). {cmd:peerpick stability}
uses it to drop one peer at a time.

{phang}
{opt dropfactor(varlist)} removes these variables from the factors.
{cmd:peerpick stability} uses it to drop one factor at a time.

{phang}
{opt ledger(filename[, replace])} writes a file with one row per unit in
scope: the id, the name, the status code and its label, the reason in words,
rank, distance, weight, the outlier flag and its distance from the test's clean subset, the factors,
path, and strata, and the settings of the call (focal unit, method, factors,
rules, distance, covariance, k, caliper, date, version). The extension picks
the format: {cmd:.csv}, or {cmd:.dta} otherwise. This is the file to hand to a
dashboard, a chart, or a reviewer. peerpick checks the path before any work:
a folder that does not exist stops the call with error 603, and an existing
file without {cmd:replace} stops it with error 602.

{phang}
{opt nochecks} skips the default outlier test (it still runs under
{cmd:prune(outliers)}) and the {cmd:sparse} check. The other checks are still
reported.

{dlgtab:Panel methods}

{phang}
{opt time(varname)} is the period variable. With it, {it:id} and {it:time} must
jointly identify rows, and the methods {cmd:trajectory} and {cmd:synth} become
available. The other methods still work in a panel but then use every row, which
is rarely what you want; keep one row per unit for them.

{phang}
{opt pre(# #)} gives the first and last period of the matching window. The focal
unit must have a complete outcome path over it; candidates with gaps get status
5 and are counted under "path" in the missing-value line.

{phang}
{opt post(# #)} gives the periods to follow after the window for {cmd:synth}.
The default is every period after the window.

{phang}
{opt growth} matches on change since the first window period for {cmd:trajectory}.

{dlgtab:Outcome and reporting}

{phang}
{opt outcome(varname)} is the measure compared. With it, {cmd:peerpick} reports the
focal value, the weighted peer mean, the gap, and a t-based interval using the
effective number of comparison units. In a panel the gap is reported at the
last window period, and {cmd:synth} adds the post-period mean gap.
{cmd:peerpick spec} and {cmd:peerpick placebo} need it.

{phang}
{opt name(varname)} is a string label used in listings and in finding the focal
unit.

{phang}
{opt level(#)} sets the confidence level for the interval.

{phang}
{opt generate(stub)} names the five variables left behind; default {cmd:pp}.
{opt replace} overwrites them.

{phang}
{opt nodisplay} suppresses the output. {opt graph} draws a dot plot of the
focal unit and its comparison units on the outcome; {opt saving()} saves it.

{phang}
{opt tolerance(#)} and {opt iterate(#)} are the convergence tolerance (default
1e-8) and iteration limit (default 500) for {cmd:entropy} and {cmd:synth}.


{marker output}{...}
{title:What peerpick leaves behind}

{pstd}
Five variables, with the {opt generate()} stub (default {cmd:pp}):{p_end}

{phang2}{cmd:pp_peer} is 1 for a comparison unit, 2 for the focal unit, 0 for
every other unit in the sample, and missing outside it.{p_end}
{phang2}{cmd:pp_w} is the comparison weight, summing to one over the comparison
units (over each period, in a panel). Equal for the nearest-neighbour methods;
fitted for {cmd:entropy} and {cmd:synth}.{p_end}
{phang2}{cmd:pp_dist} is the distance from the focal unit on the method's
scale, for every eligible candidate, not only the peers.{p_end}
{phang2}{cmd:pp_rank} is the peers' rank by distance, or by weight for the
weighted methods.{p_end}
{phang2}{cmd:pp_status} says what happened to every unit in scope; the codes
are listed under {help peerpick##pruning:Pruning rules and checks}, and the
value label is {cmd:pp_status}.{p_end}

{pstd}
The output shows the method, the pool, the balance table, and the gap. The
{bf:balance table} gives, for each factor, the focal unit's value, the weighted
peer mean, the {bf:sample} mean (over every unit in the estimation sample), the {bf:standardized difference}, and the {bf:spread}. The standardized difference is (peer mean
{c -} focal) / SD, where the SD is taken over every unit in the estimation
sample ({opt strata()} limits who can be a peer but does not change this scale). A standardized difference near zero on every factor shows
that the group resembles the focal unit on the things you chose to match; a
large one shows that the pool has no close match on that factor, and the sign
shows which way the group differs. {cmd:r(max_stddiff)} is the largest in absolute value.{p_end}

{pstd}
Averages can hide peers that are individually unlike the focal unit: one county
much richer and one much poorer average to a close match. The {bf:spread} is
the weighted SD of the factor among the peers, on the same scale. For each
factor, the squared standardized difference plus the squared spread is the mean
squared distance of the peers from the focal unit. Under the table,
{cmd:peerpick} averages these over the factors and takes the square root. The
result is in SD per factor, for the {bf:peers' mean} (standardized differences
alone, {cmd:r(dist_mean)}), for a {bf:typical peer} (with the spread,
{cmd:r(dist_peer)}), and for a {bf:typical candidate} ({cmd:r(dist_cand)}).
When the typical peer is much farther than the peers' mean, the balance comes
from averaging unlike units. This can happen with {cmd:pscore},
{cmd:predicted}, {cmd:entropy}, and {cmd:synth}, because none of them asks each
peer to be close on each factor. Units matched on a propensity score can differ
on the covariates behind it (Zubizarreta, Paredes, and Rosenbaum 2014). The
measure is not a neutral contest between methods. For a given number of peers
from the same candidates, {cmd:distance(euclidean)} on the same SDs without
{opt weights()} gives the smallest typical-peer distance possible.{p_end}

{pstd}
The {bf:gap} is the focal value minus the weighted peer mean. Its interval
treats the comparison units as a sample from the units that could have been
chosen, with a t critical value on the effective number of comparison units
minus one. It is a statement about the reference group's spread, not a test
of a policy effect; use {cmd:peerpick placebo} for the latter question.{p_end}

{pstd}
Under the gap, {bf:peers} lists the peers' names (or ids), nearest first, with weights if
they differ.{p_end}


{marker pruning}{...}
{title:Pruning rules and checks}

{pstd}
{cmd:peerpick} reports by default and drops only on request. Each unit in
scope ends with one status, and the output prints a {bf:units:} line with the
counts. For Webb County with {cmd:strata(metro)} and
{cmd:prune(size(pop 10000) outliers)} it reads "254 units in scope; 1 pruned
for missing values (unins 1); 92 pruned for size (pop < 10000); 1 pruned as
outliers (Hadi, p = .05); 86 outside the focal unit's stratum; 63
candidate(s) not picked; 10 peer(s)". A rule you asked for is listed even when
it drops no one. The same counts are in {cmd:r()} so they can feed a
table or a flow chart.{p_end}

{p2colset 8 14 16 2}{...}
{p2col :Code}Status{p_end}
{p2line}
{p2col : 1}focal unit{p_end}
{p2col : 2}peer{p_end}
{p2col : 3}candidate, not picked{p_end}
{p2col : 4}outside the focal unit's stratum{p_end}
{p2col : 5}pruned: missing value on a factor, the outcome, a stratum, or the path{p_end}
{p2col : 6}pruned: below a {cmd:size()} minimum{p_end}
{p2col : 7}pruned: multivariate outlier ({cmd:prune(outliers)}){p_end}
{p2col : 8}pruned: {cmd:flag()} variable nonzero{p_end}
{p2col : 9}pruned: beyond the {opt caliper()}{p_end}
{p2col :10}excluded by {opt exclude()}{p_end}
{p2col :11}outside the cell, cluster, group, or list the method allows{p_end}
{p2line}
{p2colreset}{...}

{pstd}
{bf:Always applied.} Units with a missing value on a variable the call uses
are dropped, and the count is given by variable. If the focal unit has a
missing value, {cmd:peerpick} stops with error 416 (error 2000 when its outcome
path is incomplete) rather than picking peers for a unit it cannot describe. Rules from the literature on reporting
attrition ask for exactly this: the number lost at each step and the reason
(von Elm et al. 2007).{p_end}

{pstd}
{bf:Applied only on request} ({opt prune()}). Dropping units changes the
question to "compared with the units that remain", so {cmd:peerpick} leaves
the choice to you and states it. Trimming units without overlap is a standard,
defensible step (Crump et al. 2009), as is restricting a donor pool to units
similar to the focal unit and removing units with shocks of their own
(Abadie 2021); {cmd:size()} and {cmd:flag()} are those two steps.
{cmd:outliers} uses a multivariate outlier test on the factors, computed in
Mata. With 5,000 or fewer units left after missing values and the {cmd:size()}
and {cmd:flag()} rules, it is Hadi's (1992, 1994) test with
the algorithm of {helpb hadimvo}: the same flags and distances. Hadi's test
grows with the square of the number of units, so above 5,000 it is BACON
(Billor, Hadi, and Velleman 2000), which reaches its clean subset in a few
large steps and takes well under a second at 50,000 units. The BACON results
follow {cmd:mvBACON} in the R package robustX, starting from the
coordinatewise medians, the same start {helpb hadimvo} uses. They do not
match the community-contributed {cmd:bacon} (Weber 2010), which compares
the unsquared distance with a chi-squared quantile rather than its square
root and never removes a unit from the clean subset; the README on GitHub
gives the formulas and the tests. On data sets small
enough for both, Hadi and BACON flag the same units or nearly so.
{cmd:r(outlier_test)} says which one ran. Neither draws from the
random-number stream ({helpb hadimvo} itself does).{p_end}

{pstd}
{bf:Checks} (reported, never applied). Each check that fires adds a keyword to
{cmd:r(checks)} and a sentence to {cmd:r(checks_text)} (sentences are
separated by " || "), and prints a {bf:check:} line:{p_end}
{phang2}{cmd:outliers}: units other than the focal unit that the outlier test
flags at .05, in or outside the focal unit's stratum, are counted
({cmd:r(n_outliers)}) and marked in the ledger but kept;
{cmd:focal_outlier} when the focal unit itself is flagged.{p_end}
{phang2}{cmd:range}: the focal unit is outside every candidate's range on a
factor, so any comparison on it extrapolates (King and Zeng 2006).{p_end}
{phang2}{cmd:support}: the {it:k}-th peer is farther from the focal unit than
the median candidate ({cmd:r(kth_dist)} against {cmd:r(median_dist)}), so the
group reaches past typical candidates.{p_end}
{phang2}{cmd:not_closer}: a typical peer is no closer to the focal unit, on the
factors, than a typical candidate ({cmd:r(dist_peer)} against
{cmd:r(dist_cand)}). It does not fire when every candidate is an equally
weighted peer.{p_end}
{phang2}{cmd:shortfall}: fewer peers than {opt k()} asked for
({cmd:r(k)} against {cmd:r(k_asked)}).{p_end}
{phang2}{cmd:sparse}: the pool has fewer than {opt mincell()} candidates.{p_end}
{phang2}{cmd:collinear}: a factor is constant or a linear combination of the
others; the note names it, and it adds nothing to the distance.{p_end}
{phang2}{cmd:fallback}: the Mahalanobis distance could not be computed (too few
units for the factors), and the standardized Euclidean distance was used.{p_end}
{phang2}{cmd:weights}: for {cmd:entropy} and {cmd:synth} with 4 or more peers,
the effective number of peers is below half their count or one weight exceeds
.25.{p_end}
{phang2}{cmd:weights_unused}: {opt weights()} was given, but the call does not use the
standardized Euclidean distance on the factors, so it had no effect.{p_end}
{phang2}{cmd:noconverge}: entropy balancing did not converge (Hainmueller 2012),
which usually means the focal unit is outside the pool's convex hull.{p_end}
{phang2}{cmd:outlier_skipped}: the outlier test did not run, because there are
too few units for the factors (3{it:k}+1 or fewer for {it:k} factors) or the
factors are collinear.{p_end}
{phang2}{cmd:focal_size}, {cmd:focal_flag}: the focal unit meets a
{cmd:size()} or {cmd:flag()} rule; it is kept.{p_end}

{pstd}
{bf:For a dashboard.} {cmd:r(status)} is an 11 x 1 matrix of counts by status
code, with row names; {cmd:r(prune)} has the five pruning counts (missing,
size, flag, outlier, distance); the scalars {cmd:r(N_scope)},
{cmd:r(N_pruned)}, {cmd:r(pruned_missing)}, and the rest hold the same numbers;
{cmd:r(prune_text)} is the {bf:units:} line as text, and {cmd:r(prune_note)} is
a one-line summary sized for a graph note, for example "10 peer(s) from 254
units; pruned: 1 missing (unins 1), 92 size (pop < 10000), 0 outlier(s); 87
outside stratum". The {opt graph} option adds it to its own note.
{opt ledger()} writes the unit-level file. {cmd:svmat} or {cmd:matrix list} turns the matrices into
data:{p_end}
{phang2}{cmd:. matrix S = r(status)}{p_end}
{phang2}{cmd:. local note `"`r(prune_note)'"'}{p_end}
{phang2}{cmd:. preserve}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. svmat S, names(col)}{p_end}
{phang2}{cmd:. local r : rownames S}{p_end}
{phang2}{cmd:. gen str20 status = word("`r'", _n)}{p_end}
{phang2}{cmd:. graph hbar (asis) units, over(status, sort(1) descending) note(`"`note'"')}{p_end}
{phang2}{cmd:. restore}{p_end}


{marker compare}{...}
{title:Comparing methods}

{pstd}
{cmd:peerpick compare} takes the last {cmd:peerpick} call, keeps its candidates,
factors, {opt k()}, strata, pruning, and exclusions, and runs the other methods
on them. Units that the call dropped only because of {opt caliper()} count as
candidates again, because a caliper belongs to one method's distance. The
propensity score takes its peers only from outside the group in {opt group()}.
Every group is then measured on one scale, the same factors and SDs, whatever
the method itself used. The table has one row per group
with{p_end}
{phang2}{bf:peers}, the number of units with weight;{p_end}
{phang2}{bf:mean} and {bf:typical}, the distances of the peers' mean and of a
typical peer from the focal unit, in SD per factor (see
{help peerpick##output:above}); a star marks a group whose typical peer is no
closer than a typical candidate;{p_end}
{phang2}{bf:factor} and {bf:size}, the largest standardized difference;{p_end}
{phang2}{bf:overlap}, the Jaccard index with the group from the call;{p_end}
{phang2}{bf:gap}, if the call named an outcome.{p_end}

{pstd}
The last row is every candidate, equally weighted. A method that lacks something
it needs is listed with what is missing, and a method that finds no group is
listed with the reason, so nothing is skipped without a line saying so.
{cmd:peerpick compare} does not name a best method, because the methods answer
different questions, and it works without an outcome so that the choice can come
first. If there is an outcome, report the range of the gaps and do not pick the
row by its gap.{p_end}

{pstd}
The new variable {cmd:pp_votes} counts how many method runs picked each unit
({cmd:entropy}, {cmd:synth}, {cmd:with()} groups, and the benchmark are not
counted). Units picked by at least half of the runs are listed and are in
{cmd:r(common)}, ready for {cmd:method(list) peers()}. Agreement among methods
shows that a unit is a stable pick on these factors. It does not show that the
factors are the right ones.{p_end}

{phang}
{opt methods(names)} limits the runs to some of {cmd:knn} (Mahalanobis),
{cmd:euclidean}, {cmd:cem}, {cmd:pscore}, {cmd:predicted}, {cmd:cluster},
{cmd:entropy}, {cmd:path} (the {opt path()} columns alone), {cmd:growth} (their
change since the first), {cmd:both} (factors and path), and {cmd:synth} (weights
that fit the {opt path()} columns). The default is all of them.

{phang}
{opt with(varlist)} adds groups you already have, one variable each: a 0/1
marker such as last year's peer list, or weights of zero or more from another
command. Only units that are candidates in the call are used.

{phang}
{opt prior(varname)} is an earlier value of the outcome, which {cmd:predicted}
needs. The default is the last {opt path()} column. Using the outcome itself
would let the outcome choose the peers.

{phang}
{opt group(varname)} is the 0/1 variable {cmd:pscore} needs, if the call did not
give one.

{phang}
{opt bins(#)} and {opt nclusters(#)} replace the settings of the call for
{cmd:cem} and {cmd:cluster}. If the focal unit's cell is empty, {cmd:cem} is run
again with one bin fewer per factor until it is not, and the row says how many
bins were used.

{phang}
{opt balance} also prints the standardized difference on every factor for every
group.

{phang}
{opt grid}, {opt keep}, and {opt matches()} show and save which method picked
which unit; see {help peerpick##matches:The matches as data}.

{phang}
{opt graph} draws the gaps with their peer-spread intervals, or, without an
outcome, the distances of the peers' mean and of a typical peer.
{opt saving()} saves the graph.

{pstd}
{cmd:peerpick compare} needs one row per unit. For a panel, {helpb reshape} the
data wide and name the earlier outcome columns in {opt path()}. Name them by
pattern ({cmd:path(ur200? ur2010)}) because {cmd:reshape} can put other
variables between {cmd:ur2000} and {cmd:ur2001}.{p_end}


{marker matches}{...}
{title:The matches as data}

{pstd}
A reader who knows the units will look at the list of names before any
statistic. The matches can be read or saved in these ways:{p_end}

{phang2}{cmd:peerpick peers} prints one row per peer beside the focal unit: rank,
weight, distance from the focal unit in SD per factor, the factor on which the
peer differs most with the size of that difference, and the outcome if the call
named one. {opt values} adds the value of every factor. It works after every
method, panels included.{p_end}
{phang2}{cmd:peerpick peers, mutual} also asks whether each peer would pick the
focal unit in turn. It reruns the call once per peer. A unit at the edge of the
data is often nobody's near neighbor, although it has near neighbors of its own
(Byrne et al. 2009). The option does not apply to {cmd:pscore}, {cmd:entropy},
{cmd:synth}, or {cmd:list}.{p_end}
{phang2}{cmd:peerpick compare, grid} prints units by methods, with the units that
the most methods picked first: x for a peer, or its weight when the weights
differ. Units that only {cmd:entropy} weights are left out, because it can give
every candidate a small weight.{p_end}
{phang2}{cmd:peerpick compare, keep} saves each method's weights in the data as
{cmd:pp_w_}{it:method}. The next {cmd:compare} removes them.{p_end}
{phang2}{cmd:peerpick compare, matches(}{it:filename}{cmd:)} writes one row per
group and peer to a {cmd:.dta} or {cmd:.csv} file: the focal unit, the group and
method, the peer's number, id, name, weight, and distance, the factor on which it
differs most, how many methods picked it, the outcome and gap, and the factor
values.{p_end}
{phang2}{opt ledger()} in the {cmd:peerpick} call writes every unit, picked or not, with its
status and the reason; see {help peerpick##pruning:Pruning rules and checks}.{p_end}


{marker validate}{...}
{title:Do the peers predict the outcome?}

{pstd}
Peers are useful as a benchmark if units with similar factors have similar
outcomes. {cmd:peerpick validate} checks this on the other units. Each candidate
becomes the focal unit in turn, every method picks its peers, and the peers'
mean is compared with that candidate's own outcome. {bf:The real focal unit takes no part}, so
its outcome cannot influence the choice of a method, {opt k()}, or the
factors.{p_end}

{pstd}
The table gives, for each method and each value of {opt k()}, the number of units that got a group, the
{bf:error} (root mean square of the unit minus its peers' mean), and the error
{bf:relative} to that of the mean of all other candidates. Below 1 means that the
peers predict better than the overall mean does; 1 or more means that these
peers are no better a benchmark for this outcome than everybody. {bf:near} is the same ratio
for the quarter of the units nearest to the focal unit (ten at least). A method
that finds a group for fewer units is compared on those units only.{p_end}

{pstd}
Lupton et al. (2011) compare neighbor models for local authorities on this scale, and
Bhojraj, Lee, and Oler (2003) and Lee, Ma, and Wang (2015) judge groups of peer
firms by how well they explain a firm's returns and ratios. A low error shows that a
group is a good benchmark for this outcome. It does not show that the group is the right
counterfactual for a policy, and small differences between methods are noise.{p_end}

{phang}
{opt outcome(varname)} is the outcome to predict; the default is that of the
call. It cannot be a factor or a {opt path()} column.

{phang}
{opt k(numlist)} tries several numbers of peers. Peers of the {it:k}-nearest
methods are nested, so extra values cost no time.

{phang}
{opt methods()}, {opt prior()}, {opt group()}, {opt bins()}, and
{opt nclusters()} are as in {cmd:peerpick compare}. {cmd:entropy} is left out unless
you name it, because it takes a second or more per unit. For {cmd:pscore}, each unit is treated as if it
belonged to the group, as the focal unit does.

{phang}
{opt maxunits(#)} limits the check to the # candidates nearest to the focal
unit; the default is 200.

{pstd}
{cmd:validate} needs one row per unit and at least ten candidates with a value
of the outcome.{p_end}


{marker checks}{...}
{title:Checking the choice}

{pstd}
Three more subcommands replay the last {cmd:peerpick} call with one thing varied
at a time, and they leave the original run's variables in place when they
finish. {cmd:spec} and {cmd:placebo} need {opt outcome()} in that call; without
it {cmd:stability} reports the overlap only. They keep the call's pruning rules
but do not write its ledger again. A rerun that fails (for example, because a
dropped factor leaves nothing to match on) is skipped and counted in
{cmd:r(n_failed)}.{p_end}

{pstd}
{bf:peerpick spec} is a specification curve. It reruns the call for every
combination of {opt k()} values, both distances ({opt distance(all)}), each
factor dropped in turn ({opt dropone}), and with the strata removed
({opt nostrata}), and lists the gap, its interval, and the Jaccard overlap of
each group with the base group. {opt graph} sorts the gaps and draws them with
their intervals. A gap that changes sign or doubles across reasonable
specifications is not ready for a report; a stable one is. The table is in
{cmd:r(specs)}.{p_end}

{pstd}
{bf:peerpick placebo} makes every unit in the sample the focal unit in turn,
with its own comparison group built the same way, and reports where the real
focal unit's gap ranks in that distribution. {cmd:r(share_ge)} is the share of
placebo gaps at least as large in absolute value; {cmd:r(pctile)} is the focal
gap's percentile. A gap that one unit in three would show is ordinary; one
that one unit in forty would show is worth a sentence. The gaps are in
{cmd:r(placebo)}.{p_end}

{pstd}
{bf:peerpick stability} runs two leave-one-out checks: it drops each
comparison unit from the pool and re-picks, reporting the range of the gap and
the mean overlap with the base group; and it drops each factor in turn,
reporting the gap and overlap for each. A factor whose removal changes half the
group, as share Hispanic does for a border county, is the factor that most
determines the group, and that is worth saying in the report. When the call
has a {opt path()} (or is {cmd:trajectory} with factors), two more rows match
on the factors alone ({cmd:covariates_only}) and on the path alone
({cmd:path_only}). The tables are in {cmd:r(loo)} and {cmd:r(dropfactor)}.{p_end}


{marker examples}{...}
{title:Examples}

{pstd}
The datasets below ship with the package ({cmd:net get peerpick}): Texas
counties from the ACS 2019-23 five-year estimates, the PLACES 2025 release
(2023 survey data), and the 2023
rural-urban continuum codes; a Texas county poverty panel from SAIPE
2005-2023; and a state panel of unemployment, income, and population from
FRED, 2000-2024.{p_end}

{pstd}{bf:Nearest neighbours within the same metro status, and the uninsured gap}{p_end}
{phang2}{cmd:. use tx_counties, clear}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) name(county_name) strata(metro) k(10) outcome(unins)}{p_end}
{phang2}{cmd:. list county_name pov hisp unins pp_dist pp_rank if inlist(pp_peer, 1, 2), noobs}{p_end}

{pstd}{bf:The same by name, with a graph}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(Webb) name(county_name) strata(metro) k(10) outcome(unins) graph replace}{p_end}

{pstd}{bf:Standardized Euclidean distance, poverty and share Hispanic counted double, and a caliper}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage, id(fips5) focal(48479) distance(euclidean) weights(2 1 2 1) caliper(2) k(10) outcome(unins) replace}{p_end}

{pstd}{bf:Pruning: small counties and multivariate outliers out, every unit's status kept}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage, id(fips5) focal(48479) name(county_name) strata(metro) k(10) outcome(unins) prune(size(pop 10000) outliers) replace}{p_end}
{phang2}{cmd:. matrix list r(prune)}{p_end}
{phang2}{cmd:. display "`r(prune_text)'"}{p_end}
{phang2}{cmd:. tabulate pp_status}{p_end}

{pstd}{bf:The same, with a ledger file for a dashboard or a reviewer}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage, id(fips5) focal(48479) name(county_name) strata(metro) k(10) outcome(unins) prune(size(pop 10000)) ledger(webb_ledger.csv, replace) replace nodisplay}{p_end}
{phang2}{cmd:. import delimited using webb_ledger.csv, clear}{p_end}
{phang2}{cmd:. tabulate pp_status_text}{p_end}

{pstd}{bf:The 0.1.x distance scale: covariance over the stratum only}{p_end}
{phang2}{cmd:. use tx_counties, clear}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage, id(fips5) focal(48479) strata(metro) k(10) outcome(unins) covariance(pool)}{p_end}

{pstd}{bf:Coarsened cells: terciles on three factors, then the nearest within the cell}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp, id(fips5) focal(48479) method(cem) bins(3) k(10) outcome(unins) replace}{p_end}

{pstd}{bf:A typology: every county with the same rural-urban code and border status}{p_end}
{phang2}{cmd:. peerpick, id(fips5) focal(48479) method(typology) strata(rucc border) outcome(unins) replace}{p_end}

{pstd}{bf:Propensity score: non-border counties that look most like a border county}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) method(pscore) group(border) k(10) outcome(unins) replace}{p_end}

{pstd}{bf:Predicted value: counties with the same expected uninsured rate}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) method(predicted) outcome(unins) k(10) replace}{p_end}
{phang2}{cmd:. display "focal residual " r(focal_resid) ", peer mean residual " r(peer_resid)}{p_end}

{pstd}{bf:Cluster membership}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) method(cluster) nclusters(6) outcome(unins) replace}{p_end}

{pstd}{bf:Entropy balancing: weights so the peer means equal the focal values}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage, id(fips5) focal(48355) method(entropy) outcome(unins) replace}{p_end}
{phang2}{cmd:. display "converged " r(converged) ", effective n " r(ess)}{p_end}

{pstd}{bf:A hand-picked list, given the same checks}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp, id(fips5) focal(48479) method(list) peers(48061 48141 48215 48323) outcome(unins) replace}{p_end}

{pstd}{bf:Trajectory: counties whose poverty rate moved like Webb's over 2010-2019}{p_end}
{phang2}{cmd:. use tx_county_panel, clear}{p_end}
{phang2}{cmd:. peerpick, id(fips5) focal(48479) name(county_name) method(trajectory) time(year) outcome(pov) pre(2010 2019) k(8)}{p_end}
{phang2}{cmd:. peerpick, id(fips5) focal(48479) name(county_name) method(trajectory) time(year) outcome(pov) pre(2010 2019) k(8) growth replace}{p_end}

{pstd}{bf:Factors and the pre-period path together: median income at 2019 and the poverty path}{p_end}
{phang2}{cmd:. peerpick mhi, id(fips5) focal(48479) name(county_name) method(trajectory) time(year) outcome(pov) pre(2010 2019) k(8) pathweight(2) replace}{p_end}
{phang2}{cmd:. peerpick stability}{p_end}

{pstd}{bf:Synthetic control: a synthetic Texas from other states' unemployment paths}{p_end}
{phang2}{cmd:. use us_states, clear}{p_end}
{phang2}{cmd:. peerpick, id(state) focal(TX) method(synth) time(year) outcome(ur) pre(2000 2009) post(2010 2024)}{p_end}
{phang2}{cmd:. matrix list r(path)}{p_end}
{phang2}{cmd:. list state year ur pp_w if pp_peer == 1 & year == 2009, noobs}{p_end}

{pstd}{bf:Every method side by side, before looking at the outcome}{p_end}
{phang2}{cmd:. use tx_counties, clear}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) name(county_name) strata(metro) k(10)}{p_end}
{phang2}{cmd:. peerpick compare, group(border) balance}{p_end}
{phang2}{cmd:. matrix list r(compare)}{p_end}
{phang2}{cmd:. list county_name pp_votes if pp_votes >= 3 & pp_votes < ., noobs}{p_end}

{pstd}{bf:The same with an earlier outcome path: states, 2000 to 2010, in wide data}{p_end}
{phang2}{cmd:. use us_states, clear}{p_end}
{phang2}{cmd:. keep state year ur pcpi}{p_end}
{phang2}{cmd:. reshape wide ur pcpi, i(state) j(year)}{p_end}
{phang2}{cmd:. peerpick pcpi2010, id(state) focal(TX) path(ur200? ur2010) k(8)}{p_end}
{phang2}{cmd:. peerpick compare, graph}{p_end}

{pstd}{bf:The checks}{p_end}
{phang2}{cmd:. use tx_counties, clear}{p_end}
{phang2}{cmd:. peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) strata(metro) k(10) outcome(unins)}{p_end}
{phang2}{cmd:. peerpick spec, k(5 10 15) distance(all) dropone nostrata graph}{p_end}
{phang2}{cmd:. peerpick placebo, graph}{p_end}
{phang2}{cmd:. peerpick stability}{p_end}

{pstd}{bf:Loop over many focal units and collect the groups}{p_end}
{phang2}{cmd:. levelsof fips5 if metro == 1, local(units) clean}{p_end}
{phang2}{cmd:. foreach u of local units {c -(}}{p_end}
{phang2}{cmd:.     peerpick pov lpop hisp medage, id(fips5) focal(`u') strata(metro) k(10) outcome(unins) nodisplay replace}{p_end}
{phang2}{cmd:.     display "`u': gap " %5.2f r(gap) "  peers " r(peers)}{p_end}
{phang2}{cmd:. {c )-}}{p_end}

{pstd}{bf:Keep the group and merge it onto another file}{p_end}
{phang2}{cmd:. keep if inlist(pp_peer, 1, 2)}{p_end}
{phang2}{cmd:. keep fips5 county_name pp_peer pp_w pp_dist pp_rank}{p_end}
{phang2}{cmd:. save peers_webb_uninsured, replace}{p_end}


{marker simulator}{...}
{title:The simulator}

{pstd}
A companion page, {cmd:simulator/peer_simulator.html}, lets you make the same
three choices by hand and watch the result: pick a unit type, a question, and a
method, then move the settings (focal unit, factors, k, strata, caliper) and see
the comparison group, the gap, the balance, and the sensitivity change, with
notes and references that follow the settings. Counties use the real data
shipped here; the other unit types are simulated for teaching. It is one file
with no server and no internet connection needed: {cmd:net get peerpick} fetches
it, or open it online at
{browse "https://ericabooth.github.io/peerpick-stata-public/simulator/peer_simulator.html"}.{p_end}


{marker limits}{...}
{title:Limitations}

{pstd}
One focal unit per call. To build groups for many units, loop over them with
{opt nodisplay} and collect {cmd:r(peers)} or the generated variables.{p_end}

{pstd}
The methods are deliberately plain: no covariate weighting inside {cmd:synth},
no cross-validated bandwidths, no doubly robust estimators. For those, build
the pool and factors here and hand the data to a dedicated estimation command.{p_end}

{pstd}
The Mahalanobis distance uses the covariance matrix over the sample (or the
pool, with {cmd:covariance(pool)}). With strongly collinear factors it is still
defined (a generalized inverse is used) but the distance then reflects the
subspace the factors span; the {cmd:collinear} check names the factors that
add nothing. Prefer fewer, less redundant factors.{p_end}

{pstd}
The outlier tests use classical means and covariances on a clean subset, which is less
robust than a minimum covariance determinant estimator when outliers cluster.
Treat its flags as a prompt to look, and prefer {cmd:flag()} with a variable
you built for a reason you can state.{p_end}

{pstd}
{cmd:cluster} starts k-means from units drawn at random with {opt seed()}, so
another seed, or one more or one fewer row in the data, can put the focal unit
in a different cluster. Rerun it with a few seeds before you rely on it.{p_end}

{pstd}
Agreement among methods is not evidence that the group is right. The methods
use the same factors, and they will agree on a unit that is close on those
factors even if a factor that matters is missing.{p_end}

{pstd}
The replay subcommands rebuild the last call from its text, so they need the
original dataset in memory. {cmd:peerpick} records a signature of every
variable the call names; if one of them has changed or is gone, the
subcommands stop with error 459 and ask you to rerun {cmd:peerpick}. Sorting
the data, adding variables, or changing variables the call does not name is
fine. The generated variables are overwritten and restored.{p_end}


{marker results}{...}
{title:Stored results}

{pstd}{cmd:peerpick} stores the following in {cmd:r()}:{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt :{cmd:r(k)}}number of comparison units{p_end}
{synopt :{cmd:r(k_asked)}}the {opt k()} asked for{p_end}
{synopt :{cmd:r(N_scope)}}units after {ifin} (the rows of the status table){p_end}
{synopt :{cmd:r(N)}}units left after missing values and pruning{p_end}
{synopt :{cmd:r(N_pool)}}candidates after {ifin}, pruning, and {opt strata()}{p_end}
{synopt :{cmd:r(N_pruned)}}units pruned for any reason (codes 5 to 9){p_end}
{synopt :{cmd:r(pruned_missing)}}, {cmd:r(pruned_size)}, {cmd:r(pruned_flag)}, {cmd:r(pruned_outlier)}, {cmd:r(pruned_distance)}: units pruned by each rule{p_end}
{synopt :{cmd:r(N_excluded)}}, {cmd:r(N_stratum)}, {cmd:r(N_cell)}, {cmd:r(N_notpicked)}: units with codes 10, 4, 11, 3{p_end}
{synopt :{cmd:r(n_outliers)}}units other than the focal unit flagged as outliers, dropped or not{p_end}
{synopt :{cmd:r(kth_dist)}}, {cmd:r(median_dist)}: distance of the farthest peer and of the median candidate{p_end}
{synopt :{cmd:r(pathweight)}}the {opt pathweight()} used{p_end}
{synopt :{cmd:r(ess)}}effective number of comparison units, (sum w)^2 / sum w^2{p_end}
{synopt :{cmd:r(focal_y)}}focal value of the outcome{p_end}
{synopt :{cmd:r(peer_y)}}weighted peer mean of the outcome{p_end}
{synopt :{cmd:r(peer_sd)}}weighted peer standard deviation{p_end}
{synopt :{cmd:r(gap)}}focal minus peer mean{p_end}
{synopt :{cmd:r(se)}}, {cmd:r(lb)}, {cmd:r(ub)}, {cmd:r(level)}: standard error and interval of the gap{p_end}
{synopt :{cmd:r(max_stddiff)}}largest absolute standardized difference in the balance table{p_end}
{synopt :{cmd:r(dist_mean)}}, {cmd:r(dist_peer)}, {cmd:r(dist_cand)}: distance from the focal unit of the peers' mean, a typical peer, and a typical candidate, in SD per factor{p_end}
{synopt :{cmd:r(gap_time)}}period at which the gap is reported (panel methods){p_end}
{synopt :{cmd:r(cell_n)}}candidates in the cell ({cmd:cem}, {cmd:typology}){p_end}
{synopt :{cmd:r(pscore_focal)}}fitted probability for the focal unit ({cmd:pscore}){p_end}
{synopt :{cmd:r(r2)}}, {cmd:r(focal_fitted)}, {cmd:r(focal_resid)}, {cmd:r(peer_resid)}: regression fit, focal fitted value, focal residual, peer mean residual ({cmd:predicted}){p_end}
{synopt :{cmd:r(cluster_n)}}members of the focal unit's cluster ({cmd:cluster}){p_end}
{synopt :{cmd:r(converged)}}, {cmd:r(maximb)}: convergence flag and remaining imbalance in SD units ({cmd:entropy}){p_end}
{synopt :{cmd:r(donors)}}, {cmd:r(rmspe_pre)}, {cmd:r(rmspe_post)}, {cmd:r(gap_post)}: donors with positive weight, fit over the window, fit after it, mean post-period gap ({cmd:synth}){p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt :{cmd:r(peers)}}ids of the comparison units, nearest first (by {cmd:pp_rank}; ties and unranked peers by id); when a string {it:id} contains spaces, each id is in double quotes so the list can be read with {cmd:foreach} or passed to {opt peers()}{p_end}
{synopt :{cmd:r(peer_names)}}the same units by {opt name()}, separated by "; ", with weights if they differ (the first 20){p_end}
{synopt :{cmd:r(focal)}}id of the focal unit{p_end}
{synopt :{cmd:r(name)}}the {opt name()} variable{p_end}
{synopt :{cmd:r(method)}}, {cmd:r(distance)}, {cmd:r(factors)}, {cmd:r(strata)}, {cmd:r(id)}, {cmd:r(outcome)}, {cmd:r(generate)}{p_end}
{synopt :{cmd:r(note)}}a one-line note on the method's result{p_end}
{synopt :{cmd:r(covariance)}}, {cmd:r(path)}: the {opt covariance()} and {opt path()} used{p_end}
{synopt :{cmd:r(prune_rules)}}the {opt prune()} rules, as parsed{p_end}
{synopt :{cmd:r(prune_text)}}the {bf:units:} line: counts by status and reason{p_end}
{synopt :{cmd:r(prune_note)}}a one-line summary of the same counts, for a graph note{p_end}
{synopt :{cmd:r(outlier_test)}}{cmd:Hadi} or {cmd:BACON}: the outlier test that ran (empty if none){p_end}
{synopt :{cmd:r(checks)}}keywords of the checks that fired{p_end}
{synopt :{cmd:r(checks_text)}}one sentence per check, separated by " || "{p_end}
{synopt :{cmd:r(ledger)}}the ledger file written{p_end}
{synopt :{cmd:r(cmdline)}}the call{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt :{cmd:r(balance)}}factors by (focal, peers, sample, stddiff, spread){p_end}
{synopt :{cmd:r(path)}}periods by (time, focal, synthetic, gap) ({cmd:synth}){p_end}
{synopt :{cmd:r(status)}}units by status code, 11 x 1, with row names{p_end}
{synopt :{cmd:r(prune)}}units pruned by rule, 5 x 1 (missing, size, flag, outlier, distance){p_end}
{p2colreset}{...}

{pstd}{cmd:peerpick compare} stores {cmd:r(compare)} (npeers, ess, dist_mean,
dist_peer, worst_stddiff, jaccard, gap, lb, ub, shared; one row per group, first the
call and last all candidates; shared is the weight a group has in common with the call's group, from 0 to 1), {cmd:r(stddiff)} (standardized differences,
factors by groups), {cmd:r(n_groups)}, {cmd:r(n_distinct)}, {cmd:r(n_votes)} (the
runs counted in {cmd:pp_votes}), {cmd:r(dist_cand)}, {cmd:r(gap_min)} and
{cmd:r(gap_max)} (all candidates not counted), {cmd:r(common)},
{cmd:r(worst_factor)}, {cmd:r(not_run)} (methods without a group and why,
separated by " || "), {cmd:r(kept)} (the variables made by {opt keep}),
{cmd:r(matches)} (the file written), and {cmd:r(n_matches)} (its rows).{p_end}

{pstd}{cmd:peerpick peers} stores {cmd:r(table)} (rank, weight, dist, sddist,
farsize, outcome; one row per peer), {cmd:r(farthest)} (the factor on which each
peer differs most), {cmd:r(peers)}, {cmd:r(focal)}, and {cmd:r(k)}; with
{opt mutual}, {cmd:r(mutual)} (1 or 0 per peer) and {cmd:r(n_mutual)}.{p_end}

{pstd}{cmd:peerpick validate} stores {cmd:r(validate)} (n, rmse, relative, near,
closer; one row per method and {it:k}, last all candidates; closer is the share
of units for which the peers' mean is closer than the overall mean),
{cmd:r(errors)} (the unit minus its peers' mean, units by methods), {cmd:r(units)} (the
units, nearest to the focal unit first), {cmd:r(n_units)}, {cmd:r(n_near)},
{cmd:r(N_pool)}, {cmd:r(outcome)}, and {cmd:r(not_run)}.{p_end}

{pstd}{cmd:peerpick spec} stores {cmd:r(specs)} (spec, k, mahalanobis, dropped,
strata, npeers, gap, lb, ub, jaccard), {cmd:r(n_spec)}, {cmd:r(n_failed)}, {cmd:r(gap_min)},
{cmd:r(gap_max)}, {cmd:r(gap_base)}.{p_end}

{pstd}{cmd:peerpick placebo} stores {cmd:r(placebo)} (gap, npeers, focal),
{cmd:r(n_placebo)}, {cmd:r(n_failed)}, {cmd:r(share_ge)}, {cmd:r(pctile)}, {cmd:r(gap_base)}.{p_end}

{pstd}{cmd:peerpick stability} stores {cmd:r(loo)} (gap, npeers, jaccard; one
row per dropped comparison unit), {cmd:r(dropfactor)} (gap, npeers, jaccard,
shared; one row per dropped factor, plus {cmd:covariates_only} and
{cmd:path_only} when there is a path), {cmd:r(n_failed)}, {cmd:r(gap_base)}.{p_end}


{marker related}{...}
{title:Related commands}

{pstd}
{bf:One treated unit and a policy to evaluate.}  To find a donor pool of similar
units ("policy twins") for a before/after design, use {opt strata()} and
{opt caliper()} to limit the candidates, {opt path()} or
{cmd:method(trajectory)} to match on the outcome before the policy, and
{opt ledger()} to save the list.  Then give the peers to {cmd:synth},
{cmd:scpi}, or {cmd:sdid} for weights and intervals, or to {cmd:didregress},
{cmd:csdid}, or {cmd:did_multiplegt} for difference-in-differences.
{cmd:peerpick} picks and checks the group; it does not estimate the policy's
effect.  {cmd:peermatch} (same author) is kept so that older do-files still run.
Since version 0.3.0 it calls {cmd:peerpick} and prints the equivalent call.

{pstd}
{bf:Many treated units, with estimation.}  Official {cmd:teffects nnmatch}
and {cmd:teffects psmatch}, {cmd:psmatch2}, and {cmd:kmatch} match and
estimate in one step, with {cmd:tebalance} or {cmd:pstest} for balance.  The
{cmd:cem} and {cmd:ebalance} packages are the full versions of the
coarsened-cell and entropy methods offered here for one focal unit.{p_end}

{pstd}
{bf:Several estimators in one call.}  For treatment effects, {cmd:drdid} with
its {cmd:all} option puts several difference-in-differences estimators in one
table. {cmd:peerpick compare} does something similar one step earlier, for the
choice of the comparison group.{p_end}


{marker refs}{...}
{title:References}

{phang}Abadie, A., A. Diamond, and J. Hainmueller. 2010. Synthetic control
methods for comparative case studies: Estimating the effect of California's
tobacco control program. {it:Journal of the American Statistical Association}
105: 493-505. {browse "https://doi.org/10.1198/jasa.2009.ap08746":doi:10.1198/jasa.2009.ap08746}{p_end}

{phang}Abadie, A. 2021. Using synthetic controls: Feasibility, data requirements,
and methodological aspects. {it:Journal of Economic Literature} 59: 391-425.
{browse "https://doi.org/10.1257/jel.20191450":doi:10.1257/jel.20191450}{p_end}

{phang}Bhojraj, S., C. M. C. Lee, and D. K. Oler. 2003. What's my line? A
comparison of industry classification schemes for capital market research.
{it:Journal of Accounting Research} 41: 745-774.
{browse "https://doi.org/10.1046/j.1475-679X.2003.00122.x":doi:10.1046/j.1475-679X.2003.00122.x}{p_end}

{phang}Billor, N., A. S. Hadi, and P. F. Velleman. 2000. BACON: Blocked adaptive
computationally efficient outlier nominators.
{it:Computational Statistics and Data Analysis} 34: 279-298.
{browse "https://doi.org/10.1016/S0167-9473(99)00101-2":doi:10.1016/S0167-9473(99)00101-2}{p_end}

{phang}Byrne, M. M., C. N. Daw, H. A. Nelson, T. H. Urech, K. Pietz, and L. A.
Petersen. 2009. Method to develop health care peer groups for quality and
financial comparisons across hospitals. {it:Health Services Research} 44:
577-592. {browse "https://doi.org/10.1111/j.1475-6773.2008.00916.x":doi:10.1111/j.1475-6773.2008.00916.x}{p_end}

{phang}Crump, R. K., V. J. Hotz, G. W. Imbens, and O. A. Mitnik. 2009. Dealing
with limited overlap in estimation of average treatment effects.
{it:Biometrika} 96: 187-199.
{browse "https://doi.org/10.1093/biomet/asn055":doi:10.1093/biomet/asn055}{p_end}

{phang}Daw, J. R., and L. A. Hatfield. 2018. Matching and regression to the mean
in difference-in-differences analysis. {it:Health Services Research} 53:
4138-4156. {browse "https://doi.org/10.1111/1475-6773.12993":doi:10.1111/1475-6773.12993}{p_end}

{phang}Hadi, A. S. 1992. Identifying multiple outliers in multivariate data.
{it:Journal of the Royal Statistical Society, Series B} 54: 761-771.
{browse "https://doi.org/10.1111/j.2517-6161.1992.tb01449.x":doi:10.1111/j.2517-6161.1992.tb01449.x}{p_end}

{phang}Hadi, A. S. 1994. A modification of a method for the detection of
outliers in multivariate samples.
{it:Journal of the Royal Statistical Society, Series B} 56: 393-396.
{browse "https://doi.org/10.1111/j.2517-6161.1994.tb01988.x":doi:10.1111/j.2517-6161.1994.tb01988.x}{p_end}

{phang}Hainmueller, J. 2012. Entropy balancing for causal effects: A
multivariate reweighting method to produce balanced samples in observational
studies. {it:Political Analysis} 20: 25-46.
{browse "https://doi.org/10.1093/pan/mpr025":doi:10.1093/pan/mpr025}{p_end}

{phang}Iacus, S. M., G. King, and G. Porro. 2012. Causal inference without
balance checking: Coarsened exact matching. {it:Political Analysis} 20: 1-24.
{browse "https://doi.org/10.1093/pan/mpr013":doi:10.1093/pan/mpr013}{p_end}

{phang}King, G., and L. Zeng. 2006. The dangers of extreme counterfactuals.
{it:Political Analysis} 14: 131-159.
{browse "https://doi.org/10.1093/pan/mpj004":doi:10.1093/pan/mpj004}{p_end}

{phang}Lawson, C. L., and R. J. Hanson. 1974.
{it:Solving Least Squares Problems}. Englewood Cliffs, NJ: Prentice-Hall. Reprinted 1995, Philadelphia:
SIAM. {browse "https://doi.org/10.1137/1.9781611971217":doi:10.1137/1.9781611971217}{p_end}

{phang}Lee, C. M. C., P. Ma, and C. C. Y. Wang. 2015. Search-based peer firms:
Aggregating investor perceptions through internet co-searches.
{it:Journal of Financial Economics} 116: 410-431.
{browse "https://doi.org/10.1016/j.jfineco.2015.02.003":doi:10.1016/j.jfineco.2015.02.003}{p_end}

{phang}Lupton, R., A. Fenton, R. Tunstall, and R. Harris. 2011. Place typologies
and their policy applications. CASEreport 65, London School of Economics.
{browse "https://sticerd.lse.ac.uk/dps/case/cr/casereport65.pdf"}{p_end}

{phang}Page, L. C., M. A. Lenard, and L. Keele. 2020. The design of clustered
observational studies in education. {it:AERA Open} 6(3).
{browse "https://doi.org/10.1177/2332858420954401":doi:10.1177/2332858420954401}{p_end}

{phang}Rosenbaum, P. R., and D. B. Rubin. 1985. Constructing a control group
using multivariate matched sampling methods that incorporate the propensity
score. {it:The American Statistician} 39: 33-38.
{browse "https://doi.org/10.1080/00031305.1985.10479383":doi:10.1080/00031305.1985.10479383}{p_end}

{phang}Simonsohn, U., J. P. Simmons, and L. D. Nelson. 2020. Specification
curve analysis. {it:Nature Human Behaviour} 4: 1208-1214.
{browse "https://doi.org/10.1038/s41562-020-0912-z":doi:10.1038/s41562-020-0912-z}{p_end}

{phang}Stuart, E. A. 2010. Matching methods for causal inference: A review and
a look forward. {it:Statistical Science} 25: 1-21.
{browse "https://doi.org/10.1214/09-STS313":doi:10.1214/09-STS313}{p_end}

{phang}von Elm, E., D. G. Altman, M. Egger, S. J. Pocock, P. C. G{c o:}tzsche, and
J. P. Vandenbroucke. 2007. The Strengthening the Reporting of Observational
Studies in Epidemiology (STROBE) statement: Guidelines for reporting
observational studies. {it:Lancet} 370: 1453-1457.
{browse "https://doi.org/10.1016/S0140-6736(07)61602-X":doi:10.1016/S0140-6736(07)61602-X}{p_end}

{phang}Weber, S. 2010. bacon: An effective way to detect outliers in
multivariate data using Stata (and Mata). {it:Stata Journal} 10: 331-338.
{browse "https://doi.org/10.1177/1536867X1001000302":doi:10.1177/1536867X1001000302}{p_end}

{phang}Zubizarreta, J. R., R. D. Paredes, and P. R. Rosenbaum. 2014. Matching for
balance, pairing for heterogeneity in an observational study of the
effectiveness of for-profit and not-for-profit high schools in Chile.
{it:Annals of Applied Statistics} 8: 204-231.
{browse "https://doi.org/10.1214/13-AOAS713":doi:10.1214/13-AOAS713}{p_end}


{title:Companion book}

{pstd}
{cmd:peerpick} is used in Chapter 8 and Appendix E of:

{phang}
Booth, E. A., and E. Teas.  January 2027.
{it:Applied Program Evaluation Using Stata: A Practical Workflow from Data to}
{it:Deliverables}.  Austin, TX: Applied Evidence Press.
{browse "https://ericabooth.github.io/applied-evaluation-stata/"}{p_end}


{marker author}{...}
{title:Author}

{pstd}
Eric A. Booth{break}
Sr Researcher, Texas 2036{break}
{browse "mailto:eric.a.booth@gmail.com":eric.a.booth@gmail.com}{break}
{browse "https://github.com/ericabooth":github.com/ericabooth}{p_end}

{pstd}MIT License. Report issues at the
{browse "https://github.com/ericabooth/peerpick-stata-public":GitHub repository}.{p_end}
