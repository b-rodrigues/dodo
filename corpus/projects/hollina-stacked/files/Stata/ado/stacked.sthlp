{smcl}
{* *! version 0.1.0 02jul2026}{...}
{title:Title}

{p2colset 5 20 22 2}{...}
{p2col:{bf:stacked} {hline 2}}Stacked difference-in-differences estimation{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 16 2}{cmd:stacked} {cmd:kappa}{cmd:,} {opt t:ime(varname)} {opt u:nit(varname)} {opt a:dopt(varname)} [{opt kpre(numlist)} {opt kpost(numlist)} {opt control:type(str)} {opt nyt:horizon(#)} {opt screen} {opt weight:type(str)} {opt pop:var(varname)} {opt weightvar(varname)} {opt bal:ance(str)}]

{p 8 16 2}{cmd:stacked} {cmd:build}{cmd:,} {opt t:ime(varname)} {opt u:nit(varname)} {opt a:dopt(varname)} [{opt kpre(#)} {opt kpost(#)} {opt control:type(str)} {opt nyt:horizon(#)} {opt weight:var(varname)} {opt data:type(str)} {opt weightt:ype(str)} {opt pop:var(varname)} {opt replace}]

{p 8 16 2}{cmd:stacked} {cmd:reg} {it:depvar} [{cmd:,} {opt cl:uster(varname)} {opt ref(#)} {opt mod:el(str)} {opt fe(str)} {opt bygroup} {opt cov:ariates(varlist)} {opt abs:orb(fvlist)} {opt unit:var(varname)} {opt time:var(varname)} {opt l:evel(#)}]

{p 8 16 2}{cmd:stacked} {cmd:summary} {it:depvar} [{cmd:,} {opt cl:uster(varname)} {opt ref(#)} {opt mod:el(str)} {opt fe(str)} {opt cov:ariates(varlist)} {opt unit:var(varname)} {opt time:var(varname)} {opt weightt:ype(str)} {opt pop:var(varname)} {opt weightvar(varname)} {opt l:evel(#)}]

{p 8 16 2}{cmd:stacked} {cmd:plot} [{cmd:,} {opt bygroup} {opt combine(str)} {opt t:itle(str)} {opt noatt} {it:twoway_options}]

{p 8 16 2}{cmd:stacked} {cmd:levels} {it:depvar} [{cmd:,} {opt weight:var(varname)} {opt bygroup} {opt plot}]

{p 8 16 2}{cmd:stacked} {cmd:pscore}{cmd:,} {opt ps:core(varname)} [{opt weight:var(varname)} {opt data:type(str)} {opt gen:erate(name)} {opt replace}]

{p 8 16 2}{cmd:stacked} {cmd:use} {it:dataset} [{cmd:,} {opt clear}]{space 6}(load a bundled dataset)

{p 8 16 2}{cmd:stacked} {cmd:duckconnect} [{cmd:,} {opt download} {opt mem:ory(str)} {opt threads(#)} {opt db(str)}]

{p 8 16 2}{cmd:stacked} {cmd:build}{cmd:,} {opt parquet(str)} {it:...} [{opt table(name)}] {space 4}(larger-than-memory)

{p 8 16 2}{cmd:stacked} {cmd:kappa}{cmd:,} {opt parquet(str)} {it:...}

{p 8 16 2}{cmd:stacked} {cmd:reg} {it:depvar}{cmd:,} {opt duck} [{opt cl:uster(name)} {opt ref(#)}]

{p 8 16 2}{cmd:stacked} {cmd:levels} {it:depvar}{cmd:,} {opt duck}

{p 8 16 2}{cmd:stacked} {cmd:duckdisconnect}


{title:Description}

{pstd}
{cmd:stacked} implements the stacked difference-in-differences estimator of
Wing, Hollingsworth, and Freedman for settings with staggered treatment
adoption. It is a Stata port of the R package {bf:stacked}
({browse "https://github.com/coadywing/stacked_did_package"}); both produce
numerically identical results on the same data.

{pstd}
The workflow has three steps. {cmd:stacked kappa} tabulates the sample-size
trade-offs of different event-window choices (kappa_pre, kappa_post).
{cmd:stacked build} replaces the data in memory with the stacked dataset:
one sub-experiment per feasible adoption cohort, with variables {bf:sub_exp},
{bf:event_time}, {bf:treat}, {bf:post}, and the sub-experiment weight
{bf:q_weight}. {cmd:stacked reg} then fits the Q-weighted event-study
regression {it:depvar} on treat interacted with event-time dummies
(reference period omitted), reporting the average post-period ATT with a
delta-method standard error.

{pstd}
{cmd:stacked reg} uses {cmd:reghdfe} when installed (or whenever
{opt absorb()} is specified) and falls back to {cmd:regress} otherwise;
point estimates and standard errors are identical for the default model.
Weights enter as {it:aweights}, matching the WLS weighting used by
R's {cmd:fixest::feols}.


{title:Options}

{dlgtab:build / kappa}

{phang}{opt time(varname)} calendar-time variable (numeric or Stata date).{p_end}
{phang}{opt unit(varname)} unit identifier.{p_end}
{phang}{opt adopt(varname)} adoption time; missing for never-treated units.
Must be constant within unit.{p_end}
{phang}{opt kpre(#)}/{opt kpost(#)} event-window bounds (defaults 3 and 2).
{cmd:stacked kappa} accepts numlists and evaluates the full grid.{p_end}
{phang}{opt controltype(str)} {cmd:both} (default), {cmd:never_treated}
({cmd:never}), or {cmd:not_yet_treated} ({cmd:notyet}).{p_end}
{phang}{opt nythorizon(#)} restrict not-yet-treated controls to units
adopting within {it:#} periods after the event window.{p_end}
{phang}{opt weightvar(varname)} survey/sampling weights.{p_end}
{phang}{opt datatype(str)} {cmd:panel} (default) or
{cmd:repeated_cross_section} ({cmd:rcs}).{p_end}
{phang}{opt weighttype(str)} {cmd:unit_weights} (default),
{cmd:population_between}, {cmd:pop_constant}, {cmd:pop_total_periods},
{cmd:pop_period_specific}, or {cmd:sample_share}. The population types
require {opt popvar()}.{p_end}
{phang}{opt replace} allow {cmd:build} to overwrite existing
{bf:sub_exp}/{bf:event_time}/{bf:treat}/{bf:post}/{bf:q_weight} variables.{p_end}

{phang}{opt screen} ({cmd:kappa} only) add design-screen columns measuring the
divergence between the target aggregation weights (treated shares) and the
implicit precision weights of an unweighted stacked regression:
{it:D = sum_a |w_a^S - w_a^T|}. D is computable from adoption dates and
masses alone, before any outcome data are examined. Values near 0 mean an
unweighted stacked regression and the Q-weighted estimator cannot differ
much whatever the treatment effects are; large values mean the unweighted
estimate is exposed to effect heterogeneity. Adds columns {bf:D},
{bf:n_valid_sub_exp}, {bf:n_dropped_sub_exp} (cohorts with no treated or no
control mass, which cannot be estimated and are excluded from D),
{bf:min_control_mass}, {bf:max_treated_share}, {bf:top_gap_cohort}, and
returns {cmd:r(cohort_weights)} with the per-cohort masses and both weight
vectors. With {opt screen}, {opt weighttype()} and {opt popvar()} choose the
masses D is computed under (units, population person-periods, etc.) -- always
screen under the same masses your target uses: a design balanced in unit
counts can be badly unbalanced in population. {opt balance(complete_window)}
restricts masses to units observed at all kappa_pre+kappa_post+1 event
times (an analysis that enforces compositional balance);
{opt balance(as_is)} (default) uses every unit with at least one
observation in the window.{p_end}

{dlgtab:reg}

{phang}{opt cluster(varname)} cluster-robust standard errors.{p_end}
{phang}{opt ref(#)} reference event time (default -1).{p_end}
{phang}{opt model(str)} {cmd:eventstudy} (default) estimates the full set of
treat-by-event-time coefficients; {cmd:att} estimates a single average
treatment effect (the coefficient on treat x post).{p_end}
{phang}{opt fe(str)} {cmd:saturated} (default) uses no fixed effects (the
design is saturated in treatment status and event time);
{cmd:interacted} absorbs unit-by-sub-experiment and time-by-sub-experiment
fixed effects -- the canonical stacked DiD specification -- via
{cmd:reghdfe}. {cmd:stacked build} records the unit/time variables, so
{opt unitvar()}/{opt timevar()} are only needed as overrides.{p_end}
{phang}{opt bygroup} additionally estimates the model separately within each
timing group (sub-experiment), reporting each cohort's ATT alongside its
aggregation weight (share of treated Q-weight) and the identity
pooled = sum of weight x cohort ATT. Results are stored in
{cmd:r(group_att)} and displayed by {cmd:stacked plot, bygroup}
({cmd:combine(overlay)} with marker size showing the weight, or
{cmd:combine(facet)} with the weight in each panel title; for
{cmd:model(att)} a cohort coefficient plot with the pooled ATT as a dashed
line). {cmd:stacked levels, bygroup} gives per-cohort weighted means.
Works with {opt duck} at full speed. Note cohorts sharing control units are
not independent experiments.{p_end}
{phang}{opt covariates(varlist)} additional controls.{p_end}
{phang}{opt absorb(fvlist)} high-dimensional fixed effects, passed to
{cmd:reghdfe} (for example {cmd:absorb(unit#sub_exp time#sub_exp)}).{p_end}

{dlgtab:summary}

{pstd}{cmd:stacked summary} {it:depvar} prints a one-row-per-timing-group
table -- N obs, obs share, treated units, treated-obs share, the {it:precision}
weight w_a^S (what an unweighted stacked TWFE implicitly places on each cohort),
the {it:corrective} Q-weight w_a^T (the treated-mass share the design targets),
their difference, and the cohort ATT, SE, and p-value -- followed by a pooled
{cmd:Total} row. Beneath the table it writes out the design divergence
{cmd:D = sum_a |w_a^S - w_a^T|} (with the largest single-cohort gap, the
{it:D-gap}) and the two aggregation identities: the precision-weighted sum of
ATTs equals the unweighted / raw-mass stacked TWFE coefficient, and the
corrective-weighted sum equals the Q-weighted stacked TWFE coefficient (the
target ATT). It combines what {cmd:stacked kappa, screen} (masses, precision
vs corrective weights, D) and {cmd:stacked reg, bygroup} (cohort ATT/SE)
report separately.{p_end}

{phang}{opt cluster(varname)}, {opt ref(#)}, {opt covariates(varlist)},
{opt level(#)} as in {cmd:reg}.{p_end}
{phang}{opt model(str)} {cmd:eventstudy} (default, average post-period ATT per
cohort) or {cmd:att}.{p_end}
{phang}{opt fe(str)} {cmd:interacted} (default here -- the precision identity is
exact only for the canonical unit#sub_exp + time#sub_exp stacked TWFE) or
{cmd:saturated}.{p_end}
{phang}{opt weighttype(str)}, {opt popvar(varname)}, {opt weightvar(varname)}
override the weighting basis used to form the masses; by default they are read
from the settings {cmd:stacked build} stamped on the data, so population and
survey weights are recast automatically (the header reports the basis in
force).{p_end}
{phang}Results are returned in {cmd:r(summary)} (matrix) and scalars
{cmd:r(D)}, {cmd:r(d_gap)}, {cmd:r(theta_precision)}, {cmd:r(theta_corrective)},
{cmd:r(twfe_precision)}, {cmd:r(twfe_corrective)}, {cmd:r(att)},
{cmd:r(att_se)}.{p_end}

{dlgtab:plot}

{phang}{opt bygroup} display the results of the last
{cmd:stacked reg, bygroup}: an overlaid event study with marker size
scaled by each cohort's weight ({opt combine(overlay)}, the default), one
panel per cohort with the weight in the title ({opt combine(facet)}), or --
after {cmd:model(att)} -- a cohort coefficient plot (x = adoption time,
marker size = weight, dashed line at the pooled ATT).{p_end}

{dlgtab:pscore}

{phang}{opt pscore(varname)} estimated propensity scores, strictly inside
(0, 1); trim before calling. {opt generate(name)} names the output weight
(default {bf:q_weight_ps}).{p_end}


{marker dataformat}{...}
{title:Input data format}

{pstd}
The data must be a long panel: one row per unit {c 215} time, with the
adoption variable repeating the unit's {it:first} treated period on every
row and set to missing ({cmd:.}) for never-treated units. Time and adoption
must be on the same scale (both integer years, or both Stata dates). A
minimal example:

{p 8 8 2}{space 2}state{space 3}year{space 3}adopt_year{space 3}uninsured{break}
{space 2}"AL"{space 4}2011{space 7}2014{space 8}.143{break}
{space 2}"AL"{space 4}2012{space 7}2014{space 8}.140{space 3}<- repeats on every row{break}
{space 2}"AL"{space 4}2013{space 7}2014{space 8}.137{break}
{space 2}"AL"{space 4}2014{space 7}2014{space 8}.121{space 3}<- first treated year{break}
{space 2}"AK"{space 4}2011{space 10}.{space 8}.187{space 3}<- never treated: missing{break}
{space 2}"AK"{space 4}2012{space 10}.{space 8}.184{p_end}

{pstd}
Outcomes must be numeric; units may be strings or numbers. Integer time
works everywhere; Stata date variables also work (with {opt parquet()} they
are converted to days since 01jan1970, so the {opt kpre()}/{opt kpost()}
window counts days). In parquet files, code never-treated adoption as NULL
(this is what R's {cmd:NA} and Stata's missing become automatically).

{marker makeparquet}{...}
{title:Creating a parquet file}

{pstd}
{opt parquet()} reads parquet {it:or} csv paths directly (globs like
{cmd:data/*.parquet} work), so the quickest route from Stata is simply
{cmd:export delimited} and point {opt parquet()} at the csv. To convert a
csv to a real parquet file (smaller, faster, typed) using this package's
own DuckDB session:

{phang2}{cmd:. export delimited using "panel.csv", replace}{p_end}
{phang2}{cmd:. stacked duckconnect}{p_end}
{phang2}{cmd:. jdbc exec "COPY (SELECT * FROM read_csv_auto('panel.csv')) TO 'panel.parquet' (FORMAT parquet)"}{p_end}

{pstd}
Or from other tools: R: {cmd:arrow::write_parquet(df, "panel.parquet")};
Python: {cmd:df.to_parquet("panel.parquet")}; DuckDB CLI:
{cmd:duckdb -c "COPY (FROM 'panel.csv') TO 'panel.parquet'"}.

{marker requirements}{...}
{title:What must be installed}

{pstd}
{cmd:stacked} itself is plain ado code for Stata 17+. Three optional
pieces, depending on what you use:

{phang2}{bf:reghdfe} ({cmd:ssc install reghdfe}) -- the default in-memory
estimation engine when installed, and required for {opt absorb()} and
{opt fe(interacted)} on in-memory stacks. Without it, {cmd:stacked reg}
falls back to {cmd:regress}.{p_end}

{phang2}{bf:DuckDB JDBC driver} -- required only for {opt parquet()}/
{opt duck}. One command fetches it: {cmd:stacked duckconnect, download}
(~75 MB, one time, into your PERSONAL directory). It is self-contained:
no separate DuckDB installation is needed.{p_end}

{phang2}{bf:Java} -- Stata's {helpb jdbc} command needs a Java runtime;
Stata 17+ ships with one, so normally nothing to do. If {cmd:jdbc} errors
about Java, see {helpb java utilities}.{p_end}

{pstd}
The companion R package needs only {cmd:data.table} (plus {cmd:fixest} for
regressions and the {cmd:DBI}/{cmd:duckdb} R packages for
{cmd:duck = TRUE}; the R duckdb package bundles the engine).

{title:Examples}

{pstd}Click any command to run it:{p_end}

{phang}{stata stacked use medicaid, clear:. stacked use medicaid, clear}{p_end}
{phang}{stata stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(1/4) kpost(1/4):. stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(1/4) kpost(1/4)}{p_end}
{phang}{stata stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2):. stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)}{p_end}
{phang}{stata stacked reg uninsured, cluster(state):. stacked reg uninsured, cluster(state)}{p_end}
{phang}{stata stacked reg uninsured, cluster(state) model(att):. stacked reg uninsured, cluster(state) model(att)}{p_end}
{phang}{stata stacked reg uninsured, cluster(state) model(att) fe(interacted):. stacked reg uninsured, cluster(state) model(att) fe(interacted)}{p_end}
{phang}{stata stacked summary uninsured, cluster(state):. stacked summary uninsured, cluster(state)}{p_end}
{phang}{stata stacked plot:. stacked plot}{p_end}
{phang}{stata stacked levels uninsured, plot:. stacked levels uninsured, plot}{p_end}

{pstd}({cmd:stacked use} finds the bundled datasets from any directory: it
checks {cmd:data/} and the current directory, then the adopath. If you
installed with {cmd:net install}, fetch the datasets once into your working
directory with {stata net get stacked:. net get stacked}.){p_end}


{title:Worked example: the sign flip}

{pstd}
The bundled {bf:signflip} dataset is a miniature of the package's shiny-app
"Sign flip" demonstration: a deterministic 12-unit, 6-year panel in which
naive stacked TWFE gets the {it:sign} of the treatment effect wrong and the
Q-weighted estimator recovers it exactly. Two "early" units adopt in year 4
(three post periods, effect -20), eight "late" units adopt in year 5 (two
post periods, effect +8), two units are never treated. There is no noise,
so every number below is exact. The treated-unit-weighted target is
(2(-20) + 8(8))/10 = {bf:+2.4}.

{pstd}
Step 1 - {cmd:stacked kappa} shows the event-window trade-off: the late
cohort has only two post periods, so {opt kpost(2)} silently drops it
(n_sub falls from 2 to 1). Choose {opt kpre(2)} {opt kpost(1)}:{p_end}

{phang}{stata stacked use signflip, clear:. stacked use signflip, clear}{p_end}
{phang}{stata stacked kappa, time(year) unit(id) adopt(adopt_year) kpre(1/2) kpost(1/2):. stacked kappa, time(year) unit(id) adopt(adopt_year) kpre(1/2) kpost(1/2)}{p_end}

{pstd}
Step 2 - {cmd:stacked build} replaces the data with the stacked dataset
(56 rows, 2 sub-experiments) and computes {bf:q_weight}:{p_end}

{phang}{stata stacked build, time(year) unit(id) adopt(adopt_year) kpre(2) kpost(1):. stacked build, time(year) unit(id) adopt(adopt_year) kpre(2) kpost(1)}{p_end}

{pstd}
Step 3 - {cmd:stacked levels} previews the answer in raw means: the
Q-weighted treated mean jumps from 6.0 to 8.4 (= +2.4) at adoption while
the control mean stays flat at 8:{p_end}

{phang}{stata stacked levels outcome, plot:. stacked levels outcome, plot}{p_end}

{pstd}
Step 4 - {cmd:stacked reg} estimates the Q-weighted event study; compare
it with the naive unweighted stacked TWFE (what pooled OLS on the stack
gives you). The naive estimate overweights the small early cohort - its
sub-experiment has many controls and hence a large share of the treatment
variance - and lands on the wrong side of zero:{p_end}

{phang}{stata stacked reg outcome, cluster(id):. stacked reg outcome, cluster(id)}{p_end}
{phang}{stata stacked reg outcome, cluster(id) model(att) fe(interacted):. stacked reg outcome, cluster(id) model(att) fe(interacted)}{p_end}

{pstd}
Step 5 - decompose by timing group. The early cohort's ATT is -20 with
weight 0.2, the late cohort's +8 with weight 0.8, and
0.2(-20) + 0.8(8) = {bf:+2.4}, the pooled estimate exactly. The by-group
plot makes the weighting visible (marker size = cohort weight):{p_end}

{phang}{stata stacked reg outcome, cluster(id) bygroup:. stacked reg outcome, cluster(id) bygroup}{p_end}
{phang}{stata stacked plot, bygroup:. stacked plot, bygroup}{p_end}
{phang}{stata stacked plot, bygroup combine(facet):. stacked plot, bygroup combine(facet)}{p_end}
{phang}{stata stacked levels outcome, bygroup:. stacked levels outcome, bygroup}{p_end}
{phang}{stata stacked plot:. stacked plot}{p_end}
{phang}{cmd:. gen naive = treat * post}{p_end}
{phang}{cmd:. reghdfe outcome naive [aw=1], absorb(id#sub_exp year#sub_exp) vce(cluster id)}{p_end}

{asis}
                                          estimate
        expected (treated-unit weighted)     +2.40
        stacked (Q-weights)                 +2.40   exact, flat pre-trends
        naive stacked TWFE (no weights)      -2.77   wrong sign

     4 |
       |                        expected = +2.4
     2 | .  .  .  .  .  .  .  .  .  x  .  .  x     x  Q-weights
       |                          |
     0 +------x---------x---------|------------------
       |    (pre-trends exactly 0)|(adoption)
    -2 |                          |
       | .  .  .  .  .  .  .  .  .  o  .  .  o     o  naive TWFE
    -4 |
       +------+---------+---------+------------+-----
             -2        -1         0            1
                            event time
{smcl}

{pstd}
The interactive shiny app that ships with the R package
({browse "https://github.com/coadywing/stacked_did_package"}) lets you move
every piece of this construction - group sizes, effects, adoption dates,
noise - with sliders and watch the two estimators diverge in real time.{p_end}


{title:Larger-than-memory data (parquet via DuckDB)}

{pstd}
With {opt parquet(filename_or_glob)}, {cmd:stacked build} and
{cmd:stacked kappa} run against parquet (or csv) files through DuckDB using
Stata's built-in {helpb jdbc} command: the stacked dataset is created inside
DuckDB and never enters Stata memory. {cmd:stacked reg, duck} then estimates
the event-study regression from an exact cell compression (one cell per
[cluster x] treat x event time), reproducing the full-data point estimates
and standard errors exactly -- sub-second even for stacks of 100M+ rows.
{cmd:stacked levels, duck} runs as one grouped query.

{pstd}
This exactness is a corollary of the paper's econometrics, not a numerical
trick. Compression-based regression collapses data to the distinct
combinations of the model's regressors, so it loses its value for
specifications that need high-dimensional fixed effects. Stacked DID never
faces that problem: once the regression is Q-weighted, fixed effects are
redundant (Wing, Freedman, and Hollingsworth 2024, Proposition 2), so the
saturated specification involves only treatment status and event time and
compresses essentially without limit. This also neutralizes the familiar
worry that stacking blows up the dataset by duplicating clean controls
across sub-experiments: the stack on disk may be many times the original
data, but its compressed size does not grow with the duplication at all, so
the speed and memory cost of building a large stack is essentially zero.

{pstd}
The same compression engine is available as standalone general-purpose
regression commands: {cmd:dbreg} for Stata
({browse "https://github.com/hollina/dbreg_stata"}) and {cmd:dbregr} for R
({browse "https://github.com/hollina/dbreg_r"}) run exact compressed OLS and
instrumental variables (with analytic and cluster-bootstrap standard errors)
on any DuckDB-backed data.

{pstd}
Setup is one command: {cmd:stacked duckconnect, download} fetches DuckDB's
self-contained JDBC driver (~75 MB) into your PERSONAL directory; afterwards
{cmd:stacked duckconnect} opens a session (done automatically on first use).
Requires Stata 17+ (bundled Java). {cmd:stacked reg, duck} supports both
{opt model(eventstudy)} and {opt model(att)}, and {opt bygroup} works at
full speed (per-cohort compression inside DuckDB). {cmd:stacked reg, duck fe(interacted)} is
supported via in-database FWL demeaning: the unit#sub-experiment fixed
effects are partialled out by within-(unit, sub-experiment) demeaning inside
DuckDB, and the demeaned regression compresses exactly. It requires
{opt cluster()}, q-weights constant within unit x sub-experiment (true for
the standard weight types), balanced windows, and units nested within
clusters -- all checked with clear errors. Standard errors follow the
fixest/reghdfe row-level convention and match the R package's duck path
exactly. Remaining duck limitations, all with clear errors: panel data only
(no repeated cross-sections yet), and no {opt covariates()} or
{opt absorb()} in {cmd:stacked reg, duck}. Time-varying population weights
and survey weights are fully supported (though not with fe(interacted)).

{title:Stored results}

{pstd}{bf:Plot style.} {cmd:stacked plot} follows the package's figure
conventions: the highlight color (RGB 230 65 115) for the estimates with
black marker outlines, a solid light-grey zero line, a dashed treatment
line, and a long-dash reference line at the average post-period ATT. The
command requests the {bf:Roboto} font for the graph session when drawing;
Roboto is never required -- if it is not installed the system default is
used. Set the global {cmd:STACKDID_FONT} to another font face, or to
{cmd:off} to leave the session's font setting untouched.{p_end}

{pstd}{cmd:stacked build} stores {cmd:r(n_obs)}, {cmd:r(n_treated)},
{cmd:r(n_control)}, {cmd:r(n_sub_exp)}, {cmd:r(n_unidentified_sub_exp)},
{cmd:r(adoption_times)}. Feasible sub-experiments that end up with no
control units (or no treated units) are dropped with a warning before
Q-weights are computed: their event-time effects are not identified (the
rows are absorbed by the interacted fixed effects), but keeping them would
assign Q-weight mass to cohorts that contribute no information. This arises
most often with {opt controltype(not_yet_treated)} and a long {opt kpost()},
where the latest cohorts have nobody left to serve as controls.
{cmd:stacked kappa} counts identified sub-experiments the same way
({bf:n_sub_exp}) and reports the excluded cohorts in
{bf:n_unidentified_sub_exp}.
{cmd:stacked kappa} stores the full grid in {cmd:r(table)}.
{cmd:stacked reg} leaves the regression results in {cmd:e()} and stores
{cmd:r(att)}, {cmd:r(att_se)}, {cmd:r(att_lb)}, {cmd:r(att_ub)},
{cmd:r(n_post)}, {cmd:r(ref)}, {cmd:r(model)}, {cmd:r(fe)}; with
{opt bygroup} additionally {cmd:r(group_att)} (one row per cohort:
sub_exp, att, se, lb, ub, weight) and {cmd:r(n_groups)}. {cmd:stacked levels} stores
{cmd:r(levels)} (with {opt bygroup}: {cmd:r(levels_bygroup)}); {cmd:stacked pscore} stores {cmd:r(sum)}, {cmd:r(mean)}.


{title:References}

{pstd}
If you use this package, please cite:{p_end}

{phang}Wing, C., Hollingsworth, A., and Freedman, S. (2024). Stacked
Difference-in-Differences. Working Paper.{p_end}

{pstd}
The DuckDB/parquet backend builds on:{p_end}

{phang}Lal, A., Fischer, A., and Wardrop, M. (2024). Large Scale
Longitudinal Experiments: Estimation and Inference. arXiv:2410.09952.
{browse "https://arxiv.org/abs/2410.09952"}{p_end}

{phang}McDermott, G. dbreg: Fast regressions on database backends.
{browse "https://github.com/grantmcdermott/dbreg"}{p_end}

{title:Acknowledgments}

{pstd}
The DuckDB backend owes a great deal to Grant McDermott and his dbreg R
package, which pioneered running regressions directly inside DuckDB via SQL
sufficient statistics; its cell-compression strategy is the blueprint for
{cmd:stacked reg, duck}. Thank you, Grant.{p_end}

{title:Authors}

{pstd}Coady Wing, Alex Hollingsworth, Seth Freedman.
Stata port generated from the R package.{p_end}
