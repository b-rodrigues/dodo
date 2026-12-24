# rateshrink

Empirical-Bayes shrinkage for noisy small-denominator rates in Stata.
Current version: 0.3.0.

Each unit (a clinic, site, county, or program) has a rate: a count divided
by a denominator, such as the share of a clinic's enrolled clients who
complete a program (completers out of enrollees) or the number of incidents
per person-year in a county. Rates computed on tiny denominators are noisy
by construction. A single failure at a five-person clinic can drop its rate
to the bottom of a ranking used to set budgets, even though one failure
among five people is weak evidence about the clinic's true rate.
`rateshrink` pulls each unit's raw rate toward the overall mean, and the
fewer cases a unit has, the stronger the pull: the rate of a site with 5
cases is pulled hard toward the average, while the rate of a site with 500
barely moves.

Two models are built in. The default, `type(ebbeta)`, is Beta-binomial
shrinkage for proportions (successes out of trials). `type(ebgamma)` is
Poisson-gamma shrinkage for event rates with exposure denominators
(events per person-year, per 1,000 residents, and so on), where the count
may exceed the denominator. In both cases the prior is estimated from the
data, by the method of moments (the default) or by maximum likelihood with
`method(ml)`, or supplied with `prior(# #)`; each shrunken rate is the
posterior mean (an
exact precision-weighted blend of the unit's raw rate and the grand mean),
and `ci(#)` adds equal-tailed posterior interval variables. With
`type(ebbeta)`, `rel(newvar)` also generates each unit's Beta-binomial
reliability, n/(n + alpha + beta), which is the weight on the unit's own
raw rate in the posterior mean. Three more `type(ebbeta)` options follow
the published methods paper (Field, Malone, Dong, **Booth**, and Hastings 2026, below): `adams(newvar)`
writes the Adams (2009) signal-to-noise reliability for comparison,
`threshold(#)` with `pbelow(newvar)` writes each unit's posterior
probability that its true rate is below a benchmark, and `minrel(#)`
reports the caseload a unit needs to reach a target reliability.

These reliability options are the Stata implementation of our paper:
Field, Malone, Dong, **Booth**, and Hastings (2026), "Rethinking
'signal-to-noise': a coherent beta-binomial reliability formulation for
assessing quality measures," *Health Services and Outcomes Research
Methodology*, <https://doi.org/10.1007/s10742-026-00403-x>. The paper's R
code and replication materials are in
[BetaBinomialPaperMaterials](https://github.com/ericabooth/BetaBinomialPaperMaterials).
See [How to cite](#how-to-cite). After running, the command prints the estimated
prior and a one-line summary of the largest move and the unit whose rate
moved most.

Typical uses: stabilizing county or campus rates for public dashboards,
ranking program sites by their rates when caseloads vary by two orders of
magnitude, and comparing clinics' rates with a regional mean so that the
order does not depend mostly on chance variation in small caseloads.

## Install

From GitHub:

```stata
net install rateshrink, from("https://raw.githubusercontent.com/ericabooth/rateshrink-stata-public/main/") replace
help rateshrink
```

It requires Stata 16.0 or newer and no other packages.

## Quick start

```stata
* 50 simulated sites, caseloads 5-500, completion rates near 0.20
clear
set seed 20260706
set obs 50
gen site  = _n
gen n     = 5 + int(495*runiform()^2)
gen ptrue = rbeta(8, 32)
gen y     = rbinomial(n, ptrue)

rateshrink, success(y) denominator(n) generate(pshrunk) ci(95) id(site)
return list
```

The output reports the estimated Beta prior, then a summary line such as
`largest move: site = 6, raw  0.0000 -> shrunken  0.1688`. The rates of
units with small denominators and extreme raw rates move the most; the
rates of large sites barely change. For event rates against exposure, use
`type(ebgamma)`:

```stata
rateshrink, success(events) denominator(pyears) generate(rshrunk) type(ebgamma)
```

To fit the prior by maximum likelihood, as the paper's R code does, add
`method(ml)`. To use a prior you already have, such as last year's or a
published one, give it with `prior(# #)`:

```stata
rateshrink, success(y) denominator(n) generate(pml) method(ml) rel(relml) minrel(0.7)
rateshrink, success(y) denominator(n) generate(pgiven) prior(8 32)
```

## Stored results

`rateshrink` is r-class:

| Result         | Meaning                                        |
| -------------- | ---------------------------------------------- |
| `r(N)`         | number of units used                           |
| `r(alpha)`     | prior alpha (estimated, or as given in `prior()`) |
| `r(beta)`      | prior beta (estimated, or as given in `prior()`) |
| `r(mean)`      | prior mean (the shrinkage target)              |
| `r(M)`         | prior size: alpha + beta (`ebbeta`) or the prior exposure beta (`ebgamma`) |
| `r(sd)`        | standard deviation of the true rates under the prior |
| `r(maxmove)`   | max \|raw - shrunken\| across units            |
| `r(floor)`     | 1 if no between-unit variance was detectable and the prior was set at the floor |
| `r(fallback)`  | 1 if `ebbeta` fell back to the uniform prior Beta(1, 1) |
| `r(ll)`        | log likelihood at the reported prior (with `method(ml)`) |
| `r(converged)` | 1 if maximum likelihood found an interior maximum (with `method(ml)`) |
| `r(meanrel)`   | mean Beta-binomial reliability (with `rel()`)  |
| `r(meanadams)` | mean Adams (2009) reliability (with `adams()`) |
| `r(threshold)` | the `threshold()` rate (with `pbelow()`)       |
| `r(minrel)`    | target reliability (with `minrel()`)           |
| `r(minn)`      | caseload that reaches `r(minrel)`              |
| `r(type)`      | shrinkage model used (`ebbeta` or `ebgamma`)   |
| `r(method)`    | how the prior was obtained (`mm`, `ml`, or `prior`) |
| `r(maxunit)`   | label of the unit whose rate moved most        |
| `r(generate)`  | name of the generated variable                 |

## Notes and limits

**Prior estimator.** The paper's R code fits the Beta prior by maximum
likelihood (VGAM's `vglm()` with the `betabinomial` family), and
`method(ml)` reproduces it: on the paper's 99-county Most-Mod data it gives
alpha = 31.53 and beta = 47.53 (M = 79.06), the values in the paper, and
`minrel(0.7)` gives a caseload of 185. The default, `method(mm)`, is the
method of moments; on the same data it gives M = 65.4, reliabilities that
differ by up to 0.05, and a caseload of 153. In simulations with 50 units
and true M = 40, the typical error in M was a factor of about 1.3 with
`method(ml)` and about 2 with `method(mm)`, and 95% intervals covered the
true rates 95% of the time with `method(ml)` and 90% with `method(mm)`. Use
`method(ml)` to report reliabilities or caseload floors next to the
paper's. `method(mm)` stays the default so that results from earlier
versions do not change. Under `type(ebgamma)`, `method(ml)` fits the
negative binomial distribution with the denominator as exposure, the same
fit as `nbreg y, exposure(E)` with no covariates.

With `method(ml)`, the command searches the profile log likelihood over
the prior size on a grid and by golden section, then finishes with
Newton-Raphson steps. If the data show no between-unit variance (the score
for between-unit variance at the boundary is not positive, or the profile
is highest at the floor size), the prior is set at the floor around the
pooled rate and `r(floor)` is 1; if under `ebbeta` the profile is highest
at a prior size near 0, the command falls back to Beta(1, 1) and
`r(fallback)` is 1; if the Newton steps do not reach a maximum, it exits
with error 430.

**Assumptions.** A unit's raw rate is y successes out of n cases
(`ebbeta`) or y events over exposure E (`ebgamma`); its true rate is the
rate it would show over a very large number of cases or a very large
exposure. The units' true rates are exchangeable draws from one common
prior, with binomial (`ebbeta`) or Poisson (`ebgamma`) counts within each
unit. The prior is fit to the units in the estimation sample, so a unit's
shrunken rate depends on which other units are in the run.

**Few units.** The prior is estimated from the same units whose rates it
shrinks, and the posterior intervals are computed as if it were known. In simulations with 100 units,
95% intervals covered the true rates about 95% of the time. With 12 units of
5 to 49 cases each, about a quarter of samples showed no detectable
between-unit variance (every rate shrank to the grand mean), and 95%
intervals covered the true rates about 65% of the time; a
maximum-likelihood fit did about as badly. With fewer than about 20 units,
report results with that caution; the command prints a note when fewer
than 20 units enter the estimate.

**Other limits.** Weights and
covariate-adjusted (regression-based) shrinkage are not supported in this
version; when true rates differ systematically between known groups of
units, shrink within groups using `if`, or fit a multilevel model. `rel()`, `adams()`, `threshold()` with `pbelow()`, and
`minrel()` are defined for the Beta-binomial model only; combining any of
them with `type(ebgamma)` exits with error 198. A denominator of zero is an
error; the paper's R code drops such units, which `if n > 0` does here. To
flag units, use `pbelow()` with a stated threshold instead of ranking the
shrunken rates alone, since shrinkage pulls the rates of truly extreme
units toward the mean as well as noisy ones.

## Testing

`test_rateshrink.do` checks the shrinkage geometry, the intervals, the
reliability identity, the input checks (error codes 110, 198, 459, and 2001),
and reference values for both
models, computed in Python from the formulas in the help file. Run it in
batch from any scratch directory and pass the package folder as the
argument (`stata-mp -b do test_rateshrink.do "<package folder>"`). Stata
names the batch log after the last argument, so read `<package folder>.log`
(for a clone, `rateshrink-stata-public.log`).

`rateshrink_faults.txt` lists twenty faults for
[`tripcheck`](https://github.com/ericabooth/tripcheck-stata-public) to plant
in `rateshrink.ado` one at a time, to check that the tests catch them:

```stata
tripcheck code using rateshrink.ado, tests(test_rateshrink.do) faults(rateshrink_faults.txt)
```

`verify_rateshrink.do` goes further, in four parts: (A) on the example data
of the methods paper, it compares every result with an R reference
(`verify_rateshrink_reference.R`, which needs the R packages VGAM and
readxl), for `method(mm)`, `method(ml)`, and `prior()`, and for
`type(ebgamma) method(ml)` against a negative binomial fit in R and
`nbreg`; (B) it simulates data from a known prior and checks recovery of
the prior, interval coverage, and the calibration of `pbelow()`, for both
methods; (C) it checks edge cases; (D) it runs every example in the
help file. Settings come from globals listed in its header; it prints pass
and fail counts at the end.

## Changelog

- 0.3.0 (2026-12-19): `method(ml)` fits the prior by maximum likelihood, of the
  beta-binomial under `type(ebbeta)` and of the negative binomial under
  `type(ebgamma)`. `method(mm)`, the method of moments, stays the default.
  `prior(# #)` supplies alpha and beta. New stored results: `r(M)`, `r(sd)`,
  `r(method)`, `r(floor)`, `r(fallback)`, and with `method(ml)` `r(ll)` and
  `r(converged)`. The command prints a note when fewer than 20 units enter the
  estimate.
- 0.2.1 (2026-12-19): the floor on the between-unit variance is relative to the
  scale of the rate, so results for rare events, and `ebgamma` results that use
  the floor, can differ from 0.2.0. Data in which every count is zero, or every
  count equals its denominator, exit with error 459. `ebbeta` prints a note when
  the floor applies. Whole-number `id()` values print in full.
- 0.2.0 (2026-12-11): three options from the published methods paper.
  `adams(newvar)` writes the Adams (2009) signal-to-noise reliability.
  `threshold(#)` with `pbelow(newvar)` writes each unit's posterior probability
  that its true rate is below `#`. `minrel(#)` reports the caseload at which
  reliability reaches `#`, in `r(minn)`.
- 0.1.3 (2026-12-09): `rel()` needs a name of its own, apart from the
  `generate()` name and its `_lb` and `_ub` names.
- 0.1.2 (2026-11-09): `ci()` takes values between 0 and 100. Omit it for no
  interval.
- 0.1.1 (2026-07-06): first public release.

## How to cite

If you use `rateshrink`, please cite the methods paper and the package:

- Field, S., Malone, P., Dong, F., **Booth, E.**, and Hastings, P. (2026).
  "Rethinking 'signal-to-noise': a coherent beta-binomial reliability
  formulation for assessing quality measures." *Health Services and
  Outcomes Research Methodology*. <https://doi.org/10.1007/s10742-026-00403-x>
- **Booth, E. A.** (2026). *rateshrink: Stata module for empirical-Bayes
  shrinkage of noisy small-denominator rates*, version 0.3.0.
  <https://github.com/ericabooth/rateshrink-stata-public>

## References

Field, S., Malone, P., Dong, F., **Booth, E.**, and Hastings, P. (2026).
"Rethinking 'signal-to-noise': a coherent beta-binomial reliability
formulation for assessing quality measures." *Health Services and Outcomes
Research Methodology*. <https://doi.org/10.1007/s10742-026-00403-x>.
Replication materials:
<https://github.com/ericabooth/BetaBinomialPaperMaterials>. The paper
shows that its CTT-coherent reliability statistic for a unit with
denominator n equals the empirical-Bayes shrinkage factor
n/(n + alpha + beta) under the Beta-binomial model (the quantity
`rel()` reports), and argues it is a more stable alternative to the
Adams (2009) signal-to-noise approach used in provider profiling
(`adams()` computes the Adams version for comparison).

## License

MIT. See [LICENSE](LICENSE). Copyright (c) 2026 Eric A. Booth.

## Companion book

`rateshrink` is used in Chapters 7 and 15 of:

Booth, E. A., and E. Teas. January 2027. *Applied Program Evaluation Using Stata:
A Practical Workflow from Data to Deliverables*. Austin, TX: Applied Evidence Press.
<https://ericabooth.github.io/applied-evaluation-stata/>

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).
