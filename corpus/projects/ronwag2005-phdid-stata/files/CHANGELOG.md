# phdid for Stata 0.1.0

First release, implementing Arora and Wagle (2026), "A Bayesian Approach to
Partial Homogeneity in Staggered Difference-in-Difference"
(doi:10.2139/ssrn.7207083).

## Input

* `phdid setup` assembles the inputs from any first-stage command that posts
  `e(b)` and `e(V)`, or from matrices supplied directly. Lemma 1 of the paper
  guarantees that two first stages giving the same `(b, V)` give the same
  partition posterior; the certification script asserts it.
* Coefficient names are parsed for the conventions used by `csdid` and the
  other common commands, with `cells()` as the fallback.
* `phdid describe` reports what is in memory and warns on a diagonal
  covariance.

## Estimation

* `phdid bayes` fits the Dirichlet process mixture by collapsed Gibbs
  sampling (Neal 2000, Algorithm 3), with the exact collapsed marginal
  likelihood in the cluster-assignment moves by default.
* `phdid l0` computes the two-step l0 estimator of Appendix B, supporting BIC
  selection along the agglomeration path, the fixed-`lambda` stopping rule,
  and a fixed group count.
* `phdid fit` gives the restricted GLS fit under a partition supplied by the
  user. Because the partition is not selected on the data, its deviance is a
  valid chi-squared test of the restriction.

## Inference

* `phdid aggregate` applies overall, event-study, by-cohort and by-calendar
  aggregators to each posterior draw, so reported intervals propagate
  uncertainty about the partition itself. After `phdid l0` or `phdid fit` the
  same aggregators are applied by the delta method.
* `phdid partition` summarises the posterior by a point partition under
  Wade-Ghahramani variation of information or Binder loss, and reports how
  little posterior mass that single partition carries. Both losses are
  computed from the co-clustering matrix (for VI, Wade and Ghahramani's lower
  bound to the expected loss), over the distinct sampled partitions plus the
  cuts of an average-linkage tree on one minus the co-clustering matrix. This
  is the estimator of `point_partition()` in the R package, and the
  certification script checks the two give the same partition and loss on
  fixed draws. The cost is linear in the number of distinct partitions
  sampled, so the step takes seconds even with 105 cells and 72,000 draws;
  an earlier draft computed the exact expected VI, whose cost is quadratic in
  that number and ran for hours on large, diffuse posteriors.

## Specification testing

* `phdid test` reports a model-implied common-effect chi-squared test on the
  pooled GLS deviance, an excess-dispersion heterogeneity share computed
  against the exact covariance, and — when placebo estimates are supplied —
  the pre/post noise gauge and within-cell randomization test of section
  5.2.3. Each block is tagged with its provenance.

## Diagnostics

* `phdid enumerate` computes the exact partition posterior for small designs,
  the Appendix E benchmark, and is the oracle the sampler is certified
  against. It returns the posterior mean, sd and interval of the overall
  effect; the sd and the interval come from the mixture of normals, one per
  partition, as in `enumerate_partitions()` in R.
* `phdid rhat` reports split-chain Gelman-Rubin statistics and effective
  sample sizes across dispersed chains, for each cell effect, for the overall
  effect and for the number of groups. The overall-effect and group-count
  rows are the two that R's `ph_rhat()` reports, and are also returned as
  `r(rhat_att)`, `r(ess_att)`, `r(rhat_m)` and `r(ess_m)`.
* `phdid covcheck` compares exact against diagonal handling of the covariance
  in the cluster-assignment moves. It returns everything it prints (the
  posterior expected number of groups, the overall effect and its posterior
  sd under each handling, the variance ratio and the largest co-clustering
  discrepancy), and starts both runs from dispersed partitions by default,
  as `phdid bayes` and R's `covariance_check()` do.
* `phdid partition` also returns `r(n_unique)`, the number of distinct
  partitions sampled.

## Using the results with other commands

* `phdid l0`, `fit` and `bayes` post the cell effects to `e(b)` and `e(V)`;
  `phdid aggregate, post` and `phdid partition, post` replace them with the
  aggregates or the fit under the point partition. All work with
  `estimates store`, `lincom`, `test`, `nlcom`, `etable`, `esttab`/`estout`
  and `outreg2`. (In an earlier draft the two `post` options failed with
  "non e-class program may not set e()"; the posting is now done by an
  eclass subroutine.)
* Aggregates are posted under plain names, `overall`, `e0`, `g2004`,
  `t2004`, so that `test e0 = e1` and `nlcom` work; an `=` in a coefficient
  name breaks both. The printed table keeps the `e=0` labels the R package
  uses.
* When the first stage posts `e(N)`, as `csdid` does, every posting command
  stores it again as `e(N)`, so tables report the first stage's number of
  observations.

## Certification

* `cert/phdid_cert.do` runs 231 checks: the deterministic estimators against
  144 reference values from the R package at 17 significant figures, the
  sampler against the exact posterior, the point partition against R on
  fixed draws, invariants that do not depend on R, and the use of every
  posted result by `lincom`, `test` and `nlcom`. Checks of counts and
  partitions require exact equality.

## Regularisation paths

* `phdid sensitivity` traces the DP estimator across the concentration
  parameter and the l0 estimator across its penalty. `type(cells)` reports the
  path for every cohort-time effect separately rather than only for the
  aggregate; this is usually the more informative view, since the overall ATT
  is robust to over-pooling and a flat aggregate path can hide cells that move
  a great deal.
* `by(m)` walks the agglomeration path one merge at a time. This is not the
  same as varying `lambda`: the Appendix B stopping rule compares each merge
  cost against `lambda * |A| * |B|`, and that factor grows as groups absorb
  one another, so the effective per-merge threshold is not monotone in the
  merge order and some group counts are unreachable by any single `lambda`. On
  the paper's first application the thresholds run 0.079, 0.686, 0.397, 1.350,
  2.765, 3.571, so nothing selects five groups.

## Graphs

* `phdid graph coclust`, `groups` and `bic`, plus a graph from
  `phdid sensitivity`. All are built from `twoway` primitives with no
  dependency on user-written graphing packages. The co-clustering grid is
  drawn with `rbar` at one data unit per cell rather than with `contour`,
  which would interpolate between grid points and imply a continuum between
  cohort-time cells that does not exist.

## Installation and the Mata core

* The numerical core ships as Mata source (`src/*.mata`) and is compiled into
  the session on first use by `phdid_mata`, which takes about 0.01 seconds and
  is skipped once the functions are in memory. Earlier development builds
  shipped a byte-compiled `lphdid.mlib` instead. A Mata library cannot be read
  by a Stata older than the one that wrote it, so a prebuilt library would have
  installed cleanly and then failed every command with `r(3499)` for anyone on
  a Stata older than the build machine's, while the package advertised Stata
  17. Compiling from source removes the ceiling and the need for a build step.
* `phdid_mata` restores `matastrict` to the user's own setting after compiling,
  and exits with `r(601)` and an explicit message if a source file is missing
  from the installation.

## Notes on choices that move results

* The BIC penalty on the two-stage route needs a sample size that the theory
  does not fix. The default is `K`, which reproduces the paper's reported
  group counts; `nbic()` exposes the choice because it changes the selected
  partition.
* The default base measure is data-scaled (`mu0` = median of the effects,
  `s0sq` = (10 sd)^2), matching the paper's applications. This is mildly
  empirical-Bayes; supply both for a prior independent of the data.
* `phdid bayes, marginal(diagonal)` reproduces the faster shortcut used in the
  original replication scripts. The default is `exact`, matching what the
  paper reports.
