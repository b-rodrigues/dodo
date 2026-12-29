# Command spec: Choice Models (`[CM]`)

- **Manual reference:** <https://www.stata.com/bookstore/choice-models-reference-manual/> (Stata 19 `[CM]`)
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (data/descriptive/postestimation), `e-class` (estimation and `margins, post`)

## Overview

Dodo implements the Stata 19 Choice Models (`[CM]`) command suite in
`src/choice.rs` and `src/interpreter/cm_cmds.rs`, covering choice-data setup
and diagnostics, conditional/rank-ordered/nested logit models, mixed logit and
panel mixed logit via simulated maximum likelihood (SML), multinomial and
rank-ordered probit via Geweke-Hajivassiliou-Keane (GHK) SML, and choice-model
postestimation (`predict`, `estat`, and `[CM] margins`).

All specifications below are clean-room summaries of Stata 19 behavior verified
against the 20-entry manual test suite under `tests/r/manual-cm/`.

## 1. Data setup & descriptive commands

| Command | Manual reference | Class | Key options & behavior |
| --- | --- | --- | --- |
| `cmset` | [cmcmset.pdf](https://www.stata.com/manuals/cmcmset.pdf) | `r-class` | Declares `caseid altvar`, `panelvar timevar altvar`, `caseid, noalternatives`, or clears with `, clear`. Stores dataset characteristics (`_cm_caseid`, `_cm_altvar`, `_cm_panelvar`, `_cm_timevar`, `_cm_panelaltid`, `_cm_noalternatives`). Generates `_caseid` and `_panelaltid` for panel choice data; validates uniqueness of alternatives per case (`force` overrides). |
| `cmsample` | [cmcmsample.pdf](https://www.stata.com/manuals/cmcmsample.pdf) | `r-class` | Flags observations excluded from choice estimation due to missing values, single-alternative cases, or invalid choice indicators (`choice()`, `casevars()`, `generate(newvar [, replace])`, `altwise`, `ranks`, plus `[fweight]`/`[iweight]`/`[pweight]` checks). Distinguishes casewise vs alternativewise deletion and excludes all-incomplete/all-tied cases when `ranks` is set. |
| `cmchoiceset` | [cmcmchoiceset.pdf](https://www.stata.com/manuals/cmcmchoiceset.pdf) | `r-class` | Tabulates observed choice-set combinations across cases; supports `generate(newvar)` (labeled categorical variable), `time` (panel choice-set tabulation across time periods), and `if`/`in` qualifiers. |
| `cmsummarize` | [cmcmsummarize.pdf](https://www.stata.com/manuals/cmcmsummarize.pdf) | `r-class` | Summarizes variables by chosen vs non-chosen alternatives and/or across alternatives (`choice()`, `stats(...)`, `if`/`in`). Uses horizontal layout when summarizing one variable with multiple statistics. |
| `cmtab` | [cmcmtab.pdf](https://www.stata.com/manuals/cmcmtab.pdf) | `r-class` | One-way and two-way tabulations of chosen alternatives (`choice()`, `row`, `column`, `cell`, `chi2`, `lrchi2`, `nokey`, `transpose`, `missing`). Notes when a tabulated variable is constant within case. |

## 2. Logit family

| Command | Manual reference | Class | Key options & behavior |
| --- | --- | --- | --- |
| `cmclogit` | [cmcmclogit.pdf](https://www.stata.com/manuals/cmcmclogit.pdf) | `e-class` | McFadden conditional logit with alternative-specific (`indepvars`) and case-specific (`casevars()`) covariates, `[fweight]`/`[pweight]`/`[iweight]` support, `basealternative()` (weighted default), `noconstant`, `altwise`, `offset()`, `constraints()`, `vce(oim \| robust \| cluster)`, `or`, `noheader`, `level()`. Panel data defaults to `vce(cluster panelvar)`. Replay supported. |
| `cmrologit` | [cmcmrologit.pdf](https://www.stata.com/manuals/cmcmrologit.pdf) | `e-class` | Rank-ordered (exploded) logit with `[fweight]`/`[pweight]`/`[iweight]` support, `ties(exactm \| efron \| breslow)`, `reverse`, `incomplete(#)` (defaults to `0`), `offset()`, `vce(oim \| robust \| cluster)`, `noheader`, `level()`. Supports factor-variable interactions and `testparm`. |
| `nlogitgen` | [cmnlogitgen.pdf](https://www.stata.com/manuals/cmnlogitgen.pdf) | `n-class` | Defines a labeled tree-level grouping variable from bottom-level alternatives (`newvar = altvar(branch1: a\|b, ...)`). |
| `nlogittree` | [cmnlogittree.pdf](https://www.stata.com/manuals/cmnlogittree.pdf) | `n-class` | Displays the nesting tree structure, case counts, and choice frequencies across hierarchy levels (`choice()`). |
| `nlogit` | [cmnlogit.pdf](https://www.stata.com/manuals/cmnlogit.pdf) | `e-class` | Two-level RUM-consistent or `nonnormalized` nested logit (`depvar [indep] \|\| branch: [z] \|\| alt: [w], case(id)`) with `[fweight]`/`[pweight]`/`[iweight]`, `altwise`, `level()`, replay, bottom-level alt equation printing, and casewise missing/valid-choice filtering. Branch equations omit constants by default (`estconst` enables them). Reports LR test for IIA (`tau = 1`: `e(chi2_c)`, `e(df_c)`, `e(p_c)`). |

## 3. Mixed logit (SML)

| Command | Manual reference | Class | Key options & behavior |
| --- | --- | --- | --- |
| `cmmixlogit` | [cmcmmixlogit.pdf](https://www.stata.com/manuals/cmcmmixlogit.pdf) | `e-class` | Mixed logit via Halton, Hammersley (default), or pseudo-random draws (`intmethod()`, `intpoints()`, `intburn()`, `intseed()`, `antithetics`, `mantithetics`) with `[fweight]`/`[pweight]`/`[iweight]` support. Supports `random()` with `normal`, `lnormal`, `tnormal` (`TN(0, 1, -1.96, 1.96)`), `uniform` (`U(-1, 1)`), `triangular` (`(-1, 1)`), and `correlated` covariance via `corrmetric(correlation \| covariance \| cholesky)` and metric-matched `constraints()`, plus factor-variable random intercepts (`random(i.altvar, correlated)`). Prints `sd(...)` / `var(...)` / `corr(...)` / `cov(...)` / `l(...)` with log-scale / Fisher-z CIs and LR test vs fixed conditional logit (`chibar2(01)` for single uncorrelated random parameter, `chi2(df_c)` otherwise). |
| `cmxtmixlogit` | [cmcmxtmixlogit.pdf](https://www.stata.com/manuals/cmcmxtmixlogit.pdf) | `e-class` | Panel mixed logit integrating random coefficients across time periods within each panel (`e(N_panel)`). Shares SML draw generation and postestimation contract with `cmmixlogit`. |

## 4. Multinomial & rank-ordered probit (GHK SML)

| Command | Manual reference | Class | Key options & behavior |
| --- | --- | --- | --- |
| `cmmprobit` | [cmcmmprobit.pdf](https://www.stata.com/manuals/cmcmmprobit.pdf) | `e-class` | Multinomial probit via pivoted GHK simulated maximum likelihood with `[fweight]`/`[pweight]`/`[iweight]` support using per-case flat Halton/Hammersley blocks matching Stata's `ghkfast` ordering and numeric case ordering. Default `basealternative()` is the first sorted alternative and default `scalealternative()` is the second. Supports differenced Cholesky (default), `structural`, `factor(d)`, `correlation(unstructured \| exchangeable \| independent \| pattern \| fixed)`, `stddev(heteroskedastic \| homoskedastic \| pattern \| fixed)`, `constraints()`, `nopivot`, `antithetics`, and `intmethod()`/`intpoints()`/`intburn()`/`intseed()`. Prints transformed `sigma#` and `rho#_#` with delta-method SEs for structural models. |
| `cmroprobit` | [cmcmroprobit.pdf](https://www.stata.com/manuals/cmcmroprobit.pdf) | `e-class` | Rank-ordered probit over strict and tied rankings (`reverse`, `incomplete(#)` encoded as orthant cone inequalities `U_{last_ranked} >= U_u`) with `[fweight]`/`[pweight]`/`[iweight]` support using the same GHK SML engine, covariance specifications, and numeric case ordering as `cmmprobit`. |

**Performance notes:** `normal_cdf` uses Cody's loop-free double-precision rational Chebyshev `erfc` approximation, GHK draws use stack-allocated scratch buffers and Acklam quantiles inside the inner simulation loop, BFGS separates scalar line-search evaluations from accepted-iterate gradient calls with diagonal-Hessian scaling, Hessians use direct symmetric second-order finite differences, and case-level probit likelihood evaluations parallelize with `std::thread::scope`.

## 5. Postestimation

- **`predict`**: Supports `pr` (default), `pr1` (first-choice probability for `cmroprobit`), `xb`, `stdp`, `scores`, `condp` (`hlevel()` for `nlogit`), and `iv` (`nlogit`). Exact-name dropping avoids prefix-abbreviation collisions (e.g., `predict p` never drops `purchase`).
- **`estat`**: `covariance`, `correlation`, `facweights` (probit models), `alternatives` (`nlogit`), `summarize`, and `ic`.
- **`margins` (`[CM] margins`)**: Covers `cmclogit`, `cmmixlogit`, `cmxtmixlogit`, `cmmprobit`, and `cmroprobit`. Supports case-specific and alt-specific marginlist factor variables and contrast operators (`r.`, `ar.`), multiple `at()` clauses (numlists and `var=generate(expr)`), `alternative(alts | simultaneous)`, `outcome(... [, altsubpop])`, `dydx()` (alt-specific default iteration across all alternatives, multi-variable, and discrete factor-variable differences), `over()`, `subpop()`, `noesample`, estimation-weight inheritance / `noweights`, `predict(pr \| xb \| pr1)`, `nose`, `post`, and `contrast(...)` (`atcontrast(r \| ar)` / `at()`, `outcomecontrast(r \| r._outcome \| r(1/2)._out)`, `nowald`).
  - Stores `r(cmd)`, `r(b)`, `r(V)`, `r(table)`, `r(L)`, `r(k_alt)`, `r(altvar)`, `r(alt#)`, `r(altvals)`, `r(at)`, `r(level)`, `r(title)`, `r(margins)`, and `r(over)` for seamless `marginsplot` rendering.
  - With `, post`, stores `e(b)` and `e(V)` using Stata factor stripes `"{o}._outcome#{a}.{altvar}#{lvl}.{mvar}"` for downstream `test` and `estimates store`/`restore`.
  - Empty `outcome # over` cells (where no case in the over-group contains the alternative) are marked `(not estimable)`.
  - Central-difference delta-method VCEs reuse fixed draws and parallelize across cases for probit and mixed logit models.

## Returned results contract

- Estimation commands populate `e(cmd)`, `e(depvar)`, `e(caseid)`, `e(altvar)`, `e(panelvar)`/`e(timevar)` (when panel), `e(N)`, `e(N_case)`, `e(N_panel)` (panel mixed logit), `e(k_alt)`, `e(k_indvars)`, `e(k_casevars)`, `e(i_base)`, `e(base)`, `e(alt_min)`, `e(alt_avg)`, `e(alt_max)`, `e(wtype)`, `e(wexp)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, `e(df_m)`, `e(p)`, `e(chi2_c)`, `e(df_c)`, `e(p_c)` (nested/mixed logit), `e(intpoints)`/`e(mc_points)`, `e(reverse)` (`cmrologit`/`cmroprobit`), `e(vce)`, `e(vcetype)`, `e(clustvar)`, `e(N_clust)`, `e(rank)`, `e(k)`, `e(ic)`, `e(converged)`, `e(b)`, `e(V)`, and `e(sample)`.
- `cmclogit` / `cmrologit` / `nlogit` / `cmmixlogit` / `cmxtmixlogit` / `cmmprobit` / `cmroprobit` support `estimates store`/`restore`, `lrtest`, `test`, `testparm`, `nlcom` (including `_b[/eq:sd(var)]` parenthesized names and `nopval`), and `estat ic` (using `e(N_ic)` in `estimates table` when present).

## Error codes & edge cases

- Missing active dataset returns `r(2000)`.
- Missing `cmset` metadata or fewer than 2 alternatives returns `r(459)`.
- Invalid or missing syntax/options return `r(198)` or `r(102)`.
- Missing variable returns `r(111)`.
- Unbalanced choice sets, casewise vs `altwise` deletion, missing `casevars` on any row within a case, extended missings, and zero-probability absent alternatives in `margins` are handled explicitly.

## Verification

- **Manual oracle suite:** 20 faithful Stata 19 `[CM]` entries under `tests/r/manual-cm/` (run via `tests/r/manual-cm/runner.R`; datasets downloaded locally and gitignored).
- **R-as-oracle suite:** `tests/r/testthat/test-choice-r-oracle.R` (synthetic-data CI-safe tests for estimators empirically verified to agree identically with Stata 19).
- **Rust unit tests:** `src/choice.rs` tests for `normal_cdf` (Cody `erfc` accuracy across `[-38, 38]`), quasi-random draws, GHK orthant probabilities, `fit_cmclogit`, `fit_cmrologit` tie handling, and `fit_nlogit`.
