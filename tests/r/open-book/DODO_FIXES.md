# Open-book oracles: findings and fixes for Dodo

Generated from running all 189 `test.do` files with the release build of `dodo` (branch `xt-oracles`)
and comparing coefficient vectors with the R oracles (`compare-open-book.R`). Oracles are R / independent
computations, **not Stata output**.

## Status
- Scripts: **119 of 189 complete, 70 fail** (was 113 / 76 before the fixes below; the `stset` fix adds at
  least one more). Table of remaining failures at the end.
- Oracle models Dodo can compare: **51 match R** (coefficients 1e-9..1e-6), **17 more match up to a different
  base category** (verified as sums/differences of Dodo coefficients), 144 are leftovers from earlier scripts in
  the same R session (not part of that case). See `baseline.csv`.

## Fixed in Dodo (this branch, with regression tests in `src/interpreter/tests.rs`)
| Fix | Where | Cases that now run |
|---|---|---|
| `xi: reg y i.a*b, opts` — comma glued to last term no longer read into variable name; preserves delimiters `(`, `)`, `[...]`, `=`, and spaces inside quotes | `exec_xi` | `lmb`-family scripts (`lmb_7`, `lmb_8`) |
| `if(cond)`, `if!(cond)`, and `if~(cond)` without a space after `if` | `split_qualifiers`, `strip_if_prefix` | What If 17.3, 17.4 and others (13.3, 13.4, 15.4 progress further) |
| `ivregress` drops collinear exogenous, endogenous, and instrument columns via 2-pass Gram-Schmidt, re-checking `p > 0` and `r(481)` after pruning | `IvDesign::prune_collinear` | `bail`, `judge_fe` get past the estimation (now stop at community `jive`) |
| `egen y = pctile(x), p(#)` and `rowpctile()` / `rowmedian()` — requires `0 < p < 100` and rejects `p()` on other `egen` functions (while preserving `concat(..., p(_))`) | `egen` options | both `moviestar` |
| `matrix accum` keeps repeated variables, handles spaced ranges (`x1 - x3`), evaluates expression weights (`[iw = r^2]`), errors on invalid expressions, and rejects negative non-`iweight` weights (`r(402)`) | `exec_matrix_accum` | unblocked `jive.ado` |
| `stset t, failure(d=1)` — validates `=`/`==` operators and parses a `numlist` | `exec_stset` | What If 17.1 (checked by test; script may stop later) |

## Still needed in Dodo
### Likely real gaps
| Item | Cases | Notes |
|---|---|---|
| `jive` (community, SJ st0108): first call per script now runs; the second call stops with `singular matrix` because its regressors (`fel mis sum F1-F3 M1-M3`) are collinear and `jive.ado` uses `inv()`. Probably the script (`$off` has `F` collinear with `fel`/`F1-F3`; `$control2` has `day3`, `t6`, which `original.R` dropped by hand). Resolved: the Stata manual says `inv()` errors on a singular matrix and only `invsym()` returns a g2 (generalized) inverse, so Dodo's `inv()` error is correct and `invsym()` already zeroes dependent rows. `jive.ado` uses `inv()`, so real Stata would stop here too unless rounding makes the matrix numerically non-singular. Needs StataCorp-internal `tsrevar` / `_find_tsops` (local stand-ins, not shipped with Dodo) | `bail` (both editions), `judge_fe` | Downloaded locally to `~/.local/share/dodo-ado-extra/` (not in the repo or install); use `DODO_EXTRA_ADOPATH` with the comparison script |
| Macro name with a trailing space inside quotes, `` `x ' `` — Dodo leaves it unexpanded; Stata (as used in `jive.ado`) treats it as expandable | `jive.ado` line 299 | Local copy was patched; verify real Stata behaviour before changing Dodo |
| `mata matsave` / `mata matuse` | `program_13_3`, `13_4` | Official Mata utilities, not implemented |
| `estat bootstrap` normal CI (`no ci_normal found`) | `program_15_4` | |
| `weights not yet supported in xtreg` | 3 cases (table) | |
| `teffects nnmatch` / `psmatch`, `teffects ipw, osample(overlap)` (`overlap` var not created), `egen first()`, `rdrobust`, `rddensity`, `synth`, `csdid2`, `ddtiming`, `weakivtest`, `combin`, `extremes`, `numlabel`, `reganat` | table | Community or unimplemented commands; `ssc` is expected to stay unsupported |
| `DCdensity` | `lmb` | Community (McCrary) |
### Performance (time out at 60 s on release)
`dw`, `confounder_multiple`. (`ipw`, `teffects_ipw`, and `teffects_nn` previously timed out only because a dead `predecessor dw` block was prepended before `use nsw_mixtape.dta, clear`; with `dw` removed, `ipw` completes in ~1 s, `teffects_ipw` reaches `osample(overlap)`, and `teffects_nn` reaches `teffects psmatch`.)
### Script extraction noise (not Dodo)
Prose/comments captured as commands (`command 33 / of / estimating / non-clustered / title(kolmogorov-smirnov`), absolute
`/Users/...` paths, `synth_3`/`synth_5` (the `synth` command line itself was lost in the reduced script, hence "unclosed if block").

## Oracle-package issues found while comparing (not Dodo bugs)
| Case | Finding | Evidence |
|---|---|---|
| `what_if/program_12_6` | Reduced script loads the full `nhefs` (1,629 obs) but the R oracle uses `nhefs.nmv` (wt82 non-missing, 1,566). Fixed by adding `drop if wt82==.` | With the drop, Dodo's logit (sex −0.5274782, race −0.8392636, age 0.1212052) equals R's to 6 digits |
| `mixtape_first_edition/lmb_6` | Stata filters on `lagdemvoteshare`, R on `demvoteshare` | `test_aligned_to_r.do` matches R (3 models) |
| `mixtape_remix_second_edition/giffen` (`model_cal_share_gt_08`) | Stata's `x>.8` includes missing values (21 of 5,235 Hunan rows are missing); R's `filter` drops them. Dodo follows Stata | Other three giffen models match R |
| `the_effect_book/EventStudies` (`m`) | Simulated data; R and Stata RNGs differ | Not reproducible |
| `the_effect_book/StatisticalAdjustment` (`m1`) | R and Stata chunks specify different models (R: Year, Weekend, quadratics) | |
| `what_if/program_15_3` (`fit.psdec`) | R's propensity score deciles come from its own predecessor model; Stata loads `nhefs-ps.dta` | Different inputs |
| `mixtape_remix_second_edition/equivalence2` (`model1`) | `feols(l_homicide ~ post*treat)` recorded with 2 coefficients instead of 4; looks like a harvest error | Dodo's `reg … post##treat` has the 4 expected terms |
| `the_effect_book/FixedEffects` (`m1`) | Oracle is a regression on within-demeaned data (intercept ≈ 0); slope matches Dodo | |
| `mixtape_first_edition/abortion_ddd2` (`regddd`) | Upstream companion-code bug: `original.R` omits `younger2*repeal + younger2*year + yr2*year + fip*t` and fits a 40-coefficient model, while `original.do` fits the full ~170-coefficient specification | Not comparable; not a Dodo issue |
| `mixtape_first_edition/abortion_ddd` (`regddd`) | 130 of 170 coefficients match exactly. `yr` (`repeal==1 & younger==1`) is collinear with `repeal*younger`, so R's QR pivoting drops `year2000`, `yr1`, `fip2`, `repeal1:year2000` where Stata drops other terms; the remaining 36 `yr*year` and `fip*t` terms differ by a re-parametrization that needs 3-4 term signed combinations of Dodo coefficients. The harness only searches combinations for models with at most 40 coefficients, so it stays `PARTIAL` | Not verified, not known to be a Dodo issue |
| `what_if/program_14_3` | Test data file `nhefs-wcens.dta` missing from the main package (in the validation bundle) | |

## Standard-error conventions (not errors)
Cluster/robust SEs differ from R's `lm_robust` (HC2/CR2) by ~1e-3 for the `lmb_*` cases. The `card` 2SLS ratio of 0.9988 is exactly sqrt((N-k)/N) = sqrt(2996/3003): Stata's `ivregress 2sls` scales by 1/N unless `, small` is given, whereas R's `AER::ivreg` uses 1/(N-k). Dodo follows Stata. (`wald_2sls` has the same cause: the do-file uses `, robust`, `original.R` fits homoskedastic `ivreg`.)

## All failing scripts (grouped by error; before the stset fix)
| Error (normalised) | # | Cases |
|---|---:|---|
| Error : command X is unrecognized | 25 | mixtape_first_edition:bail<br>mixtape_first_edition:baker<br>mixtape_first_edition:castle_5<br>mixtape_first_edition:cluster<br>mixtape_first_edition:cluster4b<br>mixtape_first_edition:judge_fe<br>mixtape_first_edition:ks<br>mixtape_first_edition:lmb<br>mixtape_first_edition:reganat<br>mixtape_first_edition:ri<br>mixtape_first_edition:synth_4<br>mixtape_first_edition:tea<br>mixtape_remix_second_edition:bail<br>mixtape_remix_second_edition:baker_cs<br>mixtape_remix_second_edition:cs_long<br>mixtape_remix_second_edition:fish<br>mixtape_remix_second_edition:ri<br>mixtape_remix_second_edition:synth_1<br>mixtape_remix_second_edition:synth_6<br>mixtape_remix_second_edition:titanic<br>mixtape_remix_second_edition:weakiv<br>openintro/01_intro_to_stata<br>what_if/program_14_1<br>what_if/program_15_2<br>what_if/program_17_5 |
| Error: execution timed out (--timeout-secs exceeded) | 5 | mixtape_first_edition:dw<br>mixtape_first_edition:ipw<br>mixtape_first_edition:teffects_ipw<br>mixtape_first_edition:teffects_nn<br>mixtape_remix_second_edition:confounder_multiple |
| Error : variable X not found | 4 | mixtape_first_edition:cem<br>mixtape_first_edition:independence<br>mixtape_remix_second_edition:ddd_equivalence<br>what_if/program_17_1 |
| Error: teffects nnmatch is not implemented (supported: ra, ipw, aipw) | 4 | mixtape_remix_second_edition:matching_biasadj<br>mixtape_remix_second_edition:nnmatch1<br>mixtape_remix_second_edition:nnmatch2<br>the_effect_book/Matching |
| Error : weights not yet supported in xtreg | 3 | mixtape_first_edition:castle_1<br>mixtape_first_edition:castle_2<br>mixtape_first_edition:castle_3 |
| Error : variable X already defined | 2 | mixtape_first_edition:rdd_simulate4<br>openintro/02_intro_to_data |
| Error: <tmp>/../data/synth/placebo_bmprate.dta: file not found (output of an earlier script) | 2 | mixtape_first_edition:synth_7<br>mixtape_remix_second_edition:synth_7 |
| Error: <tmp>/../data/synth/synth_bmprate.dta: file not found (output of an earlier script) | 2 | mixtape_first_edition:synth_2<br>mixtape_remix_second_edition:synth_2 |
| Error: no data in memory | 2 | mixtape_first_edition:castle_4<br>mixtape_first_edition:rdd_simulate3 |
| Error: unclosed if block | 2 | mixtape_first_edition:synth_3<br>mixtape_first_edition:synth_5 |
| Error : option pre not allowed | 1 | the_effect_book/PartialIdentification |
| Error: <dodo-tmp>.dta: file not found (output of an earlier script) | 1 | mixtape_remix_second_edition:texas_allsynth |
| Error: <tmp>/../data/synth/synth_bmprate_1.dta: file not found (output of an earlier script) | 1 | mixtape_remix_second_edition:synth_4 |
| Error: <tmp>/../data/synth/synth_gap_bmprate1.dta: file not found (output of an earlier script) | 1 | mixtape_remix_second_edition:synth_5 |
| Error: <tmp>/./data/nhefs-wcens.dta: file not found (output of an earlier script) | 1 | what_if/program_14_2 |
| Error: coefficient X not found | 1 | the_effect_book/DifferenceinDifference |
| Error: egen function '…' is not implemented | 1 | the_effect_book/Simulation |
| Error: estat bootstrap: no ci_normal found | 1 | what_if/program_15_4 |
| Error: foreach/forvalues requires '…' on the same line: foreach x of varlist lnw age asq bmi hispanic black other asian schooling cohab married divorc | 1 | mixtape_first_edition:sasp |
| Error: invalid set seed value '…' | 1 | openintro/04_probability |
| Error: Mata: syntax error on line 1: unexpected Ident("matsave") | 1 | what_if/program_13_3 |
| Error: Mata: syntax error on line 1: unexpected Ident("matuse") | 1 | what_if/program_13_4 |
| Error: matrix X not found | 1 | mixtape_first_edition:synth_1 |
| Error: syntax error: Stata requires '…' alone on a line and '…' on the next line: }) | 1 | openintro/05_sampling_distributions |
| Error: teffects psmatch is not implemented (supported: ra, ipw, aipw) | 1 | mixtape_remix_second_edition:dw_ipw |
| Error: unexpected '…' at statement 27 (after: pp$p_hat[i] <- sum(samp == TRUE) / input$n) | 1 | openintro/08_inf_for_categorical_data |
| Error: variable '…' used without data in memory | 1 | mixtape_first_edition:synth_6 |
| Error: X not found: /Users/scott_cunningham/Dropbox/Mixtape/Book | 1 | mixtape_first_edition:rdd_overtime |
| Error: X not found: /Users/scott_cunningham/Dropbox/Workshop/Texas/Do | 1 | mixtape_first_edition:texas_synth |
