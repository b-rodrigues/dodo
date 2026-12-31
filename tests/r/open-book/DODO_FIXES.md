# Open-book oracles: findings and fixes needed for Dodo

Generated from running all 189 `test.do` files with the release build of `dodo`
(branch `xt-oracles`) and comparing coefficient vectors with the R oracles
(`compare-open-book.R`). Oracles are R / independent computations, **not Stata output**.

## Status
- 189 scripts run: **113 complete, 76 fail** (table at the end).
- Of the oracle models Dodo can compare: **51 match R** (coefficients 1e-9..1e-6), **17 more match up
  to a different base category** (verified as sums/differences), and 144 are leftovers from earlier
  scripts in the same R session (not part of that case). Details: `baseline.csv`.
- `what_if/program_12_6` and `lmb_6` were first reported as mismatches; both are **oracle-package
  issues, not Dodo bugs** (see below). After the fix Dodo agrees with R.

## Dodo fixes needed (ordered by value)

### 1. Likely real bugs (parsing / estimation)
| Symptom | Cases | Notes |
|---|---|---|
| `variable 'demvoteshare_c,' not found` — a comma glued to the last variable of an `xi: reg y i.a*b, opts` list is read as part of the name | `lmb`, `lmb_7`, `lmb_8` (and 10 scripts the validation bundle had to repair by inserting a space) | Stata accepts `b,` — tokenizer should split at the comma |
| `variable 'if(interv' / 'if(qsmk==0' / 'death=1' not found` — `if(` with no space after `if` | `program_13_3`, `13_4`, `15_4`, `17_1`, `17_3`, `17_4` | Stata allows `if(cond)`; parser treats `if(cond` as a variable |
| `singular matrix in estimation/test` where Stata drops collinear columns and continues | `bail` (both editions), `judge_fe` | Needs omitted-variable (collinearity) handling instead of erroring |
| `unclosed if block` | `synth_3`, `synth_5` | Block parser issue; check the original do-file layout |
| `egen option is not implemented: p(85)`, `egen function first()` | `moviestar` (both editions), `Simulation` | `egen pctile(x), p(#)` and `first()` are missing |
| `matuse` unsupported in Mata block | `program_13_4` | |
| `weights not yet supported in xtreg` | 3 cases (see table) | |
| `variable '_sim_1'/'cem_weights'/'earnings' not found` | `independence`, `cem`, `ddd_equivalence` | Probably results of unsupported commands (`simulate`, `cem`) upstream; confirm |

### 2. Missing commands / features
`teffects nnmatch` and `teffects psmatch` (only ra/ipw/aipw exist), `rdrobust` and `rddensity` (commented out
in the reduced scripts, so their oracles are not exercised), `synth` and friends (`synth_*` outputs
missing), `csdid2`, `ddtiming`, `weakivtest`, `combin`, `extremes`, `numlabel`, `reganat`, `ssc`
(install; expected to stay unsupported), `egen p()`/`first()`.

### 3. Performance (still time out at 60 s on the release build)
`dw`, `ipw`, `teffects_ipw`, `teffects_nn`, `confounder_multiple` (see table). Also 5 cases exceed 40 s on a
debug build.

### 4. Probably *not* Dodo bugs (script extraction noise)
`command 33 / of / estimating / non-clustered / title(kolmogorov-smirnov is unrecognized`, `directory not found: /Users/…`,
`variable yhat/dep_type already defined`, `option pre not allowed`: prose, comments or absolute paths
captured in `test.do`. These need cleanup of the oracle package, not Dodo.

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
| `mixtape_first_edition/abortion_ddd`, `abortion_ddd2` (`regddd`) | 130 of 170 coefficients match exactly; the other 36 are interaction terms (`yr*year`, `fip*t`) whose base categories differ. Not verified | Needs a manual R refit |
| `what_if/program_14_3` | Test data file `nhefs-wcens.dta` missing from the main package (in the validation bundle) | |

## Standard-error conventions (not errors)
Cluster/robust SEs differ from R's `lm_robust` (HC2/CR2) by ~1e-3 for the `lmb_*` cases; the `card` 2SLS SEs differ by
~0.1%. Worth confirming Dodo's `ivregress` small-sample convention against Stata.

## All failing scripts (grouped by error)
| Error (normalised) | # | Cases |
|---|---:|---|
| Error : command X is unrecognized | 21 | mixtape_first_edition:baker<br>mixtape_first_edition:castle_5<br>mixtape_first_edition:cluster<br>mixtape_first_edition:cluster4b<br>mixtape_first_edition:ks<br>mixtape_first_edition:reganat<br>mixtape_first_edition:ri<br>mixtape_first_edition:synth_4<br>mixtape_first_edition:tea<br>mixtape_remix_second_edition:baker_cs<br>mixtape_remix_second_edition:cs_long<br>mixtape_remix_second_edition:fish<br>mixtape_remix_second_edition:ri<br>mixtape_remix_second_edition:synth_1<br>mixtape_remix_second_edition:synth_6<br>mixtape_remix_second_edition:titanic<br>mixtape_remix_second_edition:weakiv<br>openintro/01_intro_to_stata<br>what_if/program_14_1<br>what_if/program_15_2<br>what_if/program_17_5 |
| Error : variable X not found | 11 | mixtape_first_edition:cem<br>mixtape_first_edition:independence<br>mixtape_first_edition:lmb<br>mixtape_first_edition:lmb_7<br>mixtape_first_edition:lmb_8<br>mixtape_remix_second_edition:ddd_equivalence<br>what_if/program_13_3<br>what_if/program_15_4<br>what_if/program_17_1<br>what_if/program_17_3<br>what_if/program_17_4 |
| Error: execution timed out (--timeout-secs exceeded) | 5 | mixtape_first_edition:dw<br>mixtape_first_edition:ipw<br>mixtape_first_edition:teffects_ipw<br>mixtape_first_edition:teffects_nn<br>mixtape_remix_second_edition:confounder_multiple |
| Error: teffects nnmatch is not implemented (supported: ra, ipw, aipw) | 4 | mixtape_remix_second_edition:matching_biasadj<br>mixtape_remix_second_edition:nnmatch1<br>mixtape_remix_second_edition:nnmatch2<br>the_effect_book/Matching |
| Error : weights not yet supported in xtreg | 3 | mixtape_first_edition:castle_1<br>mixtape_first_edition:castle_2<br>mixtape_first_edition:castle_3 |
| Error: singular matrix in estimation/test | 3 | mixtape_first_edition:bail<br>mixtape_first_edition:judge_fe<br>mixtape_remix_second_edition:bail |
| Error : variable X already defined | 2 | mixtape_first_edition:rdd_simulate4<br>openintro/02_intro_to_data |
| Error: <tmp>/../data/synth/placebo_bmprate.dta: file not found (output of an earlier script) | 2 | mixtape_first_edition:synth_7<br>mixtape_remix_second_edition:synth_7 |
| Error: <tmp>/../data/synth/synth_bmprate.dta: file not found (output of an earlier script) | 2 | mixtape_first_edition:synth_2<br>mixtape_remix_second_edition:synth_2 |
| Error: egen option is not implemented: p(85) | 2 | mixtape_first_edition:moviestar<br>mixtape_remix_second_edition:moviestar |
| Error: no data in memory | 2 | mixtape_first_edition:castle_4<br>mixtape_first_edition:rdd_simulate3 |
| Error: unclosed if block | 2 | mixtape_first_edition:synth_3<br>mixtape_first_edition:synth_5 |
| Error : option pre not allowed | 1 | the_effect_book/PartialIdentification |
| Error: <dodo-tmp>.dta: file not found (output of an earlier script) | 1 | mixtape_remix_second_edition:texas_allsynth |
| Error: <tmp>/../data/synth/synth_bmprate_1.dta: file not found (output of an earlier script) | 1 | mixtape_remix_second_edition:synth_4 |
| Error: <tmp>/../data/synth/synth_gap_bmprate1.dta: file not found (output of an earlier script) | 1 | mixtape_remix_second_edition:synth_5 |
| Error: <tmp>/./data/nhefs-wcens.dta: file not found (output of an earlier script) | 1 | what_if/program_14_2 |
| Error: coefficient X not found | 1 | the_effect_book/DifferenceinDifference |
| Error: egen function '…' is not implemented | 1 | the_effect_book/Simulation |
| Error: foreach/forvalues requires '…' on the same line: foreach x of varlist lnw age asq bmi hispanic black other asian schooling cohab married divorc | 1 | mixtape_first_edition:sasp |
| Error: invalid set seed value '…' | 1 | openintro/04_probability |
| Error: Mata: syntax error on line 1: unexpected Ident("matuse") | 1 | what_if/program_13_4 |
| Error: matrix X not found | 1 | mixtape_first_edition:synth_1 |
| Error: syntax error: Stata requires '…' alone on a line and '…' on the next line: }) | 1 | openintro/05_sampling_distributions |
| Error: teffects psmatch is not implemented (supported: ra, ipw, aipw) | 1 | mixtape_remix_second_edition:dw_ipw |
| Error: unexpected '…' at statement 27 (after: pp$p_hat[i] <- sum(samp == TRUE) / input$n) | 1 | openintro/08_inf_for_categorical_data |
| Error: variable '…' used without data in memory | 1 | mixtape_first_edition:synth_6 |
| Error: X not found: /Users/scott_cunningham/Dropbox/Mixtape/Book | 1 | mixtape_first_edition:rdd_overtime |
| Error: X not found: /Users/scott_cunningham/Dropbox/Workshop/Texas/Do | 1 | mixtape_first_edition:texas_synth |
