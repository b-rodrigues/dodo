# Stata Survey Data Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Survey Data Reference Manual](https://www.stata.com/bookstore/survey-data-reference-manual/)
command by command. Each command/topic entry gets one dedicated test file
containing:

1. faithful reproductions of the worked examples printed in the manual, checking
   printed output, headers, tables, datasets, and stored `r()`/`e()` results
   (the exact manual entry URL is cited in each file);
2. independent R oracle tests using the `survey` package (plus base R + `stats`
   + `haven`) wherever R and Stata 19 agree on the output result.

Tests describe the manual specification, not Dodo's initial behavior, and must
not be weakened to pass.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-svy/runner.R'
```

## Index

| # | TOC topic | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| — | Intro | <https://www.stata.com/manuals/svyintro.pdf> | — | Overview chapter, not a command |
| 1 | Survey | <https://www.stata.com/manuals/svysurvey.pdf> | `test-001-survey.R` | Introduction to survey commands |
| 2 | bootstrap_options | <https://www.stata.com/manuals/svybootstrap_options.pdf> | `test-002-bootstrap_options.R` | Bootstrap options |
| 3 | brr_options | <https://www.stata.com/manuals/svybrr_options.pdf> | `test-003-brr_options.R` | BRR options |
| 4 | Calibration | <https://www.stata.com/manuals/svycalibration.pdf> | `test-004-calibration.R` | Calibration (`rake`, `regress`) |
| 5 | Direct standardization | <https://www.stata.com/manuals/svydirectstandardization.pdf> | `test-005-directstandardization.R` | Direct standardization (`stdize`, `stdweight`) |
| 6 | estat | <https://www.stata.com/manuals/svyestat.pdf> | `test-006-estat.R` | Survey postestimation `estat` suite |
| 7 | jackknife_options | <https://www.stata.com/manuals/svyjackknife_options.pdf> | `test-007-jackknife_options.R` | Jackknife options |
| 8 | ml for svy | <https://www.stata.com/manuals/svymlforsvy.pdf> | `test-008-mlforsvy.R` | Maximum pseudolikelihood (`ml` for `svy`) |
| 9 | Poststratification | <https://www.stata.com/manuals/svypoststratification.pdf> | `test-009-poststratification.R` | Poststratification (`poststrata`, `postweight`) |
| 10 | sdr_options | <https://www.stata.com/manuals/svysdr_options.pdf> | `test-010-sdr_options.R` | SDR options |
| 11 | Subpopulation estimation | <https://www.stata.com/manuals/svysubpopulationestimation.pdf> | `test-011-subpopulationestimation.R` | Subpopulation estimation (`subpop`) |
| 12 | svy | <https://www.stata.com/manuals/svysvy.pdf> | `test-012-svy.R` | The survey prefix command |
| 13 | svy bootstrap | <https://www.stata.com/manuals/svysvybootstrap.pdf> | `test-013-svybootstrap.R` | Bootstrap variance estimation |
| 14 | svy brr | <https://www.stata.com/manuals/svysvybrr.pdf> | `test-014-svybrr.R` | BRR variance estimation |
| 15 | svy estimation | <https://www.stata.com/manuals/svysvyestimation.pdf> | `test-015-svyestimation.R` | Estimation commands for survey data |
| 16 | svy jackknife | <https://www.stata.com/manuals/svysvyjackknife.pdf> | `test-016-svyjackknife.R` | Jackknife estimation for survey data |
| 17 | svy postestimation | <https://www.stata.com/manuals/svysvypostestimation.pdf> | `test-017-svypostestimation.R` | Postestimation tools for `svy` |
| 18 | svy sdr | <https://www.stata.com/manuals/svysvysdr.pdf> | `test-018-svysdr.R` | SDR variance estimation |
| 19 | svy: tabulate oneway | <https://www.stata.com/manuals/svysvytabulateoneway.pdf> | `test-019-svytabulateoneway.R` | One-way tables for survey data |
| 20 | svy: tabulate twoway | <https://www.stata.com/manuals/svysvytabulatetwoway.pdf> | `test-020-svytabulatetwoway.R` | Two-way tables for survey data |
| 21 | svydescribe | <https://www.stata.com/manuals/svysvydescribe.pdf> | `test-021-svydescribe.R` | Describe survey data |
| 22 | svymarkout | <https://www.stata.com/manuals/svysvymarkout.pdf> | `test-022-svymarkout.R` | Mark observations for exclusion |
| 23 | svyset | <https://www.stata.com/manuals/svysvyset.pdf> | `test-023-svyset.R` | Declare survey design for dataset |
| 24 | Variance estimation | <https://www.stata.com/manuals/svyvarianceestimation.pdf> | `test-024-varianceestimation.R` | Variance estimation for survey data |
| — | Glossary | <https://www.stata.com/manuals/svyglossary.pdf> | — | Glossary, not a command |
