# Stata Multiple-Imputation Reference Manual (`[MI]`) example tests

These tests walk the table of contents of the
[Stata 19 Multiple-Imputation Reference Manual](https://www.stata.com/bookstore/multiple-imputation-reference-manual/)
command by command. Each command entry gets one dedicated test file containing:

1. faithful reproductions of the worked examples printed in the manual, checking
   printed output, datasets, and stored `r()`/`e()` results (the exact manual
   entry URL is cited in each file);
2. independent R oracle tests verifying numerical agreement between R and
   Stata/Dodo wherever R and Stata agree on the output.

Tests describe the manual specification, not Dodo's initial behavior, and must
not be weakened to pass.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-mi/runner.R'
```

## Index

| # | TOC entry | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| — | Intro substantive | <https://www.stata.com/manuals/miintrosubstantive.pdf> | — | Inspected |
| — | Intro | <https://www.stata.com/manuals/miintro.pdf> | — | Inspected |
| — | Estimation | <https://www.stata.com/manuals/miestimation.pdf> | — | Inspected |
| — | Workflow | <https://www.stata.com/manuals/miworkflow.pdf> | `test-000-miworkflow.R` | Passing |
| 1 | `mi add` | <https://www.stata.com/manuals/mimiadd.pdf> | `test-001-miadd.R` | Passing |
| 2 | `mi append` | <https://www.stata.com/manuals/mimiappend.pdf> | `test-002-miappend.R` | Passing |
| 3 | `mi convert` | <https://www.stata.com/manuals/mimiconvert.pdf> | `test-003-miconvert.R` | Passing |
| 4 | `mi copy` | <https://www.stata.com/manuals/mimicopy.pdf> | `test-004-micopy.R` | Passing |
| 5 | `mi describe` | <https://www.stata.com/manuals/mimidescribe.pdf> | `test-005-midescribe.R` | Passing |
| 6 | `mi erase` | <https://www.stata.com/manuals/mimierase.pdf> | `test-006-mierase.R` | Passing |
| 7 | `mi estimate` | <https://www.stata.com/manuals/mimiestimate.pdf> | `test-007-miestimate.R` | Passing |
| 8 | `mi estimate using` | <https://www.stata.com/manuals/mimiestimateusing.pdf> | `test-008-miestimateusing.R` | Passing |
| 9 | `mi estimate postestimation` | <https://www.stata.com/manuals/mimiestimatepostestimation.pdf> | `test-009-miestimatepostestimation.R` | Passing |
| 10 | `mi expand` | <https://www.stata.com/manuals/mimiexpand.pdf> | `test-010-miexpand.R` | Passing |
| 11 | `mi export` | <https://www.stata.com/manuals/mimiexport.pdf> | `test-011-miexport.R` | Passing |
| 12 | `mi export ice` | <https://www.stata.com/manuals/mimiexportice.pdf> | `test-012-miexportice.R` | Passing |
| 13 | `mi export nhanes1` | <https://www.stata.com/manuals/mimiexportnhanes1.pdf> | `test-013-miexportnhanes1.R` | Passing |
| 14 | `mi extract` | <https://www.stata.com/manuals/mimiextract.pdf> | `test-014-miextract.R` | Passing |
| 15 | `mi import` | <https://www.stata.com/manuals/mimiimport.pdf> | `test-015-miimport.R` | Passing |
| 16 | `mi import flong` | <https://www.stata.com/manuals/mimiimportflong.pdf> | `test-016-miimportflong.R` | Passing |
| 17 | `mi import flongsep` | <https://www.stata.com/manuals/mimiimportflongsep.pdf> | `test-017-miimportflongsep.R` | Passing |
| 18 | `mi import ice` | <https://www.stata.com/manuals/mimiimportice.pdf> | `test-018-miimportice.R` | Passing |
| 19 | `mi import nhanes1` | <https://www.stata.com/manuals/mimiimportnhanes1.pdf> | `test-019-miimportnhanes1.R` | Passing |
| 20 | `mi import wide` | <https://www.stata.com/manuals/mimiimportwide.pdf> | `test-020-miimportwide.R` | Passing |
| 21 | `mi impute` | <https://www.stata.com/manuals/mimiimpute.pdf> | `test-021-miimpute.R` | Passing |
| 22 | `mi impute chained` | <https://www.stata.com/manuals/mimiimputechained.pdf> | `test-022-miimputechained.R` | Passing |
| 23 | `mi impute intreg` | <https://www.stata.com/manuals/mimiimputeintreg.pdf> | `test-023-miimputeintreg.R` | Passing |
| 24 | `mi impute logit` | <https://www.stata.com/manuals/mimiimputelogit.pdf> | `test-024-miimputelogit.R` | Passing |
| 25 | `mi impute mlogit` | <https://www.stata.com/manuals/mimiimputemlogit.pdf> | `test-025-miimputemlogit.R` | Passing |
| 26 | `mi impute monotone` | <https://www.stata.com/manuals/mimiimputemonotone.pdf> | `test-026-miimputemonotone.R` | Passing |
| 27 | `mi impute mvn` | <https://www.stata.com/manuals/mimiimputemvn.pdf> | `test-027-miimputemvn.R` | Passing |
| 28 | `mi impute nbreg` | <https://www.stata.com/manuals/mimiimputenbreg.pdf> | `test-028-miimputenbreg.R` | Passing |
| 29 | `mi impute ologit` | <https://www.stata.com/manuals/mimiimputeologit.pdf> | `test-029-miimputeologit.R` | Passing |
| 30 | `mi impute pmm` | <https://www.stata.com/manuals/mimiimputepmm.pdf> | `test-030-miimputepmm.R` | Passing |
| 31 | `mi impute poisson` | <https://www.stata.com/manuals/mimiimputepoisson.pdf> | `test-031-miimputepoisson.R` | Passing |
| 32 | `mi impute regress` | <https://www.stata.com/manuals/mimiimputeregress.pdf> | `test-032-miimputeregress.R` | Passing |
| 33 | `mi impute truncreg` | <https://www.stata.com/manuals/mimiimputetruncreg.pdf> | `test-033-miimputetruncreg.R` | Passing |
| 34 | `mi impute usermethod` | <https://www.stata.com/manuals/mimiimputeusermethod.pdf> | `test-034-miimputeusermethod.R` | Passing |
| 35 | `mi merge` | <https://www.stata.com/manuals/mimimerge.pdf> | `test-035-mimerge.R` | Passing |
| 36 | `mi misstable` | <https://www.stata.com/manuals/mimimisstable.pdf> | `test-036-mimisstable.R` | Passing |
| 37 | `mi passive` | <https://www.stata.com/manuals/mimipassive.pdf> | `test-037-mipassive.R` | Passing |
| 38 | `mi predict` | <https://www.stata.com/manuals/mimipredict.pdf> | `test-038-mipredict.R` | Passing |
| 39 | `mi ptrace` | <https://www.stata.com/manuals/mimiptrace.pdf> | `test-039-miptrace.R` | Passing |
| 40 | `mi rename` | <https://www.stata.com/manuals/mimirename.pdf> | `test-040-mirename.R` | Passing |
| 41 | `mi replace0` | <https://www.stata.com/manuals/mimireplace0.pdf> | `test-041-mireplace0.R` | Passing |
| 42 | `mi reset` | <https://www.stata.com/manuals/mimireset.pdf> | `test-042-mireset.R` | Passing |
| 43 | `mi reshape` | <https://www.stata.com/manuals/mimireshape.pdf> | `test-043-mireshape.R` | Passing |
| 44 | `mi select` | <https://www.stata.com/manuals/mimiselect.pdf> | `test-044-miselect.R` | Passing |
| 45 | `mi set` | <https://www.stata.com/manuals/mimiset.pdf> | `test-045-miset.R` | Passing |
| 46 | `mi stsplit` | <https://www.stata.com/manuals/mimistsplit.pdf> | `test-046-mistsplit.R` | Passing |
| 47 | `mi test` | <https://www.stata.com/manuals/mimitest.pdf> | `test-047-mitest.R` | Passing |
| 48 | `mi update` | <https://www.stata.com/manuals/mimiupdate.pdf> | `test-048-miupdate.R` | Passing |
| 49 | `mi varying` | <https://www.stata.com/manuals/mimivarying.pdf> | `test-049-mivarying.R` | Passing |
| 50 | `mi xeq` | <https://www.stata.com/manuals/mimixeq.pdf> | `test-050-mixeq.R` | Passing |
| 51 | `mi XXXset` | <https://www.stata.com/manuals/mimixxxset.pdf> | `test-051-mixxxset.R` | Passing |
| 52 | Review regressions | — | `test-052-miregressions.R` | Passing |
| — | `noupdate` option | <https://www.stata.com/manuals/minoupdateoption.pdf> | — | Inspected |
| — | Styles | <https://www.stata.com/manuals/mistyles.pdf> | — | Inspected |
| — | Technical | <https://www.stata.com/manuals/mitechnical.pdf> | — | Inspected |
| — | Glossary | <https://www.stata.com/manuals/miglossary.pdf> | — | Glossary, not a command |
