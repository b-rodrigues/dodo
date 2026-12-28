# Stata Customizable Tables and Collected Results Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Customizable Tables and Collected Results Reference Manual](https://www.stata.com/bookstore/customizable-tables-and-collected-results-reference-manual/#contents)
topic by topic. Each topic gets one dedicated test file containing:

1. a test that runs Dodo on the manual's worked example (or Quick start syntax
   when the entry has no worked example) and checks the printed output and
   stored results against the manual (the exact manual entry URL is cited in
   each file);
2. an independent R oracle test that validates the manual's example dataset or
   recomputes the reported results where executable.

These tests describe the manual specification, not Dodo's current behavior. A
failing test marks a real gap or discrepancy and must not be weakened to pass.
Datasets are downloaded on demand from the official Stata Press Stata 19
documentation datasets into the gitignored `data/` directory; entries whose
manual entry has no standalone executable example are recorded as skipped with
a reason.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-tables/runner.R'
```

The suite is also a blocking CI job (`.github/workflows/ci.yml`).

## Index

| # | TOC topic | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| 1 | Intro | <https://www.stata.com/manuals/tablesintro.pdf> | `test-001-tablesintro.R` | Skipped: No self-contained worked example in the manual entry |
| 2 | Intro 1 | <https://www.stata.com/manuals/tablesintro1.pdf> | `test-002-tablesintro1.R` | Skipped: No self-contained worked example in the manual entry |
| 3 | Intro 2 | <https://www.stata.com/manuals/tablesintro2.pdf> | `test-003-tablesintro2.R` | Collect by-group summary and two layouts |
| 4 | Intro 3 | <https://www.stata.com/manuals/tablesintro3.pdf> | `test-004-tablesintro3.R` | Skipped: Workflow outline only; no standalone worked example in the manual entry |
| 5 | Intro 4 | <https://www.stata.com/manuals/tablesintro4.pdf> | `test-005-tablesintro4.R` | Skipped: Command overview only; no self-contained worked example in the manual entry |
| 6 | Intro 5 | <https://www.stata.com/manuals/tablesintro5.pdf> | `test-006-tablesintro5.R` | Skipped: Other tabulation commands overview only; no worked example in the manual entry |
| 7 | Tables Builder | <https://www.stata.com/manuals/tablestablesbuilder.pdf> | `test-007-tablestablesbuilder.R` | Manual multiway table example |
| 8 | collect get | <https://www.stata.com/manuals/tablescollectget.pdf> | `test-008-tablescollectget.R` | Collect get e() after regress matches manual layout |
| 9 | collect fromframe | <https://www.stata.com/manuals/tablescollectfromframe.pdf> | `test-009-tablescollectfromframe.R` | Manual example 1 collects mean and median by year |
| 10 | collect unget | <https://www.stata.com/manuals/tablescollectunget.pdf> | `test-010-tablescollectunget.R` | Manual example removes base-level standard errors and replaces them |
| 11 | collect addtags | <https://www.stata.com/manuals/tablescollectaddtags.pdf> | `test-011-tablescollectaddtags.R` | Manual example adds tags and produces the expected table |
| 12 | collect clear | <https://www.stata.com/manuals/tablescollectclear.pdf> | `test-012-tablescollectclear.R` | Collect clear and clear collect clear collections in memory |
| 13 | collect combine | <https://www.stata.com/manuals/tablescollectcombine.pdf> | `test-013-tablescollectcombine.R` | Combine collections and report stored macros |
| 14 | collect composite | <https://www.stata.com/manuals/tablescollectcomposite.pdf> | `test-014-tablescollectcomposite.R` | Manual example 1 builds means and standard deviations |
| 15 | collect copy | <https://www.stata.com/manuals/tablescollectcopy.pdf> | `test-015-tablescollectcopy.R` | Copy a collection and make the copy current |
| 16 | collect create | <https://www.stata.com/manuals/tablescollectcreate.pdf> | `test-016-tablescollectcreate.R` | Create a new collection and make it current |
| 17 | collect dims | <https://www.stata.com/manuals/tablescollectdims.pdf> | `test-017-tablescollectdims.R` | Manual example lists dimensions and level counts |
| 18 | collect dir | <https://www.stata.com/manuals/tablescollectdir.pdf> | `test-018-tablescollectdir.R` | Collect dir reports collections and current collection |
| 19 | collect drop | <https://www.stata.com/manuals/tablescollectdrop.pdf> | `test-019-tablescollectdrop.R` | Drop removes the named collection |
| 20 | collect label | <https://www.stata.com/manuals/tablescollectlabel.pdf> | `test-020-tablescollectlabel.R` | Manual example labels dimension levels and previews |
| 21 | collect levelsof | <https://www.stata.com/manuals/tablescollectlevelsof.pdf> | `test-021-tablescollectlevelsof.R` | List levels of the colname dimension |
| 22 | collect notes | <https://www.stata.com/manuals/tablescollectnotes.pdf> | `test-022-tablescollectnotes.R` | Manual example adds notes and previews the table |
| 23 | collect query | <https://www.stata.com/manuals/tablescollectquery.pdf> | `test-023-tablescollectquery.R` | Query layout, autolevels, and style properties |
| 24 | collect recode | <https://www.stata.com/manuals/tablescollectrecode.pdf> | `test-024-tablescollectrecode.R` | Manual example recodes levels and prints the expected table |
| 25 | collect remap | <https://www.stata.com/manuals/tablescollectremap.pdf> | `test-025-tablescollectremap.R` | Manual example remaps tags and prints the expected table |
| 26 | collect rename | <https://www.stata.com/manuals/tablescollectrename.pdf> | `test-026-tablescollectrename.R` | Rename a collection and report current collection |
| 27 | collect save | <https://www.stata.com/manuals/tablescollectsave.pdf> | `test-027-tablescollectsave.R` | Save current collection with default and custom filenames |
| 28 | collect set | <https://www.stata.com/manuals/tablescollectset.pdf> | `test-028-tablescollectset.R` | Set the current collection |
| 29 | collect stars | <https://www.stata.com/manuals/tablescollectstars.pdf> | `test-029-tablescollectstars.R` | Manual example creates stars column, attaches stars, and shows note |
| 30 | collect title | <https://www.stata.com/manuals/tablescollecttitle.pdf> | `test-030-tablescollecttitle.R` | Manual example adds a custom title to the table |
| 31 | collect use | <https://www.stata.com/manuals/tablescollectuse.pdf> | `test-031-tablescollectuse.R` | Manual example reads a saved collection from disk |
| 32 | collect layout | <https://www.stata.com/manuals/tablescollectlayout.pdf> | `test-032-tablescollectlayout.R` | Manual example lays out one and then multiple tables |
| 33 | collect preview | <https://www.stata.com/manuals/tablescollectpreview.pdf> | `test-033-tablescollectpreview.R` | Manual example prints styled previews |
| 34 | collect export | <https://www.stata.com/manuals/tablescollectexport.pdf> | `test-034-tablescollectexport.R` | Manual quick start exports xlsx, tex, docx and html |
| 35 | collect style autolevels | <https://www.stata.com/manuals/tablescollectstyleautolevels.pdf> | `test-035-tablescollectstyleautolevels.R` | Manual example limits automatic levels |
| 36 | collect style cell | <https://www.stata.com/manuals/tablescollectstylecell.pdf> | `test-036-tablescollectstylecell.R` | Manual quick start formats coefficients and standard errors |
| 37 | collect style clear | <https://www.stata.com/manuals/tablescollectstyleclear.pdf> | `test-037-tablescollectstyleclear.R` | Manual example removes cell formatting |
| 38 | collect style column | <https://www.stata.com/manuals/tablescollectstylecolumn.pdf> | `test-038-tablescollectstylecolumn.R` | Manual example 1 shows duplicate headers once |
| 39 | collect style cons | <https://www.stata.com/manuals/tablescollectstyle_cons.pdf> | `test-039-tablescollectstylecons.R` | Manual example defaults to intercept last and moves it first |
| 40 | collect style header | <https://www.stata.com/manuals/tablescollectstyleheader.pdf> | `test-040-tablescollectstyleheader.R` | Manual example hides result header and relabels title |
| 41 | collect style html | <https://www.stata.com/manuals/tablescollectstylehtml.pdf> | `test-041-tablescollectstylehtml.R` | Manual quick start sets and clears HTML header styles |
| 42 | collect style notes | <https://www.stata.com/manuals/tablescollectstylenotes.pdf> | `test-042-tablescollectstylenotes.R` | Manual example adds a bold note and exports HTML |
| 43 | collect style putdocx | <https://www.stata.com/manuals/tablescollectstyleputdocx.pdf> | `test-043-tablescollectstyleputdocx.R` | Manual quick start sets and clears table styles |
| 44 | collect style putpdf | <https://www.stata.com/manuals/tablescollectstyleputpdf.pdf> | `test-044-tablescollectstyleputpdf.R` | Manual quick start sets and clears PDF table styles |
| 45 | collect style row | <https://www.stata.com/manuals/tablescollectstylerow.pdf> | `test-045-tablescollectstylerow.R` | Manual example 1 splits and stacks factor-variable row headers |
| 46 | collect style save | <https://www.stata.com/manuals/tablescollectstylesave.pdf> | `test-046-tablescollectstylesave.R` | Manual quick start saves styles and layout to disk |
| 47 | collect style showbase | <https://www.stata.com/manuals/tablescollectstyleshowbase.pdf> | `test-047-tablescollectstyleshowbase.R` | Manual example default shows all base levels |
| 48 | collect style showempty | <https://www.stata.com/manuals/tablescollectstyleshowempty.pdf> | `test-048-tablescollectstyleshowempty.R` | Manual example on displays empty interaction cells |
| 49 | collect style showomit | <https://www.stata.com/manuals/tablescollectstyleshowomit.pdf> | `test-049-tablescollectstyleshowomit.R` | Omitted coefficient is shown by default |
| 50 | collect style smcl | <https://www.stata.com/manuals/tablescollectstylesmcl.pdf> | `test-050-tablescollectstylesmcl.R` | Manual quick start toggles note wrapping and clears styles |
| 51 | collect style table | <https://www.stata.com/manuals/tablescollectstyletable.pdf> | `test-051-tablescollectstyletable.R` | Manual example changes table header dimension delimiter |
| 52 | collect style tex | <https://www.stata.com/manuals/tablescollectstyletex.pdf> | `test-052-tablescollectstyletex.R` | Manual quick start toggles centering in LaTeX exports |
| 53 | collect style title | <https://www.stata.com/manuals/tablescollectstyletitle.pdf> | `test-053-tablescollectstyletitle.R` | Manual example styles and exports the table title |
| 54 | collect style txt | <https://www.stata.com/manuals/tablescollectstyletxt.pdf> | `test-054-tablescollectstyletxt.R` | Manual quick start toggles note wrapping and clears styles |
| 55 | collect style use | <https://www.stata.com/manuals/tablescollectstyleuse.pdf> | `test-055-tablescollectstyleuse.R` | Manual example applies saved style and layout to a new collection |
| 56 | Appendix | <https://www.stata.com/manuals/tablesappendix.pdf> | `test-056-tablesappendix.R` | Skipped: Appendix has no standalone executable example; it only lists style keywords |
| 57 | Collection principles | <https://www.stata.com/manuals/tablescollectionprinciples.pdf> | `test-057-tablescollectionprinciples.R` | Echo tags form a two-way table |
| 58 | Predefined styles | <https://www.stata.com/manuals/tablespredefinedstyles.pdf> | `test-058-tablespredefinedstyles.R` | Manual example creates and applies a custom style |
| 59 | set collect double | <https://www.stata.com/manuals/tablessetcollect_double.pdf> | `test-059-tablessetcollectdouble.R` | Default on and off/on toggles as documented |
| 60 | set collect label | <https://www.stata.com/manuals/tablessetcollect_label.pdf> | `test-060-tablessetcollectlabel.R` | Default label setting is reported and can be reset |
| 61 | set collect style | <https://www.stata.com/manuals/tablessetcollect_style.pdf> | `test-061-tablessetcollectstyle.R` | Default setting changes to a named style and resets |
| 62 | set collect warn | <https://www.stata.com/manuals/tablessetcollect_warn.pdf> | `test-062-tablessetcollectwarn.R` | Default on and off/on toggles as documented |
| 63 | set dtable style | <https://www.stata.com/manuals/tablessetdtable_style.pdf> | `test-063-tablessetdtablestyle.R` | Default and named style settings are reported |
| 64 | set etable style | <https://www.stata.com/manuals/tablessetetable_style.pdf> | `test-064-tablessetetablestyle.R` | Default and named style settings are reported |
| 65 | set table style | <https://www.stata.com/manuals/tablessettable_style.pdf> | `test-065-tablessettablestyle.R` | Default and named style settings are reported |
| 66 | set tabulate style | <https://www.stata.com/manuals/tablessettabulate_style.pdf> | `test-066-tablessettabulatestyle.R` | Default and named style settings are reported |
| 67 | Example 1 | <https://www.stata.com/manuals/tablesexample1.pdf> | `test-067-tablesexample1.R` | Correlation table from pwcorr and collect get |
| 68 | Example 2 | <https://www.stata.com/manuals/tablesexample2.pdf> | `test-068-tablesexample2.R` | Medians and rank-sum p-values are laid out and displayed |
| 69 | Example 3 | <https://www.stata.com/manuals/tablesexample3.pdf> | `test-069-tablesexample3.R` | Comparative summary statistics table and customization |
| 70 | Example 4 | <https://www.stata.com/manuals/tablesexample4.pdf> | `test-070-tablesexample4.R` | T test results are remapped, labelled, and styled |
| 71 | Example 5 | <https://www.stata.com/manuals/tablesexample5.pdf> | `test-071-tablesexample5.R` | Regression coefficients and confidence intervals table |
| 72 | Example 6 | <https://www.stata.com/manuals/tablesexample6.pdf> | `test-072-tablesexample6.R` | Comparing two regressions with testparm results |
| 73 | Example 7 | <https://www.stata.com/manuals/tablesexample7.pdf> | `test-073-tablesexample7.R` | Survey regression coefficients and design counts |
| 74 | Example 8 | <https://www.stata.com/manuals/tablesexample8.pdf> | `test-074-tablesexample8.R` | ANOVA table with predefined anova style |
