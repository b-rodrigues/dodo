# Book-based oracle cases for Dodo

Ten cases drawn from companion do-files and datasets of four Stata books that are not already represented as book projects in the Dodo corpus:

- Lee Adkins and R. Carter Hill, Using Stata for Principles of Econometrics, 3rd edition. Source: https://www.stata.com/texts/s4poe/
- J. Scott Long, The Workflow of Data Analysis Using Stata. Source: https://www.stata-press.com/data/wdaus.html
- Ulrich Kohler, Frauke Kreuter, and Anna-Carolina Haensch, Data Analysis Using Stata, 4th edition. Source: https://www.stata-press.com/data/daus4.html
- Christopher F. Baum, An Introduction to Stata Programming, 2nd edition. Source: https://www.stata-press.com/data/itsp2.html

Each folder has a do-file, the dataset it uses, and `expected.json`.

The expected numbers were computed independently in Python from the companion datasets. They are not output from Stata. Regression results use ordinary least squares with classical standard errors. The fixed-effects case uses the within estimator, with residual degrees of freedom N - k - groups. The t test assumes equal variances. The literal centering case accounts for the default 32-bit float storage of generated variables.

The do-files are shortened versions of the companion examples. Graph, browse, edit, and table-export commands were left out so the cases stay focused on numerical results.

The companion datasets are distributed by StataCorp for use with those books. Keep this bundle for local testing, and do not commit the datasets into the Dodo repository unless their terms allow redistribution.

| Case | Book | What it checks |
| --- | --- | --- |
| adkins_hill_ch02_food_regression | Adkins and Hill | `regress food_exp income` |
| adkins_hill_ch04_log_wage_education | Adkins and Hill | `reg lwage educ` |
| adkins_hill_ch04_wheat_yield | Adkins and Hill | yield on time, and on a cubic time term |
| long_workflow_ch04_returned_results | Long | centering age with `r(mean)` |
| kohler_kreuter_daus4_income_models | Kohler, Kreuter, and Haensch | three nested income regressions |
| baum_itsp2_housing_regression | Baum | housing price regression |
| baum_itsp2_quadratic_age | Baum | quadratic age regression |
| baum_itsp2_deaths_regression | Baum | `regress deaths duration troop` |
| baum_itsp2_union_ttest | Baum | `ttest age, by(union)` |
| baum_itsp2_grunfeld_fixed_effects | Baum | `xtreg invest mvalue kstock, fe` |

Correction: this bundle corrects the Grunfeld residual degrees of freedom (188 instead of 189) and its standard errors, and the Long centering result for float storage. All ten cases were run locally through Dodo main at commit 98b39d4 and matched the corrected values.

## Wiring in the repo

- Driven by `tests/r/testthat/test-book-oracles.R`, which copies each case to a temp dir, injects `display` lines after each `regress`/`xtreg`/`ttest`, runs Dodo, and compares with `expected.json`.
- `*.dta` files are gitignored. Copy them into each case folder locally; tests skip a case when its dataset is missing.
- Provenance: `independently_verified` (computed in Python, **not** Stata output). Do not label these `stata_verified`.
