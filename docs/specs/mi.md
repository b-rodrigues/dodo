# Multiple Imputation (`mi`) Suite

Clean-room specification for Dodo's Stata 19-compatible `[MI]` multiple-imputation
suite.

- **Official references:**
  - [Stata 19 Multiple-Imputation Reference Manual](https://www.stata.com/bookstore/multiple-imputation-reference-manual/)
  - [Styles](https://www.stata.com/manuals/mistyles.pdf), [Technical](https://www.stata.com/manuals/mitechnical.pdf), [Workflow](https://www.stata.com/manuals/miworkflow.pdf)
  - [mi set](https://www.stata.com/manuals/mimiset.pdf), [mi describe](https://www.stata.com/manuals/mimidescribe.pdf), [mi convert](https://www.stata.com/manuals/mimiconvert.pdf)
  - [mi impute](https://www.stata.com/manuals/mimiimpute.pdf), [mi impute mvn](https://www.stata.com/manuals/mimiimputemvn.pdf), [mi impute chained](https://www.stata.com/manuals/mimiimputechained.pdf), [mi impute monotone](https://www.stata.com/manuals/mimiimputemonotone.pdf), [mi ptrace](https://www.stata.com/manuals/mimiptrace.pdf)
  - [mi estimate](https://www.stata.com/manuals/mimiestimate.pdf), [mi estimate using](https://www.stata.com/manuals/mimiestimateusing.pdf), [mi test](https://www.stata.com/manuals/mimitest.pdf), [mi predict](https://www.stata.com/manuals/mimipredict.pdf)

## 1. Data Representation and Styles

Four storage layouts are supported and persisted via `_dta[_mi_*]` dataset characteristics:

| Style | Layout | System variables |
| --- | --- | --- |
| `wide` | Single row per unit; imputed/passive variables add `_{m}_{var}` columns for `m = 1..M`. | None |
| `mlong` | Original rows (`_mi_m = 0`) plus incomplete rows (`_mi_miss = 1`) for each `m = 1..M`. | `_mi_m`, `_mi_id`, `_mi_miss` |
| `flong` | Full copy of all observations for `m = 0` and every `m = 1..M`. | `_mi_m`, `_mi_id`, `_mi_miss` |
| `flongsep` | Root `<name>.dta` holds `m = 0`; sibling `_<m>_<name>.dta` files hold completed datasets (`_mi_style = "flongsep sub"`). | `_mi_id` |

Characteristic contract:
- `_mi_marker` = `"_mi_ds_1"`
- `_mi_style` = `"wide"` | `"mlong"` | `"flong"` | `"flongsep"` | `"flongsep sub"`
- `_mi_M`, `_mi_N`, `_mi_n` (`mlong`), `_mi_name` (`flongsep`), `_mi_m` (`flongsep sub`)
- `_mi_ivars`, `_mi_pvars`, `_mi_rvars`, `_mi_update` (`%tc` seconds), `_mi_expr`

Missing-value distinction:
- **Soft missing (`.`):** eligible for imputation and tracked in `_mi_miss`.
- **Hard missing (`.a`..`.z`):** treated as non-imputable structural missing values and preserved across all imputation methods.

## 2. Management and Data Manipulation Commands

- **Setup & metadata:** `mi set` (`wide`/`mlong`/`flong`/`flongsep`, `M =/+=/-=`, `m -= ()`), `mi register`/`mi unregister` (`imputed`, `passive`, `regular`), `mi query`, `mi unset`, `mi describe [, detail]`, `mi update`, `mi copy`, `mi erase`, `mi varying`, `mi extract`, `mi select`, `mi misstable` (`summarize`/`patterns`/`tree`/`nested`), `mi passive:`, `mi rename`, `mi replace0`, `mi reset`, `mi xeq`, and `mi fvset`/`svyset`/`stset`/`streset`/`st`/`tsset`/`xtset`/`cmset`.
- **Style conversion:** `mi convert` supports all pairwise conversions between `wide`, `mlong`, `flong`, and `flongsep`.
- **Data management:** `mi add`, `mi append`, `mi merge`, `mi expand` (preserving original-before-copy ordering), `mi reshape`, `mi stsplit`, and `mi stjoin`.
- **Import & export:** `mi import` (`wide`, `flong`, `flongsep`, `ice`, `nhanes1`) and `mi export` (`ice`, `nhanes1`).

## 3. Imputation (`mi impute` and `mi ptrace`)

All univariate methods support `add(#)`, `replace`, `rseed(#)`, `double`, `by(varlist [, missing noreport nolegend nostop])`, `if`/`in`, `conditional(if exp)`, `dots`, `nolog`, `nolegend`, `force`, `noupdate`, `noconstant`, and `bootstrap`. Methods `logit`, `ologit`, `poisson`, `nbreg`, `truncreg`, and `intreg` additionally support `offset()` and `exposure()` (rejected with rc `198` on `regress`, `pmm`, and `mlogit`). Non-`intreg` imputation targets must be pre-registered with `mi register imputed` (rc `198`). Missing predictors that leave soft-missing target observations un-imputed return rc `498` unless `force` is specified.

- **Univariate:** `regress`, `pmm` (`knn(#)`, random tie-breaking at the k-th distance), `truncreg` (scalar or variable `ll()`/`ul()`, offset/exposure, delta-method log-scale sigma draws, reporting `r(N_trunc)`, `r(N_ltrunc)`, `r(N_rtrunc)`), `intreg` (creates and registers `newivar` as imputed and bounds as passive, fills only soft-missing pairs, updates passive bounds on `replace` across all four styles, reporting `r(N_miss)`, `r(N_cens)`, `r(N_lcens)`, `r(N_rcens)`, `r(N_intcens)`), `logit`, `ologit`, `mlogit` (`baseoutcome()`, `augment` via White–Daniel–Royston 2010 pseudo-observations, separation error rc `498` unless `augment`/`force`, `r(pp)`), `poisson`, and `nbreg` (`dispersion(mean|constant)`).
- **Multivariate monotone (`monotone`):** validates monotonicity unless `nomonotonechk` (rc `459` when violated), supports default ordering (least-to-most missing) and `custom` syntax, per-equation options, `dryrun`, and `report`.
- **Multivariate chained equations (`chained`):** delegates to monotone when data are monotone unless `nomonotone`/`nomonotonechk`; supports `custom` syntax, per-equation `include()`/`omit()`/`noimputed`/`ascontinuous`/`conditional()`, `burnin()`, `chainonly`, `orderasis`, `dryrun`, `report`, and `savetrace(file [, replace double detail])` (wide `<ivar>_mean`/`<ivar>_sd` schema with one row per `(m, iter)`, disallowed with `by()`).
- **Multivariate normal (`mvn`):** observed-data EM optimization (uniform, Jeffreys, and ridge priors with continuous fractional `df` and consistent available-case MSE scale between EM and DA; `init(ac|cc)`; `initmcmc(em|cc)`; `emonly`; `mcmconly`; `savewlf()`; `saveptrace()`). Note: Stata omits the `-0.5 * n_o * ln(2*pi)` Gaussian constant from the reported `r(llobs_em)`. MCMC data augmentation draws from the exact conditional normal I-step and Inverse-Wishart / matrix-normal P-step.
- **User-defined methods (`usermethod`):** dispatches `mi_impute_cmd_<name>_{parse,init,,return,cleanup}`, exposes `u_mi_impute_user_setup`, and sets `$MI_IMPUTE_user_*` global macros.
- **Parameter traces (`mi ptrace`):** `describe` and `use` (with `clear`, `double`, and `select()` patterns for `b[,]` and `v[,]`) operate on `.stptrace` files written by `mi impute mvn, saveptrace()`.

## 4. Estimation and Postestimation

- **`mi estimate`:** supports live estimation (`: cmd`), saved estimation pooling (`using miestfile`), and replay. Combines completed-data estimates with Rubin's rules (`b_mi`, `W_mi`, `B_mi`, `V_mi`, `rvi_mi`, `fmi_mi`, `re_mi`, `df_mi`, `pise_mi`), Barnard–Rubin (1999) small-sample degrees of freedom when `e(df_r)` is present (and large-sample otherwise or with `nosmall`), overall model Wald F-test (`e(F_mi)`, `e(df_m_mi)`, `e(df_r_mi)`, `e(p_mi)`), multivariate average RVI (`r_ave = (1 + 1/M) * tr(B * W^-1) / k`), named coefficient transformations `(name: expr)` with numerical delta-method within-imputation variances (`_Q_mi` matrices), leave-one-imputation-out jackknife Monte Carlo errors (`mcerror`, requires `M >= 3`), `saving()` (`.ster` serialization), `esample()`, `post` (sets `e(b)`/`e(V)`), `or`/`hr`/`irr`/`rrr`/`eform`, `level()`, `dftable`, `vartable`, `nocitable`, `nocoef`, `notrcoef`, `noheader`, `notable`, `cmdlegend`, `ni()`/`imputations()`/`estimations()`.
- **`mi test` / `mi testtransform`:** equal-FMI (`(1 + r_ave)^-1 * q' W^-1 q / k`) and unrestricted-FMI (`ufmitest`, using eq. 5 with multivariate trace-based FMI `tr(B T^-1)/k` for small-sample denominator df) Wald F-tests. Supports `constant` to include `_cons`. Uses Barnard–Rubin (1999) df for single-constraint tests (`k = 1`), exact Reiter (2007, *Biometrika* 94:502–508 eq. 5) small-sample df for multi-component equal-FMI tests (`k >= 2`), and Li–Raghunathan–Rubin (1991) df for large-sample equal-FMI tests (`nosmall` or missing `df_c_mi`). Stores `r(F)`, `r(df)`, `r(df_r)`, `r(p)`, `r(drop)`, `r(rvi)`.
- **`mi predict` / `mi predictnl`:** loads `.ster` results, aligns completed datasets and writes back by `_mi_id`, computes Rubin-combined linear predictions (`xb`, `equation()`, `nooffset`, `esampvaryok`, `noupdate`) and prediction standard errors (`stdp`), or arbitrary nonlinear `pnl_exp` expressions containing `predict(...)` (including `nooffset`), `xb(...)`, `_b[...]`, and `[eq]_b[...]` with numerical delta-method within-imputation variances, observation-specific Barnard–Rubin df, CIs, Wald/p-values, B/W variances, RVI, FMI, and RE. Writes to `m = 0` and optionally `m > 0` (`storecompleted`) in `flong`/`flongsep`.

## 5. Return Codes

- `110`: variable already defined in `mi predict`, `mi predictnl`, or `mi estimate, esample()`
- `111`: variable or parameter not found
- `119`: dataset not `mi set`
- `121` / `125`: invalid imputation numlist / imputation exceeds `M`
- `198`: syntax error, missing `add()`, invalid option, insufficient imputations
- `301`: previous `mi estimate` results not found
- `303`: equation or outcome not found in `mi predict` / `mi predictnl`
- `459`: non-monotone missing pattern in `mi impute monotone`, varying estimation/prediction sample without `esampvaryok`, varying parameter stripes across imputations, varying out-of-condition values in `conditional()`, or duplicate match keys in `mi add`
- `498`: perfect prediction detected in categorical imputation without `augment` or `force`, or missing imputed values produced without `force`
- `601`: `.dta`, `.ster`, or `.stptrace` file not found
- `602`: output file already exists without `replace` (`saving()`, `savetrace()`, `savewlf()`, `saveptrace()`)
- `610`: corrupt or invalid `.ster` / `.stptrace` file
