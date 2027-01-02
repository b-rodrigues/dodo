# Command spec: Spatial (`sp*`) commands

- **Manual references:** <https://www.stata.com/manuals/spspset.pdf>,
  <https://www.stata.com/manuals/spspmatrix.pdf>,
  <https://www.stata.com/manuals/spspmatrixcreate.pdf>,
  <https://www.stata.com/manuals/spspmatrixsummarize.pdf>,
  <https://www.stata.com/manuals/spspshape2dta.pdf>,
  <https://www.stata.com/manuals/spspgenerate.pdf>,
  <https://www.stata.com/manuals/spspdistance.pdf>,
  <https://www.stata.com/manuals/spspbalance.pdf>,
  <https://www.stata.com/manuals/spspcompress.pdf>,
  <https://www.stata.com/manuals/spspregress.pdf>,
  <https://www.stata.com/manuals/spspivregress.pdf>
- **Status in Dodo:** `partial`
- **Class:** mixed (`r-class` for `spset`, `spmatrix`, `spdistance`,
  `spbalance`; `e-class` for `spregress`/`spivregress`; `n-class` for
  `spgenerate`, `spcompress`, `spshape2dta`)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `spshape2dta shapefile [, clear replace saving()]`; `spset [idvar] [, modify ... clear]`; `spmatrix create contiguity\|idistance name [, ...]`, `fromdata`, `userdefined`, `dir\|list`, `drop`, `copy`, `normalize`, `summarize`, `note`, `export`, `import`, `save`, `use`, `matafromsp`, `spfrommata`, `clear`; `spgenerate newvar = W*varname [if]`; `spdistance id1 id2`; `spbalance [, balance]`; `spcompress [, force]`; `spregress depvar [indepvars] [, gs2sls\|ml dvarlag() errorlag() ivarlag() ...]`; `spivregress depvar [exog] (endog = instruments) [exog] [, gs2sls dvarlag() errorlag() ivarlag() ...]` |
| Abbreviations | Standard Stata minimum unambiguous abbreviations for `sp` subcommands/options where parsed by the implementation |
| Prefixes | `quietly`, `capture`, `noisily` through the standard command dispatcher |
| Inputs | Dataset in memory must be declared with `spset` (or created by `spshape2dta`); `spmatrix create contiguity` reads the linked shapefile `_shp.dta`; `if`/`in` qualifiers supported where applicable |
| Options | `spset`: `modify`, `clear`, coordinate/shapefile modification; `spmatrix`: normalization (`spectral`, `minmax`, `row`, `none`), `replace`; `spregress`/`spivregress`: `gs2sls` and `ml` (univariate `spregress`), `dvarlag()`, `errorlag()`, `ivarlag()`, `hetero`/`robust`, `level()`, `noconstant` |
| Data effects | `spset` sets `sp__*` dataset characteristics; `spshape2dta` creates `<name>.dta` and `<name>_shp.dta`; `spgenerate` adds a variable; `spbalance, balance` drops observations; `spcompress` drops unused shapefile coordinates |
| Printed output | `spset` Sp setting report; `spmatrix summarize` element/neighbor summary; `spdistance` coordinates and distance; `spbalance` balance message; `spregress`/`spivregress` GS2SLS/ML estimation table with spatial-term Wald test |
| Returned results | `spset`: `r(sp_ver)`, `r(sp_id)`, `r(sp_id_var)`, `r(sp_shp_dta_path)`, `r(sp_shp_dta)`, `r(sp_cx)`, `r(sp_cy)`, `r(sp_coord_sys)`, `r(sp_coord_sys_dunit)`; `spmatrix summarize`: `r(n)`, `r(min)`, `r(min0)`, `r(mean)`, `r(max)`, `r(type)`, `r(normalization)`, contiguity neighbor summaries; `spdistance`: `r(distance)`, `r(coordsys)`, `r(dunits)`; `spbalance`: `r(balanced)`, `r(Ndropped)`, matrix `r(T)`; `spregress`/`spivregress`: `e(b)`, `e(V)`, `e(cmd)`, `e(depvar)`, `e(indeps)`, `e(estimator)`, `e(N)`, `e(k)`, `e(df_m)`, `e(df_c)`, `e(r2_p)`, `e(chi2)`, `e(p)`, `e(chi2_c)`, `e(p_c)`, `e(ll)` (ML), `r(table)` |
| Errors | `r(459)` for data not spset/coordinates missing; `r(111)` for unknown weighting matrix; `r(198)` for invalid syntax/unsupported option; `r(601)` for missing shapefile; `r(602)` for existing output file without `replace` |
| Edge cases | Extended missing values in variables are treated as missing in matrix construction/lags; `spmatrix create contiguity` requires the shapefile companion dataset; panel `spbalance` checks `xtset` panel/time variables; higher-order `errorlag()` beyond first order is rejected with `r(198)`; `spxtregress`, `grmap`, `estat moran`, spatial `predict`, and `estat impact` are not yet implemented |

## Detailed semantics

- `spset` records spatial metadata in dataset characteristics (`sp__*`) and
  prints the Sp setting when called without arguments, storing the corresponding
  `r()` macros. `spset, clear` removes those characteristics.
- `spmatrix create contiguity` builds a first-order contiguity matrix from the
  linked shapefile geometry; `idistance` builds inverse-distance weights from
  centroids; `fromdata`/`userdefined` accept user-defined weights.
  Normalization is applied on creation and can be changed with
  `spmatrix normalize`.
- `spgenerate newvar = W*var` computes `W %*% var` using the ID alignment of
  the weighting matrix and the current dataset; rows outside the matrix or
  with missing inputs receive missing values.
- `spdistance` computes planar Euclidean distance or great-circle distance for
  latitude-longitude coordinates according to the dataset coordinate system.
- `spregress` implements GS2SLS and ML estimation for cross-sectional SAR
  models with optional `dvarlag()`, `errorlag()` and `ivarlag()` terms.
  `spivregress` extends GS2SLS to endogenous covariates instrumented by the
  parenthesized instrument list.
- `spbalance, balance` drops time periods not present in every panel and
  records dropped periods; `spcompress` trims stored shapefile coordinates to
  match the current dataset IDs.

## Returned results contract

List every scalar, macro, and matrix stored by each command (cleared when the
command runs):

- `spset`: `r(sp_ver)`, `r(sp_id)`, `r(sp_id_var)`, `r(sp_shp_dta_path)`,
  `r(sp_shp_dta)`, `r(sp_cx)`, `r(sp_cy)`, `r(sp_coord_sys)`,
  `r(sp_coord_sys_dunit)`.
- `spmatrix summarize`: `r(n)`, `r(min)`, `r(min0)`, `r(mean)`, `r(max)`,
  `r(type)`, `r(normalization)`, and for contiguity matrices `r(n_min)`,
  `r(n_mean)`, `r(n_max)`.
- `spdistance`: `r(distance)`, `r(coordsys)`, `r(dunits)`.
- `spbalance`: `r(balanced)`, `r(Ndropped)`, matrix `r(T)`.
- `spregress` / `spivregress`: `e()` metadata and scalars listed above,
  `e(b)`, `e(V)`, and `r(table)` with rows `b`, `se`, `z`, `pvalue`, `ll`,
  `ul`, `df`, `crit`, `eform`.

## Verification test cases

Maintained in [tests/r/manual-sp/](../tests/r/manual-sp/):

1. `test-001-spset.R` — `spset` setting report and `r()` macros; `r(459)`
   error when data are not spset.
2. `test-002-spmatrix.R` — contiguity and inverse-distance matrix creation,
   normalization metadata, and `spmatrix summarize` numbers.
3. `test-003-spgenerate-spdistance.R` — spatial lags and pairwise distance.
4. `test-004-spregress.R` — Stata 19 manual GS2SLS SAR and SARAR examples.
5. `test-005-spivregress.R` — Stata 19 manual GS2SLS endogenous-covariate
   example.
6. `test-006-spregress-ml-ivarlag.R` — `spregress, ml` (Stata 19
   `homicide1990` SARAR oracle + synthetic `normalize(none)`), `ivarlag()`
   (SLX & Spatial Durbin), `heteroskedastic`, `force`, replay, `level()`,
   `estimates store`/`restore`, unknown options, `spivregress` trailing exog,
   and collinear/single-level factor variables.
7. `test-007-sp-utilities.R` — `spshape2dta`, `spset` coordinate defaults &
   validation, `spgenerate` missing/panel/`if` semantics, `spbalance`,
   `spcompress`, and `spmatrix` I/O + Mata bridge subcommands.
