# Dodo roadmap: remaining fixes

This document tracks the review findings, reference-manual gaps
([stata-references.md](stata-references.md)), and follow-up work that remain
after the correctness, safety, and initial language/command passes.

## Completed so far

- Atomic `save`: writes to a temporary file in the destination directory and
  renames on success, so failed saves cannot destroy an existing `.dta` file.
- `sort`, `gsort`, `order`, and `compress` are implemented instead of no-ops.
- `in` row ranges are parsed and applied rather than silently discarded.
- `summarize ... if` and other qualifiers are honored; unknown variables error.
- Expression semantics aligned with Stata User's Guide Chapter 13 (`[U] 13`):
  unary minus precedence (`-2^2 == -4`), missing-value truthiness (`5 & . == 1`,
  `!. == 0`), string duplication (`"this" * 3`), and Rust-level unit tests in
  `src/expression.rs`.
- Float storage coercion is applied on assignment so `gen x = 0.1` behaves like
  Stata's float storage and stays consistent across save/reload.
- Extended missings (`.a`–`.z`) are loaded and saved without collapsing to `.`.
- `label define`, `label values`, and `label drop` are supported; value labels
  round-trip through `.dta` files.
- Comment handling preserves URLs and strings, handles block comments across
  lines, and treats `* comment ///` continuations correctly.
- Macro expansion is a single left-to-right pass; globals and locals no longer
  leak into each other and undefined macros expand to empty.
- `} else {`, unknown options/subcommands, and unsupported `set` operations
  are rejected instead of silently accepted.
- `run` preserves globals; `use file` appends `.dta`; `keep` remaps sort-order
  indices; nested `do`/`run` and deeply nested blocks have explicit limits.
- `foreach`, `forvalues`/`forval`, loop `break`/`continue`, `by`/`bysort`
  grouped commands, basic `egen`, grouped `summarize`/`tabulate`, `rename`,
  `assert`, and `preserve`/`restore` are supported.
- `stata-corpus import --replace` stages imports before swapping the project
  directory, so importing from a project's own `files/` directory is safe.
- Missing corpus files are force-added to git (351 `.do`, 25 `.dta`) and a
  manifest hash/size test was added.
- CI runs workspace tests and Clippy in the Nix dev shell.
- Clippy warnings and unused `Dataset`/`Cell` methods were cleaned up.
- Added reference basis ([stata-references.md](stata-references.md)),
  clean-room command spec template ([command-spec-template.md](command-spec-template.md)),
  first per-command spec ([specs/summarize.md](specs/summarize.md)),
  on-demand local manual fetch/convert script (`scripts/fetch-stata-manual.sh`),
  and R + `haven` (ReadStat) + `testthat` oracle test scaffolding under
  [tests/r/](../tests/r/testthat.R).
- Stored results `r()` populated by `summarize` (`r(N)`, `r(sum_w)`, `r(mean)`,
  `r(Var)`, `r(sd)`, `r(min)`, `r(max)`, `r(sum)`, including `quietly`,
  `meanonly`, and `N <= 1` missing variance/SD), `count` (`r(N)`), and
  `tabulate` (`r(N)`, `r(r)`, honoring `, missing` and `summarize(varname)`);
  `r(name)` accessible in expressions and `display` (with scalar expression
  evaluation).
- Implemented `--stata-version` CLI flag (targeting Stata **19** by default and
  rejecting undocumented versions), numeric `c(stata_version)` / `c(version)`,
  and `[P] version` (`version`, `version #`, `version #: command`; see
  [specs/version.md](specs/version.md)).
- Implemented `set seed` + deterministic `runiform()`/`rnormal()`, `ttest`
  (one-sample and two-sample equal/Welch with `r()` scalars), and `tabstat`.
- Implemented core string & utility functions (`substr`, `strlen`, `strlower`,
  `strupper`, `strtrim`/`strltrim`/`strrtrim`/`stritrim`, `strpos`, `subinstr`,
  `string`, `real`, `inlist`, `inrange`, `log10`, `mod`, `sign`, plus Stata
  missing-ignoring `min()`/`max()`), `clonevar`, `isid`, `mvencode`, `mvdecode`,
  and `assert ... if/in`.
- Implemented `pwcorr` (pairwise deletion, `r(N)`, `r(rho)`), two-way
  `tabulate var1 var2` (`r(N)`, `r(r)`, `r(c)`, exact Pearson `r(chi2)`), and
  real `log using` / `log close` file management; unlocked `00_smoke_test.do`
  and `extensions/module_C_endogeneity.do` end-to-end.
- Implemented `regress, vce(robust)` (HC1) and `vce(cluster var)` (CR1 with
  `e(N_clust)`), plus `program define [, rclass]` ... `end`, `program drop`,
  `args`, and `return scalar`/`return local`/`return clear`.
- Implemented `import delimited` and `export delimited` (RFC-4180 CSV/TSV with
  custom delimiters, `clear`, `replace`, `varnames(nonames)`, `novarnames`,
  `if`/`in`), plus `summarize, detail` exact Stata percentiles (`r(p1)`..`r(p99)`),
  `r(skewness)`, and `r(kurtosis)`.
- Implemented `reshape wide` and `reshape long` (numeric and `, string` `j()`,
  unbalanced panels, uniqueness and constant-within-`i` validation).
- Implemented `destring` (`generate()`, `replace`, `ignore()`, `force`),
  `tostring`, `encode`/`decode`, and `recode`.
- Implemented `describe`/`des` (with `r(N)`, `r(k)`, `r(datalabel)`,
  `r(sortlist)`), `list`/`li` (`if`/`in`, `clean`, `noobs`), and `duplicates`
  (`report`, `tag`, `drop`, with `r(N)`, `r(unique_value)`, `r(N_drop)`).
- Implemented `while` loops (with `break`/`continue` and iteration guard),
  `scalar` (`define`/`drop`/`list`), `tempfile`/`tempvar`, nested local macros
  (`` `spec`s'' ``), inline expression macros (`` `=exp' ``), extended macro
  `local : label`, and `_b[term]`/`_se[term]` OLS accessors; unlocked
  `extensions/module_A_loops_locals.do` end-to-end.
- End-to-end `intro-to-stata` master pipeline
  (`extensions/module_E_project_structure.do`: `02_cleaning_missings.do` →
  `03_generate_variables.do` → `04_mincer_regression.do`) and
  `extensions/module_B_merge_append.do` all run cleanly and are verified
  against independent R/`haven`/`lm()` ground truth in
  `tests/r/testthat/test-intro-pipeline.R`.
- Implemented `correlate`/`corr` (`r(N)`, `r(sum_w)`, `r(rho)`), `regress`/`reg`
  (Householder QR OLS with factor/interaction terms `i.var`, `c.a#c.b`,
  `c.a#i.b`, `c.a##i.b`, `noconstant`, `e(N)`, `e(r2)`, `e(r2_a)`, `e(rmse)`,
  `e(F)`, `e(df_m)`, `e(df_r)`, `e(mss)`, `e(rss)`, `e(rank)`, `e(sample)`),
  and `predict` (`xb` and `, residuals`), plus `e(name)` / `e(sample)` in
  expressions.
- Achieved full executable coverage across the current corpus: implemented
  `postfile`/`post`/`postclose`, `ivregress 2sls` (with `vce(cluster)` and
  `, small`), `rreg`, `xtreg` (`fe`/`re`), `estat hettest`, `hausman`,
  `prtest`, `estimates store|restore|save`, `codebook`, `dtable`/`etable`,
  `xtile`, `levelsof`, `tsset`/`xtset`, `format`, `contract`, `misstable`,
  `set type double|float`, `ib#.var` base-level factor syntax, wildcard RHS
  expansion, multi-argument `missing()`, `normal()`, `ttail()`, `reldif()`,
  `colsof(e(b))`, `` `c()/e()/r()/s()' `` macro expansion, and clustered
  `e(df_r) = G - 1`. Verified the full `eu-regional-ageing-productivity-stata`
  `master.do` pipeline (`00_setup_import` through `07_compare_matlab_stata`,
  all 30 models, 102,572 sample keys, `assert unresolved == 0`) against all 7
  real Stata 19 ground-truth CSVs (`data_audit.csv`, `iv_year_coverage_emp.csv`,
  `iv_year_coverage_lf.csv`, `sample_comparison.csv`, `comparison_summary.csv`,
  `stata_results.csv`, `stata_matlab_comparison.csv`),
  `bertrand-mullainathan-replication` (4/4 scripts + 44 assertions against real
  Stata `capstone.log`),
  `intro-to-stata` (15/15 scripts, including `module_D_export_results.do`
  executed with the real unmodified SSC `estout` `.ado` package),
  `intro-stata-econ`, `ipa-stata-trainings`, `modi-promises-replication`, and
  `beio-tmle`.
- Implemented `[D] joinby` and fixed left-to-right rank-tracking Householder QR
  in `solve_ols_qr` (omitting interleaved collinear columns without corrupting
  subsequent regressors, with column-major layout).
- Implemented `[D] import excel` (via `calamine`), `sysuse`, `pwd`,
  `estimates table`, `[R] loneway`, `[PSS] power twomeans` (unclustered &
  clustered), `[R] qreg`, `[R] margins` (`dydx` & predictive margins with
  delta-method SEs), Stata 18/19 multiway `vce(cluster)`, `[R] poisson`,
  `[R] ologit`, `[R] mlogit`, the `[MI]` multiple-imputation suite (`mi set`,
  `mi register`, `mi query`, `mi unset`, `mi passive`, `mi impute`
  `regress|pmm|logit|poisson|monotone|chained`, `mi estimate` with Rubin's
  Rules & Barnard–Rubin df, `mi convert`, `mi extract`, `mi test`), `[D] frames`
  (`frame create|change|post|copy|drop|dir|reset`, `cwf`, `pwf`,
  `frame <name>: <cmd>`), `[R] bootstrap` (including `vce(bootstrap, ...)`),
  and `[R] simulate`.
- Implemented project scaffolding (`dodo init --project`), `dodo-config.toml`,
  declarative community package management (`dodo pkg list`, `dodo pkg sync`
  for SSC/GitHub/local `.ado` packages loaded as-is into `.dodo/packages/`),
  and Stata `[P]` programming & `[P] matrix` primitives (`src/matrix.rs`,
  `mat_capp`, `file`, `tokenize`, `gettoken`, `c_local`, `numlist`, `which`,
  `_on_colon_parse`, `_parse comma`, `_return`, `_estimates`, `est_expand`,
  `_getfilename`, macro lists/subinstr/re-expansion/escapes) enabling real
  upstream SSC `eststo.ado`, `esttab.ado`, and `estout.ado` to execute
  unmodified end-to-end.
- Implemented Track 3 architecture & safety hardening: dedicated unified lexer
  (`src/lexer.rs`) with `#delimit ;`/`#delimit cr` and nested compound double
  quotes `` `"..."' ``, typed columnar storage (`ColumnData` with native
  extended-missing tags in `src/dataset.rs`), opt-in path sandboxing
  (`--sandbox`, blocking `..`, absolute-path, and symlink escapes), configurable
  resource limits (`--max-obs`, `--max-loop-iters`), and durable `sync_all()`
  before atomic `save` rename.
- Implemented Track 2 core estimation & programming features: `[P] syntax`
  option/varlist/if/in parser, `eclass`/`ereturn`, `sclass`/`sreturn` + `s()`
  stored results, left-side subscript assignment (`replace var[i] = ...`),
  weighted `regress` (`[aw=]`, `[fw=]`, `[pw=]`, `[iw=]`), `areg` with
  `absorb()` and OLS/HC1/CR1 VCE, `logit` and `probit` binary MLE with
  `predict, pr`/`xb`, and full-VCE postestimation `lincom` and `test` (Wald F
  and chi2 tests with exact t/F/chi2/normal distribution p-values).
- Implemented Track 1 corpus-driven commands & options: full `merge` options
  (`keepusing()`, `update`, `replace`, `assert()`, `keep()`, `nolabel`,
  `nonotes`, `sorted`, `_merge` codes 1–5), expanded `egen` (`rowmin`,
  `rowmax`, `sd`, `pc`, `rank`, `if`/`in`, `missing`/`prop`/`field`/`track`/
  `unique` options, Stata-compliant missing handling in `group()`/`tag()`),
  `expand`, `recast`, `mkdir`, `tempname`, `notes:`, expanded `by`/`bysort`
  coverage (fixing ascending sort-order check and supporting `count`, `list`,
  `correlate`, `pwcorr`, `regress`, `tabstat`, `ttest`, `drop`, `keep`,
  `assert`), common corpus abbreviations, and `--allow-gui-noop` for headless
  GUI/graph commands; unlocked `01_open_inspect.do`, `simulate_data.do`, and
  `exercises/solutions/solutions.do` end-to-end.
- Implemented `_rc` (populated by `capture`), `confirm` (`file`, `new file`,
  `variable`/`numeric variable`/`string variable`), `erase`/`rm`, `append using`
  (`generate()`, `keep()`, `nolabel`, `force`), `collapse` (`mean`, `median`/
  `p50`, `sd`, `sum`, `rawsum`, `count`, `min`, `max`, `first`, `last`,
  `firstnm`, `lastnm`, `by()`), and `merge` (`1:1`, `m:1`, `1:m`, `_merge` with
  value labels, `generate()`, `nogenerate`, `noreport`, key uniqueness checks),
  plus command-with-attached-comma parsing (e.g., `list, clean`).

- Implemented `[R] nbreg` (NB2 MLE), `[R] tobit`, `[R] heckman` (MLE & two-step),
  `[ST] stset`/`stcox` (Breslow & Efron ties), `[ST] sts test`,
  `[ME] mixed`/`xtmixed` (ML & REML), `[ME] melogit` (15-pt GH quadrature),
  `[ME] mepoisson` (adaptive GH `mvaghermite`), `[XT] xtreg` (Swamy–Arora GLS `re`),
  `[XT] xtivreg ..., fe`, `[XT] xtlogit`, `[XT] xtpoisson`,
  `[SVY] svyset` & `svy [, subpop(...)]:` (`regress`/`logit`/`logistic`/`probit`/`poisson`/`mean`/`total`/`proportion`),
  `[CAUSAL] teffects` (`ra`/`ipw`/`aipw` with exact stacked GMM VCE),
  `[CAUSAL] didregress`/`xtdidregress`, `[TS] dfuller`/`pperron`/`varsoc`/`var`/`newey`/`prais`,
  `[MV] factor ..., pcf`/`alpha`, `mi impute ologit|mlogit|mvn` with `by()`,
  `mi xeq`, `mi describe`, `[D] ipolate`, `_pctile`, `outsheet`, `filefilter`,
  `regexm()`/`regexs()`/`regexr()`, headless SVG plotting (`src/graphics.rs`),
  `dodo --help <cmd>` / `dodo help <cmd> [--open]`, `dodo repl`, and 8 unmodified
  SSC community packages (`estout`, `winsor2`, `distinct`, `simsum`, `regsave`,
  `regsave_tbl`, `texsave`, `appendfile`).
- Replaced legacy `src/mata.rs` with a real tree-walking Mata engine under `src/mata/`
  (~4,455 lines: lexer, AST parser, frames, classes/methods, `st_view()`/`st_data()`/
  `st_store()`/`st_matrix()` stripes, symmetric-sweep `invsym()`, Mata-style `sprintf()`,
  and single-equation `d2` `moptimize()`), plus Stata runtime primitives (`ereturn post`/
  `ereturn matrix`, `_coef_table`, `_get_diopts`, `_coef_table_header`, `._tab` table
  objects, `_dots`, `_xtreg_chk_cl2`, `replay()`, colon prefixes `qui:`/`cap:`/`noi:`,
  `[aw pw iw/]` in `syntax`, `estat` dispatch to `e(estat_cmd)`, `: colname`/`: rowname`
  abbreviations, case-sensitive `display _n`, and session-sharing `run`). Imported
  `csdid2-friosavila` (MIT, commit `738defce`) and added R `did` to `flake.nix`;
  `tests/r/testthat/test-csdid2.R` runs unmodified `csdid2.ado`/`csdid2_estat.ado` and
  its ~2,400 lines of `.mata` end-to-end: exact `mreldif < 1e-8` against `unit_test.do`
  unweighted Stata matrices, digit-for-digit match to the README `estat event` table,
  `estat event, wboot` table matching point estimates, and machine-precision agreement
  with R `did` 2.5.1 for unweighted, weighted (`[w=lpop]`), and covariate/DR (`reg`,
  `dripw`, `stdipw`, plus `drimp`) estimators.
- Expanded Mata engine and corpus with `moremata-benjann` (MIT, 90 `.mata` sources),
  `knearest-robertaue` (GPL-3.0, recursive kd-tree + brute-force tests), and
  `pip-mata-worldbank` (CC-BY-4.0, offline `test_pip_fun_mata.do` unit suite). Added
  `struct`s, general live-aliased pointers (`&var`, `&expr`, `*p`, `p->field`, `NULL`,
  `(*f)(args)`), `public:`/`private:`/`protected:` labels, optional `function` keyword,
  parameter-list newlines, Stata macro expansion inside `mata:` blocks, `st_global()`
  for `r()`/`e()`/`s()`, descending `range(a, b, d)`, scalar-weight `cross()`,
  6/7-arg `crossdev()`, `minindex()`/`maxindex()`, `st_tempfilename()`, sandbox-safe
  Mata file/path I/O & regex builtins, `copy`/`rmdir`/`c(tmpdir)`, `display()`,
  `displayflush()`, `errprintf()`, `liststruct()`, `assert()`, `epsilon()`,
  `isfleeting()`, and `any`/`all`/`anyof`/`allof`/`invtokens`/`rangen`/`minmax`/
  `quadsum`/`panelsubmatrix`/`eltype`/`missingof`. Verified in
  `tests/r/testthat/test-mata-corpus.R` (all 7 `pip` tests pass, `knearest` `find_nn`
  & 10k `find_knn` match brute force, **88/90** `moremata` files load (all non-complex
  sources), `mm_root`/`mm_cond`/`mm_quantile`/`mm_gini` match exact values, and pointer
  matrices (`J(r,c,NULL)`), `asarray*()`, `(void)` casts, `::name()` global calls,
  implicit transpose multiplication (`X'X`, `e'e`), and pure-Rust `cholesky()`/`det()`/
  `qrd()`/`symeigensystem()`/`svd()` match R LAPACK to `< 1e-11`).
  Also fixed `src/lexer.rs` so lines starting with `*` inside `mata:` blocks are
  kept as pointer dereferences instead of stripped as Stata comments.
- Imported `ftools-sergiocorreia` (MIT, `src/*.mata`), added `findfile`,
  `set matadebug`/`matalnum`/`mataoptimize`/`matafavor`/`matastrict`,
  type-defaulted omitted optional Mata params, `_collate()`, `colminmax()`, `hash1()`,
  and `st_vartype()`/`st_varformat()`/`st_varlabel()`/`st_varvaluelabel()`/`st_vlexists()`/
  `st_addobs()`/`st_macroexpand()`. Verified unmodified `class Factor`, `hash0`,
  `hash1`, string keys, multi-variable keys, `F.sort()`/`F.invsort()` (roundtrip error 0),
  and `panelsum()` in `tests/r/testthat/test-mata-corpus.R`.
- Added complex matrices (`CMat`, `1i` literals, `C()`, `Re()`, `Im()`, `Conj()`,
  conjugate transpose `'`, complex `abs()`/`exp()`, radix-2 Cooley–Tukey
  `fft()`/`invfft()` with DFT fallback), reaching **90/90 `benjann/moremata` `.mata`
  sources loading cleanly**; fixed `round(x, unit)` ignoring its 2nd argument; added
  `vec()`, `rowshape()`, `colshape()` (row-major by columns, matching Stata),
  `lowertriangle()`, `uppertriangle()`, `e(i, n)`, `cholsolve()`, and `lusolve()`.
  Verified against R `stats::fft()` (`< 1e-11`) and printed Stata outputs from Kurt
  Schmidheiny's *Coding with Mata in Stata* (`tests/r/testthat/test-mata-corpus.R`,
  105 assertions).
- Completed deep behavioral & external-certification verification pass across
  `csdid2` (`estat simple`/`group`/`calendar` matching R `did::aggte` to 10 digits),
  `ftools` (`fcollapse_functions.mata` aggregates, all 12/12 `ValidateFactor` checks
  in `test/test_mata.do`, and 8/8 `nested_within()` checks), `moremata` (`mm_ls`,
  `mm_areg`, `mm_qr` KKT optimality, `mm_ddens` FFT density integral, `mm_hl`,
  `mm_hdq`, `mm_polint`, `mm_nrroot`, `mm_finvert`, `mm_integrate_*`, `mm_cauchy`,
  `mm_kern_*`, `mm_benford`, sampling & utility functions), `knearest/test_median.do`
  exact outputs, and `benjann/colrspace` (`colrspace_source.sthlp` 5,629 lines + all
  220 color-space round-trip assertions in `colrspace_cscript.do` to `1e-12`–`1e-15`).
  Caught and fixed 12 real parity bugs: `panelsum()` scalar-weight panic, postfix
  `x++`/`x--` returning new instead of old value, `..`/`::` rounding instead of
  truncating, `runningsum()` missing propagation, `c(N)`/`c(k)`, automatic
  `preserve`/`restore` on program exit, colon-less `mata <func_header> { ... }`
  inside loops, string `==`/`!=` throwing conformability errors on mismatched
  dimensions, scalar-only `substr()`/`strpos()` (and negative `substr()` starts),
  `tokeninit("", pchars, "")` overriding explicit empty `wchars`, pointer fields
  defaulting to `0x0` real instead of `NULL`, and **reversed `atan2(x, y)` argument
  order** (Stata/Mata uses `(x, y)` vs C/Rust `(y, x)`). Added `AssociativeArray`
  built-in class, `findexternal()`/`crexternal()`/`rmexternal()`, `classname()`,
  `setbreakintr()`, `findfile()`, `inbase()`/`frombase()`, `mreldif()`/`reldif()`,
  `unorder()`, `uniform()`, `comb()`, `lngamma()`, `lnfactorial()`, `ibeta()`,
  `betaden()`, trig builtins, `stataversion()`, `hasmissing()`, `iscomplex()`,
  `ispointer()`, `st_tempname()`, `quadcolsum()`/`quadrowsum()`/`quadrunningsum()`,
  and `token*()` handle API.
- Expanded corpus to **33 open-licensed Stata projects** (520 `.do` files,
  66 `.dta` datasets, 106 `.mata` files) — including `ftools/test/`,
  `colrspace-benjann` (MIT, 5,629-line `colrspace_source.sthlp` +
  `colrspace_cscript.do` + 5 `.sthlp` libraries, no `.mlib`), and
  `csdid3-friosavila` (MIT, `drdid.mata` loads cleanly + `ddd_csdid.ipynb` real Stata
  outputs verified digit-for-digit via `csdid2`; upstream `csdid3`'s own
  `csdid.mata`/`csdid_stats.mata` are an unfinished WIP sparse-RIF draft) — verified
  across **64 R/`testthat` oracle suites** + **89 Rust tests** (81 `dodo`,
  7 `stata-corpus`, 1 `corpus_manifest`).
- Fixed GitHub Issues **#2, #3, #4, #6, and #7** (verified against Stata 18 MP outputs):
  `vce(hc2)`/`vce(hc3)` on `regress`/`areg`, `date()`/`mofd()`/`dofm()`/`qofd()`/`dofq()`/`yofd()`
  with paren-aware `display`, `.xlsx` (`rust_xlsxwriter`) and OpenXML `.docx` export
  (pure-Rust `zip` with `default-features = false, features = ["deflate"]`, removing the
  `zstd-sys`/`libzstd` C dependency so `nix build` passes cleanly), `estat hettest`
  with `rhs`, `iid` (Koenker $N \cdot R^2$), `normal`, and optional explicit varlists,
  and `etable, showstars` using Stata's two-level default (`** p<.01, * p<.05`) with
  `showstarsnote` emitted on stdout and `.txt`/`.xlsx`/`.docx` exports; imported
  `worldbank-lfs-dsanchezp18` (MIT) into the corpus.
- Completed external code-review fixes (batches 1–4): fixed non-ASCII byte-slicing
  panics (plus a `unicode_input_never_panics` fuzz test), added typed Stata return
  codes (`src/errors.rs`), implemented Stata 14+'s 64-bit Mersenne Twister RNG
  (`src/rng.rs`, matching `[R] set seed` bit for bit for `runiform()`), extended the
  shared `format_coef_table` (`t`/`z`, `P>|t|`/`P>|z|`, CIs, `level(#)`, `set level`,
  and eform skipping ancillary `/` parameters) across 24 estimators, added robust/cluster
  `regress` headers, added `fweight`/`iweight`/`aweight`/`pweight` on `summarize`,
  `fweight`/`iweight`/`pweight` on `logit`, and `fweight` on `tabulate` (one-way,
  two-way with `chi2`, and `summarize()`), enabled unique case-insensitive variable
  abbreviations and wildcards, implemented `contract, nomiss`, rejected malformed
  `display` expressions with rc 198, rejected unimplemented result-changing options
  loudly (`_pctile, altdef`, `estat bgodfrey`/`durbinalt`, `var`/`xtivreg, small`,
  `ranksum`/`ksmirnov, exact`), fixed `date()`/`normal()`/`ustrlen()`/`%fc`, and added
  `float()`, `word()`, `wordcount()`, `proper()`, and `chi2tail()`.
- Completed structural refactor (PR #5): split `src/interpreter.rs` into command-family
  submodules under `src/interpreter/` (15 files including `options.rs`) and
  `src/regression.rs` into submodules under `src/regression/` (10 files); introduced
  shared `ParsedOptions` / `VcePolicy` (`src/interpreter/options.rs`) rejecting
  unconsumed options with rc 198, migrated 23 estimation commands plus `estat hettest`
  onto it, rejected conflicting `xtreg, fe re`, and fixed `prais` silently falling
  through to OLS on `cluster()`.

## What comes next (remaining fixes)

### 1. Immediate next steps

- **Cut a new release tag:** `v0.1.999` still points at `8487629` and predates
  OpenXML `.docx` export, the pure-Rust `zip` fix, all review fixes, the module
  split + `ParsedOptions`, and Issues #6/#7.
- **Finish migrating onto `ParsedOptions`:** move the remaining command modules
  (`summary.rs`, `data.rs`, `postest.rs`, `survival_ts.rs`, `io.rs`, `mi.rs`,
  `survey_causal.rs`, `resampling.rs`, `programming.rs`) onto `ParsedOptions` and
  audit the remaining `// accepted` option arms so no result-changing option is
  silently ignored.
- **High-impact Stata parity polish:** support `etable, stars(...)` custom cutoffs,
  `estat hettest, fstat|mtest`, `tabulate` value-label display / `nolabel` parity,
  and audit `dtable`/`etable` stdout formatting against Stata 18/19.
- **CI hygiene:** add `cargo fmt --check` to [ci.yml](../.github/workflows/ci.yml)
  (`cargo test`, `clippy -D warnings`, `Rscript tests/r/testthat.R`, and `nix build`
  are already running).

### 2. Correctness and data model

- **Full columnar migration:** migrate interpreter hot loops directly onto
  `ColumnData` (building on the typed columnar representation now in
  `src/dataset.rs`) to eliminate per-row `Cell` allocation on very large datasets.
- **Storage coercion edge cases:** verify rounding, overflow-to-missing, string
  truncation, and type-specific `compress` behavior against Stata.

### 3. Language and command gaps

- **Additional estimation & postestimation:** `xtreg, be`, `xtivreg, re`,
  `xtabond`/`xtdpdsys` (Arellano–Bond dynamic panels), `arima`, `arch`, `gmm`,
  `sem`/`gsem`, and `svy` BRR/jackknife replication variance.
- **Additional SVG plot types & PDF/PNG export:** `kdensity`, `lfit`/`qfit`,
  `rarea`/`rcap`, `graph bar`/`graph box`, `marginsplot`, and optional PDF/PNG
  rasterization.
- **Control-flow completeness:** support remaining `exit` variants and
  advanced `#delimit` / program control-flow edge cases.
- **Mata completeness:** non-symmetric `eigensystem()`, `.mlib` binaries, class
  inheritance/`virtual` methods (`jrfiedler/mata_testcase`), general `optimize()`,
  `uniformseed()` (legacy KISS RNG), case-sensitive Stata dataset variable names,
  remaining `moremata` functions (`mm_ebalance`, `mm_density`, `mm_aqreg`), and
  multi-equation / `d0`/`d1`/`lf`/`gf` evaluators in `moptimize()`.

### 4. Safety and deployment

- **Wall-clock execution timeout:** `--timeout-secs` implemented; remaining work
  is fine-grained mid-command cancellation for very large matrix operations.

### 5. Verification, specs, and corpus

- **Per-command clean-room specs:** write concise specs under
  `docs/specs/<command>.md` using
  [command-spec-template.md](command-spec-template.md) before implementing new
  commands or major options.
- **Stata oracle outputs:** record real Stata outputs (`expected.log`,
  `expected.dta`, `expected-results.json`) for representative scripts and
  command-level cases, verified independently with the R + `haven` + `testthat`
  harness (`Rscript tests/r/testthat.R`).
- **Low-level Rust unit tests & fuzzing:** continue expanding Rust unit tests for
  language rules (precedence, associativity, missing-value algebra, tokenizer edge
  cases) grounded in Stata User's Guide Chapters 11–13 and 18, and broaden Unicode
  fuzzing across the remaining command modules.
- **Corpus coverage:** measure and expand the number of executable corpus
  scripts that run to completion; many are markup templates, so track plain
  scripts separately.
