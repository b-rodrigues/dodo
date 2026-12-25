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
- Completed corpus-unlocking Waves 1–3, adding **20 verified open-licensed packages**
  to the tracked corpus (`mata_testcase`, `clspl2`, `lppinvl2`, `tmpinvl2`,
  `summarizeby`, `oaxaca`, `ethiodate`, `here`, `phdid`, `summclust`, `rateshrink`,
  `simultaneous-confidence-bands`, `conformalpred`, `twopartlog`, `writeinput`,
  `undummy`, `nearmrg`, `stata-jtools` (`jcollapse`/`jmerge`/`jjoinby`), `peerpick`,
  and `xtutest`) with end-to-end R oracle & upstream certification suites. Key Wave 3
  Stata/Mata parity additions: colon-less `frame <name> { ... }`, `c(frame)`,
  `c(noisily)`, `confirm [new] frame`, `confirm <storage_type> variable`, compound
  double quotes in `label define` and `input`, `%21x` hex float parsing in `input`,
  `use [varlist] [if] [in] using filename [, clear nolabel]`, `append using` after
  `clear`, weighted `collapse` (`[aw=]`/`[fw=]`/`[pw=]`/`[iw=]`, `p1`–`p99`, `iqr`,
  `cw`), `[D] cf`, `[P] rcof`, `[MV] cluster kmeans`/`cluster drop`, `gsort`
  missing-last descending semantics (`mfirst`), `forvalues a/b` zero-iteration when
  `a > b`, `xtset` no-arg query & `xtset, clear`, `predict e|u|ue|xbu`, `correlate,
  covariance` (`r(C)`), `matrix invsym()`/`inv()`, `matrix L = ...` precedence,
  `ereturn list`, `return/ereturn/sreturn local : extfn`, direct `sclass` `sreturn`,
  quote-preserving `: list` functions, `: label (varname) #`, `tabulate, gen()`
  variable labels, `gen str`/`strL`, `_datasignature ..., nonames`, `_pi`, `strrpos()`,
  `format_with_stata_fmt` `%w.0g`, and Mata `binomial*()`, `invchi2*()`, `qrsolve()`/
  `svsolve()`, `st_sview()`, `st_frameexists()`, `_fopen()`/`_fput()`/`_fclose()`/
  `_unlink()`, `floatround()`, row-concatenating `char()`, numeric-index `st_var*()`,
  extended-missing `strofreal()`, and inline `mata: ...; mata: ...`.
- Completed corpus-unlocking Waves 4–11, expanding the tracked, verified open-licensed
  corpus to **125 projects** across **78 R/`testthat` oracle suites** and **94 `dodo`
  Rust unit tests** (zero Clippy warnings):
  - **Wave 9 (Ben Jann statistical suite, 8 MIT packages):** `robstat`, `reldist`, `dstat`,
    `mindex`, `oaxaca`, `estout`/`esttab`/`eststo`, `digdis`, and `ebalfit` (via new
    `[M-5] optimize()`, `[R] total`, `_vce_parserun`, `_get_eformopts`, `_nobs`,
    `_fv_check_depvar`, case-sensitive program keys, `convolve()`, `st_subview()`, and
    nested `tokeninit()`).
  - **Wave 10 (HDFE & DiD ecosystem, 5 packages + `stata-require`):** `ftools`
    (`fegen` + `fcollapse`), `reghdfe`, `sumhdfe`, `stackdid`, and `did_imputation`
    (via `program ..., sortpreserve`, 0-based `: sortedby`, `mata rename`, Mata class
    inheritance `super.method()`, `swap()`, `[|2x1|]` range indexing, ado-scoped private
    Mata namespaces, `matrix accum`, class arrays, `c(adopath)`, `plural()`, `Ftail()`,
    and lookahead regex).
  - **Wave 11 (Econometrics & utility packages, 7 MIT packages):** `robreg` (`m` +
    Frisch-Newton `q`), `robmv` (`classic` + Huber `m`), `riflogit`, `jmslab-xtevent`,
    `stata-misc` (`switchcase`/`genfly`/`bench`/`head`/`tail`/`timestamp`), `smartmerge`,
    and `cacheit` (via `[P] timer`, `pause`, `trunc()`, `ustrcompare()`, `scalar(expr)`,
    `c(alpha)`/`c(ALPHA)`, standalone `{ ... }`, `_assert(...)`, case-preserving `.ado`
    autoloading, `: results`, `_ms_omit_info` `r(omit)`, `regress, depname()`, and Mata
    `meanvariance()`/`correlation()`/`chi2den()`/3-arg `hash1()`).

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
- **Mata completeness:** non-symmetric `eigensystem()`, `.mlib` binaries,
  `uniformseed()` (legacy KISS RNG), remaining `moremata` functions (`mm_density`,
  `mm_aqreg`), and multi-equation / `d0`/`d1`/`lf`/`gf`
  evaluators in `moptimize()`.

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

### 6. Newly added Mata corpus (2026-12-24)

Imported seven GPL-3.0/MIT Mata projects (no implementation features were added
in this import): `mata_testcase-jrfiedler` (GPL-3.0), `mittag-leffler-droodman`
(GPL-3.0), `xtabond2-droodman` (GPL-3.0-or-later), `cmp-droodman` (GPL-3.0),
`reghdfe-sergiocorreia` (MIT), `ppmlhdfe-sergiocorreia` (MIT), and
`markstat-grodri` (MIT). Each project has a `DODO_PROVENANCE.md` with commit,
license, and redistribution notes. `sergiocorreia/stata-foobar` and
`wbuchanan/crossvalidate` were not imported because no explicit license was
found in their repositories. After that batch, the corpus contained 40 projects and 165 `.mata`
files (up from 33 projects and 106 `.mata` files), plus 3 `.mlib` binaries, 29
new `.dta` fixtures, and the markstat/reghdfe/ppmlhdfe generated documentation.

New tests in `tests/r/testthat/test-mata-enriched.R` currently pass for:

- `mata_testcase`: loading `testcase.mata` and the documented pass-count
  contract of `assert_equal()`, `assert_unequal()`, `assert_close()`,
  `assert_all()`, and `assert_any()`.
- `markstat`: loading the 27 loadable `v2/*.mata` helper sources (wrapped in a
  single Mata block like `markstat.mkm`); the `docs/auto.html` ground-truth
  OLS table (74 obs, `b(weight)=.001407`, `b(_cons)=.7707669`, `R2=.7300`,
  `F=194.71`, `RMSE=.66957`) against Dodo on the corpus `auto.dta`.
- `ppmlhdfe`: the `guides/nonexistence_examples.md` endometrial logit table
  (N=66 after excluding `x1==1`, `b(x2)=-.0421834`, `b(x3)=-2.902606`,
  `b(_cons)=4.304518`, `LL=-27.69663`, `Pseudo R2=.2644`) against Dodo's
  `logit` on a haven-round-tripped copy of `guides/input/endometrial.dat`.
- `reghdfe`: Dodo and `haven` agree on the Stata-generated
  `test/part2/toy-patents-{long,wide,wide-average}.dta` fixtures.

Items to implement against the newly added corpus:

- **Mata language/parser blockers:** **Partially resolved (2026-12-24):**
  all **31/31** `markstat/v2/*.mata` helpers, `MittagLeffler.mata`, all **9/9**
  `pretest/mata/*.mata` modules, `targetree.mata`, and `mata_clspl2.mata` now
  load and execute cleanly (`&&`/`||`, `%21x` hex floats, `external` globals,
  `class extends`, `fullsvd()`, full `m x m` `qrd()`, `norm()`, string
  duplication `n * s`, complex `C()`/`^`/`select()`/`sum()`, `orgtype()`,
  `gamma()`, `arg()`, `ustrregex*`). Remaining: `xtabond2.mata` (`pragma unset`
  / function-pointer type syntax), `cmp.mata` (multi-equation `moptimize`),
  `reghdfe` (`current-code/*.mata`), and `ppmlhdfe` (`src/*.mata`).
- **Mata class inheritance and virtual methods:** **Completed (2026-12-24):**
  `extends`, `virtual`/`final`, function-pointer/object/struct matrices,
  `asarray_first`/`next`/`key`/`contents`, re-entrant `stata()` preserving Mata
  return codes (`_rc`), and `mata drop fn()` are implemented; the full 761-line
  `jrfiedler/mata_testcase` self-test (`testcase_test.mata`) passes 100% in
  `tests/r/testthat/test-mata-enriched.R`.
- **Mata string/path builtins required by markstat helpers:** `orgtype()`,
  `ustrtrim()`/`ustrlower()`/`ustrupper()`, `char()`/`uchar()`/`ascii()`, and
  `ustrregex*()` (with `noc`) are now implemented (`mata_testcase` now passes
  all 6 assertion methods including `assert()`). Remaining for markstat
  execution: `pathsuffix()`, `pathsplit()`, `pathisurl()`, `usubstr()`,
  `ustrpos()`.
- **Mata optimization / `moptimize` API:** `cmp.mata` uses the multi-equation
  `moptimize_*` API (`moptimize_init_userinfo`, `moptimize_util_xb`,
  `moptimize_util_indepvars`, `moptimize_util_depvar`, etc.) and special
  functions such as `_mvnormalcvderiv`; `moremata`'s `mm_ebal`/`mm_ebalance`
  exercise general `optimize()`. `cmp/unit tests.do` plus the Stata 13 reference
  `cmp/unit tests.log` are the ground-truth suite (upstream Stata example
  datasets are not bundled and must be sourced separately).
- **Mittag-Leffler numerics:** **Completed (2026-12-24):** `MittagLeffler.mata`
  loads unmodified and `mlf()` matches all 4 analytical identities
  (`E_1(0)=1`, `E_1(1)=e`, `E_2(1)=cosh(1)`, `E_{1,2}(1)=e-1`) to `< 1e-12` in
  `tests/r/testthat/test-mata-enriched.R`.
- **`.mlib` binaries and packaging:** the new corpus includes `.mlib` files from
  `mata_testcase`, `cmp`, and `xtabond2`; support loading/compiling Mata
  libraries and `mata mlib create/add/index` without requiring precompiled
  `.mo`/`.mlib` files.
- **`ppmlhdfe` / `reghdfe` ground-truth tables and datasets:** use
  `ppmlhdfe/guides/nonexistence_examples.md` (17 `guides/separation_datasets/*.csv`
  plus `guides/input/*.dta`/CSV fixtures) and the reghdfe `test/part2` toy
  datasets/test scripts to implement the separation and HDFE estimators; the
  current endometrial logit subset test is the first runnable oracle.

### 7. Newly added plain-Stata and Mata corpus (2026-12-24, batch 2)

Imported nine more open-licensed projects (eight MIT, one AGPL-3.0):

- `pretest-georgeousfish` (AGPL-3.0): 9 `.mata` modules, `lpretest.mlib`,
  ado/help files, Prop99 example do/log, and example datasets.
- `arts-stata-iacanay` (MIT): `art.ado`, `base01.dta` (Angrist & Lavy 2009),
  `art_example.do`, and tutorial PDF.
- `estout-benjann` (MIT): SSC `estout`/`esttab`/`eststo`/`estadd`/`estpost`
  sources and help files (currently `estout` v3.34 / `esttab` v2.1.4).
- `ietoolkit-worldbank` (MIT): World Bank `ietoolkit` ado/help sources plus 11
  upstream test scripts.
- `repkit-worldbank` (MIT): World Bank `repkit` ado/help sources plus tests and
  four `repadolog` ground-truth CSV fixtures under
  `src/tests/repadolog/test-trk-files/`.
- `stata-require-sergiocorreia` (MIT): `require.ado`, test suite, and
  `benchmark/ground-truth.tsv` (manual-review ground truth for package/version
  parsing).
- `Stata-pkg-itemresponsewarehouse` (MIT): Item Response Warehouse Stata
  package with offline `tests/unit.do`, `tests/smoke.do`, JSON fixtures, and
  Python endpoint tests.
- `ImageConcernsPledgestoGiveBlood-chrjmeyer` (MIT): blood-donation field
  experiment replication package with 4 `.dta` datasets, 17 do-files, SMCL log,
  and LaTeX/XLSX result tables. `replication.md` contains the Table 4 ground
  truth.
- `bbdaniels-stata` (MIT): collection of 72 plain-Stata ado packages and help
  files under `pkg/`.

After this batch the corpus contains 49 projects, 174 `.mata` files, 4 `.mlib`
binaries, 108 `.dta` datasets, and 809 `.do` scripts (including markup
templates). This batch added 13 `.dta` datasets, 9 `.mata` files, 1 `.mlib`,
and 97 `.do` scripts.

New tests in `tests/r/testthat/test-stata-enriched.R` and the appended
`tests/r/testthat/test-mata-enriched.R` currently run and pass for:

- `pretest`: loading 8 of 9 `.mata` modules unmodified, and exact mathematical
  identities for `_pretest_kappa()` (`T_post=12`: `p=2 -> sqrt(mean(t^2)) =
  7.35980072193987`, `p=1 -> 12`, `p=inf -> 6.5`, overall mode `-> 1`, and
  `T_post=1 -> 1`).
- `ImageConcernsPledgestoGiveBlood`: all 35 counts (7 Table 4 rows x 5 columns)
  match the author-published `replication.md` table for
  `data/data_table_4.dta` (e.g. All Participants 614/198/157/135/124, matched
  596/193/151/131/121, previously donated 65/18/16/14/17, pledges 141/44/45/26/26,
  non-pledges 455/149/106/105/95).
- `arts-stata`: Dodo reads `base01.dta` and reproduces the `haven`/ReadStat
  oracle for N=3821, 25 variables, `zakaibag` mean/SD, `treated` mean=0.5090,
  and treatment counts (1945 treated / 1876 control).
- `bbdaniels-stata`: `pkg/dayofweek.ado` output matches R's `as.POSIXlt()$wday`
  over 14 consecutive dates covering all weekdays.

Items to implement against this newly added corpus (skipped tests are in
`tests/r/testthat/test-stata-enriched.R` with these blockers):

- **Mata optional arguments / logical operators:** **Completed (2026-12-24):**
  all **9/9** `pretest/mata/*.mata` modules (including `_pretest_covariance.mata`)
  now load unmodified in `tests/r/testthat/test-mata-enriched.R`.
- **Mata `.mlib` loading / `mata mlib`:** `pretest` ships `lpretest.mlib`;
  implement library loading/indexing so `pretest.ado` can use the compiled
  library as well as the source modules.
- **`esttab` 2.1.4 text and CSV output quoting/macro handling:** **Completed
  (2026-12-24):** validated Stata `file write` syntax (rejecting bare unquoted
  tokens with rc 198 so `estout`'s `capture file write` probe wraps delimiters)
  and outer-quote stripping in `local`/`global`; `esttab m1 using "out.csv",
  replace se b(3) se(3)` now passes all 6 R `lm()` coefficient & SE ground-truth
  checks in `tests/r/testthat/test-stata-enriched.R`.
- **`char()` and `ustrregexm()` in `_irw_json.ado`:** **Completed
  (2026-12-24):** implemented `char()`/`uchar()`, `: environment`, `c(flavor)`/
  `c(maxvar)`, `egen group(..., label)`, `global name = expr`, and typed
  `Flow::Exit` return codes; `Stata-pkg-itemresponsewarehouse`'s unmodified
  offline `tests/unit.do` now passes all 28/28 unit checks (`UNIT CHECKS PASSED`)
  in `tests/r/testthat/test-stata-enriched.R`.
- **`repadolog` adofile/frame support:** `repkit`'s `repadolog.ado` fails to
  load/execute (`unexpected '}' ... after: })`); implement the needed
  `program`/`syntax`/`frame`/`file`/`export delimited` support and validate all
  four `repadolog/repadolog.csv` fixtures byte-for-byte/logically (package,
  distribution date, download date, commands, source).
- **`iebaltab` return-matrix syntax:** `ietoolkit`'s `iebaltab.ado` fails on
  `return matrix 'emptyRow' requires '='`; support/verify return-matrix syntax
  and run upstream `iebaltab` tests (which otherwise require `repkit`/`reproot`
  and package installers).
- **`require.ado` and `c(rc)` characteristics:** `c(rc)`, `_assert`, bare `cap`,
  `syntax anything(name=...)`, and Mata `char()`/`ustrregex*()` are now
  implemented (`require version >= 16` passes); `benchmark/ground-truth.tsv`
  starbang parsing remains blocked on ICU regex look-ahead (`(?=...)`) not
  supported by Rust's `regex` crate.
- **Remaining `bbdaniels-stata` packages:** 71 of 72 ado packages are not yet
  exercised; add runnable ground-truth cases (e.g. `makeid`, `knapsack`,
  `intervals`, `rencode`, `sumstats`) as the corresponding language features are
  covered.
- **Other plain-Stata replication commands:** `ImageConcerns`'s full
  `Table 4.do` uses `tabulate, matcell(A)` (currently unimplemented), and the
  broader replication uses `putexcel`, `mixlogit`, `lassopack`, `estout`,
  `coefplot`, `cibar`, etc.; `arts-stata`'s `art.ado`/`art_example.do` still
  needs its command/Mata dependencies to run.

### 8. Newly added plain-Stata and Mata corpus (2026-12-24, batch 3)

Imported seven open-licensed projects (no implementation features were added in
this import):

- `iefieldkit-worldbank` (MIT): World Bank `iefieldkit` sources, 22 `.do` files
  (including upstream tests), 9 `.dta` fixtures under `run/`, and 6 `.ado`
  files. `iecompdup` and all 9 `.dta` round-trips are exercised by the new
  tests.
- `stata-gtools-mcaceresb` (MIT): fast gtools C/Mata sources, 16 test scripts
  (83 `.do` files), 4 issue-fixture `.dta` files, and reference logs under
  `build/`.
- `binsreg-nppackages` (GPL-3.0): `binsreg` ado/help sources, 10 `.ado` files,
  `binsreg_simdata.dta`, 4 `.do` files, and a `.mlib`.
- `walking-green-line-frarent` (MIT): clean-technology R&D replication package
  with 7 pre-built `.dta` datasets, 29 `.do` files, and vendored
  `stata_packages/` (15 `.mata` sources, 94 `.ado` files, 2 `.mlib` files).
- `stata-binscatter2-mdroste` (MIT): binscatter2 sources, 3 benchmark `.do`
  files, and `check_speed.log` / `benchmarks/benchmark_log.smcl` reference logs.
- `DiD_Intro-benyimr` (MIT): Baker et al. (2026) DiD replication materials with
  7 Stata `.do` files, R scripts, `county_mortality_data.csv`, and
  author-published `tables/table*_stata.tex`.
- `qcheck-worldbank` (GPL-3.0): World Bank `qcheck` ado/help files,
  `testqcheckstatic.dta`, and Excel workbook fixtures.

This batch added 7 projects, 1000 files (~114.6 MB), 17 `.mata` files, 5
`.mlib` binaries, 22 `.dta` datasets, 149 `.do` scripts (3 marked-up), and 162
`.ado` files. After this batch the corpus contained 56 projects and 191 `.mata`
files.

New tests in `tests/r/testthat/test-stata-enriched-batch3.R` run and pass for:

- `iefieldkit`: independent haven oracle for `iecompdup.do` duplicate counts
  (4 identical / 8 differing variables) and all 9 bundled `.dta` fixtures
  round-tripping through Dodo.
- `stata-gtools`: all 4 `src/github-issues/**/*.dta` fixtures round-tripping.
- `binsreg`: `binsreg_simdata.dta` round-tripping.
- `walking-green-line`: all 7 `data/raw_data/*.dta` datasets round-tripping and
  15 `.mata` package files present.
- `qcheck`: `testqcheckstatic.dta` round-tripping.

Blocked tests (tracked below and skipped in that file):

- **`insheet` quoted embedded newlines / CSV parsing:** **Completed
  (2026-12-24):** replaced line-based CSV splitting with a full RFC-4180 stream
  parser; `DiD_Intro`'s unmodified `0_stata_Make_data.do` reads all 31,843 rows
  from `county_mortality_data.csv` (matching R `read.csv()`'s 9,789 missing
  `yaca` values) and writes the exact 28,644 x 30 `.dta` in
  `tests/r/testthat/test-stata-enriched-batch3.R`.
- **`gtools` internals:** `src/test/gtools_tests.do` is blocked on
  `_gtools_internal.mata` parsing (bare colvector declarations), Mata
  `fbufget`/`fopen` features, and C plugin loading; reference logs are in
  `build/`.
- **`binsreg` program/Mata syntax:** `binsreg.ado` fails with
  `unexpected '}' at statement 90`; `.mlib`/Meta loading and the binsreg
  estimators remain to be implemented.
- **`walking-green-line` replication:** requires bundled
  `csdid`/`ppmlhdfe`/`reghdfe`/`ftools` commands, C plugins, and further
  `.mlib`/Mata support.
- **`stata-binscatter2` benchmarks:** require gtools C plugins/Mata internals
  and the binscatter dependency; `check_speed.log` and
  `benchmarks/benchmark_log.smcl` are the reference outputs.
- **`DiD_Intro` tables/estimators:** **Table 1 completed (2026-12-24):**
  `1_stata_adoption_table.do` runs unmodified and matches all 9 rows x 3 shares
  (27/27 values) digit-for-digit against the published Stata
  `tables/table1_stata.tex` in `tests/r/testthat/test-stata-enriched-batch3.R`.
  `2_*`–`5_*` scripts still need the DiD-family packages.
- **`qcheck` workbook workflow:** `examples/exampledofile.do` references
  external household `datatest/` files and Windows paths; the
  qcheckstatic/qcheck Excel workbook workflow needs a runnable driver fixture.

### 9. Newly added plain-Stata and Mata corpus (2026-12-24, batch 4)

Imported eleven more open-licensed projects (no implementation features were
added in this import):

- `stata-clspl2-econcz` (MIT): `clspl2` command, `mata_clspl2.mata` class
  implementation, `lclspl2.mlib`, and `clspl2_certification.do` /
  `mata_clspl2_certification.do` with pyclsp 5.1.0 reference vectors and
  return-value/error assertions.
- `stata-lppinvl2-econcz` (MIT): `lppinvl2` Stata/Mata solver and
  `lppinvl2_certification.do` with pylppinv reference vectors, bounds, status,
  and error checks.
- `stata-tmpinvl2-econcz` (MIT): `tmpinvl2` Stata/Mata table solver and
  `tmpinvl2_certification.do` with pytmpinv reference matrices, sweep counts,
  and status/error checks.
- `stata-cconv-econcz` (MIT): `cconv` command, the 250-record
  `cconv_classification.json` country-name/code mapping, and
  `cconv_certification.do` with Unicode, metadata, and error-message ground
  truth.
- `targetree-stata-lhy-0594` (MIT): `targetree` package with two `.mata`
  sources, CART/MDFS/PFS certification (`tests/certify.do`), 4 `.do` files,
  diabetes (768 x 9) and forest-fire (517 x 13) `.dta` fixtures, example
  scripts, and README confusion-matrix ground truth.
- `fect_stata-xuyiqing` (MIT): `fect.ado` and `turnout.dta` (1128 x 6),
  `simdata.dta` (7000 x 18), and `simdata1.dta` (7000 x 17).
- `xtevent-jmslab` (MIT): `xtevent` ado/help sources, `test/test.do`
  integration tests, and Git-LFS `.dta` fixtures `effect_file.dta` (920 x 3),
  `example31.dta` (20000 x 10), and
  `small_repeated_cross_sectional_example31.dta` (20000 x 13).
- `regsensitivity-mattmasten` (MIT): `regsensitivity` ado/Mata sources,
  `bfg2020.dta` (2036 x 14), and the full `vignette/vignette.do`/PDF.
- `tidy-matthieugomez` (MIT): `gather`, `spread`, and `unite` package with 11
  assertions in upstream `test.do`.
- `mrrobust-remlapmot` (GPL-3.0): Mendelian-randomization package with 20
  `.ado` files, 20 certification `cscripts/*.do` scripts, 19 reference logs,
  `dodata.dta` (185 x 21), and `mrmedianobs_testdata.dta` (1000 x 22).
- `ivreghdfe-sergiocorreia` (MIT): `ivreghdfe` ado/help sources and
  regression-equivalence/issue tests (`test.do`, `test-issue48.do`,
  `test-issue61.do`, examples, benchmark script).

This batch added 11 projects, 377 files (~17.3 MB), 3 `.mata` files, 1 `.mlib`,
11 `.dta` datasets, 41 `.do` scripts (1 marked-up), and 54 `.ado` files. After
this batch the corpus contains 67 projects, 194 `.mata` files, 10 `.mlib`
binaries, 141 `.dta` datasets, 999 `.do` scripts (including markup templates),
434 `.ado` files, and 79 `.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch4.R` run and pass for:

- **11 `.dta` round-trips:** `fect_stata` (3), `xtevent` (3),
  `regsensitivity` (1), `targetree` (2), and `mrrobust` (2), with exact
  dimensions checked independently via `haven` before Dodo round-trip equality.
- **`mrrobust` fixture inventory:** 20 certification `.do` scripts and 19
  reference `.log` files under `cscripts/`.
- **`stata-cconv` classification ground truth:** `cconv_classification.json`
  parses to 250 unique records; the certification examples for `AFG`/`AF`
  (`004`, English/French/Czech/Russian/Chinese names) and `XKX`/`XK` (empty
  `isoN`, `Kosovo*`/`Kosovo (le)*`) match the bundled JSON.

Items to implement against the newly added corpus (skipped tests record the
exact blockers):

- **`stata-clspl2` / `stata-lppinvl2` / `stata-tmpinvl2` Mata class solver
  certification:** **Completed (2026-12-24):** implemented ado-file-private
  subroutines, full `eclass` `estimates store`/`restore`/`save`/`use` (`.ster`),
  `ereturn post, esample()`/`repost`/`local = expr`, `replay()`/`_by()` on
  non-empty datasets, `mkf`, `svmat e(...)`, `ttesti`, Mata `ClassName(n)`
  (`1 x n`), `c()`, `cat()`, `rseed()`, `runiformint()`, `editvalue()`, Mata
  log capture, and range-safe One-Sided Jacobi `svd()`/`fullsvd()` + scaled
  `qrd()`/`norm()`. All three full certification suites — `clspl2_certification.do`
  (338/338 lines, `pyclsp 5.1.0`), `lppinvl2_certification.do` (116/116 lines,
  `pylppinv 5.1.0`), and `tmpinvl2_certification.do` (362/362 lines,
  `pytmpinv 5.1.0`) — now pass 100% in
  `tests/r/testthat/test-stata-enriched-batch4.R`.
- **`stata-cconv` JSON/Unicode command support:** `cconv.ado` invokes
  `ssc install libjson` unless `libjson.mlib` is present; the certification
  needs JSON reading, Unicode normalization/case-insensitive regex builtins
  (`ustrregexm`, `ustrnormalize`, etc.), `char()`/`uchar()`, and the full
  250-record classification conversion including error-message/datasignature
  checks.
- **`targetree` Mata struct/tree estimation:** **Completed (2026-12-24):**
  implemented `fileexists()`, `invlogit()`, `scalar()`, `syntax newvarname`,
  `predict` dispatch to `e(predict)`, 4-arg `st_store(..., selectvar, X)`, and
  live `external` globals in Mata; upstream `tests/certify.do` (`targetree Stata
  certification tests passed`) and all 6 README confusion matrices (Diabetes CART
  150/118/57/443, MDFS/PFS 160/108/63/437; Forest fires CART 28/123/14/352, MDFS
  53/98/55/311, PFS 49/102/47/319) pass exact integer checks in
  `tests/r/testthat/test-stata-enriched-batch4.R`.
- **`xtevent` event-study command/ado directives:** `#d;` directives now parse;
  `test/test.do` additionally exercises graphs, `reghdfe`, imputation options,
  and `xteventplot`/`xteventtest`.
- **`regsensitivity` ado parser and sensitivity estimators:** `regsensitivity.ado`
  now parses cleanly (`if(` without space fixed); the vignette additionally
  requires graph export, plotting, and the Mata sensitivity/bounds/breakdown
  routines.
- **`tidy` commands and string concatenation parsing:** **Completed
  (2026-12-24):** implemented `discard`, `ds`, `local` outer-quote stripping,
  `exit _rc` evaluation & typed `Flow::Exit` return codes, `syntax varlist(min=
  max=)` rc 102/103, and `%td` formatting in `string()`; upstream `test.do`
  passes all 11/11 assertions (`All tests passed.`) unmodified in
  `tests/r/testthat/test-stata-enriched-batch4.R`.
- **`mrrobust` certification runner/Mata internals:** cscripts use `cscript`,
  `mrmedianobs` hits `_iv_parse` not implemented, and dependencies include
  `metan9`/`moremata` from SSC. The 20 cscripts and 19 reference logs under
  `cscripts/` are the certification ground truth.
- **`ivreghdfe` regression-equivalence suite:** `test.do` needs `ivreg2`
  (SSC dependency not bundled), `cscript`, `storedresults`, and `sysuse`, and
  compares `ivreghdfe` against `ivreg2` and `reghdfe` on `auto` and issue
  regression scripts.
- **`fect_stata` estimation:** full `fect` requires `_gwtmean` (not bundled)
  and `reghdfe`/`ftools` integration; upstream README links examples but ships
  no expected Stata output beyond the 3 bundled `.dta` fixtures.

### 10. Newly added plain-Stata and Mata corpus (2026-12-24, batch 5)

Imported sixteen more open-licensed projects (no implementation features were
added in this import; licenses include MIT and GPL-3.0 and are recorded in each
project's `DODO_PROVENANCE.md`):

- `stata-igras-econcz` (MIT): `igras` and `igras_balance` packages with
  `igras_certification.do` reference matrices/error checks; depends on stock
  `tmpinvi`/`tmpinv`/`tmpinvl2` not bundled.
- `stata-summarizeby-econcz` (MIT): `summarizeby` command and
  `summarizeby_certification.do` covering all-variable summaries, `by()`,
  weights, `saving()`, and option errors.
- `stata-xtrevu-econcz` (MIT): `xtrevu` panel time-reversal command and
  `xtrevu_certification.do` with reference regression/prediction/SE values.
- `stata-xtmipolateu-econcz` (MIT): `xtmipolateu` interpolation/extrapolation
  command and `xtmipolateu_certification.do` comparing against `mipolate` and
  checking `r()` matrices.
- `stata-pyconvertu-econcz` (MIT): `pyconvertu` command with embedded-Python
  JSON classifiers (`pyconvertu_classification.json` with 250 regex records,
  `iso3166-1_all.json`, `iso0639-2_all.json`, `iso4217-2026_all.json`) and
  `pyconvertu_certification.do`.
- `repel_label_package-r-stata` (GPL-3.0): `repel_label.ado` scatter-label
  repulsion package, `moran_data.dta` (34 x 12), demos, option gallery,
  `test_options.do`, and reference figures.
- `stata_varia-epi-stats` (GPL-3.0): epidemiology package collection
  (`eggrr`, `errdif`, `logitforest`, `randomlist`, `restrand`) with
  `test_restrand.do`.
- `plssem-sergioventurini` (GPL-3.0): `plssem` partial-least-squares SEM
  package with 25 `.ado` files, `lplssem.mlib`, `ecsimobi.dta` (250 x 24),
  `workout2.dta` (246 x 12), seven example do-files, and HTML/Quarto docs.
- `stmutate-szabobarnaki` (MIT): mutation-testing package (`mutgen`, `mutrun`,
  `mutdata`, `mutdemo`), Java runner `stmutate.jar`, `test_mutdemo.do`, and
  guide/spec documentation.
- `ivonesamplemr-remlapmot` (GPL-3.0): one-sample Mendelian-randomization
  package with 8 `.ado` files, 10 `cscripts/*.do` certification scripts and
  reference logs, `ivbinoutdata.dta` (2500 x 11), and `ivmwdata.dta`
  (4000 x 10).
- `recovering-nuts3-hlfs-pinedocaro` (MIT): NUTS-3 province
  identification/reweighting do-file and `province_2000_2013_FINAL.dta`
  (1134 x 6) population lookup table.
- `coefplot-benjann` (MIT): `coefplot` module sources and help.
- `oaxaca-benjann` (MIT): `oaxaca` Blinder-Oaxaca decomposition module and
  `oaxaca.dta` (1647 x 15).
- `kmatch-benjann` (MIT): `kmatch` matching/IPW package sources and help.
- `ebalfit-benjann` (MIT): `ebalfit` entropy-balancing module sources and help.
- `interflex_stata-xuyiqing` (MIT): `interflex` interaction/moderation package
  with bundled `sample1.dta` (200 x 4), `sample2.dta` (200 x 4),
  `sample3.dta` (200 x 4), and `sample4.dta` (500 x 6).

This batch added 16 projects, 732 files (~20 MB), 11 `.dta` datasets, 43 `.do`
scripts, 56 `.ado` files, 1 `.mlib` binary, and 7 `.json` fixtures. After this
batch the corpus contains 83 projects, 194 `.mata` files, 11 `.mlib` binaries,
152 `.dta` datasets, 1042 `.do` scripts, 490 `.ado` files, and 79 `.smcl`
files.

New tests in `tests/r/testthat/test-stata-enriched-batch5.R` run and pass for:

- **11 `.dta` round-trips:** `repel_label` (1), `plssem` (2),
  `ivonesamplemr` (2), `recovering-nuts3-hlfs` (1), `oaxaca` (1), and
  `interflex_stata` (4), with exact dimensions checked independently via
  `haven` before Dodo round-trip equality.
- **`stata-pyconvertu` classification JSON oracle:** `pyconvertu_classification.json`
  has 252 entries / 250 regex records with 250 unique ISO3 codes; the
  certification examples for `AFG` (names across five languages, `isoN=004`),
  `XKX` (`isoN=""`, `Kosovo*`), and `USA` (`iso2=US`, `isoN=840`) match; the
  other ISO JSON fixtures have expected 250/487/182 regex records.

Items to implement against the newly added corpus (skipped tests record the
exact blockers):

- **`summarizeby`:** **Completed (2026-12-24):** program-scoped `tempvar`/
  `marksample` auto-drop unlocked all 17/17 assertions in
  `summarizeby_certification.do` (`tests/r/testthat/test-stata-enriched-unlocked.R`).
- **`igras` / `igras_balance`:** certification needs stock `tmpinvi`/`tmpinv`/
  `tmpinvl2`, matrix operations, and the package's balancing/error checks.
- **`xtrevu`:** certification needs bundled `grunfeld` data (or `webuse`),
  panel `xtset`/reversal, replay/prediction restoration, and the stored
  `r(N_g)`/`r(N_reversed)`/prediction macro checks.
- **`xtmipolateu`:** certification compares against external `mipolate` and
  needs `sysuse xtline1`, missing/fill matrices, replay, and error checks.
- **`pyconvertu`:** `pyconvertu.ado` needs embedded Python, JSON input/output,
  Unicode case/regex classification, and the ~250-record mapping plus error
  checks in `pyconvertu_certification.do`.
- **`repel_label`:** demo/test scripts need scatter graph rendering, overlap
  metrics, and Mata label-repulsion runtime; `test_options.do` also hard-codes
  macOS paths and requires adapting to `moran_data.dta`.
- **`stata_varia`:** `test_restrand.do` needs Stata RNG stream parity and
  ado/assert runtime for constrained randomization; `eggrr`/`errdif`/
  `logitforest`/`randomlist` sources are included for future command tests.
- **`plssem`:** examples need Meta `.mlib` loading and the full PLS-SEM
  Mata/ado implementation and postestimation workflow; two `.dta` fixtures
  are bundled.
- **`stmutate`:** mutation tests need an external Java runner (`stmutate.jar`)
  and `mutgen`/`mutrun`/`mutdemo`/`mutdata` driver commands.
- **`ivonesamplemr`:** certification needs `cscript`, SSC dependencies, and
  the MR estimators `iv`/`ivfsw`/`ivlsmm`/`ivmsmm`/`ivtsps`/`ivtsri`/`ivmw`/
  `ivxtile`; 10 cscripts and reference logs are included as ground truth.
- **`recovering-nuts3-hlfs`:** end-to-end execution needs the active HLFS
  microdata (`subregion`, `weight`, `rural`, `year`) not bundled; the province
  population lookup fixture is included and round-trips.
- **`oaxaca`:** **Completed for 3-fold & 2-fold (`weight(1)`/`weight(0)`)
  decompositions (2026-12-24):** implemented `[R] mean` (`docs/specs/mean.md`),
  matrix equation slices (`"eq:"`), empty weight clauses `[]`, Mata
  `blockdiag()`, and clearing stale `e_matrices`/`e_sample` across built-in
  estimators. Unmodified `benjann/oaxaca.ado` matches exact R OLS + Delta-method
  SEs to 10 digits (`tests/r/testthat/test-stata-enriched-unlocked.R`);
  `pooled`/`omega` still need `suest`. `stata-ethiodate-guturago` (1,501-year
  round-trip suite + historical dates), `here-korenmiklos`,
  `ronwag2005-phdid-stata` (all 231/231 CRAN-R `phdid 0.1.0` certification
  checks), `mattdwebb-summclust` (`certify_summclust.do` 5.0.0 certification),
  `ericabooth-rateshrink-stata-public` (all 15 test groups + R-frozen ML
  reference values), `ryanedmundkessler-simultaneous-confidence-bands`
  (`basic_functionality.do` 9/9 + `monte_carlo.do`),
  `ericabooth-conformalpred-stata-public`, and `dearfh-twopartlog` (verified
  against R) are also unlocked and verified in
  `tests/r/testthat/test-stata-enriched-unlocked.R`.
- **`coefplot` / `kmatch` / `ebalfit`:** need full ado/Mata package runtime
  beyond import.
- **`interflex`:** estimation/graph scripts need full `interflex` ado/Mata
  runtime; four bundled sample `.dta` fixtures round-trip.

### 11. Newly added plain-Stata and Mata corpus (2026-12-24, batch 6)

Imported fourteen more open-licensed projects (no implementation features were
added in this import; all are MIT and licenses are recorded in each project's
`DODO_PROVENANCE.md`):

- `psweight-kkranker` (MIT): `psweight` propensity-score weighting package with
  `psweight.ado`, `psweight.mata`, `lpsweight.mlib`, `psweight_example.do`,
  and author-published Stata/R example logs (`psweight_example.log`,
  `psweight_example_R.log`).
- `Stata-IE-Visual-Library-worldbank` (MIT): DIME Analytics impact-evaluation
  visual library with 28 `.do` examples, 31 `.dta` fixtures, 21 helper
  `.ado`/help files (`betterbar`, `chartable`, `freeshape`, `labelcollapse`,
  `reftab`, `tabgen`, `tabstatout`, `weightab`), notebooks, and JSON.
- `stata-visual-library-worldbank` (MIT): DIME Analytics Stata visualization
  library with 36 `.do` examples, 27 `.dta` fixtures, 9 helper `.ado` files,
  CSV fixture, and HTML docs.
- `ivcrc-torgovitsky` (MIT): `ivcrc` instrumental-variables correlated-random-
  coefficients package (`ivcrc.ado`, `_ivcrc_estimator.ado`, help/pkg) with
  `test/fastqr_benchmark.do` and `test/qrprocess_objective.do`.
- `countyfips-cbgoodman` (MIT): `countyfips` command and embedded
  `countyfips_data.ado` lookup data.
- `msacrosswalk-cbgoodman` (MIT): metro/micro-area crosswalk package with
  `msacrosswalk.ado` and 2013/2015/2017 data `.ado` files.
- `ccodes-andybega` (MIT): `ccodes` country-code conversion package
  (`ccodes.do`, `.pkg`, `.sthlp`).
- `here-korenmiklos` (MIT): `here` project-root-relative path package.
- `catigen-ARCED` (MIT): `catigen` SurveyCTO CATI form generator with XLSX
  templates, XML/field-plugin attachments, and `template_user_assignment.do`.
- `group-bukanpeneliti` (MIT): `group` package with `ado/group.ado` and
  `examples/group_examples.do`.
- `dtkit-bukanpeneliti` (MIT): `dtkit` data toolkit (`dtfreq`, `dtkit`,
  `dtmeta`, `dtparquet`, `dtstat`), 13 example/test `.do` scripts, Rust plugin
  sources, and a 26 MB `bpom_test.parquet` fixture.
- `stata-treemap-asjadnaqvi` (MIT): `treemap` graph package, `installation/`
  sources, two `.dta` datasets, and reference figures.
- `stata-sankey-asjadnaqvi` (MIT): `sankey` graph package, `installation/`
  sources, two `.dta` datasets, three XLSX fixtures, and reference figures.
- `stpackages-friosavila` (MIT): collection of 30+ Stata packages (`csdid2`,
  `drdid`, `feqreg`, `intreg_mi`, `mbitobit`, `regxfe`, `xtheckmanfe`,
  `ridge_plot`, `sankey_plot`, etc.) with 229 `.ado` files, 13 `.mata`
  sources, 4 `.mlib` binaries, 26 `.dta` datasets, and 104 `.do` scripts.

This batch added 14 projects, 1321 files (~152 MB), 88 `.dta` datasets, 187
`.do` scripts, 279 `.ado` files, 14 `.mata` sources, 5 `.mlib` binaries, 1
`.json`, 2 `.csv`, 9 `.xlsx`, and 1 `.parquet` fixture. After this batch the
corpus contains 97 projects, 208 `.mata` files, 16 `.mlib` binaries, 240 `.dta`
datasets, 1229 `.do` scripts, 769 `.ado` files, and 80 `.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch6.R` run and pass for:

- **80 `.dta` round-trips:** `Stata-IE-Visual-Library` (26 supported of 31),
  `stata-visual-library` (24 supported of 27), `stpackages` (26), `treemap`
  (2), and `sankey` (2), comparing values, storage types, missing-value tags,
  labels, and formats independently via `haven`.
- **`stpackages` fixture spot-checks:** 26 datasets present, including
  `csdid2/saux.dta`, `drdid/gmm820/lalonde.dta`, and `regxfe/cps_sample.dta`
  verified as 165439 x 9 with variables `state`, `age`, `lnwageh`, and
  `yrs_school`; package counts verified as 13 `.mata` and 4 `.mlib` files.
- **`psweight` fixture inventory:** `psweight.ado`, `psweight.mata`,
  `lpsweight.mlib`, `psweight_example.do`, and both Stata/R reference logs are
  present and non-trivial.

New blocker discovered by the corpus tests (tracked in a skipped test):

- **Legacy Stata .dta encoding tolerance:** eight bundled datasets from the
  visual libraries fail Dodo's DTA reader with invalid-encoding errors while
  `haven`/ReadStat reads them successfully:
  - `Stata-IE-Visual-Library`:
    `Library/Bar plots/Bar plot of two variables/data.dta` (characteristics
    byte 13941), `Library/Bar plots/Horizontal bar plot/data2.dta`
    (characteristics byte 6352), `Library/Bar plots/Side by side horizontal
    bar plot with betterbar/data.dta` (records section),
    `Library/Maps/Map displaying levels of a variable/world_shape.dta`
    (records section), and `Library/Scatter plots/Scatter plot with polynomial
    smoothing and confidence intervals/data.dta` (value labels section).
  - `stata-visual-library`: `Library/data/bar-custombar.dta` (records),
    `Library/data/bar-over.dta` (characteristics byte 13941), and
    `Library/data/scatter-poly-ci.dta` (value labels).
  These files likely contain Latin-1/non-UTF-8 bytes from older Stata versions;
  the reader should decode or preserve legacy encodings as Stata does.

Items to implement against the newly added corpus (skipped tests record the
exact blockers):

- **`psweight`:** needs `lpsweight.mlib`/`psweight.mata` loading and the full
  propensity-score weighting estimator/Mata class; author Stata and R logs are
  the reference outputs.
- **Visual library examples:** need graph rendering and helper ado commands
  (`betterbar`, `chartable`, `freeshape`, `labelcollapse`, `reftab`, `tabgen`,
  `tabstatout`, `weightab`) used by the bundled `.do` scripts.
- **`ivcrc`:** needs `ivcrc.ado`/`_ivcrc_estimator.ado` and Mata optimizer
  support for `test/qrprocess_objective.do` and `test/fastqr_benchmark.do`.
- **`countyfips` / `msacrosswalk`:** need runtime support for the lookup ado
  programs and embedded data `.ado` files.
- **`ccodes` / `here`:** need full ado/path/package runtime; source and help
  examples are bundled.
- **`catigen` / `group`:** need SurveyCTO template/XML generation and group
  package ado runtime; `examples/group_examples.do` is bundled.
- **`dtkit`:** needs `dtkit` ado tests plus Rust plugin/parquet reading
  (`dtparquet`) and the 26 MB `bpom_test.parquet` fixture.
- **`stata-treemap` / `stata-sankey`:** need graph rendering/ado runtime for
  the `treemap` and `sankey` commands; `.dta` fixtures round-trip.
- **`stpackages`:** per-package runtime for the 30+ packages, including
  `.mata`/`.mlib` loading and example scripts; all 26 `.dta` fixtures
  round-trip.

### 12. Newly added plain-Stata and Mata corpus (2026-12-24, batch 7)

Imported thirty-six more open-licensed projects (no implementation features
were added in this import; licenses are recorded in each project's
`DODO_PROVENANCE.md`, MIT for the first 22 and GPL-3.0 for the remainder):

- **Ben Jann MIT modules:** `geoplot-benjann`, `dstat-benjann`,
  `heatplot-benjann`, `palettes-benjann`, `sttex-benjann`, `estwrite-benjann`,
  `udiff-benjann`, and `webdoc-benjann` (map drawing, summary/distribution
  statistics, heat/hex plots, palettes, LaTeX/HTML/Markdown output, estimate
  storage, and generalized unidiff models).
- **Innovations for Poverty Action MIT tools:** `odkmeta-povertyaction`
  (`odkmeta` ODK import with 143 `.dta`, 506 `.csv`, and 29 test `.do`
  fixtures), `project-mata-povertyaction`, `stata-template-engine-povertyaction`,
  and `findcmd-povertyaction`.
- **Other MIT packages:** `parallel-gvegayon` (18 `.mata`, 23 `.ado`, 31 `.do`,
  1 `.mlib`), `stata-power-mcaceresb`, `misc-ado-matthieugomez` (42 `.ado`),
  `sankeyplot-mhamjediers`, `nopo_decomposition-mhamjediers`,
  `tex3pt-derekwolfson`, `dbnomics-stata-dbnomics`, `rscript-reifjulian`,
  `python-in-stata-jrfiedler`, and `cic-kkranker`.
- **GPL-3.0 packages:** `open-ado-economic-research` (26 `.ado`),
  `stata-ethiodate-guturago` (Mata Ethiopian/Gregorian date conversion),
  `multistate-mjcrowther` (47 `.mata`, 167 `.ado`, 55 `.do`, 90 `.dta`, 18
  `.mlib`), `survsim-mjcrowther`, `strcs-mjcrowther`, `stmixed-mjcrowther`
  (15 `.mata`, 19 `.ado`, 8 `.dta`, 1 `.mlib`), `ipdmetan-ucl`,
  `metafloat-ucl`, `metan-ucl` (115 `.ado`, 11 `.mata`, 11 `.mlib`, 48 `.dta`,
  56 `.smcl`, 5 `.xlsx`), `stexcess-reddooranalytics`,
  `stmerlin-reddooranalytics`, `sts_graph_landmark-dcr-unibe-ch`,
  `domin-jluchman`, and `domme-jluchman`.

This batch added 36 projects, 4479 files (~168 MB), 296 `.dta` datasets, 145
`.do` scripts, 602 `.ado` files, 133 `.mata` sources, 35 `.mlib` binaries, 2
`.json`, 508 `.csv` files, 5 `.xlsx`, and 56 `.smcl` reference logs. After this
batch the corpus contains 133 projects, 341 `.mata` files, 51 `.mlib` binaries,
536 `.dta` datasets, 1374 `.do` scripts, 1371 `.ado` files, 17 `.json`, and 136
`.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch7.R` run and pass for:

- **All 296 bundled `.dta` round-trips:** `odkmeta` (143), `parallel` (1),
  `multistate` (90), `stmixed` (8), `ipdmetan` (5), `metafloat` (1), and
  `metan` (48), checked via `haven` for dimensions, values, storage types,
  extended missing tags, labels, and formats.
- **Rich package fixture inventories:** `odkmeta` (143 `.dta`, 506 `.csv`, 19
  `.mata`, 3 `.ado`), `parallel` (23 `.ado`, 18 `.mata`, 31 `.do`, 1 `.mlib`),
  `multistate` (47 `.mata`, 167 `.ado`, 55 `.do`, 90 `.dta`, 18 `.mlib`),
  `metan` (115 `.ado`, 11 `.mata`, 11 `.mlib`, 48 `.dta`, 6 `.do`, 56 `.smcl`,
  5 `.xlsx`), `ipdmetan` (71 `.ado`, 5 `.dta`), `stmixed` (15 `.mata`, 19
  `.ado`, 8 `.dta`, 1 `.mlib`), and `stata-ethiodate` (`to_ethiopian.ado`,
  `to_gregorian.ado`, `test/test-ethiodate.do`).

Blocked runtime tests (skipped and tracked here):

- **New benjann modules:** `geoplot`/`dstat`/`heatplot`/`palettes`/`sttex`/
  `estwrite`/`udiff`/`webdoc` need full ado/Mata/mlib runtime and their
  help/example workflows; sources and package files are bundled.
- **IPA tools:** `odkmeta`, `project-mata`, `stata-template-engine`, and
  `findcmd` need Mata/ado runtime and sysutils/ODK fixture workflows; `odkmeta`
  has the largest new certification corpus (143 `.dta`, 506 `.csv`, 29 `.do`).
- **Parallel and utility packages:** `parallel` needs its Mata/ado/mlib and
  test suite; `stata-power`, `misc.ado`, `sankeyplot`, `nopo_decomposition`,
  `tex3pt`, `cic`, `open-ado`, `domin`, and `domme` need package-specific
  ado/Mata runtime.
- **External-runtime packages:** `dbnomics` needs DB.nomics API/network access,
  `rscript` needs external `Rscript`, and `python-in-stata` needs embedded
  Python.
- **`stata-ethiodate`:** needs Mata/ado runtime for `to_ethiopian`/
  `to_gregorian` and `test/test-ethiodate.do`.
- **Survival/meta packages:** `multistate`, `survsim`, `strcs`, `stmixed`,
  `ipdmetan`, `metafloat`, `metan`, `stexcess`, `stmerlin`, and
  `sts_graph_landmark` need full estimation, Mata/`.mlib`, and graph runtime;
  152 bundled `.dta` fixtures (plus 56 `.smcl` reference logs in `metan`) are
  the ground truth.

### 13. Newly added plain-Stata and Mata corpus (2026-12-24, batch 8)

Imported forty more open-licensed projects (no implementation features were
added in this import; licenses are recorded in each project's
`DODO_PROVENANCE.md`):

- **World Bank:** `stata-tables-worldbank` (MIT), `stata-linter-worldbank`
  (MIT), `pip-worldbank` (CC-BY-4.0, `pip` poverty/inequality module with 27
  `.ado`, 1 `.mata`, 41 `.do`, 1 `.dta`), `datalibweb-worldbank` (MIT, 78
  `.ado`, 173 `.do`, 3 `.dta`), `dime-stata-training-worldbank` (MIT),
  `space2stats-stata-worldbank` (MIT), `blackmarble-stata-worldbank` (MIT),
  and `stata2r-worldbank` (MIT).
- **Innovations for Poverty Action:** `ipa-stata-trainings-povertyaction`
  (CC-BY-4.0, 310 `.do`, 16 `.dta`, 77 `.smcl` logs), `guides-povertyaction`
  (CC-BY-4.0), and MIT tools `high-frequency-checks-povertyaction` (18 `.ado`,
  10 `.do`, 2 `.dta`), `bcstats-povertyaction`, `cfout-povertyaction` (152
  `.dta`, 13 `.do`), `ipa-stata-template-povertyaction`,
  `stgit-povertyaction`, `readreplace-povertyaction` (27 `.dta`, 30 `.csv`),
  `surveycto_api-povertyaction`, `tamerge-povertyaction`,
  `ipacheckscto-povertyaction`, `remedia-povertyaction`,
  `tsheets-povertyaction`, `odkmergerepeats-povertyaction`,
  `ipahelper-povertyaction`, `ste-example-povertyaction`,
  `stata-java-povertyaction`, `dtanotes-povertyaction`, and
  `compdta-povertyaction`.
- **GPL-3.0 packages:** `stackme-ldesio`, `mvmeta-ucl` (11 `.ado`, 9 `.do`,
  18 `.dta`, 1 `.smcl`), `brad-stata-bbradfield` (7 `.ado`, 1 `.mata`),
  `did_stepwise-nikoharm`, `stepp-sergioventurini` (5 `.ado`, 7 `.dta`, 1
  `.mlib`), `extreme-droodman` (4 `.ado`, 1 `.mata`, 1 `.mlib`, 7 `.dta`),
  `segregsmall-stata-rolandrr`, `specurve-mgao6767`,
  `prodest-gabrielerovigatti` (5 `.ado`, 6 `.do`, 4 `.dta`), `pcn-gpid-wb`
  (28 `.ado`, 1 `.mata`), `stata-derivescores-dirtyhawk`,
  `goodfit-jphenson`, and `oesch-sikaiser`.

This batch added 40 projects, 2518 files (~98 MB), 239 `.dta` datasets, 662
`.do` scripts, 270 `.ado` files, 8 `.mata` sources, 3 `.mlib` binaries, 2
`.json`, 107 `.csv` files, 11 `.xlsx`, and 79 `.smcl` reference logs. After
this batch the corpus contains 173 projects, 349 `.mata` files, 54 `.mlib`
binaries, 775 `.dta` datasets, 2036 `.do` scripts, 1641 `.ado` files, 19
`.json`, and 215 `.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch8.R` run and pass for:

- **238 supported `.dta` round-trips:** `pip` (1), `datalibweb` (2 of 3),
  `IPA-Stata-Trainings` (16), `high-frequency-checks` (2), `cfout` (152),
  `readreplace` (27), `tamerge` (2), `mvmeta` (18), `stepp` (7), `extreme`
  (7), and `prodest` (4), compared via `haven` for values, storage types,
  extended missing tags, labels, and formats.
- **Fixture inventories:** `cfout` (152 `.dta`, 13 `.do`, 2 `.ado`),
  `datalibweb` (78 `.ado`, 173 `.do`, 3 `.dta`), `IPA-Stata-Trainings` (310
  `.do`, 16 `.dta`, 77 `.smcl`, 5 `.csv`), `high-frequency-checks` (18 `.ado`,
  10 `.do`, 2 `.dta`, 4 `.xlsx`), `readreplace` (27 `.dta`, 30 `.csv`, 1
  `.ado`, 4 `.do`), `pip` (27 `.ado`, 1 `.mata`, 41 `.do`, 1 `.dta`),
  `mvmeta` (11 `.ado`, 9 `.do`, 18 `.dta`, 1 `.smcl`), `extreme` (4 `.ado`,
  1 `.mata`, 1 `.mlib`, 7 `.dta`), `stepp` (5 `.ado`, 1 `.mlib`, 7 `.dta`),
  and `prodest` (5 `.ado`, 6 `.do`, 4 `.dta`).

Blocked/legacy tests (skipped and tracked here):

- **Legacy DTA format version 70:** `datalibweb-worldbank`'s
  `Python/output/cpi.dta` uses an old Stata DTA format (version 70) that both
  Dodo and `haven`/ReadStat reject as unsupported; the fixture is preserved
  for possible legacy-format reader support.
- **World Bank data/training repos:** `stata-tables`, `datalibweb`,
  `dime-stata-training`, `space2stats-stata`, `blackmarble-stata`, `stata2r`,
  and `pip` need API/microdata access or full ado/Mata runtime/training
  workflows.
- **IPA tools:** `high-frequency-checks`, `bcstats`, `cfout`,
  `ipa-stata-template`, `stgit`, `readreplace`, `surveycto_api`, `tamerge`,
  `ipacheckscto`, `remedia`, `tsheets`, `odkmergerepeats`, `ipahelper`,
  `ste-example`, `stata-java`, `dtanotes`, `compdta`, and `guides` need
  ado/Mata runtime, SurveyCTO/ODK external workflows, Java plugin classes, and
  template/course assets.
- **Stata linter/training repos:** `stata-linter`, `dime-stata-training`,
  `stata-tables`, `stata2r`, and `guides` need linter/Python or Stata tooling
  runtime and course/guide workflows.
- **GPL packages:** `StackMe`, `mvmeta`, `brad-stata`, `did_stepwise`,
  `stepp`, `extreme`, `segregsmall-stata`, `specurve`, `prodest`, `pcn`,
  `stata-derivescores`, `goodfit`, and `oesch` need full
  estimation/Mata/`.mlib`/Mata-class runtime.

### 14. Newly added plain-Stata and Mata corpus (2026-12-24, batch 9)

Imported fifty more MIT Stata/Mata projects (no implementation features were
added in this import; licenses are recorded in each project's
`DODO_PROVENANCE.md`):

- **Ben Jann MIT modules (28):** `violinplot-benjann`, `crosswalk-benjann`,
  `addlegend-benjann`, `mklegend-benjann`, `robreg-benjann`, `mrtab-benjann`,
  `erepost-benjann`, `listreg-benjann`, `robstat-benjann`, `cdist-benjann`,
  `iscogen-benjann`, `twolevelr2-benjann`, `grinset-benjann`,
  `jmpierce-benjann`, `fairlie-benjann`, `ipwlogit-benjann`,
  `riflogit-benjann`, `lnmor-benjann`, `reldist-benjann`,
  `xtrobreg-benjann`, `addplot-benjann`, `fre-benjann`, `robmv-benjann`,
  `digdis-benjann`, `mgof-benjann`, `gsample-benjann`, `grstyle-benjann`, and
  `mindex-benjann`.
- **David Roodman MIT packages (4):** `freqci-droodman` (1 `.do`, 1 `.json`,
  125 `.csv` fixtures), `julia-ado-droodman` (`julia.ado` bridge with 2 `.ado`,
  2 `.do`), `reghdfejl-droodman` (8 `.ado`, 1 `.do`), and
  `rdboottest-droodman` (1 `.ado`, 1 `.mata`, 1 `.mlib`, 1 `.do`, 4 `.dta`).
- **Mauricio Caceres MIT packages (5):** `stata-parquet-mcaceresb`,
  `stata-shasum-mcaceresb` (4 `.ado`, 4 `.do`, 5 `.csv`),
  `stata-diffiv-mcaceresb`, `stata-misc-mcaceresb`, and
  `stata-qsort-mcaceresb`.
- **Asjad Naqvi MIT graph packages (13):** `stata-waffle-asjadnaqvi`,
  `stata-marimekko-asjadnaqvi`, `stata-treecluster-asjadnaqvi`,
  `stata-geoflow-asjadnaqvi`, `stata-splinefit-asjadnaqvi`,
  `stata-vcontrol-asjadnaqvi`, `stata-tidytuesday-asjadnaqvi`,
  `stata-bumparea-asjadnaqvi`, `stata-alluvial-asjadnaqvi`,
  `stata-graphfunctions-asjadnaqvi` (8 `.ado`, 2 `.dta`),
  `stata-polarspike-asjadnaqvi`, `stata-streamplot-asjadnaqvi`, and
  `stata-bumpline-asjadnaqvi`.

This batch added 50 projects, 1195 files (~111 MB), 16 `.dta` datasets, 16
`.do` scripts, 95 `.ado` files, 1 `.mata` source, 1 `.mlib` binary, 2 `.json`,
and 130 `.csv` fixtures. After this batch the corpus contains 223 projects, 350
`.mata` files, 55 `.mlib` binaries, 791 `.dta` datasets, 2052 `.do` scripts,
1736 `.ado` files, 21 `.json`, and 215 `.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch9.R` run and pass for:

- **All 16 bundled `.dta` fixtures:** `mrtab` (1), `listreg` (1), `fairlie`
  (1), `rdboottest` (4), `treecluster` (1), `geoflow` (1), `bumparea` (1),
  `graphfunctions` (2), `polarspike` (1), `streamplot` (2), and `bumpline`
  (1), compared via `haven` for values, storage types, extended missing tags,
  labels, and formats.
- **Ground-truth fixture inventories:** all 28 Ben Jann packages present with
  `LICENSE` and `.ado` sources; `freqci` 125 `.csv` + 1 `.json` + 1 `.do`;
  `rdboottest` 4 `.dta` + 1 `.mata` + 1 `.mlib` + 1 `.ado`;
  `stata-shasum` 4 `.ado` + 4 `.do` + 5 `.csv`; `stata-parquet` 1 `.ado` +
  1 `.do`; `treecluster` 1 `.dta` + 1 `.ado`; `graphfunctions` 2 `.dta` + 8
  `.ado`; all five Caceres packages and all thirteen Naqvi packages have
  `LICENSE` and bundled sources.

Corpus-tooling fix required for import:

- **Non-ASCII prefix boundary in `stata-corpus` analyzer:**
  `strip_word_prefix()` sliced a line at `word.len()` without checking
  `is_char_boundary`, which panicked when importing Roodman's `rdboottest`
  (`sim/HB20 sims.do` contains Greek variable names such as `μ`, `ρ`, `ζ`).
  Added a char-boundary guard and a regression unit test
  (`non_ascii_prefix_does_not_panic`).

Blocked runtime tests (skipped and tracked here):

- **New Ben Jann modules:** 28 modules need full ado/Mata runtime; sources,
  help, and example files are bundled.
- **Roodman packages:** `freqci`, `julia.ado`, `reghdfejl`, and `rdboottest`
  need Julia bridge/installation, Mata/`.mlib` loading, and estimation runtime.
- **Caceres packages:** `stata-parquet`, `stata-shasum`, `stata-diffiv`,
  `stata-misc`, and `stata-qsort` need C plugin loading, parquet/OpenSSL
  external libraries, and ado/Mata runtime.
- **Naqvi graph packages:** the 13 packages need graph rendering/ado runtime;
  9 bundled `.dta` fixtures round-trip above.

### 15. Newly added plain-Stata and Mata corpus (2026-12-24, batch 10)

Imported seventeen more open-licensed Stata projects with substantial bundled
ground truth (no implementation features were added in this import; licenses
are recorded in each project's `DODO_PROVENANCE.md`):

- **Survival/Mata packages:** `merlin-reddooranalytics` (MIT; 318 `.mata`, 112
  `.ado`, 93 `.do`, 28 `.mlib`, 12 `.dta`, 1 `.csv`),
  `uhtred-reddooranalytics` (MIT; 32 `.mata`, 67 `.ado`, 50 `.do`, 14
  `.mlib`, 5 `.dta`), `stdmest-reddooranalytics` (MIT; 1 `.mata`, 15 `.ado`,
  27 `.do`, 5 `.mlib`, 2 `.dta`), `staft-mjcrowther` (MIT; 3 `.mata`, 15
  `.ado`, 2 `.do`, 6 `.mlib`), `nnplot-mjcrowther` (GPL-3.0),
  `jmqaly-stata-reddooranalytics` (GPL-3.0; 1 `.mata`, 1 `.ado`, 3 `.do`, 1
  `.mlib`), and `morgana-reddooranalytics` (GPL-3.0).
- **Examples/replication repositories:** `jmqaly-example-reddooranalytics`
  (MIT; 2 `.dta`, 3 `.do`, 1 `.xlsx`),
  `multilevel-survival-regstd-reddooranalytics` (MIT; 5 `.dta`, 2 `.do`, 16
  `.xlsx`, 2 `.rds`), `nesc-hsurv-2023-reddooranalytics` (CC0-1.0; 1 `.dta`,
  1 `.do`), `seqtte-remlapmot` (MIT; 1 `.ado`, 3 `.do`, 1 `.dta`, 1 `.json`),
  `mrdags-remlapmot` (GPL-3.0; 2 `.json`), `mvmr-onesample-example-remlapmot`
  (GPL-3.0; 1 `.dta`), and `smm-example-remlapmot` (MIT).
- **JMSLab repositories:** `directedsensitivity-jmslab` (MIT; 12 `.json`, 5
  `.csv`, 1 `.xlsx`), `congresstext-jmslab` (MIT; 1 `.csv`), and
  `bootstrapreport-jmslab` (MIT; 1 `.json`, 8 `.csv`).

This batch added 17 projects, 1830 files (~94 MB), 29 `.dta` datasets, 185
`.do` scripts, 214 `.ado` files, 355 `.mata` sources, 54 `.mlib` binaries, 16
`.json`, 15 `.csv`, 18 `.xlsx`, and 2 `.rds` fixture files. After this batch
the corpus contains 240 projects, 705 `.mata` files, 109 `.mlib` binaries, 820
`.dta` datasets, 2237 `.do` scripts, 1950 `.ado` files, 37 `.json`, and 215
`.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch10.R` run and pass for:

- **All 29 bundled `.dta` fixtures:** `merlin` (12), `uhtred` (5), `stdmest`
  (2), `jmqaly-example` (2), `multilevel-survival-regstd` (5),
  `nesc-hsurv-2023` (1), `seqtte` (1), and `mvmr-onesample-example` (1),
  compared via `haven` for values, storage types, extended missing tags,
  labels, and formats.
- **Fixture and ground-truth inventories:** `merlin` (318 `.mata`, 112 `.ado`,
  93 `.do`, 28 `.mlib`, 12 `.dta`, 1 `.csv`), `uhtred` (32 `.mata`, 67 `.ado`,
  50 `.do`, 14 `.mlib`, 5 `.dta`), `stdmest` (1 `.mata`, 15 `.ado`, 27 `.do`,
  5 `.mlib`, 2 `.dta`), `staft` (3 `.mata`, 15 `.ado`, 2 `.do`, 6 `.mlib`),
  `jmqaly-example` (2 `.dta`, 3 `.do`, 1 `.xlsx`),
  `multilevel-survival-regstd` (5 `.dta`, 2 `.do`, 16 `.xlsx`, 2 `.rds`),
  `seqtte` (1 `.ado`, 3 `.do`, 1 `.dta`, 1 `.json`), `BootstrapReport` (8
  `.csv`, 1 `.json`), `DirectedSensitivity` (5 `.csv`, 12 `.json`, 1
  `.xlsx`), and `CongressText` (1 `.csv`).

Blocked runtime tests (skipped and tracked here):

- **Survival/Mata packages:** `merlin`, `uhtred`, `stdmest`, `staft`,
  `nnplot`, `jmqaly-stata`, and `morgana` need full estimation/Mata/`.mlib`/
  graph runtime; 19 bundled `.dta` fixtures round-trip above.
- **Examples/research repositories:** `jmqaly-example`,
  `multilevel-survival-regstd`, `nesc-hsurv-2023`, `seqtte`, `mrdags`,
  `mvmr-onesample-example`, `smm-example`, `DirectedSensitivity`,
  `CongressText`, and `BootstrapReport` need merlin/seqtte/smm package runtime,
  external R/Python/Stata workflows, and research-repository drivers; their 10
  bundled `.dta` plus CSV/JSON/XLSX/RDS fixtures are preserved as ground truth.

### 16. Newly added replication-package corpus with repository outputs (2026-12-24, batch 11)

Imported twenty-six more open-licensed Stata replication projects with
repository-provided data and result tables (no implementation features were
added in this import; licenses and commits are recorded in each project's
`DODO_PROVENANCE.md`):

- **Replication packages with bundled datasets/tables:**
  `reifjulian-my-project` (BSD-3-Clause; 4 `.dta`, 7 `.do`, 7 PDF result
  tables/figures, 1 CSV, log),
  `pedrohcgs-kmdr-replication` (GPL-3.0; 7 `.dta`, 82 `.do`, 88 CSV, 4 PDF,
  1 `.xlsx`, table text files),
  `simonmongey-mpw-replication` (MIT; 17 `.dta`, 17 `.do`, 4 CSV, 4 PDF),
  `thomasblanchet-real-time-inequality` (BSD-3-Clause; 57 `.do`, 1 `.dta`,
  5 `.xlsx`, 1 CSV), `worldbank-rio-safe-space` (CC0-1.0; 83 `.do`, 41
  `.xlsx`, 51 `.txt` codebook/data files, 7 PDF, 1 CSV),
  `dveenman-insidedebt` (MIT; 3 `.dta`, 14 `.do`, 2 PDF),
  `hollina-marijuana-legalization-replication` (BSD-3-Clause; 40 `.do`, 31
  PDF), `moonconomics-oil-price-shocks-replication` (MIT; 16 `.xlsx`, 1
  `.do`), `wlxie-covid19-tradecredit-replication` (MIT; 3 `.do`, 1 `.xlsx`),
  `ilyamorozov-adcontent-replication` (GPL-3.0; 9 `.do`, 5 CSV, 46 PDF),
  `pinedocaro-recovering-nuts3-hlfs` (MIT; 1 `.do`, 1 `.dta`),
  `yang-liang-jae-seatbelt` (MIT; 14 `.do`, 4 `.dta`),
  `edksmith-food-waste-erl` (MIT; 14 `.do`, 9 `.xlsx`, 10 PDF, 2 logs,
  summary TXT), `alessandrodinallo-pregnancy-loss-job-market` (MIT; 48 `.do`,
  26 `.dta`, 15 CSV, 3 `.xlsx`, Zenodo JSON),
  `martindohmen-freedom-of-enterprise` (GPL-3.0; 41 `.dta`, 10 `.do`, 14 CSV,
  4 `.xlsx`, 2 PDF), `persuasio-junlee-jpe` (GPL-3.0; 12 `.do`, 5 `.dta`),
  `jacekrothert-pej2025-covid-gini` (GPL-3.0; 1 `.do`, 1 `.dta`, 1 `.xlsx`),
  `stellenbosch-capital-flow-management` (GPL-3.0; 2 `.do`, 4 `.dta`),
  `thomas-u-grund-football-pass-network` (MIT; 4 `.do`, 106 CSV,
  `data/README.txt`).
- **Additional replication packages:** `ilyamorozov-twitch-replication`
  (GPL-3.0; 16 `.do`, 1 `.dta`, 7 CSV, 14 `.xlsx`, 11 PDF, claim TXT),
  `jakeorchard-cds-public` (GPL-3.0; 20 `.do`, 2 `.dta`, 2 `.xlsx`),
  `ibragimov-qsbs2025-formd-replication` (MIT; 2 `.do`, 30 CSV, 1 `.json`,
  1 `.xlsx`), `erdeyl-short-term-mobility-cultural-trade` (MIT; 70 `.do`,
  70 CSV, 109 logs, 1 `.dta`, 10 `.json`, 2 PDF, 2 `.xlsx`),
  `eyimfor-misconduct-synergies-replication` (MIT; 86 `.do`, 2 `.dta`,
  exhibit JSON/TXT manifests, 1 CSV), and `murabus-clientelism-data`
  (GPL-3.0; 1 `.dta`, 1 CSV, 1 `.do`, codebook PDF).

This batch added 26 projects, 2972 files (~508 MB), 121 `.dta` datasets, 633
`.do` scripts, 427 `.ado` files, 42 `.mata` sources, 8 `.mlib` binaries, 13
`.json`, 109 CSV, 19 `.xlsx`, 14 PDF, 109 logs, and 9 TXT files. After this
batch the corpus contains 266 projects, 747 `.mata` files, 117 `.mlib`
binaries, 941 `.dta` datasets, 2870 `.do` scripts, 2377 `.ado` files, 50
`.json`, and 219 `.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch11.R` run and pass for:

- **115 supported bundled `.dta` fixtures:** `reifjulian` (4), `KMDR` (7),
  `Mongey-Pilossoph-Weinberg` (17), `real-time-inequality` (1),
  `insidedebt` (3), `recovering-nuts3-hlfs` (1), `jae-seatbelt` (4),
  `pregnancy-loss-job-market` (26), `martindohmen` (35 supported of 41),
  `JunLee-JPE` (5), `PEJ2025_Covid_Gini` (1), `Capital-Flow-Management` (4),
  `TwitchReplication` (1), `CDS-Public` (2), `cultural-trade` (1),
  `misconduct-synergies` (2), and `clientelism_data` (1), compared via
  `haven` for values, storage types, extended missing tags, labels, and
  formats.
- **Repository output ground truths:** parsed PDF tables/READMEs from
  `reifjulian`, `KMDR`, `Mongey-Pilossoph-Weinberg`, `rio-safe-space`,
  `insidedebt`, `marijuana` manuscript, `martindohmen`, and `clientelism`
  codebook; CSV tables from `KMDR`, `Mongey-Pilossoph-Weinberg`,
  `real-time-inequality`, `pregnancy-loss-job-market`, `martindohmen`,
  `adContent`, `football-pass-network`, `TwitchReplication`, `cultural-trade`,
  `misconduct-synergies`, and `clientelism`; contrast/result summaries from
  `edksmith-food-waste-erl`; codebook/table text from `worldbank-rio-safe-space`;
  workbook archives from every project with `.xlsx` outputs; and JSON exhibit/
  metadata manifests from `pregnancy-loss-job-market`, `ibragimov`, and
  `misconduct-synergies`.

Legacy fixture note:

- **Six Martin Dohmen `.dta` files** (`ipehd_1821_area.dta`,
  `ipehd_1821_pop.dta`, `ipehd_1878_income_tax.dta`,
  `ipehd_1878_pop_demo.dta`, `ipehd_1878_wag_tax.dta`, and
  `Landesgrenzen_daten.dta`) use Stata 118 containers with untagged legacy
  string bytes. `haven` reads them, while Dodo's DTA decoder rejects their
  invalid UTF-8 records; they remain preserved as fixtures and are explicitly
  checked in the batch11 suite.

Blocked runtime tests (skipped and tracked here):

- **Batch11 research repositories:** the 26 imported projects need full
  ado/package/estimation runtime, external R/Python/Stata workflows, or
  repository-specific drivers. Their supported `.dta`, CSV, XLSX, JSON, log,
  TXT, and PDF outputs are preserved and verified as ground truth above.

### 17. More replication packages and output tables (2026-12-24, batch 12)

Imported seven more licensed Stata replication projects with substantial
repository-provided outputs (no implementation features were added in this
import; licenses and commits are recorded in each project's
`DODO_PROVENANCE.md`):

- `pachadotdev-tradepolicy` (CC-BY-4.0; 14 `.do`, 30 `.dta`, 5 logs, 1 CSV,
  1 TXT table, 1 `.json`, 1 PDF, 6 `.xls`), `jamesbland-ktz2025comment` (MIT;
  1 `.do`, 3 `.dta`, 1 `.xlsx`, 1 PDF, README TXT),
  `kuochh-csl-loc-replication` (MIT; 9 `.do`, 44 CSV result tables, paper
  PDF), `pengzhenli-tfsc2019-replication` (MIT; 3 `.do`, 2 `.dta`, 4 CSV,
  2 logs, table2 TXT), `nathumbehav-25073099-replication` (GPL-3.0; 6 `.do`,
  5 `.xlsx`, 4 query TXT files), `subashsp-elite-capture-replication`
  (GPL-3.0; 2 `.do`, 1 `.dta`), and `androdri-hbp-wealthgradient` (GPL-3.0;
  6 `.do`, 1 `.dta`).

This batch added 7 projects, 277 files (~354 MB), 37 `.dta` datasets, 41
`.do` scripts, 49 CSV, 6 `.xlsx`, 3 PDF, 1 `.json`, 7 logs, 7 TXT files, and
6 `.xls` files. After this batch the corpus contains 273 projects, 747 `.mata`
files, 117 `.mlib` binaries, 978 `.dta` datasets, 2911 `.do` scripts, 2377
`.ado` files, 51 `.json`, and 219 `.smcl` files.

New tests in `tests/r/testthat/test-stata-enriched-batch12.R` run and pass for:

- **All 37 bundled `.dta` fixtures:** `pachadotdev-tradepolicy` (30),
  `jamesbland-ktz2025comment` (3), `pengzhenli-tfsc2019-replication` (2),
  `subashsp-elite-capture-replication` (1), and `androdri-hbp-wealthgradient`
  (1), compared via `haven` for values, storage types, extended missing tags,
  labels, and formats.
- **Repository output ground truths:** parsed TXT/CSV/log/JSON results from
  `pachadotdev-tradepolicy`, table TXT/log results from
  `pengzhenli-tfsc2019-replication`, CSV result rows from
  `kuochh-csl-loc-replication`, workbook archives from
  `jamesbland-ktz2025comment` and `nathumbehav-25073099-replication`, dataset
  dimensions/names from `jamesbland`, `subashsp`, and `androdri`, and PDF
  README/paper/codebook text from `pachadotdev-tradepolicy`,
  `jamesbland-ktz2025comment`, and `kuochh-csl-loc-replication`.

Blocked runtime tests (skipped and tracked here):

- **Batch12 research repositories:** the seven imported projects need full
  ado/package/estimation runtime or external R/Python/Stata workflows. Their
  bundled `.dta`, CSV, XLSX, XLS, JSON, log, TXT, and PDF outputs are preserved
  and verified as ground truth above.

### 18. More replication packages and output fixtures (2026-12-24, batch 13)

Imported fourteen more licensed Stata projects with bundled data and
repository-provided outputs (no implementation features were added in this
import; licenses and commits are recorded in each project's
`DODO_PROVENANCE.md`):

- `ana-rekovets-income-inequality-decomposition` (1 `.do`, 2 PDF, log/TXT),
  `anthonywray-lifetime-child-health` (58 `.do`, 2 `.dta`, 237 CSV, 2 `.xlsx`,
  1 `.xls`, 1 TXT), `b0ydt-winter-is-coming-replication` (2 `.do`, 1 `.dta`),
  `jharke-covid19-prosociality` (9 `.do`, 2 `.dta`, 1 JSON, 1 TXT),
  `kateschneider-malawi-diet-quality-shared-meals` (1 `.do`, 2 `.dta`, 1 `.xlsx`),
  `msantos8-repeated-measures` (1 `.do`, 1 `.dta`), `msantos8-years-lost`
  (1 `.do`, 1 `.dta`), `opportunityinsights-differential-privacy` (3 `.do`,
  3 `.dta`, 1 PDF), `quemeb-tutoring-effectiveness-study` (1 `.do`, 3 CSV),
  `samuele-scaglioni-when-banks-leave` (23 `.do`, 5 CSV, 1 TXT),
  `silvia-mov-paraguay-exports-industrial-policy` (8 `.do`, 15 CSV, 15 `.xlsx`,
  3 TXT), `souleymanefaye-global-offshore-wealth-2001-2021` (17 `.do`,
  11 `.dta`, 21 CSV, 22 `.xlsx`, 1 `.xls`, 7 TXT), `ipollert-wwtl` (2 `.do`,
  1 PDF, 1 TXT), and `frtous-distributional-house-price-cycles` (19 `.do`,
  6 CSV).

This batch added 14 projects, 1017 files, 23 `.dta` datasets, 146 `.do`
scripts, 84 `.ado` files, 287 CSV, 40 `.xlsx`, 2 `.xls`, 4 PDF, 15 TXT, 1 JSON,
and 32 `.tex` files.

New tests in `tests/r/testthat/test-stata-enriched-batch13.R` run and pass for:

- **22 supported bundled `.dta` fixtures**, plus one `jharke` `.dta` with strL
  long strings preserved and readable via `haven` but rejected by Dodo.
- **Repository output ground truths:** TXT/CSV/TeX/XLSX/JSON/PDF result tables,
  logs, workbooks, metadata, and codebooks parsed directly from the imported
  projects.

Blocked runtime tests (skipped and tracked here):

- **Batch13 research repositories:** the fourteen imported projects need full
  ado/package/estimation runtime or external R/Python/Stata workflows. Their
  bundled `.dta`, CSV, XLSX, XLS, JSON, log, TXT, and PDF outputs are preserved
  and verified as ground truth above.

### 19. More replication packages and repository outputs (2026-12-24, batch 14)

Imported eighteen more licensed Stata replication projects with repository-
provided datasets, result tables, logs, workbooks, PDFs, and metadata (no
implementation features were added in this import; licenses and commits are
recorded in each project's `DODO_PROVENANCE.md`):

- `johannesskunz-assessing-quality-public-services` (23 `.do`, 1 `.dta`,
  5 `.tex`, 8 `.png`), `mengsong-wfh-flfp-replication` (56 `.do`, 9 CSV),
  `dr-ahmed-dao-delegation-replication` (4 `.do`, 3 CSV, 5 `.rtf`, 1 TXT),
  `dreddiemahembe-structural-gravity-ppml` (1 `.do`, 1 `.dta`, 1 `.xlsx`,
  1 log, 1 TXT, 1 PDF), `rkmccord-drc-electricity-hcfs` (1 `.do`, 3 `.Rmd`,
  2 PDF), `pierrebachas-informality-taxes-redistribution` (73 `.do`,
  7 `.dta`, 3 CSV, 9 `.xlsx`, 2 `.xls`, 2 PDF),
  `johannesskunz-intergenerational-language-proficiency` (13 `.do`,
  2 `.dta`, 4 `.tex`, 1 TXT, 4 PDF), `murabus-medit-politics-article`
  (2 `.do`, 2 `.dta`), `murabus-religion-data` (1 `.do`, 2 `.dta`),
  `jonasstl-food-sources` (30 `.do`, 21 `.dta`),
  `man-fern-bhalotra-bmj-replication` (7 `.do`, 6 TXT, 6 `.tex`),
  `briac-financial-literacy-wealth-replication` (1 `.do`, 1 PDF, 1 TXT),
  `bonorinoa-water-scarcity-replication` (38 `.do`, 46 `.ado`, 1 `.dta`,
  26 `.tex`, 2 CSV, 1 JSON, 13 PDF), `hollina-duke-replication` (32 `.do`,
  13 `.ado`, 38 `.tex`, 3 TXT, 99 PDF), `cmakridis-crypto-airdrops` (1 `.do`,
  3 CSV), `panosni-ectd-replication` (4 `.do`, 1 `.tex`, 7 `.gph`),
  `hchulkim-malaria-urban-china-eer` (1 `.do`, 10 `.tex`, 2 PDF), and
  `bruno-veltri-public-appeals-replication` (21 `.do`, 1 TXT, 3 `.md`).

This batch added 18 projects, 1008 files, 37 `.dta` datasets, 309 `.do`
scripts, 59 `.ado` files, 20 CSV, 10 `.xlsx`, 2 `.xls`, 126 PDF, 1 log, 15 TXT,
2 JSON, and 90 `.tex` files. After this batch the corpus contains 305 projects,
1038 `.dta` datasets, 3366 `.do` scripts, 2520 `.ado` files, 1572 CSV, 290
`.xlsx`, 444 PDF, 454 TXT, 54 `.json`, and 120 `.xls` files.

New tests in `tests/r/testthat/test-stata-enriched-batch14.R` run and pass for:

- **32 supported bundled `.dta` fixtures:** `dreddiemahembe` (1), `pierrebachas`
  (7), `intergenerational-language-proficiency` (1 supported), `murabus`
  politics/religion (4), `jonasstl` (18 supported), and `bonorinoa` (1),
  compared via `haven` for values, storage types, extended missing tags,
  labels, and formats.
- **Repository output ground truths:** parsed TeX tables from
  `assessing-quality`, `intergenerational-language-proficiency`, `man-fern`,
  `bonorinoa`, `hollina`, `panosni`, and `hchulkim`; TXT/CSV/RTF/log/JSON
  results from `dr-ahmed`, `mengsong`, `dreddiemahembe`, `assess-quality`,
  `bonorinoa`, `hollina`, `cmakridis`, `bruno`, and `jonasstl`; workbook
  archives from `dreddiemahembe` and `pierrebachas`; and PDF paper/README
  extraction from `briac`, `dreddiemahembe`, `pierrebachas`, `bonorinoa`, and
  `hchulkim`.

Legacy fixture note:

- **Five batch14 `.dta` files** are preserved and readable via `haven` but
  rejected by Dodo's decoder: `maindata.dta` uses strL long strings, while
  `LSAC_main_LD_ASJP.dta`, `cntrylvldata.dta`, `tableS3.dta`, and
  `timetrends.dta` contain untagged legacy value-label/characteristic bytes.
  They remain preserved as fixtures and are explicitly checked in the batch14
  suite.

Blocked runtime tests (skipped and tracked here):

- **Batch14 research repositories:** the eighteen imported projects need full
  ado/package/estimation runtime, external R/Python/Stata workflows, or
  restricted-data access. Their supported `.dta`, CSV, XLSX, XLS, JSON, log,
  TXT, RTF, TeX, and PDF outputs are preserved and verified as ground truth
  above.

### 20. More replication packages, outputs, and package sources (2026-12-24, batch 15)

Imported ten more licensed Stata projects with bundled data, result tables,
workbooks, PDFs, and package sources (no implementation features were added in
this import; licenses and commits are recorded in each project's
`DODO_PROVENANCE.md`):

- `atar-hub-taxcomplexity` (MIT; 3 `.do`, 3 `.dta`, 1 `.xlsx`),
  `johannesskunz-supply-of-foreign-talent` (MIT; 18 `.do`, 1 `.dta`, 3 zipped
  `.dta` inputs), `lfsanche-count-on-me` (Apache-2.0; 8 `.dta`, 3 CSV, 7 `.tex`,
  1 TXT), `quarcs-lab-mendez2020-convergence-clubs` (MIT; 1 `.do`, 3 `.dta`,
  4 CSV, 2 PDF, 3 TXT), `uchekabuoh-bitcoin-monetary-policy` (MIT; 1 `.do`,
  1 `.dta`, 5 CSV, 1 `.json`, 1 `.tex`, 21 PDF),
  `plusssamiya-tariff-did-trade` (MIT; 7 `.do`, 2 CSV, 1 PDF),
  `febriady-kvpara-replication` (MIT; 1 `.ado`, 1 `.sthlp`, 1 PDF),
  `ce-legend-stata-panel-playbook` (MIT; 1 `.do`, 1 CSV, 6 `.md`),
  `michaelkotrous-form477-panels` (MIT; 22 `.do`), and
  `enricopfeifer-caregiving-transitions-uk` (MIT; 10 `.do`).

This batch added 10 projects, 257 files, 16 `.dta` datasets, 63 `.do` scripts,
1 `.ado` file, 15 CSV, 1 `.xlsx`, 25 PDF, 5 TXT, 1 JSON, and 8 `.tex` files.
After this batch the corpus contains 315 projects, 21,975 files, 1054 `.dta`
datasets, 3429 `.do` scripts, 2521 `.ado` files, 1587 CSV, 291 `.xlsx`, 469
PDF, 459 TXT, 55 `.json`, and 120 `.xls` files.

New tests in `tests/r/testthat/test-stata-enriched-batch15.R` run and pass for:

- **12 supported bundled `.dta` fixtures:** `atar-hub-taxcomplexity` (3),
  `johannesskunz-supply-of-foreign-talent` (1), `lfsanche-count-on-me` (4
  supported of 8), `quarcs-lab-mendez2020-convergence-clubs` (3), and
  `uchekabuoh-bitcoin-monetary-policy` (1), compared via `haven` for values,
  storage types, extended missing tags, labels, and formats.
- **Repository output ground truths:** TeX/CSV/JSON tables and descriptive
  results from `lfsanche-count-on-me`, `uchekabuoh-bitcoin-monetary-policy`,
  `quarcs-lab-mendez2020-convergence-clubs`, `atar-hub-taxcomplexity`, and
  `plusssamiya-tariff-did-trade`; workbook archives from
  `atar-hub-taxcomplexity`; package `.ado`/`.sthlp` sources and READMEs from
  `febriady-kvpara-replication`; sample CSV/report outputs from
  `ce-legend-stata-panel-playbook`; script/README inventories from
  `michaelkotrous-form477-panels` and `enricopfeifer-caregiving-transitions-uk`;
  and PDF paper/documentation text from `quarcs-lab`, `plusssamiya`,
  `febriady-kvpara-replication`, and `uchekabuoh-bitcoin-monetary-policy`.

Legacy fixture note:

- **Four `lfsanche-count-on-me` `.dta` files** (`ARTICLES_UPDATED.dta`,
  `FINAL_SAMPLE_UPDATED.dta`, `ARTICLES.dta`, and `FINAL_SAMPLE.dta`) use strL
  long strings. They are preserved and readable via `haven`, while Dodo's DTA
  decoder rejects them; they remain preserved as fixtures and are explicitly
  checked in the batch15 suite.

Blocked runtime tests (skipped and tracked here):

- **Batch15 research repositories:** the ten imported projects need full
  ado/package/estimation runtime, external R/Python/Stata workflows, or
  restricted-data access. Their supported `.dta`, CSV, XLSX, JSON, TeX, TXT,
  and PDF outputs are preserved and verified as ground truth above.

### 21. More replication packages, datasets, and package sources (2026-12-24, batch 16)

Imported fifteen more licensed Stata projects with bundled datasets, result
tables, workbooks, PDFs, package sources, and replication scripts (no
implementation features were added in this import; licenses and commits are
recorded in each project's `DODO_PROVENANCE.md`):

- `stata-club-sharing-center` (MIT; 92 `.dta`, 29 `.do`, 2 `.ado`, 3 `.xls`,
  2 PDF, 9 TXT, 2 JSON, 2 logs), `richard-lwc-belief-overreaction` (MIT;
  1 `.dta`, 4 `.do`, 16 CSV, 3 PDF, 5 TXT),
  `reblocke-hickams-dictum` (MIT; 1 `.do`, 1 CSV, 3 `.xlsx`, 1 TXT),
  `dassangita-dynamic-panel-data-analysis` (MIT; 1 `.dta`, 1 `.do`),
  `deva-dharshini-pay-equity-analysis` (MIT; 1 `.do`, 1 `.xlsx`, 1 log),
  `johannesskunz-arerecessions-bad-for-loneliness` (MIT; 8 `.do`),
  `mariakwis-telemedicine-prescribing-quality` (MIT; 9 `.do`),
  `da-deg-covid-integration-demographic-research` (MIT; 13 `.do`),
  `prats-china-emergency-lending-cds` (MIT; 1 `.do`, 5 CSV, 1 TXT),
  `exeterhems-hums-responsiveness` (MIT; 5 `.do`), `tessam30-fad`
  (Apache-2.0; 2 `.do`, 2 TXT), `hhsievertsen-speccurve` (MIT; 1 `.do`),
  `shoaibibrahimm-impact-evaluation-via-stata` (MIT; 1 `.do`, 1 PDF),
  `leotaby-mandatory-monitoring-credit-risk` (MIT; 2 `.do`, 2 TXT), and
  `alexiakarain-asm-child-outcomes` (MIT; 1 `.do`, 1 `.sps`).

This batch added 15 projects, 381 files, 94 `.dta` datasets, 79 `.do` scripts,
2 `.ado` files, 22 CSV, 4 `.xlsx`, 3 `.xls`, 6 PDF, 20 TXT, 2 JSON, and 3 logs.
After this batch the corpus contains 330 projects, 22,371 files, 1148 `.dta`
datasets, 3508 `.do` scripts, 2523 `.ado` files, 1609 CSV, 295 `.xlsx`, 123
`.xls`, 475 PDF, 479 TXT, 57 `.json`, and 432 `.tex` files.

New tests in `tests/r/testthat/test-stata-enriched-batch16.R` run and pass for:

- **89 supported bundled `.dta` fixtures:** `stata-club-sharing-center` (87
  supported of 92), `richard-lwc-belief-overreaction` (1), and
  `dassangita-dynamic-panel-data-analysis` (1), compared via `haven` for
  values, storage types, extended missing tags, labels, and formats.
- **Repository output ground truths:** TeX/CSV/XLSX/JSON/TXT/SMCL/log/ADO/PDF
  tables, descriptive results, data dictionaries, package sources, and README
  content parsed directly from all fifteen imported projects.

Legacy fixture note:

- **Five `stata-club-sharing-center` `.dta` files** under `article/` use strL
  long strings (`中文停用词表.dta`, `哈工大停用词表.dta`,
  `四川大学机器智能实验室停用词库.dta`, `爬虫俱乐部停用词表.dta`, and
  `百度停用词表.dta`). They are preserved and readable via `haven`, while
  Dodo's DTA decoder rejects them; they remain preserved as fixtures and are
  explicitly checked in the batch16 suite.

Blocked runtime tests (skipped and tracked here):

- **Batch16 research repositories:** the fifteen imported projects need full
  ado/package/estimation runtime, external R/Python/Stata workflows, or
  restricted-data access. Their supported `.dta`, CSV, XLSX, XLS, JSON, TXT,
  SMCL, log, ADO, and PDF outputs are preserved and verified as ground truth
  above.

### 22. More Stata packages, fixtures, and replication code (2026-12-24, batch 17)

Imported seventeen more licensed Stata projects with bundled datasets, Stata
package sources, replication scripts, CSV fixtures, and research outputs (no
implementation features were added in this import; licenses and commits are
recorded in each project's `DODO_PROVENANCE.md`). Candidates already present
under older corpus IDs (`coefplot`, `kmatch`, `survsim`, `cic`, `ivcrc`,
`did_stepwise`, and `ivreghdfe`) were deduplicated to their existing entries:

- `reifjulian-regsave` (MIT; 49 `.dta` test fixtures, 2 `.ado`, 2 `.hlp`,
  1 `.do`), `cid-harvard-ecomplexity` (MIT; 22 `.ado`, 2 `.sthlp`, 3 `.pkg`),
  `ocbe-uio-deaths-potentially-averted` (GPL-3.0; 15 `.do`, 10 `.ado`, 1 TXT),
  `myroslavpidkuyko-cex-dictionary` (GPL-3.0; 17 `.do`),
  `paulbousquet-smoothlp` (MIT; 2 `.ado`, 1 CSV),
  `stata-club-cnmapsearch` (MIT; 1 `.ado`, 1 `.sthlp`, 1 `.pkg`),
  `sseconomics-stata-economics-masterclass` (MIT; 5 `.do`, 3 CSV),
  `opensdp-cleaning-raw-data-stata` (MIT; 1 `.do`, 1 TXT, 1 LFS-pointer `.dta`),
  `fbittmann-statabook` (GPL-3.0; 8 `.do`), `reowen-stata` (MIT; 18 `.do`),
  `kabante-phlcustomsopendata` (MIT; 2 `.do`),
  `mrawle-delirium-vomri-insight46` (GPL-3.0; 1 `.do`),
  `xiaochenphd-trajectory-rtms` (GPL-3.0; 1 `.do`, 3 `.Rmd`),
  `amarder-stata-tutorial` (MIT; 1 `.do`, 2 `.md`),
  `mb4468-bartik-intro` (MIT; 1 `.do`),
  `damiancclarke-mcpanel` (GPL-3.0; 1 `.ado`, 1 `.sthlp`), and
  `kfinlay-stata-tools` (MIT; 5 `.ado`).

This batch added 17 projects, 262 files, 50 `.dta` files, 71 `.do` scripts,
43 `.ado` files, 4 `.sthlp`, 4 CSV, and 2 TXT files. After this batch the corpus
contains 347 projects, 22,650 files, 1198 `.dta`, 3579 `.do`, 2566 `.ado`,
1613 CSV, 295 `.xlsx`, 123 `.xls`, 475 PDF, 481 TXT, 57 `.json`, 432 `.tex`,
and 1644 `.sthlp` files.

New tests in `tests/r/testthat/test-stata-enriched-batch17.R` run and pass for:

- **48 supported `reifjulian-regsave` `.dta` fixtures**, plus one `bigreturns.dta`
  with strL long strings preserved/readable via `haven` but rejected by Dodo.
- **Repository output and package ground truths:** README/package/script/TXT/
  CSV/LOG assertions across all seventeen imported projects, including
  `regsave` fixture dimensions, `ecomplexity` ado/help, CEX dictionary scripts,
  `survsim`-adjacent package examples, SmoothLP data, masterclass CSV fixtures,
  OpenSDP's LFS-pointer fixture, and package/source headers for the Stata
  modules.

Legacy fixture note:

- **`reifjulian-regsave/test/compare/bigreturns.dta`** uses strL long strings;
  preserved and readable via `haven`, rejected by Dodo.
- **`opensdp-cleaning-raw-data-stata/data/raw/TEST_2006_2010.dta`** is an
  un-smudged Git LFS pointer (`version https://git-lfs.github.com/spec/v1`),
  preserved as a repository fixture and explicitly checked as such.

Blocked runtime tests (skipped and tracked here):

- **Batch17 research repositories:** the seventeen imported projects need full
  ado/package/estimation runtime, Julia/Python/R interoperability, or external
  Stata workflows; their bundled `.dta`, `.ado`, `.sthlp`, `.hlp`, `.pkg`, CSV,
  TXT, and log fixtures are preserved and verified as ground truth above.


### 23. More Stata econometric packages, replications, and utilities (2026-12-24, batch 18)

Added 37 more licensed Stata projects to the corpus:

- `theraciborskis-cea` (AGPL-3.0; 17 `.ado`, 8 `.sthlp`, 2 `.dta`, `.pkg`),
  `sourceheor-htasurv` (AGPL-3.0; 8 `.ado`, 3 `.sthlp`, 2 `.do`, `.pkg`),
  `mdroste-stata-pylearn` (MIT; 7 `.ado`, 6 `.sthlp`, images),
  `lsys-stata-utils` (MIT; 16 `.ado`, 1 TXT),
  `lsgs-redcap-api-and-stata` (MIT; 11 `.do`, 2 `.ado`, REDCap XML),
  `ponzanomarta-wqsreg` (AGPL-3.0; `.dta`, `.ado`, `.sthlp`, `.pkg`),
  `damiancclarke-panelEvent` (AGPL-3.0; `.dta`, 3 `.ado`, `.sthlp`),
  `anddis-med4way` (AGPL-3.0; 3 `.dta`, 3 `.ado`, `.sthlp`),
  `monicaaa-regression-course-stata` (MIT; 11 `.do`, `.dta`),
  `aliye-nezhad-nordic-gdp-health-panel-stata` (MIT; `.dta`, `.xlsx`, 4 TXT, `.do`),
  `ryanedmundkessler-simultaneous-confidence-bands` (MIT; 3 `.do`, `.ado`,
  `.sthlp`, PDF, 3 `.log`), `isapollnik-stattotex` (MIT; `.ado`, `.sthlp`,
  `.do`, 2 `.tex`, PDF, TXT), `avila-mat2tex` (MIT; `.ado`, `.sthlp`, `.do`,
  `.tex`), `econcz-stata-etsauto` (MIT; 2 `.ado`, `.sthlp`, `.do`),
  `econcz-stata-xtetsu` (MIT; `.ado`, `.sthlp`, `.do`),
  `econcz-stata-tmpinvi` (MIT; `.ado`, `.sthlp`, `.do`),
  `damiancclarke-eventdd` (AGPL-3.0; 2 `.ado`, `.sthlp`, 2 PDF),
  `borusyak-did-imputation` (AGPL-3.0; 2 `.ado`, 2 `.sthlp`, `.do`),
  `danielegirardi-lpdid` (AGPL-3.0; 6 `.do`, 2 R example files),
  `lfkrebs-stata-cookbook` (MIT; 7 `.do`), `azaelmateo-enoe-enoe-n`
  (AGPL-3.0; 3 `.do`), `azev77-compare-did-estimators` (MIT; 3 `.do`),
  `lsun20-eventstudyinteract` (MIT; `.ado`, `.sthlp`, `.do`),
  `snake111679-didint-stata` (MIT; `.ado`, `.sthlp`, `.pkg`, BibTeX),
  `jonugos-gender-sickness-gap-portugal` (MIT; `.do`, Python, JSON, TXT),
  `robelalemu01-iodized-salt-ethiopia` (MIT; 2 `.do`, 2 R scripts),
  `sanjaybasu-nhanesml` (MIT; `.do`, R script),
  `jia792905831-digital-transformation-carbon-asset-value` (MIT; `.do`),
  `jsemprini-cancerscreening-covid-brfss` (CC0-1.0; `.do`),
  `emaakter-quality-anc-bdhs` (MIT; `.do`),
  `dimitritchakounte-stata-do-file` (MIT; `.do` under `.github/workflows`),
  `tchiofoubruel-prog-survey-data-analysis` (MIT; `.do`),
  `harryspooner123-compulsory-voting-dissertation` (MIT; `.do`),
  `beatarefada-climate-opinion-stata` (MIT; `.do`),
  `chad-fisher-stata-do-files` (MIT; 2 `.do`),
  `vasscodes-plfs-2017-18` (MIT; `.do`), and
  `tesyeshi-technical-efficiency-stata` (MIT; `.do`, docs).

This batch added 37 projects, 415 files, 9 `.dta` fixtures, 69 `.do` scripts,
70 `.ado` files, 31 `.sthlp`, 1 `.xlsx`, 4 PDF, 6 TXT, 1 `.json`, 1 `.tex`,
and 3 `.log` files. After this batch the corpus contains 384 projects,
23,065 files, 1207 `.dta`, 3648 `.do`, 2636 `.ado`, 1613 CSV, 296 `.xlsx`,
123 `.xls`, 479 PDF, 488 TXT, 58 `.json`, 435 `.tex`, 1675 `.sthlp`, and
231 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch18.R` run and pass for:

- **All 9 bundled `.dta` fixtures** across `theraciborskis-cea`,
  `ponzanomarta-wqsreg`, `damiancclarke-panelEvent`, `anddis-med4way`,
  `monicaaa-regression-course-stata`, and
  `aliye-nezhad-nordic-gdp-health-panel-stata` round-trip through Dodo and
  match `haven`/ReadStat exactly.
- **Repository ground truths:** READMEs, `.ado`/`.sthlp` package headers,
  example `.do` scripts, aliye's Stata log tables and workbook, ryanedmundkessler's
  Stata 15.1 logs, stattotex/mat2tex TeX outputs, and script/package fixtures
  across all 37 imported projects.

Blocked runtime work (tracked here):

- **Batch18 research/package repositories:** the imported projects require
  full Stata estimation/package runtime, Python/R interoperability, or external
  datasets; their bundled `.dta`, `.ado`, `.sthlp`, `.do`, TeX, logs, and
  workbooks are preserved and verified as ground truth above.

### 24. More Stata packages, teaching repositories, and datasets (2026-12-24, batch 19)

Added 37 more licensed Stata projects to the corpus:

- `aahrens1-ddml` (MIT; 4 `.dta`, 13 `.do`, 18 `.ado`, 40 `.sthlp`, 3 CSV,
  10 `.log`), `aahrens1-pystacked` (MIT; `.dta`, 4 `.do`, 7 `.ado`,
  `.sthlp`, CSV, 8 TXT, `.log`),
  `adamrossnelson-stataquickreference` (MIT; 8 `.dta`, 23 `.do`, 2 `.ado`,
  `.sthlp`, 5 CSV, `.xlsx`, 6 PDF), `agrogan1-stata` (GPL-3.0; `.dta`, `.do`,
  3 `.ado`, 2 `.sthlp`, CSV, 4 PDF, JSON), `arlionn-lianxh` (MIT; `.do`, `.ado`,
  2 `.sthlp`), `asjadnaqvi-stata-geoboundary` (MIT; `.dta`, `.ado`, `.sthlp`),
  `asjadnaqvi-stata-ridgeline` (MIT; 4 `.dta`, 2 `.ado`, 2 `.sthlp`),
  `asjadnaqvi-stata-schemepack` (MIT; `.dta`, `.do`, `.sthlp`),
  `asjadnaqvi-stata-spider` (MIT; 2 `.dta`, `.ado`, `.sthlp`),
  `cbgoodman-countyfips` (MIT; 2 `.ado`, `.sthlp`),
  `centeronbudget-getcensus` (MIT; 5 `.do`, 6 `.ado`, 2 `.sthlp`, 2 `.xlsx`,
  JSON), `fahad-mirza-sparkta-stata` (MIT; 17 `.do`, 22 `.ado`, `.sthlp`,
  3 PDF, TXT, 4 JSON), `fanwangecon-stata4econ` (MIT; 23 `.do`, 29 PDF,
  14 `.tex`), `fishball0703-empiricalwiki` (MIT; 5 `.do`, 2 TXT, 13 JSON),
  `friosavila-stataviz` (MIT; 5 `.dta`, 7 `.do`, 13 `.ado`, 7 `.sthlp`,
  6 TXT), `gerhardkling-datasciencestata` (MIT; `.dta`, 20 `.do`, 2 CSV),
  `graykimbrough-uncluttered-stata-graphs` (MIT; `.dta`, `.do`),
  `gvegayon-parallel` (MIT; `.dta`, 31 `.do`, 23 `.ado`, 5 `.sthlp`, 7 PDF,
  6 TXT, 51 `.tex`), `hollina-event-study-graphs` (MIT; `.dta`, 3 `.do`, PDF),
  `jngod2011-stata-for-econometrics` (MIT; 12 `.do`, 6 PDF),
  `kkranker-dtalink` (MIT; 2 `.do`, `.ado`, `.sthlp`, PDF, TXT, `.log`),
  `korenmiklos-here` (MIT; `.ado`), `kosukeimai-qss-stata` (GPL-3.0; 62 `.dta`,
  8 `.do`, CSV, 87 TXT), `matthieugomez-bytwoway` (MIT; `.ado`, TXT),
  `matthieugomez-regife` (MIT; 3 `.dta`, 3 `.do`, 3 `.ado`, `.sthlp`, 2 CSV,
  TXT), `matthieugomez-sumup` (MIT; 2 `.ado`, `.sthlp`, TXT),
  `mattmasten-regsensitivity` (MIT; `.dta`, `.do`, 8 `.ado`, 5 `.sthlp`,
  PDF, TXT), `mdroste-stata-regressby` (MIT; `.ado`, `.sthlp`),
  `pedrohcgs-csdid-stata` (MIT; 16 `.dta`, 301 `.do`, 26 `.ado`, 24 `.sthlp`,
  1729 CSV, PDF, 36 TXT, 340 JSON), `pwya-staggered-did` (MIT; 26 `.do`,
  2 `.ado`, `.sthlp`, 18 CSV, 3 TXT, `.log`),
  `shngli-stata-econometrics` (GPL-3.0; 13 `.dta`, 10 `.do`, `.xlsx`,
  5 `.xls`, 8 PDF, 6 TXT, 10 `.log`),
  `shutterzor-statatutorialappendixdata` (GPL-3.0; 8 `.dta`, 2 `.xls`,
  2 PDF, 19 TXT), `unicef-drp-unicefdata` (MIT; 27 `.do`, 50 `.ado`,
  7 `.sthlp`, 25 CSV, PDF, 9 TXT, 7 JSON),
  `wenddymacro-stata-causality-handbook-zh` (GPL-3.0; 15 `.do`, 7 PDF),
  `wschpero-statapush` (MIT; 3 `.ado`, `.sthlp`, TXT),
  `wschpero-statastates` (MIT; 2 `.ado`, `.sthlp`, TXT), and
  `wsf921109-stata-prov-map` (GPL-3.0; 22 `.dta`, `.do`, 4 CSV).

This batch added 37 projects, 6914 files, 156 `.dta` fixtures, 561 `.do`
scripts, 201 `.ado` files, 110 `.sthlp`, 1791 CSV, 4 `.xlsx`, 7 `.xls`,
77 PDF, 190 TXT, 366 JSON, 65 `.tex`, and 23 `.log` files. After this batch
the corpus contains 421 projects, 29,979 files, 1363 `.dta`, 4209 `.do`,
2837 `.ado`, 3404 CSV, 300 `.xlsx`, 130 `.xls`, 556 PDF, 678 TXT, 424 `.json`,
500 `.tex`, 1785 `.sthlp`, and 254 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch19.R` run and pass for:

- **154 supported bundled `.dta` fixtures** across all 37 batch19 repositories
  round-trip through Dodo and match `haven`/ReadStat exactly.
- **Two documented unsupported fixtures:** `asjadnaqvi-stata-ridgeline`'s
  `data/rescale_test.dta` (invalid encoding in characteristic value) and
  `kosukeimai-qss-stata`'s `DISCOVERY/constitutions.dta` (strL long strings)
  are preserved, readable via `haven`, and explicitly rejected by Dodo with
  the expected errors.
- **Repository ground truths:** README/ado/help/script assertions across all
  37 imported projects, representative dataset shapes, and XLSX workbook
  checks for `adamrossnelson-stataquickreference` and
  `centeronbudget-getcensus`.

Legacy fixture notes:

- **`asjadnaqvi-stata-ridgeline/files/data/rescale_test.dta`**: characteristic
  section contains invalid encodings; preserved for reader-robustness work.
- **`kosukeimai-qss-stata/files/DISCOVERY/constitutions.dta`**: uses strL
  strings; preserved and readable via `haven`, rejected by Dodo.

Blocked runtime work (tracked here):

- **Batch19 research/package repositories:** the imported projects require
  full Stata estimation/package runtime, Python/Java interoperability (e.g.
  `pystacked`, `sparkta`), or external datasets; their bundled `.dta`, `.ado`,
  `.sthlp`, `.do`, schemes, logs, PDFs, and workbooks are preserved and
  verified as ground truth above.

### 25. More Stata packages, network analysis suites, and simulation datasets (2026-12-24, batch 20)

Added 57 more licensed Stata projects to the corpus:

- **Graph modules:** `asjadnaqvi-stata-arcplot`, `asjadnaqvi-stata-circlebar`,
  `asjadnaqvi-stata-ntwrk`, `asjadnaqvi-stata-sunburst` (all MIT; `.ado`,
  `.sthlp`, bundled `.dta` + examples).
- **Econometrics and causal-inference packages:** `bbachilles-dwlsmv`
  (GPL-3.0; 5 `.dta`, 202 `.do`, 8 `.ado`, 6 `.sthlp`, 173 CSV, 44 JSON),
  `daniel-pailanir-sdid` (GPL-3.0; 2 `.dta`, 3 `.do`, 2 `.ado`, 2 `.sthlp`),
  `dvbn-cdid-stata` (GPL-3.0; `.dta`, 5 `.do`, 45 `.ado`, 24 `.sthlp`),
  `ehsanx-svytmle-stata` (GPL-3.0; 14 `.dta`, 3 `.do`, `.ado`, `.sthlp`,
  5 CSV), `johannes-schmieder-ferank` (GPL-3.0; 9 `.do`, 4 `.ado`,
  2 `.sthlp`, 21 JSON, 7 `.tex`), `justinwaddy-trop` (GPL-3.0; `.ado`,
  `.sthlp`, CSV), `jdickinson202-genmatch-stata` (GPL-3.0; 2 `.dta`, 13 `.do`,
  3 `.ado`, 25 CSV, 5 JSON),
  `remlapmot-cibookex-r` (GPL-3.0; 13 `.dta`, 2 `.do`, CSV),
  `migariane-eltmle` and `migariane-meltmle` (GPL-3.0; 2 `.ado`, 2 `.sthlp`
  each), plus `rdahis-smartmerge`
  (MIT), `maykolmedrano-enahodata` (MIT), `nicolatommasi8-dest-com` (GPL-3.0),
  `vedshastry-india-bridge` (GPL-3.0; 3 `.dta`, 8 `.do`, 6 `.ado`, CSV/XLSX),
  and `vnyaga-metapreg` (GPL-3.0; 25 `.dta`, 27 `.do`, 5 `.ado`, 2 `.sthlp`).
- **Utilities and statistical commands:** `biostatglobalconsulting-assertlist`
  (MIT), `biostatglobalconsulting-extractsurveyicc-deff-cvw` (GPL-3.0; 7 `.dta`,
  6 `.do`, 7 `.ado`), `cesarlgm-psetup` (GPL-3.0), `cesarlgm-tex-integration`
  (GPL-3.0; 12 `.ado`, 12 `.sthlp`), `chrissoria-cat-llm` (GPL-3.0; 11 `.do`,
  7 `.ado`, 7 `.sthlp`), `excel-wang-stata` (GPL-3.0; 17 `.ado`, 15 `.sthlp`),
  `fbittmann-benchmark` and `fbittmann-gbs` (GPL-3.0), `fmg-jluchman-fm-scheme`
  (GPL-3.0), `jjkrueg-mvsuite` (GPL-3.0; 8 `.ado`, 10 `.sthlp`),
  `jjkrueg-stata-peanuts` (GPL-3.0), `khaled22219-widbulk` (GPL-3.0),
  `kleindaniel81-mimrgns`, `kleindaniel81-pwmc`, `kleindaniel81-trackobs`
  (GPL-3.0), `manhhb94-varlmhet`, `manhhb94-xttest4` (GPL-3.0),
  `peterdutey-adotest` (GPL-3.0; 10 `.do`, 5 `.ado`, 16 TXT, 3 `.log`),
  `rgempp-gtcsem` (GPL-3.0), `se-lang-wgtdistrim` (GPL-3.0), and
  `skolenik-stata-post-lca-class-predimpute` (GPL-3.0; 10 `.do`, 3 `.ado`,
  8 PDF, 28 `.tex`).
- **Network-analysis suites:** `thomas-u-grund-nwalaam`, `nwdynam`, `nwlsm`,
  `nwrem`, and `nwsbm` (all GPL-3.0; combined 326 `.do`, 35 `.ado`,
  17 `.sthlp`, 4187 CSV, 80 `.tex`).
- **Simulation/teaching and data projects:** `ucl-siman` (GPL-3.0; 27 `.dta`,
  28 `.do`, 17 `.ado`, 16 `.sthlp`, 3 `.xlsx`, 23 `.log`), `ucl-simcheck`
  (GPL-3.0; `.dta`, 15 `.do`), `reifjulian-texsave` (MIT; `.dta`, `.do`,
  2 `.ado`, `.sthlp`, 29 PDF, 31 `.tex`), `bugbunny-pathways-to-low-fertility`
  (GPL-3.0; 2 `.dta`, 8 `.do`, 2 `.ado`, 2 `.xlsx`),
  `cyshapland-indoormold-lungfunction` (GPL-3.0; 8 `.do`),
  `davcik-litdiscover` (GPL-3.0; `.dta`, 2 `.ado`, `.sthlp`),
  `davcik-littext` (GPL-3.0; `.dta`, 8 `.ado`, 2 `.sthlp`),
  `dkwan13-measuring-cognitive-empathy-using-story-stem-narratives`
  (GPL-3.0; `.do`), `cronos1967-stata-tricks` (GPL-3.0; `.do`),
  `rmjoseph-mirtazapinesafetyanalysis` (MIT; 130 `.do`, 3 CSV, `.xlsx`),
  `zeinalamah-stata-workflow-custom-commands` (GPL-3.0; 3 `.do`), and
  `zezhenhe-methods-for-causal-inference-in-marketing` (MIT; `.do`).

This batch added 57 projects, 8553 files, 120 `.dta` fixtures, 836 `.do`
scripts, 237 `.ado` files, 164 `.sthlp`, 4419 CSV, 10 `.xlsx`, 2 `.xls`,
92 PDF, 373 TXT, 74 JSON, 150 `.tex`, and 31 `.log` files. After this batch
the corpus contains 478 projects, 38,589 files, 1483 `.dta`, 5045 `.do`,
3074 `.ado`, 7823 CSV, 310 `.xlsx`, 132 `.xls`, 648 PDF, 1051 TXT, 498 JSON,
650 `.tex`, 1949 `.sthlp`, and 285 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch20.R` run and pass for:

- **119 supported bundled `.dta` fixtures** across all 57 batch20 repositories
  round-trip through Dodo and match `haven`/ReadStat exactly.
- **One documented unsupported fixture:** `davcik-littext/data/littext_example.dta`
  uses strL long strings, is readable via `haven`, and is explicitly rejected
  by Dodo with the expected error.
- **Repository ground truths:** README/ado/help/script assertions across all
  57 imported projects, representative dataset shapes, and an XLSX workbook
  check in `ucl-siman`.

Legacy fixture note:

- **`davcik-littext/files/data/littext_example.dta`**: uses strL strings;
  preserved and readable via `haven`, rejected by Dodo.

Blocked runtime work (tracked here):

- **Batch20 research/package repositories:** the imported projects require
  full Stata estimation/package runtime, Julia/Python/R plugin interoperability,
  or external datasets; their bundled `.dta`, `.ado`, `.sthlp`, `.do`,
  schemes, logs, PDFs, workbooks, and scripts are preserved and verified as
  ground truth above.

### 26. More community Stata modules, data toolkits, and simulation data (2026-12-24, batch 21)

Added 56 more licensed Stata projects to the corpus:

- **Community Stata modules and utilities:** `akirawisnu-stata-translate`
  (MIT; `.dta`, `.ado`, `.sthlp`), `andyphilips-dynsimpie` (MIT),
  `arced-foundation-odksplit` (MIT), `arlionn-getiref` (MIT; 3 `.do`),
  `bbdaniels-betterbar`, `bbdaniels-crossfold`, `bbdaniels-dta2kml`,
  `bbdaniels-forest`, `bbdaniels-hashdata`, `bbdaniels-makeid`,
  `bbdaniels-outwrite`, `bbdaniels-sumstats` (all MIT),
  `bid-data-idbsocialdata` (MIT; `.do`, 2 `.ado`),
  `cobanomics-rbicopula` and `cobanomics-rbiprobit` (MIT; `.dta`, 5 `.ado`,
  4 `.sthlp`), `ed-dehaan-sumhdfe` (MIT; `.dta`, 11 `.do`, 5 `.ado`),
  `hanlulong-excelclean` (MIT; 4 `.xlsx`), `iabaako-ipacheckscto` (MIT),
  `jacobwtriplett-stackdid` (MIT; `.dta`, `.ado`, `.sthlp`),
  `jpazvd-adecomp` (MIT; 3 `.dta`, 4 `.do`, 2 `.ado`), `jpazvd-apoverty`,
  `jpazvd-dfl`, `jpazvd-factortest`, `jpazvd-fhsae`, `jpazvd-groupfunction`,
  `jpazvd-grqreg`, `jpazvd-package` (all MIT),
  `junyuan-chen-posthdf` (MIT), `jvali1-stata-adoactive` (MIT),
  `matthieugomez-compress-ado` (MIT; 7 `.ado`),
  `maykolmedrano-usebcrp` (MIT), `randrescastaneda-dim` and
  `randrescastaneda-googletrans` (MIT), `sergiocorreia-bcrpuse` (MIT),
  `sergiocorreia-useful-stata` (MIT), and `reifjulian-strgroup` (MIT; 4 `.dta`),
  `reifjulian-wyoung` (MIT; 55 `.dta`, 3 `.do`, `.ado`, 5 PDF, 5 `.tex`),
  plus `tpmorris-simtutorial` (MIT; 3 `.dta`, 4 `.do`).
- **Data acquisition and teaching projects:** `carloeduardo-01-web-scraping-enaho-2004-2025`
  and `carloeduardo-02-web-scraping-endes-2004-2025` (MIT),
  `chickymonkeys-laevenvalenciabankingcrises` (GPL-3.0),
  `depressioncenter-data-and-design-core` (GPL-3.0; 5 `.do`, 4 `.xlsx`),
  `dballaelliott-esplot` (MIT; `.do`, `.ado`, `.sthlp`, CSV, JSON),
  `fahad-mirza-distribution-sideplot-group-overlay-stata` (MIT),
  `haghish-machinelearning` (MIT; 2 `.dta`, 8 `.do`, 5 `.ado`),
  `hfanalyticslab-covid19-ons-mortality` (MIT), `kylebarron-stata-parquet-old`
  (GPL-3.0), `lianxhcn-stata-ai` (MIT; 2 `.do`, 6 CSV),
  `peter1098-stata-logit` (GPL-3.0; `.dta`, 2 `.do`),
  `renacorza-stata` (GPL-3.0; 2 `.dta`, 6 `.do`), and
  `tcampbell3-black-lives-matter-lethal-force` (MIT; `.dta`, 60 `.do`).
- **Large toolkits and research repositories:** `keisukekondokk-moransi`
  (MIT; 20 `.dta`, 5 `.do`, 4 `.tex`), `lsms-worldbank-hfps-harmonization-working`
  (MIT; 15 `.dta`, 126 `.do`, 8 `.ado`, 78 CSV),
  `mattdwebb-summclust` (MIT; 13 `.do`, 2 `.ado`),
  `tpcopeland-stata-tools` (MIT; 253 `.dta`, 1797 `.do`, 395 `.ado`,
  102 `.sthlp`, 210 CSV, 26 `.xlsx`), and `worldbank-learningpoverty`
  (MIT; 53 `.do`, 2 `.ado`, 74 CSV, 4 `.xlsx`).

This batch added 56 projects, 13,106 files, 365 `.dta` fixtures, 2116 `.do`
scripts, 482 `.ado` files, 146 `.sthlp`, 378 CSV, 40 `.xlsx`, 12 PDF, 86 TXT,
9 JSON, 11 `.tex`, and 23 `.log` files. After this batch the corpus contains
534 projects, 51,751 files, 1848 `.dta`, 7161 `.do`, 3556 `.ado`, 8201 CSV,
350 `.xlsx`, 132 `.xls`, 660 PDF, 1137 TXT, 507 JSON, 661 `.tex`, 2095 `.sthlp`,
and 308 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch21.R` run and pass for:

- **354 supported bundled `.dta` fixtures** across all 56 batch21 repositories
  round-trip through Dodo and match `haven`/ReadStat exactly.
- **Six fixtures readable by haven but rejected by Dodo:** `gdelt_v2_api_test.dta`
  (strL strings), two `lsms-worldbank-hfps-harmonization-working` Burkina Faso
  files (invalid string encoding in value labels), and three Uganda files
  (invalid encoding in characteristics).
- **Five legacy shapefile-derived `.dta` fixtures** in `keisukekondokk-moransi`
  rejected by haven/ReadStat and by Dodo (strL), preserved as repository
  fixtures and explicitly checked.
- **Repository ground truths:** README/ado/help/script assertions across all
  56 imported projects, representative dataset shapes, and XLSX workbook checks
  for `hanlulong-excelclean` and `depressioncenter-data-and-design-core`.

Legacy fixture notes:

- **`akirawisnu-stata-translate/files/stata_translate_sample_data/gdelt_v2_api_test.dta`**:
  uses strL strings; preserved and readable via `haven`, rejected by Dodo.
- **`lsms-worldbank-hfps-harmonization-working`**: five bundled input `.dta`
  files contain non-UTF-8 value-label/characteristic encodings; preserved as
  upstream fixtures and documented reader limitations.
- **`keisukekondokk-moransi` Japanese shapefile `.dta` fixtures**: five
  legacy shapefile-derived files (`SHP_*_shp.dta`) preserved, rejected by
  haven/ReadStat and by Dodo.

Blocked runtime work (tracked here):

- **Batch21 research/package repositories:** the imported projects require
  full Stata estimation/package runtime, Python/Java/R plugin interoperability,
  or external data APIs; their bundled `.dta`, `.ado`, `.sthlp`, `.do`,
  scripts, logs, PDFs, and workbooks are preserved and verified as ground
  truth above.

## 27. Corpus enrichment — batch 22 (63 more licensed Stata projects)

Batch 22 adds 63 more licensed Stata projects covering Stata graph and
geography modules, diagnostic and hypothesis-testing commands, reporting
helpers, AI/LLM tooling bridges, teaching repositories, and applied-economics
replication packages.

- **Graph and geography modules:** `asjadnaqvi-stata-circlepack`,
  `asjadnaqvi-stata-clipgeo`, `asjadnaqvi-stata-delaunay-voronoi`,
  `asjadnaqvi-stata-ternary`, `asjadnaqvi-stata-trimap`,
  `fahad-mirza-calligram-stata`, `fahad-mirza-co2-emissions-per-capita-and-climate-change-vulnerability`,
  `fahad-mirza-correlation-bar-plot-conf-int-stata`,
  `fahad-mirza-excel-date-time-conversion`,
  `fahad-mirza-stata-bar-plot-gender-icons`,
  `fahad-mirza-stata-date-time-tutorial`,
  `fahad-mirza-stata-icons-visualization-waffle`,
  `fahad-mirza-tag-observations-same-value-stata`, and
  `masud90-pyramid-chart`.
- **Diagnostics, testing, and estimation utilities:** `aassumpcao-textfind`,
  `borusyak-shift-share`, `colzoel-explain`, `colzoel-statahelper`,
  `conroylau-mivcausal`, `dacs-dcm-stata-ados`, `damiancclarke-rwolf2`,
  `damiancclarke-rwolf`, `daniel-pailanir-tscb-ccv`,
  `dianagold-dependencies`, `econcz-stata-arimaauto`,
  `econcz-stata-xtarimau`, `econcz-stata-xtimportu`,
  `gratzt-coef-stability-oster`, `johannesskunz-brfeglm`,
  `johntwk-stata-backtesting`, `meiting-wang-wmtcorr`,
  `meiting-wang-wmtreg`, `meiting-wang-wmtsum`, `meiting-wang-wmttest`,
  and `reifjulian-svret`.
- **Reporting, automation, and AI bridges:** `adamrossnelson-colscore`,
  `arced-foundation-arceddataflow`, `dobst-stata-telegram`,
  `ericabooth-driftcheck-stata-public`, `ericabooth-gemini-stata`,
  `ericabooth-mergemap-stata-public`, `ericabooth-peerpick-stata-public`,
  `ericabooth-projectbuilder-stata-public`,
  `ericabooth-sparkta2-stata-public`, `randrescastaneda-do2screen`, and
  `randrescastaneda-dotemplate`.
- **Teaching, templates, and applied research replication:**
  `adriendeschampsau-gpp-and-smes`,
  `amina06-cyber-education-occupation-mismatch-pakistan-lfs2024`,
  `andreasebbehoj-2020-adrmet-prognosis-ev`, `bbieri-stataprojecttemplate`,
  `cbgoodman-localdebtlimits`, `cbgoodman-tels-data`,
  `ckabudula-haalsi-mortality`, `cuetovivar-gender-inequalities-spain`,
  `dgbassanilab-lgf-rtm`, `hugocruces-dissertation-materials`,
  `jdingel-dingelneiman-workathome`,
  `jonathanbatty-stata-nmf`, `laurentpauwels-sanctionpaper`,
  `liuhuhuhuhu-applied-econometrics-with-stata`,
  `lucasmorin-income-life-expectancy`, `migariane-sim-tmle-tutorial`, and
  `reusilience-families-in-households-typology-replication-files`.

This batch added 63 projects, 1,728 files, 56 `.dta` fixtures, 378 `.do`
scripts, 135 `.ado` files, 41 `.sthlp`, 35 CSV, 15 `.xlsx`, 1 `.xls`, 17 PDF,
49 TXT, 1 JSON, 1 `.tex`, and 3 `.log` files. After this batch the corpus
contains 597 projects, 53,479 files, 1904 `.dta`, 7539 `.do`, 3691 `.ado`,
2136 `.sthlp`, 8236 CSV, 365 `.xlsx`, 133 `.xls`, 677 PDF, 1186 TXT, 508 JSON,
662 `.tex`, and 311 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch22.R` run and pass for:

- **44 supported bundled `.dta` fixtures** across batch22 repositories
  round-trip through Dodo and match `haven`/ReadStat exactly.
- **Three strL fixtures readable by haven but rejected by Dodo:**
  `aassumpcao-textfind/soData.dta`, `fahad-mirza-calligram-stata/cg_alice.dta`,
  and `fahad-mirza-calligram-stata/cg_inaugural.dta`.
- **Nine GIS shapefile-derived fixtures** in `asjadnaqvi-stata-clipgeo` (5) and
  `asjadnaqvi-stata-trimap` (4) rejected by both haven/ReadStat and Dodo,
  preserved as upstream fixtures and explicitly checked.
- **Repository ground truths:** file inventories, README/ado/help/script
  assertions across all 63 imported projects, representative dataset shapes,
  and an XLSX workbook check for `fahad-mirza-excel-date-time-conversion`.

Blocked runtime work (tracked here):

- **Batch22 research and package repositories:** imported projects require full
  Stata estimation/graph/network runtime or external APIs; their bundled
  `.dta`, `.ado`, `.sthlp`, `.do`, data, and documentation files are preserved
  and verified as ground truth above.

## 28. Corpus enrichment — batch 23 (111 more licensed Stata projects)

Batch 23 adds 111 more licensed Stata projects: graph packages, community
estimation and testing modules, Eric A. Booth's Stata utilities, teaching
templates, and applied-economics replication materials.

- **Stata graphics packages:** `asjadnaqvi-stata-alluvial`,
  `asjadnaqvi-stata-bumparea`, `asjadnaqvi-stata-bumpline`,
  `asjadnaqvi-stata-marimekko`, `asjadnaqvi-stata-polarspike`,
  `asjadnaqvi-stata-splinefit`, `asjadnaqvi-stata-streamplot`,
  `asjadnaqvi-stata-treemap`, `asjadnaqvi-stata-waffle`,
  `profmusgrave-swissplot`, and `mhamjediers-sankeyplot`.
- **Estimation, inference, and data tools:** `acarril-wsga`,
  `a-torgovitsky-ivcrc`, `econcz-stata-clspl2`, `econcz-stata-igras`,
  `econcz-stata-lppinvl2`, `econcz-stata-tmpinvl2`, `hollina-stacked`,
  `jespernwulff-powerape-stata`, `jespernwulff-stata-apexog`,
  `jmslab-xtevent`, `ldesio-stackme`, `matthieugomez-misc-ado`,
  `matthieugomez-tidy`, `mhamjediers-nopo-decomposition`,
  `muhammedalkhalaf-tca`, `pdavidboll-spur`, `randrescastaneda-cache`,
  `randrescastaneda-cacheit`, `remlapmot-ivonesamplemr`,
  `remlapmot-mrrobust`, `ronwag2005-phdid-stata`,
  `saudiwin-ordbetareg-stata`, `seb-f-johansson-contdid-stata`,
  `sergioventurini-plssem`, `sseconomics-bumidas-stata`,
  `statausername-mcui-stata`, `ucl-mvmeta`, `xuyiqing-fect-stata`,
  `world-inequality-database-wid-stata-tool`, `w4rhol-sqldta`,
  `worldbank-space2stats-stata`, and `wbepl-unpopado`.
- **Eric A. Booth Stata utilities:** 35 `ericabooth-*` projects covering
  variable labels, file conversion and combination, conformal prediction,
  cross-wave changelogs, data dictionaries, ERCOT APIs, Google Charts and
  Google Sheets, mixed-model R-squared, ImportR, fuzzy merging, backups,
  rate shrinkage, reshape syntax, residual undocumented estimates,
  k-anonymity risk scanning, ROI simulation, slide viewing, source tagging,
  small-cell suppression, survey maps, synthetic data, trip checks,
  undummying, package management, email validation, web APIs, and writeinput.
- **Teaching, templates, and applied research:** `adamreir-statapar`,
  `alekrutkowski-stata-rbridge`, `aliye-nezhad-financial-cycles-macroeconomic-fluctuations-stata`,
  `anthony-maxed-enaho-stata-tool`, `atacankck-turkiye-macro-econometrics`,
  `bbradfield-brad-stata`, `bergsr-stata`, `bmelly-stata`,
  `brendonmcconnell-clustercostmin`,
  `brendonmcconnell-clusterpowermax`,
  `cruncheconometrix-time-series-analysis-stata`, `dacs-dcm-stata-do`,
  `eweisbrod-projectpaths`, `far-harbor-betabinomialpapermaterials`,
  `gxstorer-project-template`, `haiderall-psl-wicket-recovery-analysis`,
  `iikromov-pisa2022-bullying-uzbekistan`, `jerggutmann-stata-tools`,
  `joieensor-pm-suite`, `marshallwg-framecreate-ado`,
  `maziarafshar-troponin-ckd-mortality-meta-analysis`,
  `mcshaz-applylogits`, `mehedy0905-statatemplate`,
  `milanmatskevych-press-freedom-corruption`,
  `mjeans-multilevel-outcomes-analysis`,
  `ngarndolegom2-ui-stata-panel-econometrics-training`,
  `povertyaction-ipa-stata-template`,
  `raselbw-banbeis-unicef-stata-training`,
  `richard-herron-ado-files`, `sankyoh-bmi-image-guided-port-placement`,
  `szabobarnaki-dopack`, `texas-2036-driveuse-stata-public`,
  `twalstrum-adothom`, `urbaninstitute-education-data-package-stata`,
  `vedshastry-stata-ado-personal`, and
  `willahock-commute-time-wage-analysis`.

This batch added 111 projects, 3,650 files, 162 `.dta` fixtures, 331 `.do`
scripts, 392 `.ado` files, 192 `.sthlp`, 101 CSV, 36 `.xlsx`, 23 PDF, 60 TXT,
8 JSON, 18 `.tex`, and 46 `.log` files. After this batch the corpus contains
708 projects, 57,129 files, 2066 `.dta`, 7870 `.do`, 4083 `.ado`, 2328
`.sthlp`, 8337 CSV, 401 `.xlsx`, 133 `.xls`, 700 PDF, 1246 TXT, 516 JSON, 680
`.tex`, and 357 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch23.R` run and pass for:

- **159 supported bundled `.dta` fixtures** across the 111 batch23 projects
  round-trip through Dodo and match `haven`/ReadStat exactly.
- **Three Git LFS pointer `.dta` fixtures** in `jmslab-xtevent` preserved as
  upstream pointer files, rejected by both haven/ReadStat and Dodo.
- **Repository ground truths:** file inventories and README/ado/help/script
  assertions across all 111 imported projects, plus representative dataset
  shapes for `acarril-wsga`, `asjadnaqvi-stata-treemap`, `bmelly-stata`,
  `hollina-stacked`, `janetmalzahn-megamerge`,
  `ngarndolegom2-ui-stata-panel-econometrics-training`,
  `profmusgrave-swissplot`, `raselbw-banbeis-unicef-stata-training`, and
  `ericabooth-surveymap-stata-public`.

Blocked runtime work (tracked here):

- **Batch23 research and package repositories:** imported projects require full
  Stata estimation/graph/network runtime, external APIs, or plugin
  interoperability; their bundled `.dta`, `.ado`, `.sthlp`, `.do`, data, and
  documentation files are preserved and verified as ground truth above.

## 29. Corpus enrichment — batch 24 (54 more licensed Stata projects)

Batch 24 adds 54 more licensed Stata projects: Stata utilities and modules,
workshops and teaching materials, replication-package templates, and
applied-economics analysis code.

- **Community modules and utilities:** `aboufarasse-ecobounds`,
  `akirawisnu-cosinematch`, `armanmahmud1-sendemail`, `bbdaniels-knapsack`,
  `bbdaniels-statflow`, `bbdaniels-txt2qr`, `benjann-moremata`,
  `bkondratek-uirt`, `blacaber8-rfixest`, `bojeryd91-stata-jtools`,
  `chrgan-h-index`, `davnika-stringtocode`, `dearfh-ihsretran`,
  `dearfh-twopartlog`, `econcz-mpanelimport`,
  `ericabooth-dashboardbuilder-example-site`,
  `ericabooth-statashiny-public`,
  `fahad-mirza-geo-stata-geospatial-package`, `fahad-mirza-xlpolish`,
  `firouzima-tssynth`, `grodri-mkado`, `juksentang-preleveldose`,
  `kleindaniel81-markobs`, `kleindaniel81-rioc`,
  `kleindaniel81-tab2diag`, `lfelderecon-cem-peede-felder`,
  `liu-yunhan-csdidjack`, `louis8102-varorder`, `manhhb94-xtgls2`,
  `manhhb94-xtgmmfa`, `markoledic-ineqrif`,
  `marshallwg-graphsout-ado`, `nickch-k-stata`, `sankyoh-swbin`,
  `sarwarislam-kmunicate-stata`, `sharadananda-causal-panel-tools`,
  `vanessasticher-usedpkgs`, `vijayshree-jayaraman-naam`,
  `waiguru254-odk-stata-ado`, and `ytoyinyusuf-prog-xtutest`.
- **Templates and reproducibility tooling:**
  `aeadataeditor-replication-template`,
  `aeadataeditor-replication-template-development`,
  `munchthetail-post-double-selection-example-code`, and
  `claudiolucinda-stata-codes`.
- **Workshops, teaching, and applied research:** `jlhavlik1-psychiatry-labor-losses-psid`,
  `knoh-albany-patentclock`, `lemykhuyen-statamaterials`,
  `leonardomichi-brca-cox-stata`,
  `roxanneconnelly-introduction-to-stata-workshop`,
  `tuffyli-eae1310-aps-2025`, `ulissesflores-rifle-gap-bias`,
  `vernongayle-statistical-modelling-in-stata`, `xstata-xstata`, and
  `zilinskyjan-r-stata-tutorials`.

This batch added 54 projects, 2,296 files, 57 `.dta` fixtures, 120 `.do`
scripts, 184 `.ado` files, 141 `.sthlp`, 156 CSV, 36 `.xlsx`, 7 `.xls`, 20 PDF,
28 TXT, 39 JSON, 11 `.tex`, and 8 `.log` files. After this batch the corpus
contains 762 projects, 59,425 files, 2123 `.dta`, 7990 `.do`, 4267 `.ado`,
2469 `.sthlp`, 8493 CSV, 437 `.xlsx`, 140 `.xls`, 720 PDF, 1274 TXT, 555 JSON,
691 `.tex`, and 365 `.log` files.

New tests in `tests/r/testthat/test-stata-enriched-batch24.R` run and pass for:

- **57 supported bundled `.dta` fixtures** across all 54 batch24 repositories
  round-trip through Dodo and match `haven`/ReadStat exactly.
- **Repository ground truths:** file inventories and README/ado/help/script
  assertions across all 54 imported projects, plus representative dataset
  shapes for `lemykhuyen-statamaterials`, `leonardomichi-brca-cox-stata`,
  `louis8102-varorder`,
  `roxanneconnelly-introduction-to-stata-workshop`,
  `vernongayle-statistical-modelling-in-stata`,
  `vijayshree-jayaraman-naam`, `ytoyinyusuf-prog-xtutest`, and
  `zilinskyjan-r-stata-tutorials`.

Blocked runtime work (tracked here):

- **Batch24 research and package repositories:** imported projects require full
  Stata estimation/graph/network runtime, Mata/ado execution, or external R/Python
  interoperability; their bundled `.dta`, `.ado`, `.sthlp`, `.do`, data, and
  documentation files are preserved and verified as ground truth above.

## Wave 4 unlocked & verified open-licensed corpus packages

Nine additional open-licensed packages were unlocked and verified end-to-end in
`tests/r/testthat/test-stata-enriched-wave4.R` (paired with unit test
`wave4_stata_and_mata_parity_features` in `src/interpreter/tests.rs`):

- `ericabooth-roisim-stata-public` (MIT): full upstream `test_roisim.do`.
- `avila-mat2tex` (MIT): `tabstat` + matrix stacking + LaTeX generation verified
  against `auto.dta` via independent R oracle.
- `ericabooth-combineall-stata-public` (MIT): full 704-line upstream
  `test_combineall.do` (`all asserts passed`).
- `ericabooth-datadictionary-stata-public` (MIT): full 775-line upstream
  `test_datadictionary.do` (`ALL TESTS PASSED`).
- `ericabooth-convertanything-stata-public` (MIT): full 884-line upstream
  `test_convertanything.do` (`ALL TESTS PASSED: convertanything battery complete`).
- `se-lang-wgtdistrim` (GPL-3.0): Beta-distribution weight trimming verified
  against an independent R `qbeta()` iterative oracle + all 6 error-code contracts.
- `markoledic-ineqrif` (MIT): S-Gini (`v=2`, `v=5`) & weighted RIF OLS verified
  against an independent R oracle to `< 1e-8`.
- `ericabooth-suppress-stata-public` (MIT): all 11 synthetic disclosure-control
  tests (`ALL SUPPRESS TESTS PASSED`).
- `cic-kkranker` (MIT): Athey–Imbens (2006) Changes-in-Changes (`continuous`,
  `all`, `did`, `qdid`, `dci`, `bounds`) verified against an independent R
  quantile-inversion oracle to `< 1e-8`.

## Wave 5 unlocked & verified open-licensed corpus packages

Eight additional open-licensed packages were unlocked and verified end-to-end in
`tests/r/testthat/test-stata-enriched-wave5.R` (paired with unit test
`wave5_stata_and_mata_parity_features` in `src/interpreter/tests.rs`):

- `stata-summarizeby-econcz` (MIT): full upstream `summarizeby_certification.do`
  (`T|DONE`).
- `econcz-stata-etsauto` (MIT): full upstream `etsauto_certification.do`
  (`etsauto: all certification checks passed`, verified against R `forecast 9.0.2`
  ETS reference values).
- `econcz-stata-xtetsu` (MIT): full upstream `xtetsu_certification.do`
  (`xtetsu: all certification checks passed`, panel ETS on `grunfeld.dta`).
- `stata-xtrevu-econcz` (MIT): full upstream `xtrevu_certification.do`
  (`xtrevu: all certification checks passed`, verified against R `rpanelrev 1.1.0`
  reference values to `< 1e-6`).
- `econcz-stata-xtimportu` (MIT): full 352-line upstream
  `xtimportu_certification.do` (`xtimportu: all certification checks passed`,
  covering IMF WEO `.xls`, semicolon decimal-comma CSV, merged Excel headers,
  SDMX, Eurostat TSV, Unicode/Windows-1250 detection, CRLF/CR/LF embedded line
  breaks, and `cellrange()` edge cases).
- `dearfh-ihsretran` (MIT): full upstream `test_ihsretran.do` (`=== All tests
  completed successfully! ===`) plus exact independent R verification of Duan's
  smearing factor and IHS marginal effects.
- `gratzt-coef-stability-oster` (GPL-3.0): full upstream `auto_example.do` plus
  exact independent R verification of Oster (2019) adjusted $\beta$ and $\delta$.
- `econcz-stata-clspl2` (MIT): full upstream `mata_clspl2_certification.do`
  (Mata `CLSPL2` class certification) plus `clspl2 ap` (`ap_zd` and `ap_bounded`)
  verified against `pyclsp 5.1.0` reference values to `< 1e-7`. (Note: upstream
  `clspl2.ado:443` writes `if "`x'" == ""` around a macro set to `,"x_upper"` in
  the `general` 1-column branch.)

## Wave 6 unlocked & verified open-licensed corpus packages

Nine additional open-licensed packages were unlocked and verified end-to-end in
`tests/r/testthat/test-stata-enriched-wave6.R` (paired with unit test
`wave6_stata_and_mata_parity_features` in `src/interpreter/tests.rs`):

- `ericabooth-applyvarlabels-stata-public` (MIT): full unmodified 14-test
  upstream `test_applyvarlabels.do` (`ALL TESTS PASSED`).
- `ericabooth-cxchangelog-stata-public` (MIT): full unmodified upstream
  `test_cxchangelog.do` (`test_cxchangelog.do: ALL TESTS PASSED`).
- `stmutate-szabobarnaki` (MIT): full unmodified 6-test upstream
  `test_mutdemo.do` (0 failed tests).
- `matthieugomez-tidy` (MIT): full unmodified upstream `test.do` (`gather`,
  `spread`, `unite` — `All tests passed.`).
- `vijayshree-jayaraman-naam` (MIT): full unmodified upstream `example_naam.do`
  (Excel variable/value-label export and reattachment verified with `haven`).
- `goodfit-jphenson` (GPL-3.0): full unmodified `examples/example1.do` plus
  exact independent R `glm(..., family = binomial)` oracle for TPR, TNR, PPV,
  NPV, accuracy, and MCC (`< 1e-6`).
- `seb-f-johansson-contdid-stata` (MIT): full unmodified
  `examples/example_contdid.do` (Callaway–Goodman-Bacon–Sant'Anna continuous
  DiD) with exported dose-response and event-study `.dta` tables verified in R.
- `reifjulian-regsave` (MIT): 16 upstream `regsave_tests.do` comparisons
  (`examp1`–`examp7`, `regsave_tbl_autoid`, `asterisk`, `asterisk_decimal`,
  `ci`, `autoid1`–`autoid4`, `df`) verified bit-for-bit via `cf _all` against
  real Stata-generated `compare/*.dta` ground-truth files.
- `daniel-pailanir-sdid` (GPL-3.0): Synthetic Difference-in-Differences
  (`sdid.ado`) on bundled `quota_example_cluster.dta` covering `method(did)`
  (matched to exact independent R DiD oracle to `< 1e-6`), `method(sc)`,
  `method(sdid)` with `vce(jackknife)`, and `covariates(lngdp, projected)`.

## Wave 7 unlocked & verified open-licensed corpus packages

Nine additional MIT-licensed packages were unlocked and verified end-to-end in
`tests/r/testthat/test-stata-enriched-wave7.R` (paired with unit test
`wave7_stata_and_mata_parity_features` in `src/interpreter/tests.rs`):

- `davnika-stringtocode` (MIT): full unmodified 24-test-group Stata 18
  certification suite (`All 24 stringtocode test groups passed.`), exercising
  `frame put`, `frlink`, `frget`, `compress, nocoalesce`, `ustrnormalize()`,
  extended missings, and transactional rollback.
- `janetmalzahn-megamerge` (MIT): full unmodified `tests/run_tests.do`
  (`minimerge` + `megamerge` integration suite across 5 `.ado` files and 13
  `.dta` fixtures — `ALL TESTS PASSED`).
- `fre-benjann` (MIT): Ben Jann's frequency-table utility verified against an
  exact R `table()` oracle on `auto.dta` (`foreign`, `rep78`).
- `fairlie-benjann` (MIT): Ben Jann's Fairlie (2005) nonlinear Blinder–Oaxaca
  decomposition on bundled `homecomp.dta` verified against an exact independent
  R `glm(..., family = binomial)` oracle (`< 1e-6`).
- `erepost-benjann` (MIT): Ben Jann's `erepost` utility (`b =`, `V =`, `drop()`)
  verified against an independent R `lm()` oracle (`< 1e-6`).
- `dearfh-twopartlog` (MIT): full unmodified `test_example_do.do` (`MASTER
  REPLICATION COMPLETED SUCCESSFULLY!`) plus exact independent R `lm()` oracle
  for GSLT `c = 1` coefficients and average elasticity (`< 1e-4`).
- `reifjulian-texsave` (MIT): LaTeX table generation verified line-for-line
  against bundled real Stata ground-truth `test/align1.tex` and `test/align2.tex`.
- `reifjulian-svret` (MIT): `svret e` saving estimation results to dataset,
  verified against R `lm()` $R^2$ (`< 1e-5`).
- `kleindaniel81-markobs` (MIT): observation-marking utility verified against
  exact R complete-case mask on `auto.dta`.

## Wave 8 unlocked & verified open-licensed corpus packages

Eight additional MIT-licensed packages — including Ben Jann's 90-file `moremata`
scientific Mata library and its downstream ecosystem — were unlocked and
verified end-to-end in `tests/r/testthat/test-stata-enriched-wave8.R` (paired
with unit test `wave8_stata_and_mata_parity_features` in
`src/interpreter/tests.rs`):

- `moremata-benjann` (MIT): Ben Jann's `.mata` library (`mm_version`, `mm_gini`,
  `mm_freq`, `mm_kern`, `mm_ecdf`, `mm_mgof`, `mm_sample`, `mm_crosswalk`, etc.)
  verified against exact R oracles (`< 1e-8`).
- `mgof-benjann` (MIT): multinomial goodness-of-fit (`Pearson's X2` and log
  likelihood ratio `G2`, powered by `moremata`) verified against exact R
  `chisq.test()` / $G^2$ oracle (`< 1e-5`).
- `gsample-benjann` (MIT): without-replacement (`wor`) and `generate()` random
  sampling (powered by `moremata`) verified for exact sample size and uniqueness
  invariants.
- `crosswalk-benjann` (MIT): bulk recoding/crosswalk (powered by `moremata`)
  verified against exact R recode oracle via `haven::read_dta`.
- `mrtab-benjann` (MIT): multiple-response tabulation on bundled `drugs.dta`
  verified against exact R case/response counts (`N = 265`, `N_miss = 707`,
  responses `[100, 189]`).
- `bmelly-stata` (MIT): Blaise Melly's nonparametric local linear regression
  (`locreg`, powered by `moremata`) on bundled `engel.dta` verified against R.
- `a-torgovitsky-ivcrc` (MIT): Instrumental Variables Correlated Random
  Coefficients (`_iv_parse`, `fvexpand`, `fvrevar`, `_qreg`) on `auto.dta`.
- `ste-example-povertyaction` (MIT): Innovations for Poverty Action Stata
  Template Engine (`randomdo.do` + 3 `.ado` builders) verified end-to-end.

## Waves 9–19 unlocked & verified open-licensed corpus packages (178 tracked corpus projects, 86 R oracle test suites, 102 Rust unit tests)

- **Wave 9 (`tests/r/testthat/test-stata-enriched-wave9.R`, 8 MIT packages, 59 assertions):**
  `robstat-benjann`, `reldist-benjann`, `dstat-benjann`, `mindex-benjann`,
  `oaxaca-benjann`, `estout-benjann`, `digdis-benjann`, and `ebalfit-benjann`
  (unlocked via `[M-5] optimize()`, `findexternal()`, `st_subview()`, `total`,
  and case-sensitive user program resolution).
- **Wave 10 (`tests/r/testthat/test-stata-enriched-wave10.R`, 6 MIT packages, 42 assertions):**
  `ftools-sergiocorreia` (`fegen` + `fcollapse`), `stata-require-sergiocorreia`,
  `reghdfe-sergiocorreia`, `ed-dehaan-sumhdfe`, `jacobwtriplett-stackdid`, and
  `borusyak-did-imputation` (unlocked via `sortpreserve`, `matrix accum`,
  `mata rename`, class inheritance/`super`, and ado-scoped Mata namespaces).
- **Wave 11 (`tests/r/testthat/test-stata-enriched-wave11.R`, 7 MIT packages, 56 assertions):**
  `robreg-benjann`, `robmv-benjann`, `riflogit-benjann`, `jmslab-xtevent`,
  `stata-misc-mcaceresb`, `rdahis-smartmerge`, and `randrescastaneda-cacheit`.
- **Wave 12 (`tests/r/testthat/test-stata-enriched-wave12.R`, 6 packages, 60 assertions):**
  `jpazvd-factortest`, `jpazvd-groupfunction`, `jpazvd-apoverty`,
  `jmpierce-benjann`, `ipwlogit-benjann` (including exact two-step influence-function
  VCE adjustment), and `anddis-med4way` (VanderWeele 4-way causal decomposition
  powered by `[M-5] deriv()`).
- **Wave 13 (`tests/r/testthat/test-stata-enriched-wave13.R`, 9 MIT packages, 61 assertions):**
  `bbdaniels-crossfold`, `bbdaniels-sumstats`, `bbdaniels-makeid`,
  `bbdaniels-knapsack`, `cid-harvard-ecomplexity` (powered by general real
  `eigensystem()`), `chrgan-h-index` (`rpoisson()` + `moremata`),
  `kleindaniel81-rioc`, `paulbousquet-smoothlp`, and `johannesskunz-brfeglm`
  (matched to exact R Kosmidis–Firth bias-reduced FE logit IWLS oracle via
  weighted `areg`).
- **Wave 14 (`tests/r/testthat/test-stata-enriched-wave14.R`, 7 MIT packages & empirical pipelines, 55 assertions):**
  `readreplace-povertyaction`, `dtanotes-povertyaction`, `misc-ado-matthieugomez`,
  `wschpero-statastates`, `cbgoodman-countyfips`,
  `aliye-nezhad-nordic-gdp-health-panel-stata` (matched against published Stata
  `model_comparison.txt` across `FE`, `RE`, `FE_AR1`, `GLS_AR1`, and `hausman`),
  and `atar-hub-taxcomplexity` (`CFC_regressions.do`, `GAAR_regressions.do`,
  `IDL_regressions.do`).
- **Wave 15 (`tests/r/testthat/test-stata-enriched-wave15.R`, 6 packages, 75 assertions):**
  `damiancclarke-panelEvent` (`eventdd`), `damiancclarke-rwolf`,
  `damiancclarke-rwolf2`, `listreg-benjann`, `xtrobreg-benjann`, and
  `lnmor-benjann` (unlocked via `[R] xi`, `[R] fracreg`, `[P] _predict`,
  `[P] _ms_lf_info`, `_estimates hold, restore`, `comb()`/`factorial()`/`lngamma()`).
- **Wave 16 (`tests/r/testthat/test-stata-enriched-wave16.R`, 8 packages, 93 assertions):**
  `mdroste-stata-regressby`, `domin-jluchman`, `kleindaniel81-pwmc`,
  `kleindaniel81-trackobs`, `manhhb94-xttest4`, `ponzanomarta-wqsreg`,
  `econcz-stata-tmpinvi` (verified against official `pytmpinv 5.1.0` reference
  matrices), and `econcz-stata-igras` (unlocked via `tukeyprob()`/`invtukeyprob()`,
  `cvpermutesetup()`/`cvpermute()`, `_st_data`/`_st_store`, `st_dir()`, `getmata (...)`).
- **Wave 17 (`tests/r/testthat/test-stata-enriched-wave17.R`, 7 packages, 53 assertions):**
  `matthieugomez-sumup`, `tamerge-povertyaction` (verified against bundled Stata
  `merged.dta`), `bbdaniels-hashdata`, `oesch-sikaiser` (all 16/8/5 Oesch classes),
  `meiting-wang-wmtreg`, `fahad-mirza-stata-date-time-tutorial`, and
  `fahad-mirza-tag-observations-same-value-stata` (unlocked via `[D] xpose`,
  `[R] anova`, `clock()` `#` skip masks, `dofc()`/`cofd()`/`hh()`/`mm()`/`ss()`,
  `datasignature set saving()/confirm using`, and `generate ..., after()/before()`).
- **Wave 18 (`tests/r/testthat/test-stata-enriched-wave18.R`, 5 MIT packages & empirical replications, 77 assertions):**
  `pengzhenli-tfsc2019-replication` (reproduces bundled Stata `output/table2.txt`
  and `output/results.log` across all 4 FE/RE/Hausman models and US$ threshold),
  `atacankck-turkiye-macro-econometrics` (both Cobb–Douglas and Phillips curve
  pipelines verified against R `lm()` / Breusch–Godfrey `nomiss0` / Prais–Winsten),
  `msantos8-repeated-measures` (full 375-line HLM + OLS + `margins` + `lincom` +
  `contrast` + `table` + `estat icc` replication),
  `mattmasten-regsensitivity` (DMP bounds, breakdown frontier, and Oster cubic
  polynomial bounds matching every published number in official Stata
  `vignette/vignette.pdf`), and
  `cfout-povertyaction` (matches Stata `cscript` `r(N) == 15000`, `r(discrep) == 44`,
  and exact 44-row CSV + `.dta` discrepancy tables verified cell-by-cell against
  R `haven::read_dta`). Unlocked via `[R] table`, `[R] contrast`, `mixed, vce(robust)`,
  `estat icc` after `mixed`, `estat bgodfrey, nomiss0` + `r()` matrices, multivariate
  `hausman ., sigmamore/sigmaless`, Excel DateTime import, `tin()` date literals,
  Mata polynomial family (`polyadd`/`polymult`/`polyderiv`/`polyinteg`/`polyeval` +
  conjugate-symmetrized `polyroots`), `st_dropvar()`, true call-by-reference Mata
  slot aliasing across variables & dereferenced pointers, Stata matrix & scalar
  extended missings (`.a`–`.z`) round-trips, and staged `return()`/`ereturn()`/`sreturn()`
  in expressions and macro expansion.
- **Wave 19 (`tests/r/testthat/test-stata-enriched-wave19.R`, 5 open-licensed packages & workflows, 55 assertions):**
  `juksentang-preleveldose` (passes `reference_assertions.do`, all 533 lines of
  Python/NumPy `template_assertions.do` at `1e-9` precision, `boundaries.do`,
  `collections.do`, `consistency.do`, and `diagnostics.do`),
  `mrrobust-remlapmot` (`mrivests`, `mregger, ivw`, `mregger`, and unweighted/weighted/penalized
  `mrmedian` matching bundled StataNow/MP 19.5 `cscripts/*.log` to 7 digits),
  `bbieri-stataprojecttemplate` (`xtreg, re vce(robust)` matching bundled Stata
  `log_analyze.log` to all 7–8 published digits across coefficients, cluster SEs,
  `sigma_u`, `sigma_e`, `rho`, and R²),
  `reifjulian-my-project` (4-stage pipeline matching bundled Stata `my_regressions.tex`
  and `my_summary_stats.tex` verbatim), and
  `renacorza-stata` (UTF-8 Spanish workflow matching bundled Stata `tarea_a5.log`).
  Unlocked via Halley-refined double-precision `invnormal()`, overflow-to-missing
  arithmetic, `_N == 0` on empty memory, `.dta` saving for `strL` variables (<= 2045 B),
  Mata vector-broadcasting `rnormal()`, `[D] move` directional placement, `%w.dg`/`%w.dgc`
  significant-digit formatting, and `xtreg, re vce(robust)` finite-sample scaling.
- **Wave 20 (`tests/r/testthat/test-stata-enriched-wave20.R`, 5 open-licensed packages & workflows, 38 assertions):**
  `seqtte-remlapmot` (full 28-test sequential target trial emulation `cscripts/seqtte.do`
  passing 100% end-to-end including 20/20 clustered bootstrap replicates and g-computation CIFs),
  `kkranker-dtalink` (baseball dedup/merge/bestmatch/combinesets/ties/using/block/calcweights
  and birth-certificate EM training weights & linkage matching bundled Stata `dtalink_example.log`),
  `leonardomichi-brca-cox-stata` (full 361-line 2,982-patient breast cancer survival cohort
  matching bundled Stata `brca_Cox.log` across `stdes`, `stsum`, `strate`, `sts list`, `sts test`,
  `sts test, trend`, `stmh`, `stcox`, `lrtest`, `xi: stcox i.hormon*i.nodescat`, `lincom, hr`,
  `estat phtest, detail` global `chi2 = 125.18`, `stsplit`, and post-split `stcox` LL `-3520.4441`),
  `jespernwulff-powerape-stata` (10-file Mata + Stata power analysis engine matching exact
  triple-binomial analytical power and Stata `validation/tierA-results.txt` across `engine(mata)`
  and `engine(stata)` including `probit, asis` separation handling), and
  `matthieugomez-regife` (`ife` factor extraction on `income-deregulation.dta` matching exact R
  `svd()` singular values to `1e-10`). Unlocked via `[R] logistic`, `probit`/`logit, asis`
  boundary convergence & `from()`, `[D] inspect`, `egen cut()`, `describe`/`list` wildcard
  varlist expansion, `reshape` default `j(_j)`, `bsample, cluster() idcluster()`, `syntax`
  `varlist(fv)` options, `xi:` `i.v1*i.v2` Stata naming, `stcox` QR collinearity omission,
  `lincom, hr`, full survival suite (`stdes`/`stsum`/`strate`/`sts list`/`sts test, trend`/
  `stmh`/`stsplit`/`lrtest`/`estat phtest`), StataNow `version 19.5`, `set processors`,
  `rowsof(M')` transpose, Mata virtual method dispatch on `this`, `st_rclear()` preserving
  staged `return()`, `_diag()`, `logisticden()`, Genz 20-pt `binormal()`, `rngstate()`,
  `st_frame*`, `st_dropobsin()`, and `st_keepvar()`.
- **Wave 21 (`tests/r/testthat/test-stata-enriched-wave21.R`, 5 open-licensed packages & empirical replications):**
  `ehsanx-svytmle-stata` (full 679/679 survey-weighted cross-fitted TMLE & AIPW certification suite
  `cert/run_cert.do` passing with 0 failures and max `|Dodo - R| = 2.49e-9`, including `mi estimate: svytmle`
  and zero-weight PSU `svy: mean` cross-checks),
  `binsreg-nppackages` (`binsregselect` matching official R `binsreg` to all 10 decimal places on
  `nbinsrot_poly=18`, `nbinsdpi=21`, and all four IMSE constants; `binsreg, dots(0 0) ci(3 3) savedata()`
  matching R across all 21 bins to `6.66e-16`; and `binstest, testmodelpoly(1)`),
  `prodest-gabrielerovigatti` (Olley–Pakes `poly(4)`, Levinsohn–Petrin `opt(dfp)`, and Ackerberg–Caves–Frazer
  production function estimation on `prodest.dta` verified against an independent R `foplp` oracle),
  `lemykhuyen-statamaterials` (`liner_regression_analysis_1.do`, `statistical_inference_4.do`, and `tabstat`
  matching bundled Stata `log/20230901.log` across OLS, `margins`, `predict, stdf`, 95% PIs, `sdtest`, JB tests,
  and ANOVA), and
  `persuasio-junlee-jpe` (Jun & Lee JPE `table1.do` all 6 studies `calc4persuasio` exact bounds + `tableH1.do`
  matching independent R weighted probit & influence-function `svy: mean` oracle to 6 digits).
  Unlocked via dynamic positional `` `*' `` macro expansion, `ibn.`/`bn.`/`ib(first|last|freq|none).` factor
  bases, `_pctile` weight clauses (`[pw/aw/fw/iw]`), `svy: mean`/`total`/`proportion` `e(b)`/`e(V)` storage,
  `svyset` query mode + `r()` results + `preserve`/`restore` persistence + zero-weight PSU inclusion,
  `mi estimate:` user `eclass` support, `fvrevar` tempvar materialization, `predict, stdf`, `t(df, x)` CDF,
  `irecode()`/`recode()`, `c(macrolen)`/`c(rng_current)`, `forv`..`forvalues` and `noc`..`noconstant`
  abbreviations, `confirm integer n` & empty `confirm var` rc 100, `collapse (skewness|kurtosis|range)`,
  `xtdescribe, i() t()` + `r(sum)`, `_xt`, `_getcovcorr`, `set graphics`, dash-range varlists (`v1-v2`),
  `ereturn post` option abbreviations, Mata fast Householder `qrsolve()`, `jumble()`, `st_tsrevar()`, and
  in-block Mata directive skipping.
- **Wave 22 (`tests/r/testthat/test-stata-enriched-wave22.R`, 5 open-licensed packages & empirical replications):**
  `dreddiemahembe-structural-gravity-ppml` (full 11-model Yotov et al. WTO/UNCTAD structural gravity
  replication `gravity_replication.do` across 99,981 obs with `regress`, `reghdfe`, 7 `ppmlhdfe` HDFE
  models, `lincom`, `eststo`, and `esttab` CSV exports matching bundled real Stata 16.1
  `gravity_replication_stata.log` across every model, coefficient, SE, deviance, log-likelihood, and star),
  `hollina-stacked` (full 14-section Wing–Freedman–Hollingsworth stacked DiD certification suite
  `test/cert_stacked.do` passing 100% against R `fixest` golden assertions),
  `aahrens1-ddml` (Double/Debiased Machine Learning `lddml.do` + `ddml init partial` + `crossfit` +
  `estimate, robust` matching independent R Frisch–Waugh–Lovell HC1 cross-fitting oracle to 10 decimal places),
  `interflex_stata-xuyiqing` (Hainmueller–Mummolo–Xu multiplicative interaction binning diagnostics on
  `sample1.dta` and `sample2.dta` matching independent R `lm()` and Wald test p-values), and
  `peter1098-stata-logit` (`Ejercicio 1 que se hizo en excel.dta` matching bundled real Stata 17
  `Mis amores.smcl` verbatim).
  Unlocked via `normalden()`, tab-delimited `if\t` parsing, exact Stata mixed-case option local naming
  (`minT0`) and `numlist [sort]` expansion in `syntax`, parenthesized/scaled `lincom` expressions
  (`(a + b + c)/3`), `egen cut(..., group())` `0..g-1` coding, `estimates store`/`dir`/`est_expand` for
  `ereturn post` `eclass` models, Mata `struct` vs `class` typing (`eltype()`/`structname()`), ado-private
  Mata class namespaces (`ado_classes` + per-object `ado_ns`, isolating `reghdfe` v6 vs `ppmlhdfe` v5
  `FixedEffects`), and LAPACK Householder QR + triangular solvers (`_hqrdp`/`hqrdp`/`_hqrd`/`hqrd`/
  `hqrdmultq1t`/`hqrdmultq`/`hqrdq`/`hqrdq1`/`_solveupper`/`solveupper`/`_solvelower`/`solvelower`,
  unlocking unmodified `ppmlhdfe`).
