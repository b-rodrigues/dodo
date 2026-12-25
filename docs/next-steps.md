# Dodo — Missing Features & Next Steps

> Snapshot at commit `09cf35c` (`main`, synced with `origin/main`).
> **205 tracked, verified corpus projects** under `corpus/projects/`.
> See [implemented.md](implemented.md) for what already works (organized by topic).

## 1. Current baseline

- `cargo test -p dodo`: **110/110 passing**
- `cargo test -p stata-corpus`: **9/9 passing** (including `every_corpus_manifest_matches_its_files`)
- `cargo clippy --workspace --all-targets -- -D warnings`: **0 warnings**
- R `testthat` suite: **91/91 suites green** at `77641ac`, plus `test-wave28.R` (**27/27**) and `test-wave29.R` (**26/26**) passing at `09cf35c`
- Recent milestones pushed on `main`:
  - **`77641ac`:** `[R] ml` (`ml model lf|lf0|lf1|lf2|d0|d1|d2`, `ml init`, `ml max[imize]`, `ml display`, `ml query`, `ml check`, `ml clear`, `ml count`, `ml search`), `[R] constraint`, multi-equation Mata `moptimize()` with `userinfo` and `$ML_M` bridging, `matrix cholesky()`, `_get_mldiopts`, `[eq]_b[var]`/`[eq]_cons`, `mvmeta-ucl` REML (7–8 digit match to Stata 19.5 logs), **`extreme-droodman` (#201)**.
  - **`249fcdb`:** `betaden()`, `query`, `tsunab`/`fvunab`, `S_FN`/`c(filename)` fallback for `save, replace`, `nocoef`, legacy `estimates` aliases, Mata `favorspeed()`, TS ops in `MataHost::varlist()`/`st_data()`, `(a = expr)[idx] = rhs`, two-part `[|rows, cols|]` range subscripts, empty `0×0` uninitialized struct vectors; verified **`xtabond2-droodman` (#202)** (`1e-6` vs R Arellano–Bond GMM) and **`saudiwin-ordbetareg-stata` (#203)** (`1e-3` vs R `optim()`).
  - **`09cf35c`:** `binormal()` expression function (12-digit match to R `stats::integrate()`), `mleval`, ado `lf1`/`lf2` evaluator modes, `i.`/`c.`/`#.` factor variables in `ml model`, `_b[/eqname]` shorthand, spaced `local ++ var` / `local -- var`, `_prefix_footnote`, multi-name `..` matrix slicing; verified **`cobanomics-rbiprobit` (#204)** (`3.96e-10` ll match to exact global MLE on `ess7_uk.dta`) and **`xtevent-jmslab` (#205)** (`1e-4` vs independent R TWFE OLS, `N = 9000`).

---

## 2. What is still missing

### `[R] ml` and estimation
- **General linear constraints (`R b = r`):** `constraint` currently enforces fixed-value constraints (`[eq]var = #`, `[eq]_cons = #`). General linear combinations (e.g., `[eq1]x = [eq2]x` or `[eq1]x + [eq2]y = 1`) need nullspace projection or Lagrange multipliers.
- **`ml score` & `score()` option:** Generating observation-level score variables after `ml maximize` is accepted as an option on `ml model` but not yet written out.
- **Robust/cluster VCE for ado `lf`/`lf1` evaluators:** Currently computed for Mata `lf`/`lf1`/`lf2` evaluators in `moptimize()`; extend `src/interpreter/ml.rs` to also accumulate sandwich VCE from observation-level scores returned by ado `lf1` and finite-differenced ado `lf`.
- **`margins` after `ml` / `ereturn post` models:** `ordbetareg`'s `sim_ordbeta_v2.do` reaches `margins, dydx(X)` at line 66 and fails with `"margins requires a previous estimation result"` because `margins` currently requires `last_regression.is_some()` rather than working on generic `e(b)`/`e(V)` posted by `ml`/`ereturn post`.
- **`ivregress gmm` / `ivregress liml` and `ivreg2`:** Needed by `ivonesamplemr-remlapmot` (`ivfsw`, `ivtsri`, `ivtsps`).
- **`gf` evaluator family in Mata `moptimize()`.**

### Mata engine
- **`.mlib` binary archives** (compiled Mata libraries cannot be loaded directly; source `.mata` files must be run instead).
- **`uniformseed()`** (legacy KISS RNG).
- **Stata OOP `.class` files** (e.g. `.tcresults = .testsuite.new`), blocking `peterdutey-adotest`.

### Expression / CLI / runtime
- **Graphics rendering:** Interactive/window commands like `graph drop _all` require `--allow-gui-noop` (headless SVG export via `graph export` works).
- **Exact CI/test check:** Run the full `Rscript tests/r/testthat.R` suite after Wave 28/29 changes when making further shared edits to `src/expression.rs`, `src/mata/`, or `src/interpreter/mod.rs`.

---

## 3. Ready next corpus targets (already probed)

| Project | License | Size | Ground truth / value | Known blocker |
| --- | --- | ---: | --- | --- |
| `udiff-benjann` | MIT | 224K | Ben Jann's unidiff model via `[R] ml` + Mata `lf2` | Stops at `invalid numlist value: .` — check `udiff.ado:30` (`CONSTRaints(numlist int <=1 <=1999)`) and trace exact line. |
| `ivonesamplemr-remlapmot` | GPL-3.0 | 5.0M | 11 real Stata `.log` files + `ivbinoutdata.dta`, `ivmwdata.dta` | `ivmw` already ran its first rolling regression & graph; 2nd call hit `rolling could not determine statistics to collect`. `ivfsw`/`ivtsri`/`ivtsps` need `ivreg2` / `ivregress gmm`. |
| `cmp-droodman` | GPL-3.0 | 956K | 1 `.log`, `cmp.mata`, `ml=2` — Roodman's Conditional Mixed Process | Not yet probed in depth; likely needs `ml`/Mata features or `ghk` / `moptimize` extensions. |
| `jmqaly-example-reddooranalytics` | MIT | 2.9M | 3 `.do`, 3 `.log`, 2 `.dta` | Not yet probed. |
| `stdmest-reddooranalytics` | — | 5.8M | 23 real Stata `.log` files, 2 `.dta`, 1 `.mata` | Not yet probed (check license in `manifest.toml` first). |
| `dassangita-dynamic-panel-data-analysis` | MIT | 352K | `do_file.do`, `log_file.smcl`, `data.dta` | Uses hardcoded Windows paths; rewrite paths in a temp copy when testing. |
| `staft-mjcrowther` / `stmixed-mjcrowther` / `strcs-mjcrowther` | — | 1.2–2.3M | Crowther survival/mixed MLE packages (`ml=2..6`) | Not yet probed (check licenses first). |
| `ucl-siman` | — | 23M | 23 logs, 27 `.dta` | `siman setup` + `simsum` pass; full `siman analyse` needs SSC `byvar.ado` and `labelsof.ado`. |

Also note **`pachadotdev-tradepolicy`** (verified in Wave 26 for WTO/UNCTAD 2006 PPML): keep **untracked** in git because `Chapter2/Datasets/` has 90–91 MB `.dta` files (near GitHub's 100 MB limit).

---

## 4. Known upstream bugs / intentional stops (do not chase)

- **`qcheck-worldbank`:** `qcheckstatic.ado` has an upstream unmatched `else {` at line 260.
- **`mvmeta-ucl` `mm1` on `smoking_for_mvmeta.dta`:** Upstream division-by-zero in Jackson's formula when `_S_B_C = 0`; `mm2` hits uninitialized `Wsum` in upstream `mvmeta_bscov_unstructured.ado:322`. (`berkey.dta` `mm1` and `telomerase2.dta` `reml` both match exact ground truth.)
- **`bbachilles-dwlsmv`:** `test_asym.do`, `test_breaddiag.do`, and `test_acov.do` pass 100%; `test_admissible_rescov.do` hits `luinv(): singular matrix` (`rc 3352`), and `test_polychoric.do` has 2 numeric failures (though `rho-hat` matches to `1.11e-16`).
- **`roxanneconnelly-introduction-to-stata-workshop` & `vernongayle-statistical-modelling-in-stata`:** Contain intentional `stop` commands in classroom scripts.

---

## 5. Recommended next session order

1. **Quick win — `udiff-benjann` (MIT, 224K):** Trace `invalid numlist value: .`, fix, verify against exact R log-multiplicative/UNIDIFF `glm`/`optim` MLE, add `tests/r/testthat/test-wave30.R`, force-add project **#206**.
2. **High-value — `ivonesamplemr-remlapmot` (`ivmw`):** Fix the second `rolling` call (`rolling could not determine statistics to collect`) and verify against `cscripts/ivmw.log`. Optionally implement `ivregress liml`/`gmm` to unlock `ivtsps`/`ivtsri`.
3. **Probe `cmp-droodman` & `jmqaly-example-reddooranalytics`:** Check how far `cmp.mata` + `cmp.ado` get with our new `[R] ml` + multi-equation `moptimize()` engine; compare against `unit tests.log`.
4. **Broad `[R] ml` polish (optional):** General linear constraints `R b = r`, ado `lf`/`lf1` robust/cluster sandwich VCE, `ml score`, and `margins` support on generic `e(b)`/`e(V)` posted by `ml`/`ereturn post`.
5. **Run full verification before pushing:**
   ```sh
   nix develop -c bash -lc '
     set -eo pipefail
     cargo build --release -p dodo
     cargo test -p dodo
     cargo test -p stata-corpus
     cargo clippy --workspace --all-targets -- -D warnings
     DODO_BIN="$PWD/target/release/dodo" Rscript tests/r/testthat.R
   '
   ```
   Check any newly tracked corpus project for size (<50 MB) and LFS pointers (`grep -rn "git-lfs.github.com/spec/v1"`), keep [implemented.md](implemented.md) organized strictly by topic (**no Wave headings**), and verify all relative links in `docs/implemented.md`.

## 6. Environment notes

- Always run Rust/Clippy/R commands inside `nix develop` with `set -eo pipefail`.
- `python3` is not on the default `PATH` (use `bash`/`awk`/`Rscript`).
- CLI invocation is `dodo run <script.do>` (not `dodo <script.do>`).
- Never modify upstream files under `corpus/projects/`; copy scripts into temp dirs when experimenting.
- Do not commit `references/`, `.dodo/`, temp files, or unverified corpus projects.
