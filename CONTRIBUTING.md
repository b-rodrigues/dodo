# Contributing to Dodo

Thank you for your interest in contributing to **Dodo**!

**LLM-assisted and agent-authored contributions are more than welcome.** If you
are using an AI coding agent (or you *are* one), read [AGENTS.md](AGENTS.md)
first—it encodes the repository's specification, testing, and clean-room rules.

## How we build Dodo: spec-first, test-driven development

Our workflow is intentionally simple and repeatable: **pick a command → verify
Stata's exact behavior → write failing tests → implement → open a PR.**

### 1. Pick a command or feature

- Check [docs/roadmap.md](docs/roadmap.md) for current gaps and priorities
  (or pick a command needed by a script in [corpus/](corpus/README.md)).
- Focus on one command or one tightly scoped language feature per PR.

### 2. Study how Stata actually works

We need exact expected behavior for **both printed output and returned results**
(`r()`, `e()`, `s()`), plus data/metadata effects, error cases, and missing
values (`.` and `.a`–`.z`).

- **If you have access to a licensed Stata installation (ideal):**
  Run focused test cases in Stata and contribute oracle fixtures under
  `tests/<command>/<case>/` (`input.do`, `input.dta`, `expected.log`,
  `expected.dta`, and `expected-results.json`), recording your Stata version,
  OS, execution settings, and random seed (`provenance: stata_verified`).
- **If you do not have Stata:**
  Use the official Stata manuals and annotated outputs listed in
  [docs/stata-references.md](docs/stata-references.md). Inside `nix develop`,
  fetch the specific per-chapter or per-command PDF locally into the gitignored
  `references/` directory:

  ```sh
  ./scripts/fetch-stata-manual.sh rsummarize dcount u13
  ```

  This creates `references/text/<entry>.txt` (layout-preserved; best for Stata
  output tables and syntax diagrams) and `references/md/<entry>.md` (best for
  prose and searching). Read the **entire** entry—including *Options*, *Stored
  results*, and *Methods and formulas*.
- **Write a clean-room spec:**
  Summarize the command's behavior in your own words under
  `docs/specs/<command>.md` using
  [docs/command-spec-template.md](docs/command-spec-template.md) (see
  [docs/specs/summarize.md](docs/specs/summarize.md) for an example).

### 3. Write tests first (TDD)

Write failing tests with verified expected values *before* changing runtime
code, confirm they fail, then implement until they pass:

- **Rust unit tests (`cargo test`)** for low-level language and runtime logic:
  - Tokenizing, parsing, operator precedence (e.g., `-2^2 == -4`),
    missing-value algebra/truthiness, storage coercion, macro expansion,
    subscripts, and `r()`/`e()`/`s()` lookup.
- **R + `haven` + `testthat` tests (`tests/r/testthat/`)** for end-to-end
  command and `.dta` verification:
  - Uses `haven` (**ReadStat**) as an independent `.dta` reader/writer so we
    cross-check Dodo's `.dta` serialization rather than testing Dodo only with
    its own reader.
  - Use the helpers in [tests/r/testthat/helper-dodo.R](tests/r/testthat/helper-dodo.R):
    `run_do_string()`, `run_oracle_case()`, `expect_dta_equal()`, and
    `expect_dta_matches_df()` (checks dimensions, variable names/order, exact
    or explicit-tolerance values, extended missing tags `.a`–`.z`, variable and
    value labels, and Stata display formats).

  - **Be careful when using R as an independent numerical oracle:** R's
    defaults do **not** always match Stata's exact definitions! Always prefer
    real Stata logs/CSVs or the official Stata manual *Methods and formulas*
    first, and when cross-checking with R, match Stata's exact formulas:
    - `regress ..., vce(robust)` uses **HC1** (`N / (N - K)`), whereas
      `sandwich::vcovHC` defaults to HC3 and `estimatr::lm_robust` defaults to
      HC2.
    - `regress ..., vce(cluster g)` uses `(G / (G - 1)) * ((N - 1) / (N - K))`
      with `t(G - 1)` inference, while `ivregress 2sls ..., vce(cluster g)`
      omits the finite-sample correction unless `, small` is specified.
    - Quantiles (`summarize, detail`, `xtile`, `_pctile`) use Stata's
      definition (analogous to R's `quantile(..., type = 2)`), not R's default
      `type = 7`.
    - `rreg` (Cook's D > 1 screening, Huber + biweight IRLS, Street–Carroll–Ruppert
      pseudovalue SEs) differs from `MASS::rlm`.

### 4. Run all checks locally

Enter the Nix development shell (which provides Rust, Clippy, `poppler-utils`,
and R with `haven`, `testthat`, and `jsonlite`):

```sh
nix develop
```

Then build and run every check:

```sh
cargo build --workspace
cargo test --workspace
cargo clippy --workspace --all-targets -- -D warnings
Rscript tests/r/testthat.R
```

### 5. Open a Pull Request

In your PR description, please include:

- Which command(s) or language feature(s) were added or fixed.
- How expected values were verified:
  - `stata_verified` (run in Stata — include Stata version and OS), or
  - Official Stata manual / annotated output (link the manual entry or page).
- Confirmation that `cargo test`, `cargo clippy`, and `Rscript tests/r/testthat.R`
  all pass.

## Clean-room and licensing rules

- **Never commit anything under `references/`** (StataCorp PDFs or converted
  `.txt`/`.md` files). `/references/` is gitignored and local-only.
- **Never copy verbatim text** from Stata manuals into the repository; write
  original specifications in your own words and link to the official manual URL.
- **Respect third-party licenses** when adding projects to `corpus/`—never
  commit proprietary or non-redistributable datasets or book companion files.
- All contributions to Dodo are licensed under the **EUPL-1.2** (see
  [LICENSE](LICENSE)).
