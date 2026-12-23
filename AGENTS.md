# Agent rules for Dodo

This file defines working conventions for agents and contributors developing
**Dodo** (the Rust Stata-compatible runtime in `src/`) and **`stata-corpus`**
(the corpus tooling in `stata-corpus/`).

## 1. Environment and build commands

- Use the Nix development shell (`nix develop`) for Rust tooling (`cargo`,
  `rustc`, `clippy`, `rustfmt`), local reference utilities (`curl`,
  `pdftotext` from `poppler-utils`), and the R oracle test harness (`Rscript`
  with `haven`, `testthat`, and `jsonlite`).
- Keep `dodo` and `stata-corpus` cleanly separated as workspace crates.

## 2. Specification-first workflow for Stata features

- Treat [docs/stata-references.md](docs/stata-references.md) as the reference
  basis for three complementary sources of truth:
  1. **Official Stata manuals** — semantic specification (syntax, options,
     expressions, data/metadata effects, returned results, errors).
  2. **Stata programming books & companion scripts** — idiomatic programs and
     workflows.
  3. **Annotated outputs (e.g., UCLA OARC) and Stata logs** — concrete
     command-to-output expectations.
- Follow the recommended study and implementation progression in
  [docs/stata-references.md](docs/stata-references.md): language syntax (`u11`)
  -> macros and programming (`u18`) -> programming reference (`psyntax`,
  `macro`, `return`, etc.) -> base commands -> data management -> real-world
  workflows.
- Before implementing or substantially extending a Stata command:
  1. Read the command's **full** Stata manual entry locally—not just the top
     syntax line.
  2. Write or update a concise, clean-room specification under
     `docs/specs/<command>.md` using
     [docs/command-spec-template.md](docs/command-spec-template.md).
  3. Explicitly specify **both printed output and returned results** (`r()`,
     `e()`, `s()`), along with data/metadata effects, error return codes, and
     edge cases (missing values `.` and `.a`..`.z`, strings, empty datasets,
     `if`/`in` qualifiers).
  4. Update [docs/implemented.md](docs/implemented.md) when adding or
     substantially extending a command or language feature.
- **Target Stata version policy:** target **Stata 19** (`--stata-version 19`,
  the default) as the baseline specification. Only add previous versions to
  `StataVersion` when specific, clearly documented version-gated compatibility
  behaviors are implemented and tested (see [docs/specs/version.md](docs/specs/version.md)).

## 3. Fetching and converting Stata manuals locally

- Fetch only the specific per-chapter or per-command PDF you are actively
  working on—never bulk-download entire multi-thousand-page manuals.
- Use [scripts/fetch-stata-manual.sh](scripts/fetch-stata-manual.sh) inside
  `nix develop`:

  ```sh
  ./scripts/fetch-stata-manual.sh u11 u18 psyntax
  ./scripts/fetch-stata-manual.sh rsummarize dgenerate rlog
  ./scripts/fetch-stata-manual.sh --url https://www.stata.com/manuals17/gsm16.pdf gsm16
  ```

- Converted files are written to the gitignored `references/` directory:
  - `references/pdfs/<entry>.pdf` — original PDF
  - `references/text/<entry>.txt` — layout-preserved text (`pdftotext -layout`);
    **prefer this file** when checking Stata output tables, column alignment,
    and syntax diagrams.
  - `references/md/<entry>.md` — readable Markdown; convenient for prose and
    searching.

## 4. Copyright, licensing, and clean-room boundaries

- **Never commit anything under `references/`** (StataCorp PDFs or converted
  `.txt`/`.md` files). `/references/` is gitignored and must remain local-only.
- **Never copy verbatim text** from Stata manuals into the repository. Always
  distill specifications into original, clean-room documentation in your own
  words and link to the official manual URL.
- **Respect third-party licensing:** do not commit proprietary or
  non-redistributable book companion files (such as Stata Press downloads) into
  `corpus/` unless their license explicitly permits redistribution. Keep
  license, attribution, and provenance metadata attached to every corpus
  project.

## 5. Corpus safety and oracle testing

- **Static and safe collection:** treat downloaded corpus repositories as
  untrusted. Never execute corpus `.do` files or package installers
  (`ssc install`, `net install`) during discovery or static analysis.
- **Oracle provenance:** never treat checked-in logs or datasets as
  `stata_verified` unless confirmed by an actual Stata execution. Always record
  provenance (`stata_verified`, `author_published`, `independently_verified`,
  `inferred`, `unverified`).
- **Command-level oracle tests:** pair command implementations with focused
  oracle test cases under `tests/<command>/<case>/` containing `input.do`,
  `input.dta`, `expected.log`, `expected.dta`, and `expected-results.json`
  (capturing `r()`/`e()`/`s()`, scalars, macros, and error codes). Record Stata
  version, OS, execution settings, and random seed for every reference run.
- **Dataset and numerical comparisons:** compare `.dta` files logically (values,
  storage types, missing-value codes, variable/value labels, formats, sort
  order, characteristics) rather than relying solely on raw file hashes. Never
  silently substitute approximate tolerances for exact equality.
- **Independent ReadStat verification (R + `testthat` + `haven`):** use the R
  test harness under [tests/r/](tests/r/testthat.R) (`expect_dta_equal()`,
  `run_dodo()`, `run_oracle_case()`) to validate Dodo-generated `.dta` files
  against Stata ground truth with an independent reader (`haven`/ReadStat).
  Run it after building `dodo` with:

  ```sh
  cargo build -p dodo
  Rscript tests/r/testthat.R
  ```
