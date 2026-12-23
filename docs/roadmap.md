# Dodo roadmap: remaining fixes

This document tracks the review findings and follow-up work that remain after
the correctness, safety, and initial language/command fixes.

## Completed in this pass

- Atomic `save`: writes to a temporary file in the destination directory and
  renames on success, so failed saves cannot destroy an existing `.dta` file.
- `sort`, `gsort`, `order`, and `compress` are implemented instead of no-ops.
- `in` row ranges are parsed and applied rather than silently discarded.
- `summarize ... if` and other qualifiers are honored; unknown variables error.
- Unary minus precedence matches Stata (`-2^2 == -4`).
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

## Remaining fixes

### 1. Correctness and data model

- **Typed column storage:** replace the row-oriented `Vec<Vec<Cell>>` dataset
  with typed columns, including native extended-missing storage, to avoid
  cloning every cell and to make per-column operations cheaper and safer.
- **Full lexer:** replace remaining ad-hoc line/string parsing with a single
  lexer that consistently handles comments, continuations, quoting, macro
  references, and statement/block boundaries.
- **Left-side subscripts and assignments:** support commands such as
  `replace var[i] = ...` and matrix/estimation subscript expressions.
- **Grouped command coverage:** support `by`/`bysort` for more commands (for
  example grouped `count`, `list`, and additional `egen` functions) and preserve
  exact Stata group ordering/missing-value edge cases.
- **Storage coercion edge cases:** verify rounding, overflow-to-missing, string
  truncation, and type-specific `compress` behavior against Stata.
- **Additional `egen` functions and options:** implement the remaining commonly
  used functions and options rather than only the current basic subset.

### 2. Language and command gaps

- **`program define` / `program drop`:** support user-defined programs,
  arguments, `syntax`, return values, and `capture program drop`.
- **Extended macro/expression features:** support local expression macros such
  as `` `=_N' ``, `r()`/`e()` results, `tempvar`, `tempfile`, and `scalar`.
- **Data manipulation commands:** add `merge`, `append`, `reshape`, `duplicates`,
  `destring`, `tostring`, `collapse`, and related common workflow commands.
- **Output/statistics commands:** implement common reporting and estimation
  commands (`describe`, `list`, `regress`, etc.) or explicitly reject their
  unsupported options; currently several output-only commands remain no-ops.
- **Control-flow completeness:** support `return`, `exit` variants, and any
  remaining loop/program control-flow semantics.

### 3. Safety and deployment

- **Path sandboxing:** add an opt-in mode (for server/Docker use) restricting
  do-file reads, writes, `cd`, `do`, and nested scripts to an allowed root
  directory. Currently do-files can access any path the process can.
- **Resource limits:** guard against runaway loops, huge `set obs`, and
  recursive includes with configurable limits/timeouts.
- **Save durability:** consider syncing the temporary file before rename for
  crash-consistency guarantees beyond atomic replacement.

### 4. Verification and corpus

- **Stata oracle outputs:** record real Stata outputs for representative
  scripts and compare Dodo results against them; the current end-to-end test
  still validates behavior against Rust-written expectations.
- **Corpus coverage:** measure and expand the number of executable corpus
  scripts that run to completion; many are markup templates, so track plain
  scripts separately.
- **CI coverage:** add packaging (`nix build`) verification and optionally a
  formatting check to the existing test/Clippy workflow.
- **Commit recovered corpus files:** the 306 previously ignored corpus files are
  staged locally but still need to be committed.

