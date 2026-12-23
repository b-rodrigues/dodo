# Dodo implementation roadmap

This roadmap tracks concrete runtime gaps and next milestones discovered while
auditing and testing Dodo against the Stata reference manuals
([stata-references.md](stata-references.md)) and the corpus
([plan.md](plan.md)).

## Current baseline

Implemented and covered by Rust unit tests (`cargo test`) and the R + `haven` +
`testthat` suite (`Rscript tests/r/testthat.R`):

- **Data I/O & metadata:** `use [, clear]`, `save [, replace]` (auto-`.dta`),
  `clear`, `label variable`, preservation of dataset/variable/value labels and
  display formats.
- **Data transformations:** `generate`/`gen` (`byte`, `int`, `long`, `float`,
  `double`, `str#`, `if`), `replace` (`if`), `drop` (varlist and `if`), `keep`
  (varlist and `if`).
- **Expressions & functions:** arithmetic (`+`, `-`, `*`, `/`, `^`, unary `-`),
  string `+` and `*`, relational (`==`, `!=`/`~=`, `<`, `<=`, `>`, `>=` with
  Stata missing-value ordering), logical (`&`, `|`, `!`/`~`), `_n`/`_N`,
  `c(username)`/`c(pwd)`/`c(stata_version)`/`c(os)`, and core functions
  (`cond`, `missing`, `ln`/`log`, `exp`, `sqrt`, `abs`, `floor`, `ceil`,
  `round`, `int`, `min`, `max`).
- **Inspection & output:** `count [if]`, `summarize`/`sum`, `tabulate`/`tab`,
  `display`/`di`.
- **Control flow & scripts:** `local`, `global`, `if`/`else if`/`else`, `do`,
  `run`, `include`, `cd` (`--ignore-cd`), `exit [code]`, prefixes (`capture`,
  `quietly`/`qui`, `noisily`/`noi`), comments (`*`, `//`, `/* */`), and `///`
  continuations.

## Priority gaps to address next

### 1. Stored/returned results (`r()`, `e()`, `s()`)
- Populate `r()` results from `summarize` (`r(N)`, `r(mean)`, `r(sd)`, `r(Var)`,
  `r(min)`, `r(max)`, `r(sum)`), `count` (`r(N)`), and `tabulate` (`r(N)`,
  `r(r)`).
- Support reading `r(...)`, `e(...)`, `s(...)` in expressions and `display`.
- Pair with command-level `expected-results.json` oracle checks.

### 2. Qualifier completeness (`in` and `if`)
- Implement `in` row-range qualifiers (e.g., `in 1/5`, `in -3/L`, `in 10`) in
  `generate`, `replace`, `drop`, `keep`, `count`, `summarize`, and `tabulate`.
  Currently `in` is silently stripped in `split_expr_qualifiers()`.
- Support `if` qualifiers on `summarize` and `tabulate`.

### 3. Extended missing values (`.a`–`.z`)
- Preserve extended missing values `.a`–`.z` through `Dataset::from_dta()` and
  `Dataset::to_dta()` instead of collapsing them to system missing `.`.
- Implement Stata's full missing-value ordering:
  `all finite numbers < . < .a < .b < ... < .z`.
- Verify round-trip fidelity with `haven::tagged_na()` in the R oracle suite.

### 4. Macro expansion correctness
- Separate `local` (`` `name' ``) and `global` (`$name`, `${name}`) expansion
  properly instead of expanding `$name` for locals.
- Eliminate prefix-collision bugs caused by iterating a `HashMap` in arbitrary
  order (e.g., `$x` matching inside `$x2`); tokenize macro references properly
  and support nested local expansion (`` ``name'' ``).
- Add `foreach`, `forvalues`, and `while` loops.

### 5. Replace no-op stubs with real semantics
Currently accepted silently as no-ops:
- **Ordering & reshaping:** `sort`, `gsort`, `order`, `compress`.
- **Labels & metadata:** `label data`, `label define`, `label values`,
  `label drop`.
- **Inspection & logging:** `describe`/`des`, `list`, `log`, `notes`/`note`.

### 6. Command specifications & low-level unit tests
- Write clean-room per-command specs under `docs/specs/<command>.md` using
  [command-spec-template.md](command-spec-template.md) before implementing new
  commands or major options.
- Maintain Rust-level unit tests for low-level language rules (operator
  precedence, associativity, missing-value algebra, string operators, tokenizer
  edge cases) grounded directly in Stata User's Guide Chapters 11–13 and 18.
- Maintain R + `haven` + `testthat` oracle tests under
  [tests/r/](../tests/r/testthat.R) for end-to-end `.dta` and command
  verification.
