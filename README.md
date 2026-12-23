<p align="center">
  <img src="logo.png" alt="Dodo logo" width="320">
</p>

# Dodo

**Dodo** is an open-source, Stata-compatible runtime written in Rust. Its goal is
to run existing Stata `.do` scripts in Docker containers, servers, and other
environments without requiring a proprietary Stata installation or license.

Rather than recreating the entire Stata ecosystem, Dodo focuses on the commands,
language features, and workflows commonly used in real-world statistical and
econometric projects. It aims to execute existing scripts with results as close
as possible to those produced by Stata, including data transformations,
statistical calculations, and output files.

## Why Dodo?

Stata-based research workflows are often difficult to automate and reproduce
outside a proprietary runtime. Dodo aims to make them lightweight, reliable,
reproducible, and easy to deploy on open-source infrastructure.

## Corpus-first approach

A central part of the project is building a large, diverse corpus of real-world
Stata projects: `.do` scripts, `.dta` datasets, intermediate files, and expected
outputs. The corpus serves both as a development resource and as a compatibility
test suite, allowing Dodo's results to be compared systematically against
verified Stata outputs.

The first phase of work is therefore corpus acquisition: discovering and
collecting real Stata projects, analyzing their scripts and dependencies, and
recording oracle outputs with clear provenance. See [docs/plan.md](docs/plan.md)
for the corpus roadmap, [docs/implemented.md](docs/implemented.md) for the
currently implemented Stata commands, [docs/roadmap.md](docs/roadmap.md) for
remaining runtime gaps, [docs/stata-references.md](docs/stata-references.md) for
the Stata language and command reference basis, and
[docs/command-spec-template.md](docs/command-spec-template.md) for the
per-command specification format.

## Status

Dodo is at an early stage. The repository currently provides:

- A Nix flake with a Rust development shell and package builds for `dodo` and
  `stata-corpus`.
- A non-interactive `dodo run` CLI that parses a `.do` file, executes a growing
  subset of Stata commands, and writes datasets with the Rust `dta` crate.
- An initial `stata-corpus` CLI with inventory, corpus import, and `inspect-dta`
  commands.
- An initial committed corpus of 8 Stata projects, including 351 `.do` files
  and 25 `.dta` datasets, with generated manifests and DTA metadata.
- The initial project plan for building the Stata compatibility corpus and a
  report from inspecting the first seed repositories.

The runtime currently supports enough of Stata to run the corpus's full
`intro-to-stata` master pipeline (`extensions/module_E_project_structure.do`:
`code/02_cleaning_missings.do` → `code/03_generate_variables.do` →
`code/04_mincer_regression.do`) as well as `extensions/module_B_merge_append.do`,
including `use`, `save`, `erase`, `confirm` + `_rc`, `append`, `collapse`,
`merge` (`1:1`, `m:1`, `1:m`), `correlate`, `regress` (OLS with factor and
interaction terms `i.`, `c.#c.`, `c.##i.`, and `e()` / `e(sample)`), `predict`
(`xb` and `residuals`), `generate`, `replace`, `drop`, `keep`, `sort`/`gsort`,
`order`, `compress`, `count`, `summarize` (with `meanonly` and `r()` results),
`tabulate` (with `missing` and `summarize()`), `display` expressions, `version`,
value labels, `if`/`else` blocks, `foreach`/`forvalues` loops with
`break`/`continue`, `by`/`bysort` grouped commands, basic `egen` functions,
grouped `summarize`/`tabulate`, `rename`, `assert`, `preserve`/`restore`,
variable subscripts, macros, expressions, extended missing-value handling, and
preserved DTA metadata. Many commands and language features are still
unimplemented, and corpus discovery/analysis tooling is at an early stage.

## Running a do-file

Dodo is non-interactive for now. Run a do-file against a project working
directory:

```sh
cargo run -p dodo -- run path/to/script.do \
  --workdir path/to/project \
  --ignore-cd \
  --username adefebriady \
  --quiet
```

`--ignore-cd` skips machine-specific `cd` commands so corpus scripts can be run
from a reproducible working directory. The runner currently writes output
files relative to `--workdir`; the repository's first end-to-end example runs
`corpus/projects/intro-to-stata/files/code/02_cleaning_missings.do` and writes
`data/simulated/wage_survey_clean.dta`.

## Development

Enter the development shell:

```sh
nix develop
```

Build, test, and run:

```sh
cargo build --workspace
cargo test --workspace
Rscript tests/r/testthat.R
cargo run -p dodo -- --help
cargo run -p dodo -- run path/to/script.do --workdir path/to/project --ignore-cd --quiet
cargo run -p stata-corpus -- --help
cargo run -p stata-corpus -- inventory path/to/project
```

Build packaged binaries through Nix:

```sh
nix build
./result/bin/dodo
nix build .#stata-corpus
./result/bin/stata-corpus --help
```

## Repository layout

```text
.
├── Cargo.toml
├── Cargo.lock
├── AGENTS.md
├── CONTRIBUTING.md
├── flake.nix
├── flake.lock
├── LICENSE
├── README.md
├── corpus/
│   ├── README.md
│   └── projects/
│       └── <project>/
│           ├── files/
│           └── manifest.toml
├── docs/
│   ├── command-spec-template.md
│   ├── corpus-seed-inspection.md
│   ├── implemented.md
│   ├── plan.md
│   ├── roadmap.md
│   ├── specs/
│   └── stata-references.md
├── scripts/
│   └── fetch-stata-manual.sh
├── src/
│   ├── dataset.rs
│   ├── expression.rs
│   ├── interpreter.rs
│   ├── main.rs
│   └── regression.rs
├── tests/
│   ├── critical_bugs.rs
│   └── r/
│       ├── testthat.R
│       └── testthat/
│           ├── helper-dodo.R
│           └── test-*.R
├── vendor/
│   └── dta/
└── stata-corpus/
    ├── Cargo.toml
    ├── src/
    │   ├── analyzer.rs
    │   ├── dta_info.rs
    │   ├── import.rs
    │   ├── inventory.rs
    │   └── main.rs
    └── tests/
        └── corpus_manifest.rs
```

## Contributing

Contributions—including LLM-assisted and agent-authored PRs—are very welcome!
See [CONTRIBUTING.md](CONTRIBUTING.md) for the spec-first, test-driven workflow
(and [AGENTS.md](AGENTS.md) for agent conventions).

## License

Dodo is licensed under the European Union Public Licence, version 1.2
(`EUPL-1.2`). See [LICENSE](LICENSE) for the full licence text.
