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

## Quickstart

### 1. Run a `.do` file directly from the CLI

Dodo is non-interactive. You can run any `.do` script directly without a project
config file:

```sh
dodo run path/to/script.do \
  --workdir path/to/project \
  --ignore-cd \
  --username researcher \
  --allow-gui-noop
```

Common CLI flags:

| Flag | Purpose |
| --- | --- |
| `--workdir DIR` | Working directory for relative file paths (defaults to config `workdir` or cwd) |
| `--config PATH` | Explicit path to a `dodo-config.toml` file |
| `--stata-version 19` | Target Stata version (default: `19`) |
| `--ignore-cd` | Skip machine-specific `cd` commands in scripts |
| `--username NAME` | Value returned by `c(username)` (default: `dodo`) |
| `--quiet` | Suppress command output |
| `--allow-gui-noop` | Treat GUI/plotting commands (`browse`, `histogram`, `twoway`, `graph`) as non-fatal no-ops |
| `--sandbox` | Restrict all file/directory access strictly to `--workdir` |
| `--max-obs N` | Maximum number of observations allowed (default: `10000000`) |
| `--max-loop-iters N` | Maximum iterations for a `while` loop (default: `1000000`) |

### 2. Set up a project with `dodo-config.toml`

Scaffold a new project directory with `dodo init --project`:

```sh
dodo init --project my-study
cd my-study
dodo run
```

This creates a standard layout:

```text
my-study/
├── dodo-config.toml
├── README.md
├── .gitignore
├── do/
│   └── main.do
├── data/
├── output/
└── ado/
```

Every `dodo run` CLI flag can be configured in `dodo-config.toml`:

```toml
[project]
name = "my-study"
description = "Wage regression analysis"
authors = ["Jane Doe"]
entrypoint = "do/main.do"

[runtime]
workdir = "."
stata_version = "19"
ignore_cd = true
username = "dodo"
quiet = false
allow_gui_noop = true
sandbox = false
max_obs = 10000000
max_loop_iters = 1000000

[packages]
# Local .ado directories searched automatically (relative to project root)
adopath = ["ado"]
```

When you run `dodo run` inside the project (or pass `--config path/to/dodo-config.toml`),
Dodo automatically discovers `dodo-config.toml` and runs `[project].entrypoint`.
Settings follow the precedence **CLI flags > `dodo-config.toml` > built-in defaults**,
so you can still override any option or pass a different script on the command line:

```sh
dodo run do/robustness.do --quiet --sandbox
```

### 3. Community packages (SSC, GitHub, and local `.ado`)

Dodo executes community `.ado` packages **as-is**—it does not re-implement them
in Rust. Declare packages under `[[packages.community]]` in `dodo-config.toml`:

```toml
[packages]
adopath = ["ado"]

# Download from Boston College SSC
[[packages.community]]
name = "estout"
source = "ssc"

# Download from a GitHub repository (optional git tag/branch/commit in `version`)
[[packages.community]]
name = "reghdfe"
source = "github"
repo = "sergiocorreia/reghdfe"
version = "v6.12.3"

# Point to an existing local directory of .ado files
[[packages.community]]
name = "my_helpers"
source = "local"
path = "vendor/my_helpers"
```

Manage and sync declared packages with `dodo pkg`:

```sh
# Check declared packages and whether they are installed
dodo pkg list

# Download SSC/GitHub packages into .dodo/packages/<name>/ and verify local paths
dodo pkg sync

# Force re-download of cached packages
dodo pkg sync --force
```

Synced packages are stored in `.dodo/packages/<name>/` (gitignored by default)
and automatically added to Dodo's `adopath`, so `which <cmd>` and `.do` scripts
load their `.ado` files directly. See
[docs/specs/project-config.md](docs/specs/project-config.md) for the full
configuration specification.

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
│   ├── config.rs
│   ├── dataset.rs
│   ├── expression.rs
│   ├── interpreter.rs
│   ├── lexer.rs
│   ├── main.rs
│   ├── pkg.rs
│   └── regression.rs
├── tests/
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
