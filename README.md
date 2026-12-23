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

You can run any `.do` script non-interactively without a project config file:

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
| `--timeout-secs N` | Optional wall-clock execution timeout in seconds |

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

### 4. Interactive REPL (`dodo repl`)

For exploratory analysis or quick checks, start an interactive Stata session
with `dodo repl`:

```sh
dodo repl --workdir path/to/project
```

The REPL keeps your active dataset, frames, macros, scalars, matrices, and
estimation results alive across commands, supports multi-line `{ ... }` and
`program define ... end` blocks, and automatically picks up `adopath` from any
discovered `dodo-config.toml`:

```stata
dodo> clear
dodo> set obs 100
dodo> gen x = rnormal()
dodo> gen y = 2 + 3 * x + rnormal()
dodo> regress y x
dodo> exit
```

Flags supported by `dodo repl`: `--workdir DIR`, `--stata-version 19`,
`--allow-gui-noop`, and `--sandbox`.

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

Dodo is in active development and already executes a wide range of real-world
Stata 19 workflows end-to-end. The repository currently provides:

- A Nix flake with a Rust development shell, R/`haven`/`mice`/`testthat` oracle
  harness, and package builds for `dodo` and `stata-corpus`.
- A `dodo` CLI (`dodo run`, `dodo repl`, `dodo init --project`, `dodo pkg list`,
  `dodo pkg sync`) targeting **Stata 19** (`--stata-version 19`), with
  `dodo-config.toml` project configuration and unmodified community `.ado`
  package support (e.g., SSC `estout` and `winsor2`).
- A committed corpus of **14 open-licensed Stata projects** (**438 `.do` files**
  and **47 `.dta` datasets**) with manifests, DTA metadata, and provenance-tracked
  oracle tests across **43 R/`testthat` suites** + **47 Rust unit/manifest tests**.

### Highlights of currently supported Stata features

- **Data I/O & manipulation:** `use` (with `if`/`in`), `save` (atomic + `sync_all`),
  `input ... end`, `sysuse`, `import delimited` / `export delimited`,
  `import excel` (`.xlsx`/`.xls`/`.ods`), `append`, `merge` (`1:1`, `m:1`, `1:m`,
  full options), `joinby`, `collapse`, `contract`, `reshape` (`wide`/`long`),
  `fillin`, `tsfill`, `ipolate` (with `epolate` & `by`), time-series operators
  (`L.`, `L#.`, `F.`, `D.`, `S.`),
  `generate`/`replace` (sequential lag/carry-forward & subscript assignment),
  `egen`, `destring`/`tostring`, `encode`/`decode`, `recode`, `mvencode`/`mvdecode`,
  `misstable`, `duplicates`, `sort`/`gsort`/`order`/`compress`, `expand`, `recast`,
  `preserve`/`restore`, `[D] frames` (`frame create|change|post|copy|drop|dir|reset`,
  `cwf`, `pwf`, `frame <name>: <cmd>`), `postfile`/`post`/`postclose`, value labels,
  and native extended missings (`.a`–`.z`).
- **Estimation, inference & resampling:** `regress` (Householder QR with rank-tracking
  collinearity omission, factor/interaction terms `i.`/`c.`/`#`/`##`/`ib#.`, weights,
  OLS/HC1/CR1/Stata 18–19 multiway `vce(cluster)`/`vce(bootstrap)`), `areg`,
  `xtreg` (`fe`/`re`), `ivregress 2sls`, `rreg`, `qreg`, `logit`, `probit`,
  `poisson` (`exposure()`/`offset()`/`irr`), `nbreg`, `tobit`, `heckman` (MLE &
  two-step), `ologit`, `oprobit`, `mlogit` (`baseoutcome()`/`rrr`), `glm`,
  `stset`/`stcox` (Breslow & Efron ties), `mixed`/`xtmixed` (ML & REML),
  `margins` (`dydx` & predictive margins with delta-method SEs), `predict`,
  `lincom`, `test`, `nlcom`, `testnl`, `estat hettest`, `hausman`, `estimates`,
  `bootstrap`, `bsample`, `simulate`, `statsby`, `rolling`, `clogit`, `cloglog`, `xtlogit`, `xtpoisson`, `newey`, `prais`, `sureg`, `mvreg`, `zip`, `zinb`, `truncreg`, `sts test`, `estat` (`hettest`/`vif`/`dwatson`/`bgodfrey`), `loneway`, `oneway`, `power twomeans`
  (unclustered & clustered), `ttest`, `prtest`, `sdtest`, `robvar`, `sktest`, `swilk`, `sfrancia`, `ksmirnov`, `ranksum`, `signrank`, `kwallis`,
  `correlate`/`pwcorr`, `spearman`, `ktau`, `summarize` (with `detail`), `_pctile`, `tabulate`,
  and `tabstat`.
- **Multiple Imputation (`[MI]`):** `mi set` (`wide`/`mlong`/`flong`), `mi register`,
  `mi query`, `mi describe`, `mi unset`, `mi passive`, `mi impute` (`regress`, `pmm`,
  `logit`, `poisson`, `ologit`, `mlogit`, `mvn` MCMC data augmentation, `monotone`,
  `chained`, and `by()`), `mi estimate` (Rubin's Rules + Barnard–Rubin small-sample
  df), `mi convert`, `mi extract`, `mi test` (Li et al. 1991), and `mi xeq`.
- **Programming & scripting:** `#delimit`, compound double quotes, nested/inline
  macros, `if`/`else`, `foreach`/`forvalues`/`while`, `by`/`bysort`, `capture`/`_rc`,
  `program`/`syntax`/`args`/`return`/`ereturn`/`sreturn`, `[P] matrix`, `mata:`
  (`st_data`, `st_matrix`, `st_numscalar`, `st_local`, `cross`, `invsym`), `file`,
  `tokenize`/`gettoken`, `c_local`, `numlist`, `log`, and `version`.

### Verification highlights

- **Real Stata 19 CSVs:** Full `eu-regional-ageing-productivity-stata` pipeline
  (`00`–`07`, 30 models, 102,572 sample keys) verified against all 7 real Stata 19 CSVs.
- **Real Stata logs & tables:** Verified digit-for-digit against `bertrand-mullainathan-replication`
  (`capstone.log`), `stataguide-accounting` printed Stata tables (DiD, 50-var collinear
  `logit`, and unmodified Ch5 bootstrap scripts), `mi-making-up` real Stata `estimates.dta`,
  UCLA OARC's published `poisson`, `ologit`, `mlogit`, `nbreg`, and `tobit` Stata output
  tables, and official Stata 19 manual tables (`heckman` on `womenwk.dta`, `stcox` on
  `drugtr.dta`, `mixed` on `pig.dta`, `clogit` on `clogitid.dta`/`lowbirth2.dta`,
  `kwallis` on `census.dta`, `statsby` on `auto.dta`, `rolling` on `ibm.dta`,
  `newey` on `idle2.dta`, `xtlogit, fe` on `union.dta`, `xtpoisson` (`fe`/`re`) on `ships.dta`,
  `prais` on `idle.dta`, `sureg` on `auto.dta`, `sts test` on `stan3.dta`,
  `estat dwatson`/`bgodfrey` on `qsales.dta`, `spearman`/`sdtest`/`sktest`/`swilk`/`sfrancia` on `auto.dta`,
  `zip`/`zinb` on `fish.dta`, `truncreg` on `laborsub.dta`, `ksmirnov` on `ksxmpl.dta`,
  `cloglog`/`mvreg` on `auto.dta`, and `robvar` on `stay.dta`).

See [docs/implemented.md](docs/implemented.md) for the full command inventory and
[docs/roadmap.md](docs/roadmap.md) for remaining work.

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
