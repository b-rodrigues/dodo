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
| `--allow-gui-noop` | Treat unsupported GUI/plotting commands (`browse`, `edit`, `graph export *.pdf`) as non-fatal no-ops (SVG plotting via `histogram`, `scatter`, `line`, `tsline`, `twoway`, and `graph export *.svg` works natively without this flag) |
| `--sandbox` | Restrict all file/directory access strictly to `--workdir` |
| `--max-obs N` | Maximum number of observations allowed (default: `10000000`) |
| `--max-loop-iters N` | Maximum iterations for a `while` loop (default: `1000000`) |
| `--timeout-secs N` | Optional wall-clock execution timeout in seconds |
| `--log` | Tee a plain-text session log to `<script>.log` (or `dodo.log` for `-e`/`-`) while keeping `stdout` output-only |
| `--log-file FILE` | Tee a plain-text session log to `FILE` (enforces `--sandbox`) |
| `--log-append` | Append to the session tee log instead of truncating (implies `--log` when no log file is configured) |
| `--no-log` | Disable session tee logging configured in `dodo-config.toml` |
| `--no-profile` | Skip automatic `profile.do` startup execution |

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
log = false
# log_file = "output/session.log"
no_profile = false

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
estimation results alive across commands, supports multi-line `///`, `{ ... }`,
`program define ... end`, `mata ... end`, `input ... end`, and `/* ... */`
blocks, and automatically picks up `adopath` from any discovered
`dodo-config.toml`. It includes:

- **Context-aware Tab completion** for Stata commands, user/ado programs,
  subcommands, options (after `,`), dataset variables (including `i.`/`c.`/`L.`
  prefixes), local/global macros (`` ` ``, `$`), stored results (`r(`, `e(`,
  `s(`), frames, scalars, matrices, value labels, and file paths
- **Inline history hints**, reverse search (`Ctrl-R`), **Stata syntax
  highlighting**, and matching bracket highlights (respects `NO_COLOR`)
- **Dynamic prompt** showing the active frame and dataset dimensions
  (e.g., `dodo [74x12]> `), plus continuation prompts (`mata> `, `prog> `,
  `data> `)
- **Dot-commands**: `.help`, `.vars [filter]`, `.frames`, `.macros`, `.scalars`,
  `.matrices`, `.programs`, `.results`, `.status`, `.run <file.do>`,
  `.timing [on|off]`, `.color [on|off]`, `.quit`

```stata
dodo> clear
dodo> set obs 100
dodo [100x0*]> gen x = rnormal()
dodo [100x1*]> gen y = 2 + 3 * x + rnormal()
dodo [100x2*]> regress y x
dodo [100x2*]> exit
```

Flags supported by `dodo repl`: `--config FILE`, `--workdir DIR`,
`--stata-version 19`, `--allow-gui-noop`, `--sandbox`, `--no-banner`,
`--no-color`, `--timing`, `-e CODE`, `--history FILE`, `--no-profile`, and
`--framed`.

You can also run inline snippets (`dodo -e "di 2+2"`, `dodo run -e "..."`),
pipe code from stdin (`dodo run -`), and generate shell completions
(`dodo completions bash|zsh|fish`).

### 5. Command help & Stata 19 manual lookup (`dodo --help <cmd>` / `dodo help <cmd>`)

Look up Dodo's supported syntax and the official Stata 19 manual web page for any
command directly from the CLI or inside `dodo repl`:

```sh
dodo --help xtreg
dodo help teffects
dodo help svy --open        # opens the official Stata 19 manual page in your browser
dodo help --list            # list all built-in help topics
dodo help --search panel    # search built-in help entries
```

For commands not in the built-in summary catalog, Dodo still provides the
official Stata web help link (`https://www.stata.com/help.cgi?<topic>`).

### 6. Headless SVG plotting

Dodo includes a zero-dependency pure-Rust SVG renderer for `histogram`,
`scatter`, `line`, `tsline`, and multi-layer `twoway (scatter|line|connected|bar)`
plots, exporting directly via `graph export file.svg, replace` or
`saving(file.svg, replace)`—no display server or `--allow-gui-noop` required:

```stata
histogram price, bin(10) frequency title("Price Distribution")
graph export "price_hist.svg", replace

twoway (scatter mpg weight) (line yhat weight), title("MPG vs Weight")
graph export "mpg_weight.svg", replace
```

### 7. Logging, `cmdlog`, and `profile.do`

Dodo supports Stata-compatible **plain-text** logging in `.do` files and
`dodo repl`, plus cross-platform CLI tee logging in `dodo run` (full SMCL body
markup is planned for a later release).

- **Plain-text session logs (`log`):** Use `log using`, `log off`/`on`,
  `log query`, and `log close` just like in Stata. Concurrent named logs are
  supported with `name(...)`, and `log close _all` closes every open handle.
  Customize defaults with `set logtype text`, `set logmsg off`, and
  `set linesize #`, suppress open/close banners with `nomsg` (or restore them
  with `msg`), and dump recent buffered output with
  `translate @Results recovered.txt`.

  ```stata
  capture log close
  log using "session.log", text replace

  summarize mpg weight
  log off
  * paused output is omitted from the log
  log on
  display "resumed"

  log query
  log close
  ```

  Use `append` instead of `replace` to continue an existing log file.

- **Command-only logs (`cmdlog`):** Record top-level commands verbatim—without
  `. ` prompts or output tables—alongside or independently of a full `log`:

  ```stata
  cmdlog using "commands.txt", replace
  * ... run commands ...
  cmdlog off
  cmdlog on
  cmdlog close
  ```

- **Non-interactive CLI tee (`dodo run`):** By default, `dodo run` streams
  output-only to `stdout` without creating stray `.log` files so it composes
  cleanly with pipes and redirection. Enable the built-in cross-platform tee
  (Linux, macOS, Windows) to write a full plain-text transcript (header,
  `. <cmd>` echoes, output tables, errors, and footer) to disk while keeping
  `stdout` clean:

  ```sh
  dodo run analysis.do --log                          # writes analysis.log
  dodo run analysis.do --log-file output/session.log  # custom path (--sandbox checked)
  dodo run analysis.do --log-append                   # appends instead of truncating
  dodo run analysis.do --no-log                       # overrides [runtime] log/log_file
  ```

  You can also turn tee logging on by default in `dodo-config.toml` via
  `[runtime]` `log = true` or `log_file = "output/session.log"`.

- **Automatic startup scripts (`profile.do`):** Both `dodo repl` (excluding
  `--framed`) and `dodo run` execute the first matching `profile.do` once at
  startup unless `--no-profile` or `DODO_NO_PROFILE=1` is set:
  1. `DODO_PROFILE` (environment variable; checked against `--sandbox`)
  2. `<workdir>/profile.do`
  3. `<adopath>/profile.do` *(skipped under `--sandbox`)*
  4. `~/.dodo/profile.do` *(skipped under `--sandbox`)*
  5. `~/profile.do` *(skipped under `--sandbox`)*

See [docs/specs/log.md](docs/specs/log.md) for the full specification,
supported abbreviations, error codes, and stored `r()` results.

## Companion R package: `rhea`

[**rhea**](https://github.com/b-rodrigues/rhea) is the companion R package for
running Dodo from R, executing `.do` scripts and inline snippets, and comparing
generated `.dta` outputs against ground truth. Both Dodo's R oracle suite
(`tests/r/testthat.R`) and its Stata 19 Base Reference Manual suite
(`tests/r/manual-base/runner.R`, currently **109/109 passing**) are built on
`rhea`.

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
- A `dodo` CLI (`dodo run`, `dodo repl`, `dodo help <cmd>` / `dodo --help <cmd>`,
  `dodo init --project`, `dodo pkg list`, `dodo pkg sync`) targeting **Stata 19**
  (`--stata-version 19`), with `dodo-config.toml` project configuration and
  **8 unmodified SSC community `.ado` packages** verified end-to-end (`estout`,
  `winsor2`, `distinct`, `simsum`, `regsave`, `regsave_tbl`, `texsave`, and
  `appendfile`).
- A committed corpus of **25 open-licensed Stata projects** (**499 `.do` files**
  and **62 `.dta` datasets**) with manifests, DTA metadata, and provenance-tracked
  oracle tests across **60 R/`testthat` suites** + **48 Rust unit/manifest tests**.

### Highlights of currently supported Stata features

- **Data I/O & manipulation:** `use` (with `if`/`in`), `save` (atomic + `sync_all`),
  `input ... end`, `sysuse`, `import delimited` / `export delimited`, `insheet` /
  `outsheet`, `import excel` (`.xlsx`/`.xls`/`.ods`), `filefilter`, `append`,
  `merge` (`1:1`, `m:1`, `1:m`, legacy `merge` with `uniqusing`/`uniqmaster`, full
  options), `joinby`, `collapse`, `contract`, `reshape` (`wide`/`long`), `fillin`,
  `tsfill`, `ipolate` (with `epolate` & `by`), time-series operators
  (`L.`, `L#.`, `L(a/b).`, `F.`, `D.`, `S.`), Stata date/time functions
  (`td()`, `tm()`, `tq()`, `mdy()`, `ym()`, `yq()`, `year()`, `month()`, `day()`,
  `quarter()`, `dow()`, `tin()`, `twithin()`), `generate`/`replace` (sequential
  lag/carry-forward, running `sum()`, row-wise `regexm()`/`regexs()`, auto string
  inference & widening, subscript assignment), `egen`, `destring`/`tostring`
  (with `format()`), `encode`/`decode`, `recode`, `mvencode`/`mvdecode`,
  `misstable`, `duplicates`, `sort` (including `stable`)/`gsort`/`order`
  (`before()`/`after()`)/`move`/`compress`, `expand`, `recast`, `describe using`,
  `preserve`/`restore`, `[D] frames` (`frame create|change|post|copy|drop|dir|reset`,
  `cwf`, `pwf`, `frame <name>: <cmd>`), `postfile`/`post`/`postclose`, value labels,
  and native extended missings (`.a`–`.z`).
- **Estimation, causal, survey, panel & time series:** `regress` (Householder QR
  with rank-tracking collinearity omission, factor/interaction terms
  `i.`/`#.`/`c.`/`#`/`##`/`ib#.`, weights, OLS/HC1/CR1/Stata 18–19 multiway
  `vce(cluster)`/`vce(bootstrap)`), `areg`, `xtreg` (`fe` & Swamy–Arora GLS `re`),
  `xtivreg ..., fe`, `xtlogit`, `xtpoisson`, `ivregress 2sls`, `rreg`, `qreg`,
  `logit`/`logistic`, `probit`, `poisson` (`exposure()`/`offset()`/`irr`), `nbreg`,
  `zip`, `zinb`, `tobit`, `truncreg`, `heckman` (MLE & two-step), `ologit`,
  `oprobit`, `mlogit` (`baseoutcome()`/`rrr`), `clogit`, `cloglog`, `glm`,
  `sureg`, `mvreg`, `newey`, `prais`, `dfuller`, `pperron`, `varsoc`, `var`,
  `stset`/`stcox` (Breslow & Efron ties), `sts test`, `mixed`/`xtmixed` (ML &
  REML), `melogit` (15-pt Gauss–Hermite quadrature), `mepoisson` (adaptive
  Gauss–Hermite `mvaghermite`), `svyset` & `svy [, subpop(...)]:` (`regress`,
  `logit`, `logistic`, `probit`, `poisson`, `mean`, `total`, `proportion`),
  `teffects` (`ra`, `ipw`, `aipw` with exact stacked GMM VCE), `didregress` /
  `xtdidregress`, `factor ..., pcf` + `predict`, `alpha`, `margins` (`dydx` &
  predictive margins with delta-method SEs), `predict`, `lincom`, `test`, `nlcom`,
  `testnl`, `hausman`, `estimates`, `bootstrap`, `bsample`, `simulate`, `statsby`,
  `rolling`, `estat` (`hettest`/`vif`/`dwatson`/`bgodfrey`/`durbina`/`gof`/`icc`),
  `loneway`, `oneway`, `power twomeans` (unclustered & clustered), `ttest`,
  `prtest`, `sdtest`, `robvar`, `sktest`, `swilk`, `sfrancia`, `ksmirnov`,
  `ranksum`, `signrank`, `kwallis`, `correlate`/`pwcorr`, `spearman`, `ktau`,
  `summarize` (with `detail`), `_pctile`, `tabulate` (with `generate()`), and
  `tabstat`.
- **Headless SVG Graphics:** `histogram`, `scatter`, `line`, `tsline`,
  `twoway (scatter|line|connected|bar)`, `saving(*.svg)`, and
  `graph export *.svg, replace`.
- **Multiple Imputation (`[MI]`):** `mi set` (`wide`/`mlong`/`flong`), `mi register`,
  `mi query`, `mi describe`, `mi unset`, `mi passive`, `mi impute` (`regress`, `pmm`,
  `logit`, `poisson`, `ologit`, `mlogit`, `mvn` MCMC data augmentation, `monotone`,
  `chained`, and `by()`), `mi estimate` (Rubin's Rules + Barnard–Rubin small-sample
  df), `mi convert`, `mi extract`, `mi test` (Li et al. 1991), and `mi xeq`.
- **Programming & scripting:** `#delimit`, compound double quotes, nested/inline
  macros, `if`/`else`, `foreach`/`forvalues`/`while`, `by`/`bysort`, `capture`/`_rc`,
  `program`/`syntax`/`args`/`return`/`ereturn`/`sreturn`, `[P] matrix`, `mata:`
  (`st_data`, `st_matrix`, `st_numscalar`, `st_local`, `cross`, `invsym`), `file`,
  `tokenize`/`gettoken`, `c_local`, `numlist`, `log`/`cmdlog`, and `version`.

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
  `cloglog`/`mvreg` on `auto.dta`, `robvar` on `stay.dta`, `xtreg, re` & `xtivreg, fe`
  on `nlswork.dta`, `varsoc`/`var` on `lutkepohl2.dta`, `dfuller`/`pperron` on `air2.dta`,
  `melogit` on `bangladesh.dta`, `mepoisson` on `epilepsy.dta`, `svy` & `svy, subpop()`
  on `nhanes2f.dta`/`nhanes2d.dta`, `teffects ra`/`ipw`/`aipw` on `cattaneo2.dta`,
  `didregress` on `hospdd.dta`, and 11 additional real-world replication projects
  including unmodified `regsave`/`regsave_tbl`/`texsave`/`appendfile` LaTeX table
  generation in `reif-my-project`).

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
Rscript tests/r/manual-base/runner.R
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
│   ├── graphics.rs
│   ├── help.rs
│   ├── interpreter.rs
│   ├── lexer.rs
│   ├── main.rs
│   ├── mata.rs
│   ├── matrix.rs
│   ├── mi.rs
│   ├── pkg.rs
│   └── regression.rs
├── tests/
│   └── r/
│       ├── testthat.R
│       └── testthat/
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
