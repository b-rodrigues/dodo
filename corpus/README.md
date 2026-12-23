# Dodo Stata corpus

This directory contains the initial v0 corpus of real-world Stata projects.
Each project preserves its source directory layout under
`projects/<id>/files/` and has a generated `projects/<id>/manifest.toml`
recording provenance, file hashes, script references, package dependencies, and
DTA metadata read with the Rust `dta` crate.

Original project licenses and attribution are preserved in each project's files
and in its manifest. Check the source repository and license before
redistributing or adapting any project.

## Projects

| Project | License | Files | `.do` | `.dta` | `.smcl` | Input→output scripts | Source |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| `intro-to-stata` | MIT | 31 | 15 | 2 | 0 | 3 | https://github.com/febriady/intro-to-stata |
| `ipa-stata-trainings` | CC-BY-4.0 | 458 | 310 | 16 | 77 | 0 | https://github.com/PovertyAction/IPA-Stata-Trainings |
| `intro-stata-econ` | CC-BY-4.0 | 12 | 3 | 3 | 0 | 0 | https://github.com/paolajaimes/intro-stata-econ |
| `modi-promises-replication` | MIT | 98 | 4 | 2 | 0 | 0 | https://github.com/rgrier88/modi-promises-replication |
| `econ-5213-project` | MIT | 29 | 3 | 0 | 0 | 0 | https://github.com/nowshed-imran/ECON-5213-Project |
| `bertrand-mullainathan-replication` | MIT | 13 | 4 | 1 | 0 | 0 | https://github.com/hrmoriarty/bertrand-mullainathan-replication |
| `eu-regional-ageing-productivity-stata` | MIT | 28 | 11 | 0 | 0 | 0 | https://github.com/RaffaeleBozzi/eu-regional-ageing-productivity-stata |
| `beio-tmle` | MIT | 11 | 1 | 1 | 0 | 0 | https://github.com/migariane/BEIO-TMLE |
| `da-coding-stata` | MIT | 34 | 13 | 3 | 0 | 0 | https://github.com/gabors-data-analysis/da-coding-stata |
| `stataguide-accounting` | MIT | 49 | 31 | 13 | 0 | 0 | https://github.com/dveenman/stataguide |
| `jpal-sample-size-power` | MIT | 11 | 3 | 1 | 0 | 1 | https://github.com/J-PAL/Sample_Size_and_Power |
| `johansson-2023-jhe` | MIT | 14 | 9 | 1 | 0 | 0 | https://github.com/JohannesSKunz/ReductionsInOut-of-PocketPrices |
| `stata-course-5week` | MIT | 41 | 30 | 0 | 0 | 11 | https://github.com/pengrubin/stata-course |
| `mi-making-up` | MIT | 16 | 1 | 4 | 0 | 0 | https://github.com/tpmorris/MI-making-up |

Totals: 14 projects, 845 files, 438 `.do` files, 47 `.dta` files, and 77
`.smcl` files.

The IPA repository contains many generated pseudo-SMCL `.do` templates (257 of
its 310 `.do` files are classified as templates) and 8 `.do` files that are not
valid UTF-8. The manifests preserve those files and classify them rather than
discarding them.

## Commands

From the repository root (inside `nix develop`):

```sh
cargo run -p stata-corpus -- inventory corpus/projects/intro-to-stata/files
cargo run -p stata-corpus -- inspect-dta corpus/projects/intro-to-stata/files/data/simulated/wage_survey_raw.dta
cargo run -p stata-corpus -- import path/to/repo --id project-id
```

`import` copies all non-`.git` files into the corpus, records SHA-256 hashes,
extracts static `use`/`save`/`import`/`export`/`do`/`include` references and
package installs, and inspects every `.dta` file.
