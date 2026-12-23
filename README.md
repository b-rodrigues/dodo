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
for the full roadmap.

## Status

Dodo is at an early stage. The repository currently provides:

- A Nix flake with a Rust development shell and package builds for `dodo` and
  `stata-corpus`.
- A minimal Rust binary scaffold for Dodo.
- An initial `stata-corpus` CLI with inventory, corpus import, and `inspect-dta`
  commands.
- An initial committed corpus of 8 Stata projects, including 351 `.do` files
  and 25 `.dta` datasets, with generated manifests and DTA metadata.
- The initial project plan for building the Stata compatibility corpus and a
  report from inspecting the first seed repositories.

The interpreter is not implemented yet, and corpus discovery/analysis tooling is
still at an early stage.

## Development

Enter the development shell:

```sh
nix develop
```

Build, test, and run:

```sh
cargo build --workspace
cargo test --workspace
cargo run -p dodo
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
│   ├── corpus-seed-inspection.md
│   └── plan.md
├── src/
│   └── main.rs
└── stata-corpus/
    ├── Cargo.toml
    └── src/
        └── main.rs
```

## License

Dodo is licensed under the European Union Public Licence, version 1.2
(`EUPL-1.2`). See [LICENSE](LICENSE) for the full licence text.
