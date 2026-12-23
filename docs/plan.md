# Project plan: Building a Stata compatibility corpus and an independent Rust runtime

## Overview

The first objective is to build the largest practical collection of real-world
Stata execution examples, together with their datasets and expected outputs. The
second is to turn that collection into a reproducible compatibility benchmark
for Dodo.

This initial work is called **Stata Corpus Builder**. It is deliberately kept
independent of the interpreter so that it remains useful even if the runtime
architecture changes later. Dodo consumes the resulting corpus as its test
suite.

The overall strategy is:

1. **Discover** — find public repositories containing `.do` files, `.dta` files,
   and research replication packages.
2. **Collect** — download scripts, datasets, dependencies, documentation, and
   existing outputs while recording provenance.
3. **Understand** — parse scripts, discover dependencies, and build execution
   graphs.
4. **Classify** — identify commands, language constructs, external
   dependencies, and execution complexity.
5. **Create oracles** — extract existing reference results and, where possible,
   obtain Stata-generated reference outputs.
6. **Benchmark** — build a permanent test corpus against which the Rust
   interpreter can be evaluated.

## Phase 1 — Establish the initial corpus

Before writing a crawler, seed the corpus manually with high-quality
repositories.

### 1.1 Initial seed repositories

| Priority | Source | Main objective |
| --- | --- | --- |
| 1 | [IPA Stata Trainings](https://github.com/PovertyAction/IPA-Stata-Trainings) | Language and command coverage: basic and advanced training, programming constructs, macros, loops, data management, and SMCL logs. |
| 1 | [University of Groningen — Intro to Stata](https://github.com/febriady/intro-to-stata) | End-to-end execution: sequential scripts, deterministic simulated datasets, cleaning, intermediate data, and regression validation. |
| 2 | [Harvard DSS Stata Workshops](https://dss.fas.harvard.edu/workshops/) | Conventional research workflows: data management, regression, graphics, and exercises with associated datasets. |
| 2 | [Intro Stata Econometrics](https://github.com/paolajaimes/intro-stata-econ) | Statistical command coverage: cross-sectional and panel data, merging, reshaping, and econometric workflows. |
| 3 | [Economics research replication packages](https://github.com/search?q=stata+replication+package&type=repositories) | Realistic, complex pipelines: real research projects, master scripts, intermediate files, figures, and tables. |

Two additional discovery sources are particularly valuable because they contain
research projects that are not necessarily hosted on GitHub:

- [Harvard Dataverse](https://dataverse.harvard.edu/) — research datasets and
  replication packages.
- [openICPSR](https://www.openicpsr.org/) — social science research data and
  reproducibility packages.

Before writing Rust code for the collector, manually download the first two
repositories, inspect their directory structures, and record what an automated
collector must discover. That provides a concrete specification for the corpus
tooling rather than a crawler designed around hypothetical repositories.

## Phase 2 — Build the automatic corpus discovery tool

Create a command-line application named `stata-corpus`, written in Rust. Its job
is to find candidate projects, retrieve their contents, understand their
structure, and prepare them for compatibility testing.

### 2.1 Sources to crawl

| Source | What to search for |
| --- | --- |
| GitHub code search | Individual `.do` files |
| GitHub repository search | Complete projects |
| AEA Data & Code Repository | Peer-reviewed replication packages |
| Harvard Dataverse | Research datasets and code |
| openICPSR | Social science replication projects |
| Zenodo | Archived research packages |
| re3data | Discovery of additional research repositories |

The [AEA Data and Code Repository](https://www.icpsr.umich.edu/sites/aea/home)
deserves particular attention. It has a substantial historical collection of
replication packages with associated code, data, and documentation. The AEA's
reproducibility requirements encourage master scripts and inclusion of code for
data transformations and analysis.

### 2.2 Discovery workflow

1. **Source discovery** — GitHub API, Dataverse API, openICPSR, Zenodo, and
   repository search.
2. **Repository acquisition** — download repository archives or individual
   files. Record commit SHA, URL, and license.
3. **File inventory** — identify `.do`, `.ado`, `.dta`, `.smcl`, `.log`, `.csv`,
   `.xlsx`, `.txt`, `.mata`, and other relevant files.
4. **Script analysis** — extract commands, referenced files, macros, package
   dependencies, and execution relationships.
5. **Corpus classification** — assign quality scores, complexity scores, and
   compatibility categories.
6. **Corpus storage** — store files, metadata, dependency graphs, and available
   oracle outputs.

### 2.3 GitHub discovery

Start with GitHub because it has a straightforward API and many public
repositories. Search queries should include:

```text
extension:do
stata replication
stata research data
stata econometrics
stata master.do
stata analysis
stata data cleaning
stata panel data
stata survey analysis
stata simulation
```

The GitHub API provides repository search and code search, although code search
has authentication requirements and search limitations. Use both repository
search and file-level search rather than relying on one endpoint.

Do not search only for `.do` files. Prefer repositories that contain both `.do`
and `.dta` files, and repositories with a master script, README, and multiple
subdirectories. Those are much more likely to contain complete execution
pipelines.

### 2.4 What to download

For every repository, download the entire relevant project where licensing and
size permit, not just individual `.do` files. For example:

```text
repository/
├── README.md
├── LICENSE
├── master.do
├── do/
│   ├── 01_import.do
│   ├── 02_clean.do
│   ├── 03_analysis.do
│   └── 04_tables.do
├── data/
│   ├── raw/
│   │   └── original.dta
│   ├── intermediate/
│   │   └── cleaned.dta
│   └── final/
│       └── analysis.dta
├── logs/
│   └── analysis.log
└── output/
    ├── table1.tex
    └── figure1.pdf
```

Preserve directory structure. Relative paths and working-directory assumptions
are part of the program's behaviour.

Also preserve the original repository archive and its Git commit identifier so
the exact version incorporated into the corpus can be reproduced.

## Phase 3 — Automatically understand the scripts

The corpus tool should determine whether a project is executable and what its
dependencies are.

### 3.1 Lightweight Stata static analyzer

Implement a lexical scanner that initially recognizes:

- Stata commands.
- File references.
- Macro definitions and references.
- `do` and `run` calls.
- `include` statements.
- `use`, `save`, `append`, `merge`, `import`, and `export`.
- `cd` and global path definitions.
- `capture`, `quietly`, and conditional execution.

For example:

```stata
global raw "data/raw"
global clean "data/clean"

use "$raw/survey.dta", clear

do "scripts/clean.do"

save "$clean/analysis.dta", replace
```

The analyzer should produce discovered execution dependencies:

1. `survey.dta` — input
2. `scripts/clean.do` — script dependency
3. `analysis.dta` — output

For more complicated projects, construct a dependency graph. For example,
`master.do` calls `import.do` and `analysis.do`; `import.do` consumes `raw.dta`
and produces `clean.dta`; `analysis.do` consumes `clean.dta` and produces
`results.dta`.

Macros can construct filenames dynamically, paths can depend on the machine,
and loops can execute scripts conditionally. The graph should therefore
distinguish between:

- Confirmed dependencies.
- Inferred dependencies.
- Unresolved dynamic dependencies.

Do not discard projects merely because static analysis cannot resolve
everything.

### 3.2 Extract command statistics

For every project, produce a command inventory:

```json
{
  "commands": {
    "use": 12,
    "save": 8,
    "generate": 37,
    "replace": 21,
    "merge": 4,
    "reshape": 2,
    "regress": 6,
    "egen": 9
  },
  "language_features": [
    "local",
    "global",
    "foreach",
    "forvalues",
    "program",
    "if"
  ]
}
```

Also track:

- Number of do-files.
- Number of DTA files.
- Total dataset size.
- Number of commands.
- Number of external packages.
- Number of unresolved file references.
- Presence of master scripts.
- Presence of existing logs and output tables.

### 3.3 Identify external packages

A do-file may contain:

```stata
ssc install reghdfe
ssc install estout

reghdfe wage education experience, absorb(year country)
esttab using results.tex, replace
```

The analyzer should identify `reghdfe` and `esttab` and mark them as external
dependencies. Eventually, build a package compatibility database mapping Stata
packages to their commands and implementation status in the Rust runtime.

Do not automatically execute downloaded scripts or package installers. The
discovery stage must be static and safe.

## Phase 4 — Design the corpus database

Use SQLite initially. It is sufficient for a local corpus and makes it easy to
ship corpus metadata with the project.

| Table | Contents |
| --- | --- |
| `sources` | GitHub, Dataverse, AEA, Zenodo |
| `repositories` | Repository URL, commit, license |
| `files` | File path, type, SHA-256, size |
| `scripts` | Do-file metadata |
| `commands` | Commands found in scripts |
| `dependencies` | Script-to-script and file references |
| `packages` | External Stata dependencies |
| `datasets` | DTA metadata and variable descriptions |
| `oracles` | Expected outputs and their provenance |
| `test_runs` | Interpreter execution results |

Each project should have a unique ID. Suggested layout:

```text
corpus/
├── objects/
│   ├── sha256/
│   │   ├── ab/
│   │   │   └── abc123...
│   │   └── cd/
│   │       └── cde456...
│
├── projects/
│   ├── ipa-stata-training/
│   ├── groningen-intro-stata/
│   └── research-project-001/
│
├── metadata/
│   └── corpus.db
│
└── reports/
    ├── discovery.json
    ├── command-frequency.csv
    └── missing-dependencies.csv
```

Store actual files by content hash, but maintain their original directory
layout in a project manifest. This avoids downloading identical datasets
multiple times.

Example project manifest:

```toml
[project]
id = "groningen-intro-stata"
source = "github"
repository = "https://github.com/febriady/intro-to-stata"
commit = "RECORDED_COMMIT_SHA"
license = "MIT"

[files]
scripts = 12
datasets = 3

[execution]
master_script = "code/00_smoke_test.do"
stata_version = "14+"

[oracle]
logs_available = true
expected_datasets_available = true
stata_verified = true
```

The numbers and verification fields above are illustrative, not claims about
the repositories' current contents.

## Phase 5 — Build the oracle collection

A repository containing scripts and datasets is not automatically a test case.
We also need to know what the expected results are.

### 5.1 Oracle classification

| Oracle type | Example | Value |
| --- | --- | --- |
| Source oracle | Existing `.smcl` or `.log` | Command outputs |
| Dataset oracle | Published intermediate `.dta` | Exact data comparisons |
| Analysis oracle | Regression tables, CSV, LaTeX | Statistical results |
| Execution oracle | Exit status and error messages | Runtime behaviour |

For each project, record which types are available. For example:

```text
Project: economics-replication-001

Input:
  raw_data.dta

Scripts:
  master.do
  01_clean.do
  02_analysis.do

Intermediate:
  cleaned_data.dta

Final:
  analysis_data.dta

Oracles:
  [x] Published intermediate dataset
  [x] Published final dataset
  [x] Regression tables
  [ ] SMCL log
  [ ] Exact Stata error output
```

### 5.2 Do not confuse published outputs with verified oracles

A final `.dta` file might be present in a repository without being generated by
the accompanying scripts, or it might have been manually modified. Assign every
oracle a provenance status:

- `stata_verified`: confirmed by an actual Stata execution.
- `author_published`: supplied by the research author.
- `independently_verified`: checked against independent calculations.
- `inferred`: extracted from documentation or tables.
- `unverified`: found, but provenance is unclear.

This prevents the corpus from accumulating false confidence.

### 5.3 Create an oracle generation program

Eventually, create a companion utility that runs on a machine with a legitimate
Stata installation. It should accept a corpus project and:

1. Run the master do-file.
2. Run all scripts in the required order.
3. Collect outputs.
4. Serialize and hash datasets.
5. Collect logs.
6. Extract regression results.
7. Record the environment and Stata version.

Stata is not needed on the Rust development machine; occasional access to a
Stata installation is enough to generate authoritative reference results.
Collaborators can also contribute reference runs through the utility.

The resulting oracle package could look like:

```text
oracle/
├── project-001/
│   ├── environment.json
│   ├── execution.json
│   ├── logs/
│   │   └── master.log
│   ├── datasets/
│   │   ├── cleaned.dta
│   │   └── final.dta
│   ├── statistics/
│   │   └── regression.json
│   └── checksums.json
```

Stata logs can contain timestamps, machine-specific paths, and other
nondeterministic content. The comparison system should distinguish exact
comparisons of meaningful command output from incidental environmental
differences.

#### Command-level oracle test cases

Alongside project-level corpus oracles, maintain focused command-level oracle
tests (paired with per-command specifications written from
[command-spec-template.md](command-spec-template.md) and
[stata-references.md](stata-references.md)):

```text
tests/
  summarize/
    basic/
      input.do
      input.dta
      expected.log
      expected.dta
      expected-results.json
    missing-values/
      input.do
      input.dta
      expected.log
      expected.dta
      expected-results.json
  regress/
    basic/
      input.do
      input.dta
      expected.log
      expected-results.json
```

`expected-results.json` captures returned results (`r()`, `e()`, `s()`), scalar
values, macros, and error codes that are not always visible in the printed log.
Every reference run should also record the Stata version, operating system,
execution settings, and random seed so genuine Dodo incompatibilities can be
distinguished from environment differences.

### 5.4 Dataset comparison must go beyond file hashes

Create a dedicated comparison utility for `.dta` files. It should compare:

- Number of observations.
- Number of variables.
- Variable names and ordering.
- Storage types.
- Numeric values.
- String values.
- Missing-value codes.
- Variable labels.
- Value labels.
- Formats.
- Sort metadata.
- Dataset characteristics.

Maintain two comparison modes:

- **Logical comparison:** same dataset content and metadata, regardless of
  binary serialization differences.
- **Binary comparison:** identical file bytes.

Logical comparison is the primary compatibility metric. Binary comparison is
useful for detecting serialization differences.

For numerical results, support both exact equality and explicitly configured
tolerances. Never silently substitute tolerance-based comparison for exact
comparison.

## Phase 6 — Rank and curate the corpus

Many discovered repositories will not be useful: a single `.do` file with no
data, scripts that depend on inaccessible proprietary datasets, a complete
pipeline with no master script, or a full reproducibility package with all
inputs and outputs.

Assign each project a quality score. Initial proposal:

| Criterion | Points |
| --- | --- |
| Contains multiple do-files | 10 |
| Contains one or more DTA files | 15 |
| Has a master script | 10 |
| Has documented execution instructions | 10 |
| Has intermediate datasets | 15 |
| Has final datasets | 10 |
| Has reference logs | 10 |
| Has statistical outputs | 10 |
| Has a clear license | 5 |
| Has reproducible input data | 5 |
| **Total** | **100** |

The scoring system should be configurable.

Also create a separate compatibility-complexity classification:

| Category | Description |
| --- | --- |
| Basic | Data loading, generation, replacement |
| Intermediate | Macros, loops, merging, reshape |
| Statistical | Regression, hypothesis testing |
| Advanced | Panel, time series, survey statistics |
| Complex | User-written ado packages, Mata, simulations |

This gives two independent dimensions: how useful a repository is as a test
case and how difficult it is to execute.

## Phase 7 — Implementation schedule

Structure the first two months around corpus acquisition, not interpreter
development.

1. **Week 1 — Seed collection**
   - Clone the initial teaching repositories.
   - Download selected AEA replication packages.
   - Inspect available files and licenses.
   - Establish the directory structure.
   - Deliverable: initial corpus.
2. **Week 2 — Discovery engine**
   - Implement GitHub repository search.
   - Implement repository archive downloads.
   - Identify Stata-related files.
   - Record commit hashes and licenses.
   - Deliverable: automated repository collector.
3. **Week 3 — Static analysis**
   - Implement basic Stata lexical scanning.
   - Extract commands.
   - Extract file references.
   - Detect macros and script calls.
   - Deliverable: script analyzer.
4. **Week 4 — Dependency graphs**
   - Build script dependency graphs.
   - Identify input and output datasets.
   - Detect unresolved paths.
   - Identify external packages.
   - Deliverable: project dependency maps.
5. **Week 5 — Dataset inspection**
   - Integrate a DTA reader.
   - Extract metadata and variable descriptions.
   - Identify duplicate datasets.
   - Generate dataset inventories.
   - Deliverable: dataset catalog.
6. **Week 6 — Oracle extraction**
   - Extract available logs.
   - Extract published result tables.
   - Identify intermediate and final datasets.
   - Implement oracle provenance.
   - Deliverable: initial oracle database.
7. **Week 7 — Large-scale discovery**
   - Expand GitHub searches.
   - Crawl research archives.
   - Introduce project scoring.
   - Deduplicate repositories and datasets.
   - Deliverable: expanded corpus.
8. **Week 8 — Corpus validation**
   - Review the highest-quality projects.
   - Test dependency discovery.
   - Document missing dependencies.
   - Generate command frequency reports.
   - Prepare the first compatibility benchmark.
   - Deliverable: corpus v1.

These are development targets, not guarantees of how many usable projects the
archives will yield.

## Phase 8 — Technical implementation

Preferred technology choices:

| Component | Technology |
| --- | --- |
| Corpus collector | Rust |
| GitHub integration | GitHub REST API |
| Dataverse integration | Dataverse APIs |
| Archive handling | `zip`, `tar`, `flate2` |
| File hashing | `sha2` |
| Metadata database | SQLite + `sqlx` |
| CLI | `clap` |
| Parallel downloads | `tokio` |
| Static analysis | Custom Rust lexer |
| DTA inspection | Existing Rust DTA implementation |
| Reports | JSON, CSV, Markdown |
| Dependency graphs | `petgraph` |

Suggested modular layout for the corpus tool:

```text
stata-corpus/
├── crates/
│   ├── corpus-core/
│   ├── source-github/
│   ├── source-dataverse/
│   ├── source-openicpsr/
│   ├── source-zenodo/
│   ├── archive-downloader/
│   ├── file-detector/
│   ├── stata-scanner/
│   ├── dependency-analyzer/
│   ├── dta-inspector/
│   ├── oracle-manager/
│   └── corpus-db/
│
├── cli/
│   └── src/main.rs
│
└── tests/
```

Example commands for the eventual CLI:

```text
# Search GitHub
stata-corpus search github --query "stata replication"

# Search for repositories with do-files and datasets
stata-corpus discover --require do,dta

# Download a repository
stata-corpus fetch github owner/repository

# Analyze scripts
stata-corpus analyze ./corpus/project-001

# Build dependency graph
stata-corpus graph ./corpus/project-001

# Extract dataset metadata
stata-corpus inspect-dta ./corpus/project-001

# Generate corpus statistics
stata-corpus report --format markdown
```

Downloaded repositories should be treated as untrusted. Do not execute their
scripts during collection. Do not assume that publicly accessible research
datasets are legally redistributable; some packages contain restricted or
sensitive data. Keep license metadata and access restrictions attached to every
artifact.

## Phase 9 — Measurable success criteria

Do not start interpreter development until there is a useful baseline corpus.

Corpus v1 targets:

- **100+** collected projects.
- **500+** do-files.
- **200+** DTA datasets.
- **30+** complete workflows.

Quality targets:

- All downloaded files have hashes.
- All projects have source and license metadata.
- All do-files have command inventories.
- All identifiable dependencies are catalogued.
- All oracle outputs have provenance.
- No restricted datasets are redistributed.

Prioritize 30 genuinely complete projects over 1,000 disconnected do-files.

## Phase 10 — Longer-term vision

Eventually, the corpus builder becomes the foundation of an automated
compatibility testing system:

```text
Corpus of public Stata projects
        ↓
Dependency resolution and test preparation
        ↓
Reference oracle (Stata-generated outputs)
        ↓
Rust interpreter (Dodo)
        ↓
Automated comparison (datasets, metadata, numerical outputs, logs)
        ↓
Compatibility dashboard (pass rates, unsupported commands, regressions, discrepancies)
```

A compatibility report for each release could eventually look like:

```text
Stata-RS Compatibility Report

Corpus: 1,250 projects
Do-files: 8,430
Datasets: 3,200

Execution:
  Fully passed:          42%
  Partially passed:      31%
  Unsupported commands: 19%
  Execution failures:     8%

Command coverage:
  generate:              99%
  replace:               99%
  merge:                 87%
  reshape:               73%
  regress:               81%
```

The numbers are illustrative, but this is the kind of measurable engineering
progress to aim for.

## Recommended project separation

Keep the deliverables separate:

- **`stata-corpus`** — an open-source discovery, collection, analysis, and
  benchmarking system. It is useful independently of the interpreter and can
  attract contributors interested in reproducible research.
- **`dodo`** — the Rust execution runtime, developed against the corpus.

The first project should produce a well-structured dataset of programs and
expected behaviour. The second consumes that dataset as its test suite.
