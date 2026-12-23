# Stata technical references and study basis for Dodo

To implement an independent, Stata-compatible runtime, Dodo relies on reference
sources that clarify three distinct aspects of Stata behaviour:

1. **The language specification:** how Stata parses commands, expressions,
   macros, loops, programs, options, qualifiers, and variable lists.
2. **The command semantics:** exactly what each command does to the active
   dataset, metadata, and execution environment.
3. **The expected output:** what Stata prints, saves, or returns (`r()`, `e()`,
   `s()`) when a command runs.

The official Stata manuals serve as the semantic specification, programming
books provide realistic executable programs, and annotated online outputs
provide concrete command-to-output checks. Combined with the real-world
replication corpus under [corpus/](../corpus/README.md), this gives Dodo three
complementary forms of evidence: what Stata is supposed to do, how users
actually write Stata code, and what Stata produces.

## 1. Official Stata technical documentation

### Priority manuals

1. **Stata User's Guide** — [u.pdf](https://www.stata.com/manuals/u.pdf) *(highest priority)*
   - **Chapter 11** ([u11.pdf](https://www.stata.com/manuals/u11.pdf)): Language syntax.
   - **Chapter 12 onward**: Data, expressions, missing values, and functions.
   - **Chapter 18** ([u18.pdf](https://www.stata.com/manuals/u18.pdf)): Programming Stata.
   - This is the single most important starting document for Dodo: command
     syntax, expressions, `if`/`in` qualifiers, macros, program arguments,
     temporary objects, and returned results.

2. **Programming Reference Manual** — [Bookstore / overview](https://www.stata.com/bookstore/programming-reference-manual/) *(highest priority)*
   - Detailed reference for programming constructs and command machinery:
     - `syntax` ([psyntax.pdf](https://www.stata.com/manuals/psyntax.pdf)), `args`, and `program` definitions
     - `macro`, `local`, and `global`
     - `foreach`, `forvalues`, and `while`
     - `capture`, `confirm`, `return`, and `ereturn`
     - `#delimit`, `byable`, `preserve`, and `restore`
   - Entries include syntax diagrams, descriptions, worked examples, and
     programming details.

3. **Base Reference Manual** — [Bookstore / overview](https://www.stata.com/bookstore/base-reference-manual/) *(essential command reference)*
   - The command encyclopedia documenting syntax, options, examples, methods,
     and formulas.
   - Before implementing any command in Dodo (such as `generate`, `replace`,
     `summarize`, `regress`, `predict`, `merge`, `sort`, or `collapse`), study
     its full manual entry—not just the top syntax line.

4. **Data Management Reference Manual** — [Stata documentation portal](https://www.stata.com/features/documentation/) *(essential for the data engine)*
   - Covers dataset and variable storage, numeric and string types, missing
     values, sorting and observations, merging and appending, reshaping and data
     transformations, and labels, characteristics, and metadata.
   - Study thoroughly before extending `.dta` manipulation.

5. **Full documentation collection & Mata** — [Stata documentation portal](https://www.stata.com/features/documentation/)
   - Stata's official collection spans 19,000+ pages across commands, methods,
     formulas, and worked examples.
   - Consult the Mata documentation if/when Dodo supports Stata's matrix
     programming language; Mata is a distinct language environment rather than
     an ordinary set of Stata commands.

### Per-entry PDFs and local conversion workflow

Stata publishes individual chapter and command PDFs at
`https://www.stata.com/manuals/<entry>.pdf` (for example, `u11.pdf`, `u18.pdf`,
`psyntax.pdf`, `rsummarize.pdf`, `dgenerate.pdf`, `rlog.pdf`). Fetching only the
specific entry you are working on is much faster and cleaner than downloading
entire multi-thousand-page manuals.

Inside `nix develop`, use [scripts/fetch-stata-manual.sh](../scripts/fetch-stata-manual.sh)
to fetch a manual entry into the gitignored `references/` directory and convert
it locally to both layout-preserved plain text (best for Stata output tables and
syntax diagrams) and Markdown (best for prose and searching):

```sh
./scripts/fetch-stata-manual.sh u11 u18 psyntax
./scripts/fetch-stata-manual.sh rsummarize dgenerate rlog
./scripts/fetch-stata-manual.sh --url https://www.stata.com/manuals17/gsm16.pdf gsm16
```

Outputs are written to:

- `references/pdfs/<entry>.pdf`
- `references/text/<entry>.txt` (`pdftotext -layout`)
- `references/md/<entry>.md`

> **Copyright and clean-room rule:** Official Stata manuals are copyrighted by
> StataCorp LLC. Never commit downloaded PDFs or converted text/Markdown files
> under `references/` to git, and never copy verbatim manual text into the
> repository. Distill what you learn into original, clean-room command
> specifications under `docs/specs/` using [command-spec-template.md](command-spec-template.md).

## 2. Books with commands, examples, and results

These books show how Stata commands fit together in complete workflows and often
ship companion do-files and datasets:

1. **An Introduction to Stata Programming, 2nd Edition** — Christopher F. Baum
   - [Book page](https://www.stata-press.com/books/introduction-stata-programming/)
   - [Companion do-files, datasets, and ado-files](https://www.stata-press.com/data/itsp2.html)
   - *Best for Dodo's interpreter:* covers do-files, ado-files, macros, loops,
     expressions, data management, returned results, estimation commands, and
     Mata, with cookbook-style programming examples.

2. **Data Analysis Using Stata, 4th Edition** — Ulrich Kohler, Frauke Kreuter, and Anna-Carolina Haensch
   - [Book page](https://www.stata-press.com/books/data-analysis-using-stata/)
   - *Best for command behavior:* hands-on coverage of Stata syntax, data
     loading, variable manipulation, missing values, `by`, descriptive
     statistics, tables, graphs, regression, and do-files, with downloadable
     datasets useful for small, realistic command tests.

3. **The Workflow of Data Analysis Using Stata** — J. Scott Long
   - [Book page](https://www.stata-press.com/books/workflow-data-analysis-stata/)
   - [Supporting do-files and datasets](https://www.stata-press.com/data/wdaus.html)
   - *Best for real-world project structure:* master do-files and sub-files,
     macros and loops, `include` and ado-files, data cleaning and verification,
     labels/notes/metadata, and reproducible output workflows.

4. **A Gentle Introduction to Stata** — Alan C. Acock
   - [Book page](https://www.stata-press.com/books/gentle-introduction-to-stata/)
   - Practical examples of data manipulation, descriptive statistics, graphs,
     regression, and post-estimation, useful for understanding expected
     workflows and result presentation.

> **Licensing note:** Treat Stata Press book companion downloads as local study
> and test references unless their license explicitly permits redistribution. Do
> not commit proprietary or non-redistributable book materials into `corpus/`.

## 3. Online resources with actual Stata output

For verifying expected outputs without an interactive Stata session:

- **UCLA OARC Statistical Consulting — Stata Learning Materials & Annotated Output** —
  [stats.oarc.ucla.edu/stata/](https://stats.oarc.ucla.edu/stata/)
  *(highly recommended for command-level tests)*
  - Shows exact input commands alongside actual Stata output and field-by-field
    explanations. Particularly useful examples:
    - [Simple regression](https://stats.oarc.ucla.edu/stata/webbooks/reg/chapter1/simple-regression-analysis/)
    - [Multiple regression](https://stats.oarc.ucla.edu/stata/webbooks/reg/chapter1/multiple-regression-analysis/)
    - [Logistic regression](https://stats.oarc.ucla.edu/stata/output/logistic-regression-analysis/)
    - [Regression tables](https://stats.oarc.ucla.edu/stata/faq/can-i-make-regression-tables-that-look-like-those-in-journal-articles/)

- **Official Stata logging documentation** — [rlog.pdf](https://www.stata.com/manuals/rlog.pdf)
  - Documents plain-text `.log` files, SMCL (`.smcl`) formatted output, and
    command-only `cmdlog` logs. Essential for designing how reference outputs
    are captured and compared.

- **Stata example session showing logs** — [gsm16.pdf](https://www.stata.com/manuals17/gsm16.pdf)
  - Compact worked session showing `sysuse`, `by`, `summarize`, and `corr`
    followed by their actual Stata output.

## 4. Recommended reading and implementation order

Follow this sequence when designing and extending Dodo:

1. **User's Guide, Chapter 11 (`u11`):** Language syntax, tokens, qualifiers, and options.
2. **User's Guide, Chapter 18 (`u18`):** Macros, programs, arguments, and execution model.
3. **Programming Reference Manual (`psyntax`, `macro`, `return`, etc.):** Command parsing and programming semantics.
4. **Base Reference Manual:** Per-command specifications for core commands (`generate`, `replace`, `summarize`, `regress`, etc.).
5. **Data Management Reference Manual:** Dataset storage, types, missing values, sorting, merging, reshaping, and metadata.
6. **Baum's *Introduction to Stata Programming*:** Real programming idioms and companion scripts.
7. **UCLA Annotated Output:** Command-to-output verification cases.
8. **Kohler, Kreuter, and Haensch (*Data Analysis Using Stata*):** Realistic statistical and data-management workflows.

## 5. Turning references into Dodo specs and tests

Do not treat these documents merely as passive reading material:

- Before implementing or significantly extending a command, write a concise,
  clean-room specification using [command-spec-template.md](command-spec-template.md)
  (stored under `docs/specs/<command>.md`).
- Capture both **printed output** and **returned results** (`r()`, `e()`, `s()`).
- Pair each command spec with command-level oracle test cases as described in
  [plan.md](plan.md#53-create-an-oracle-generation-program).
