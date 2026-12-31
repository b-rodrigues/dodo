# Open-book oracle cases

Do-files and `expected.json` for 205 cases drawn from openly published companion
code of *The Effect*, *Causal Inference: The Mixtape* (1st and 2nd ed.),
*Causal Inference: What If*, and OpenIntro labs. See `README.package.md` (the
package's own description) and `manifest.csv`.

- **Provenance:** expected values come from companion R scripts or independent
  R computations, **not** from Stata (`independently_verified`).
- **Validation:** `VALIDATION.md` and `validation.csv` record a first Dodo run:
  of 104 scripts, 53 completed, 51 failed or timed out, 10 of those were
  repaired (the repaired `test.do` files are the ones stored here). Execution
  only; numerical agreement was not checked.
- **Datasets are not committed.** Only `test.do`, `expected.json`, and the
  original scripts are kept. Run a case from a folder that also contains its
  input data (from the original package or the upstream repositories).
- The five Stata-bearing source repos were imported as local-only corpus
  projects (`corpus/projects/` is gitignored): `scunning1975-mixtape`,
  `scunning1975-mixtape-remix`, `eleanormurray-causalinferencebook-stata`,
  `openintrostat-oilabs-stata`; `remlapmot-cibookex-r` already existed locally.
- Run command from the package: `dodo run test.do --no-color --no-profile
  --sandbox --workdir . --timeout-secs 40`.

## Running the execution check

```sh
cargo build --release -p dodo
DODO_BIN=$PWD/target/release/dodo DODO_RUN_OPEN_BOOK=1 \
  DODO_OPEN_BOOK_ORACLES=/path/to/dodo-open-book-oracles \
  Rscript tests/r/testthat.R
```

Use the **release** build: five cases (`cluster3`, `lmb_9`, both `thornton_ri`,
`StatisticalAdjustment`) exceed the 40 s timeout on a debug build. Cases that
`validation.csv` lists as failing after repair are not asserted. With the
release build, all cases that complete in `validation.csv` also complete here.
`what_if/program_14_3` needs `data/nhefs-wcens.dta`, which is in the validation
bundle (not the main package).
