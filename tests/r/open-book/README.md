# Dodo vs the open-book R oracles

`compare-open-book.R` runs each oracle-ready case under Dodo (release build) with
every estimation command instrumented to dump `e(b)` and `sqrt(diag(e(V)))`, then
compares against the coefficient vectors in `expected.json`.

```sh
cargo build --release -p dodo
Rscript tests/r/open-book/compare-open-book.R [case-regex]
OB_SKIP_RUN=1 ...            # re-analyse cached logs in /tmp/ob_out
OB_CHECK_BASELINE=1 ...      # fail if a matched model regressed
OB_WRITE_BASELINE=1 ...      # refresh baseline.csv
```

## Why the comparison can be trusted
- Models are paired **by value**: an oracle model matches a Dodo estimation only if
  *every* oracle coefficient appears among that estimation's coefficients (names are
  ignored). A whole vector cannot agree by chance, so the pairing is verified, not assumed.
- Standard errors are compared separately and reported (`SE match`, `SE close`,
  `SE DIFFER`); R's `lm_robust` (HC2/CR2) and Stata's `robust` (HC1) legitimately differ.
- `REPARAM verified`: R and the Stata do-file use different base categories; every
  unmatched oracle coefficient is shown to be an exact sum/difference of Dodo coefficients.
- Scalar oracles (`numeric_objects`) are looked up among all Dodo coefficients/SEs; this is
  weak evidence and is reported separately.
- Oracle models without a counterpart (`ABSENT`) are mostly objects left over from
  predecessor scripts (What If chapters 12-16): they are not evidence of a Dodo bug.
- The oracles are R / independent computations, **not Stata output**. Agreement between
  Dodo and R is evidence for both, disagreement needs manual triage.

See `baseline.csv` for the current status of every oracle model.
