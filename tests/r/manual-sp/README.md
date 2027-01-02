# Stata 19 Spatial Reference Manual (`[SP]`) example tests

These tests encode worked examples and specifications from the
[Stata 19 Spatial Reference Manual](https://www.stata.com/bookstore/spatial-reference-manual/).
Each file cites its manual URL and asserts printed output plus stored
`r()`/`e()` results from the manual. R oracles are based on the exact
Stata 19 manual values.

Assets are downloaded on demand from Stata Press R19 into the gitignored
`tests/r/manual-sp/data/` directory (see `data/README.md`).

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/debug/dodo Rscript tests/r/manual-sp/runner.R'
```

## Index

| # | Manual entry | Test file |
| --- | --- | --- |
| 001 | `spset` | `test-001-spset.R` |
| 002 | `spmatrix create` / `spmatrix summarize` | `test-002-spmatrix.R` |
| 003 | `spgenerate` / `spdistance` | `test-003-spgenerate-spdistance.R` |
| 004 | `spregress` | `test-004-spregress.R` |
| 005 | `spivregress` | `test-005-spivregress.R` |
| 006 | `spregress, ml` / `ivarlag()` / replay & edge cases | `test-006-spregress-ml-ivarlag.R` |
| 007 | `spshape2dta` / `spset` / `spgenerate` / `spbalance` / `spcompress` / `spmatrix` | `test-007-sp-utilities.R` |

Unimplemented or partial entries in the manual (`spxtregress`, `grmap`,
`estat moran`, `estat impact`, spatial `predict`) are tracked in
[`docs/specs/spatial.md`](../../../docs/specs/spatial.md).
