# Stata Financial Statistics Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Financial Statistics Reference Manual](https://www.stata.com/bookstore/financial-statistics-reference-manual/)
command by command. Each command entry gets one dedicated test file containing:

1. faithful reproductions of the worked examples printed in the manual, checking
   printed output, exported graphs, datasets, and stored `r()`/`e()` results
   (the exact manual entry URL is cited in each file);
2. independent R oracle tests (base R + `stats` + `haven`, plus CRAN packages
   `FinTS`, `quadprog`, `sandwich`, and `vars`) verifying numerical agreement
   between R and Stata/Dodo.

Tests describe the manual specification, not Dodo's initial behavior, and must
not be weakened to pass.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-fin/runner.R'
```

## Index

| # | TOC topic | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| — | Intro | <https://www.stata.com/manuals/finintro.pdf> | — | Overview chapter, not a command |
| 1 | fin | <https://www.stata.com/manuals/finfin.pdf> | `test-001-fin.R` | Full workflow: returns, `tsreport`, `tsline`, portfolios, summaries, CAPM, `estat grstest`, FMB, VaR, `arimasoc`, `arima`, out-of-sample MSE, `estat archlm`, `arch`, `forecast`, `twoway rarea`, `var`, `bcal webcopy stock` |
| 2 | finportfolio | <https://www.stata.com/manuals/finfinportfolio.pdf> | `test-002-finportfolio.R` | Examples 1–8: `minvariance`, `target()`, `noshort`, `maxsharpe`, `rfrate()`, `equal`, `fixed`/`at()`, `generate()`, `sort()`, `novarlabel`, errors, R oracles |
| 3 | finregress capm | <https://www.stata.com/manuals/finfinregresscapm.pdf> | `test-003-finregresscapm.R` | Examples 1–2: single-factor & multifactor CAPM, `vce()` modes, `noconstant`, `level()`, `coeflegend`, replay, R oracles |
| 4 | finregress capm postestimation | <https://www.stata.com/manuals/finfinregresscapmpostestimation.pdf> | `test-004-finregresscapmpostestimation.R` | Example 1: `estat grstest`, `estat grstest, finite`, `predict xb/residuals`, `equation()`, `test`/`lincom`/`estat vce`/`estat summarize`/`estimates`, R oracles |
| 5 | finregress fmb | <https://www.stata.com/manuals/finfinregressfmb.pdf> | `test-005-finregressfmb.R` | Examples 1–3: single-factor, multifactor, `rfrate()`/`adjust()`, `gls`, `dfk`, `small`, `shanken`, `noconstant`, `generate()`, R oracles |
| 6 | finregress fmb postestimation | <https://www.stata.com/manuals/finfinregressfmbpostestimation.pdf> | `test-006-finregressfmbpostestimation.R` | `estimates`, `etable`, `estat vce`, `estat summarize`, `test`, `lincom`, `nlcom`, `testnl`, R oracles |
| 7 | finreturns | <https://www.stata.com/manuals/finfinreturns.pdf> | `test-007-finreturns.R` | Examples 1–4: `simple`, `ratio`, `fdiff`, `log`, `annual`, `logannual`, `stlabel`, `multiply()`, `add()`, `preview()`, `annualfreq()`, `ceiling`, `numbered`, `float`, `replace`, `if`/`in`, R oracles |
| 8 | finsummarize | <https://www.stata.com/manuals/finfinsummarize.pdf> | `test-008-finsummarize.R` | Examples 1–4: basic, `rfrate()`/`benchmark(..., adjust)`, `statistics()`, `detail`, `post`, `nodfk`, `vce(cluster/hac)`, `novarlabel`, `coeflegend`, weights, R GMM oracles |
| 9 | finvalrisk | <https://www.stata.com/manuals/finfinvalrisk.pdf> | `test-009-finvalrisk.R` | Examples 1–8: histograms, historical/normal VaR, `percentiles()`, `levels()`, `altdef`, `arima`, `ewma`, `arch` (normal, GED estimated/fixed, Student-t), `tsline`, R oracles |
| — | Glossary | <https://www.stata.com/manuals/finglossary.pdf> | — | Glossary, not a command |
