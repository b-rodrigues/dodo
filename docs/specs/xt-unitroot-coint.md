# Command spec: Panel unit-root and cointegration tests (`[XT]`)

- **Manual references:**
  - `xtunitroot`: <https://www.stata.com/manuals/xtxtunitroot.pdf>
  - `xtcointtest`: <https://www.stata.com/manuals/xtxtcointtest.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Command | Supported tests and options | Key stored results |
| --- | --- | --- |
| `xtunitroot` | `llc` (Levin–Lin–Chu), `ht` (Harris–Tzavalis), `breitung` (Breitung), `ips` (Im–Pesaran–Shin), `fisher` (`dfuller` / `pperron` meta-tests: `P`, `Z`, `L*`, `Pm`), `hadri` (Hadri LM). Options include `trend`, `noconstant`, `demean`, `lags(#\|aic\|bic\|hqic)`, `kernel(bartlett\|parzen\|quadspec, #\|nwest\|andrews)`, `robust`. | `r(N)`, `r(N_g)`, `r(N_t)` (or `r(N_t_bar)`), `r(t_stat)` / `r(z)` / `r(rho)` / `r(wtbar)` / `r(P)` / `r(L)` / `r(Pm)`, `r(p)`, `r(lags)`, `r(demean)`, `r(test)`. |
| `xtcointtest` | `kao` (Kao 1999: DF, modified DF, ADF, unadjusted DF, unadjusted modified DF), `pedroni` (Pedroni 1999/2004: modified PP, PP, ADF, plus panel/group variants via `ar(same\|panelspecific)`), `westerlund` (Westerlund 2005 variance-ratio test: `allpanels`, `somepanels`). Options include `trend`, `noconstant`, `demean`, `lags(...)`, `kernel(...)`. | `r(N)`, `r(N_g)`, `r(N_t)`, `r(stats)` matrix, named scalar statistics and p-values for each test variant, `r(lags)`, `r(kernel)`. |

## Detailed semantics and edge cases

- Both commands require `xtset` with both panel and time variables (`r(459)` when unset).
- Strongly balanced panel tests (`llc`, `ht`, `breitung`, `hadri`) validate balancedness and absence of gaps, returning Stata's panel error code on unbalanced/gapped samples.
- Cross-sectional demeaning (`demean`) subtracts the period-specific cross-panel mean prior to computing test regressions and serial-correlation adjustments.
- Extended missing values (`.a`–`.z`) and leading/trailing gaps follow Stata's sample-restriction rules; zero-variance panels or insufficient time depth return explicit non-zero return codes.
