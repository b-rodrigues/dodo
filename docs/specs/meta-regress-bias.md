# Command spec: `meta regress`, `meta regress postestimation`, `meta bias`, `meta trimfill`

- **Manual references:**
  - <https://www.stata.com/manuals/metametaregress.pdf>
  - <https://www.stata.com/manuals/metametaregresspostestimation.pdf>
  - <https://www.stata.com/manuals/metametabias.pdf>
  - <https://www.stata.com/manuals/metametatrimfill.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `meta regress` (`e-class`); `meta bias` & `meta trimfill` (`r-class`)

## Summary

| Command | Syntax | Key options |
| --- | --- | --- |
| `meta regress` | `meta regress moderators [if] [in] [, options]` | `random(method)`, `fixed`, `multiplicative`, `se(khartung[, truncated])`, `tdistribution`, `tau2(#)`, `i2(#)`, `noconstant`, `eform`, `level(#)` |
| `meta regress` postest | `estat bubbleplot`, `margins`, `predict`, `qnorm` | Mirrors fitted meta-regression into `e(b)`/`e(V)`/`last_regression`; `margins` uses normal `z`/CI unless `use_t` is active |
| `meta bias` | `meta bias [moderators] [if] [in] [, test options]` | `egger`, `harbord`, `peters`, `begg`, `traditional`, `tdistribution`, `detail`; moderators disallowed with `common` (except `begg`) |
| `meta trimfill` | `meta trimfill [if] [in] [, options]` | `estimator(linear\|run\|quadratic)`, `left\|right`, `itermethod()`, `poolmethod()`, `funnel`, `eform`, `level(#)` |

## Detailed semantics

- **`meta regress`**: Estimates `tau2` via REML, ML, EB, DL, SJ, HE, or HS; performs listwise deletion on missing moderators; supports replay (`meta regress [, eform level()]`); supports fixed-effects additive and multiplicative (`phi`) models and Knapp–Hartung / truncated Knapp–Hartung SE adjustments with Student-*t* / *F* inference. Header probabilities (`Prob > F`, `Prob > chi2`, `Prob > Q_res`) use `%6.4f`; coefficient table `P>|z|`/`P>|t|` use `%6.3f`. Rejects `icma` method automatically with a note falling back to `reml`. Inherited `mhaenszel` and `peto` methods fall back to `invvariance` with a note, whereas explicit `fixed(mhaenszel)`/`common(mhaenszel)`/`peto` on `meta regress` return `r(198)`.
- **`meta regress` postestimation (`predict`)**: Supports `[if]`/`[in]` qualifiers, `fixedonly`, and `marginal`. Leverage `h_j = w_j^* x_j (X' W^* X)^{-1} x_j'` uses the unadjusted inverse information matrix (unscaled by Knapp–Hartung `q_KH` or multiplicative `phi`). For random-effects BLUPs, `predict ..., reffects se(newvar)` is a synonym for `reses(newvar, diagnostic)` (`lambda_j * sqrt(v_j^* - q_j)`), while `reses(newvar)` defaults to comparative SE (`sqrt(tau2 - lambda_j^2 * (v_j^* - q_j))`).
- **`meta bias`**:
  - Regression tests (`egger`, `harbord`, `peters`) perform listwise deletion on missing moderators, skip zero-information double-zero binary studies cleanly in Harbord/Peters, and fit weighted regressions against SE or precision proxies, displaying raw moderator names (without factor prefixes such as `1.`). With `traditional`, enables fixed-effects multiplicative dispersion and *t* inference. With `detail`, prints the full regression coefficient table before the test summary. Inherited `icma` falls back to `reml` (and inherited `mhaenszel`/`peto` fall back to `invvariance`) with a note; explicit disallowed overrides return `r(198)`.
  - Rank test (`begg`) computes Kendall's score, SE, normal `z`, and two-sided p-value.
- **`meta trimfill`**: Implements Duval & Tweedie (2000a, 2000b) iterative trimming and imputation with `linear` (`L0`), `run` (`R0`), and `quadratic` (`Q0`) estimators, displaying `Observed` and `Observed + Imputed` pooled estimates and CIs and storing `r(table)` alongside `r(K_observed)`, `r(K_imputed)`, `r(K_total)`, `r(converged)`, `r(side)`, and `r(estimator)`. Inherited `icma` falls back to `reml` (and inherited `mhaenszel`/`peto` fall back to `invvariance`) with a note; explicit disallowed overrides return `r(198)`.

## Verification test cases

- [test-011-metaregress.R](../../tests/r/manual-meta/test-011-metaregress.R), [test-012-metaregresspostestimation.R](../../tests/r/manual-meta/test-012-metaregresspostestimation.R), [test-015-metabias.R](../../tests/r/manual-meta/test-015-metabias.R), [test-016-metatrimfill.R](../../tests/r/manual-meta/test-016-metatrimfill.R)
- [test-027-r-oracles.R](../../tests/r/manual-meta/test-027-r-oracles.R) (`metafor::rma`, `metafor::regtest`, `metafor::trimfill`)
