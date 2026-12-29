# Command spec: Dynamic panel GMM and panel VAR (`[XT]`)

- **Manual references:**
  - `xtabond`: <https://www.stata.com/manuals/xtxtabond.pdf>
  - `xtdpd`: <https://www.stata.com/manuals/xtxtdpd.pdf>
  - `xtdpdsys`: <https://www.stata.com/manuals/xtxtdpdsys.pdf>
  - `xtvar`: <https://www.stata.com/manuals/xtxtvar.pdf>
  - `xtvar postestimation`: <https://www.stata.com/manuals/xtxtvarpostestimation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`xtabond`, `xtdpd`, `xtdpdsys`, `xtvar`), `r-class` (`xtvarsoc`, `estat` diagnostics)

## Summary

| Command | Canonical syntax | Primary behavior |
| --- | --- | --- |
| `xtabond` | `xtabond depvar [indepvars] [if] [in] [, lags(#) maxldep(#) maxlags(#) pre(...) endog(...) twostep vce(robust) artests(#) noconstant]` | Arellano–Bond (1991) difference-GMM estimator using lagged levels as instruments for first-differenced equations, with one-step, two-step, and Windmeijer (2005) finite-sample corrected robust VCEs. |
| `xtdpd` | `xtdpd depvar [indepvars] [if] [in] [, dgmmiv(...) lgmmiv(...) div(...) liv(...) twostep vce(robust) hascons noconstant artests(#)]` | General dynamic panel GMM estimator with explicit difference- and level-equation instrument blocks (GMM-style and IV-style). |
| `xtdpdsys` | `xtdpdsys depvar [indepvars] [if] [in] [, lags(#) maxldep(#) maxlags(#) pre(...) endog(...) twostep vce(robust) artests(#) noconstant]` | Arellano–Bover (1995) / Blundell–Bond (1998) system-GMM estimator augmenting difference equations with lagged-difference instruments for levels. |
| `xtvar` | `xtvar depvarlist [if] [in] [, lags(#) exogenous(varlist) endogenous(varlist) predetermined(varlist) minldep(#) maxldep(#) collapse fodeviation fd onestep vce(robust)]` | Panel vector autoregression (`lags()` default 1) via stacked GMM in forward orthogonal deviations or first differences. |
| `xtvarsoc` | `xtvarsoc [namelist] [, minlag(#) maxlag(#) ...]` | Computes Andrews–Lu (2001) MMSC-BIC, MMSC-AIC, and MMSC-HQIC lag-order selection criteria and Hansen's J statistic for stored `xtvar` estimates or the active `xtvar` fit. |

## Postestimation and returned results

- Dynamic panel GMM (`xtabond`, `xtdpd`, `xtdpdsys`):
  - `predict`: `xb`, `e`, `difference`.
  - `estat abond [, artests(#)]`: Arellano–Bond serial-correlation z-tests (`AR(1)`, `AR(2)`, …) storing `r(arm#)`, `r(p#)`, `r(z#)`.
  - `estat sargan`: Sargan test of overidentifying restrictions (`r(chi2)`, `r(df)`, `r(p)`).
  - Stored `e()`: `e(N)`, `e(N_g)`, `e(zrank)`, `e(g_min)`, `e(g_avg)`, `e(g_max)`, `e(t_min)`, `e(t_max)`, `e(chi2)`, `e(df_m)`, `e(p)`, `e(sargan)`, `e(arm1)`, `e(arm2)`, `e(b)`, `e(V)`, `e(sample)`.
- Panel VAR (`xtvar`):
  - `vargranger`: panel Granger-causality Wald tests.
  - `varstable`: companion-matrix eigenvalues and modulus stability check.
  - `varwle`: lag-exclusion Wald tests.
  - `irf` integration: creates/tables/graphs orthogonalized impulse-response functions (`oirf`), cumulative IRFs, and FEVD tables from `xtvar` estimates.
