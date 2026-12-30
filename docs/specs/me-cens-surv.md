# Command spec: Censored, Interval, and Survival Mixed-Effects (`metobit`, `meintreg`, `mestreg`)

- **Manual references:**
  - <https://www.stata.com/manuals/memetobit.pdf>
  - <https://www.stata.com/manuals/memeintreg.pdf>
  - <https://www.stata.com/manuals/memestreg.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

- `metobit` fits multilevel mixed-effects Tobit regression with left and/or right censoring limits (`ll([var|#])`, `ul([var|#])`).
- `meintreg` fits multilevel mixed-effects interval-censored Gaussian regression (`meintreg depvar_lo depvar_hi ...`).
- `mestreg` fits multilevel mixed-effects parametric survival models on `stset` data (or datasets already carrying `_st`, `_d`, `_t`, `_t0`).

## Distributions & Parameterizations (`mestreg`)

- `distribution(exponential)`: PH (default, `hr`) or AFT (`time`).
- `distribution(weibull)`: PH (default, `hr`, ancillary `/ln_p`) or AFT (`time`). Hazard terms are evaluated in log space (`exp(eta + p * ln(t))` clamped at `[-700, 50]`) to avoid underflow on small baseline hazards.
- `distribution(lognormal)`: AFT (ancillary `/lnsigma`).
- `distribution(loglogistic)`: AFT (ancillary `/lngamma`).
- `distribution(gamma)`: 2-parameter Gamma AFT (`k = exp(-2 * logs)`, `scale = exp(eta) / k`, ancillary `/logs`).
- Display options: `hr` (default for PH), `nohr`, `tratio`, `time`, `eform`.

## Postestimation

- **`metobit` / `meintreg`:**
  - `predict`: `eta` (default), `xb`, `stdp`, `pr(a,b)`, `e(a,b)`, `ystar(a,b)`, `reffects`, `reses()`, `marginal`, `conditional(...)`. Balanced parenthesis scanning supports expressions such as `pr(., log(90))`.
  - `_b[/var(e.depvar)]`, `_b[/var(_cons[level])]`, and `_b[/var(_cons[lvl1>lvl2])]` are exposed for postestimation expressions and `generate`.
  - `margins` differentiates `pr(a,b)` with respect to fixed effects and residual scale (`lnsig_e`), holding random-effect variances fixed for delta-method SEs.
- **`mestreg`:**
  - `predict`: `median` (default), `mean`, `survival`, `hazard`, `eta`, `xb`, `reffects`, `marginal`, `conditional(...)`. For Weibull PH `mean marginal`, uses `exp(-xb / p) * Gamma(1 + 1/p) * exp(v_re / 2)`.
  - `margins ..., at(...)` and `marginsplot` for marginal survival/mean curves.
  - `stcurve [, survival | hazard at(...) range(# #)]` renders marginal survival/hazard curves.

## Returned Results

- `e(cmd)` = `"meglm"` (`metobit`, `meintreg`) or `"gsem"` (`mestreg`), `e(cmd2)` = wrapper name, `e(distribution)`, `e(frm2)` (`"hazard"`/`"time"`), censoring counts (`e(N_unc)`, `e(N_lc)`, `e(N_rc)`, `e(N_int)`), `e(ll)`, `e(chi2)`, `e(b)`, `e(V)`, `e(N_g)`, and `r(table)`.
