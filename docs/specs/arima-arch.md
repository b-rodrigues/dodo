# Command spec: `arima`, `arimasoc`, `arch`, and `estat archlm`

- **Manual references:**
  - <https://www.stata.com/manuals/tsarima.pdf>
  - <https://www.stata.com/manuals/tsarimasoc.pdf>
  - <https://www.stata.com/manuals/tsarch.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`arima`, `arch`); `r-class` (`arimasoc`, `estat archlm`)

## Summary

| Command | Syntax | Class | Key options |
| --- | --- | --- | --- |
| `arima` | `arima depvar [indepvars] [if] [in] [, options]` | `e-class` | `ar(numlist)`, `ma(numlist)`, `arima(p,d,q)`, `noconstant`, `vce(opg \| robust)`, `level(#)`, `nolog`, `iterate(#)` |
| `arimasoc` | `arimasoc depvar [indepvars] [if] [in] [, options]` | `r-class` | `maxar(#)` (default 2), `maxma(#)` (default 2), `n(#)`, `arimaopts(opts)` |
| `arch` | `arch depvar [indepvars] [if] [in] [, options]` | `e-class` | `ar(numlist)`, `ma(numlist)`, `arch(numlist)`, `garch(numlist)`, `distribution(gaussian \| normal \| t [#] \| ged [#])`, `arch0(xb \| xb0 \| zero \| #)`, `noconstant`, `vce(opg \| robust)`, `level(#)`, `nolog`, `iterate(#)` |
| `estat archlm` | `estat archlm [, lags(numlist)]` | `r-class` | `lags(numlist)` (default `1`) |

## Detailed semantics

- **`arima`**:
  - Fits regression with ARMA disturbances $y_t = x_t'\beta + u_t$, $\phi(L) u_t = \theta(L)\varepsilon_t$, $\varepsilon_t \sim N(0, \sigma^2)$ (or on $D^d y_t$ under `arima(p,d,q)`) by exact Gaussian ML via the state-space Kalman filter initialized from the stationary Lyapunov solution $P_{1|0} = T P_{1|0} T' + R Q R'$.
  - Default standard errors use OPG ($(\sum_t g_t g_t')^{-1}$).
  - Stores `e(cmd)="arima"`, `e(depvar)`, `e(N)`, `e(k)`, `e(df_m)`, `e(ll)`, `e(sigma)`, `e(chi2)`, `e(p)`, `e(tmin)`, `e(tmax)`, `e(ar_max)`, `e(ma_max)`, `e(b)`, `e(V)`, `e(sample)`, and structured ARIMA state for `predict` (`xb`/`y`, `residuals`, dynamic & out-of-sample) and `forecast estimates`.
- **`arimasoc`**:
  - Evaluates all $(p, q)$ pairs with $0 \le p \le \text{maxar}$ and $0 \le q \le \text{maxma}$ using `arima`.
  - Parameter count `df` includes AR lags, MA lags, exogenous vars, constant (if included), and `/sigma`.
  - Computes $\text{AIC} = -2\ell + 2\cdot\text{df}$, $\text{BIC} = -2\ell + \ln(N)\cdot\text{df}$, $\text{HQIC} = -2\ell + 2\ln(\ln(N))\cdot\text{df}$.
  - Prints the `Lag-order selection criteria` table and `Selected (max) LL / (min) AIC / BIC / HQIC` summary lines; stores `r(table)`.
- **`arch`**:
  - Fits conditional ML regression with ARMA disturbances and conditional variance $h_t = \omega + \sum_i \alpha_i \varepsilon_{t-i}^2 + \sum_j \beta_j h_{t-j}$.
  - Default priming: `arma0(zero)` ($\varepsilon_t = u_t = 0$ for $t \le 0$) and `arch0(xb)` ($s_0 = T^{-1}\sum_{t=1}^T \varepsilon_t^2$ for presample $\varepsilon^2$ and $h$).
  - Supports `gaussian`/`normal`, standardized Student-$t$ ($\nu > 2$), and standardized generalized error distribution ($\nu > 0$), with optional fixed shape parameter.
  - Multi-stage BHHH -> BFGS optimization; default VCE is OPG.
  - Stores `e(cmd)="arch"`, `e(depvar)`, `e(N)`, `e(ll)`, `e(chi2)`, `e(p)`, `e(tmin)`, `e(tmax)`, `e(b)`, `e(V)`, `e(sample)`, and structured ARCH state for `predict` (`xb`, `variance`, `residuals`).
- **`estat archlm`**:
  - After `regress`, runs Engle's LM test for each lag $p$ in `lags(numlist)`: regresses squared OLS residuals $e_t^2$ on $1, e_{t-1}^2, \dots, e_{t-p}^2$ (dropping the first $p$ observations), reporting $LM = N_{\text{eff}} R^2$, `df = p`, and `Prob > chi2`.
  - Stores `r(arch)` ($1 \times L$), `r(df)`, `r(p)`, `r(lags)`.

## Verification test cases

Tested in `tests/r/manual-fin/test-001-fin.R` (`arimasoc`, `arima`, out-of-sample AR MSE, `estat archlm`, `arch`, `forecast`) and `tests/r/manual-fin/test-009-finvalrisk.R` (`arima`, `arch`, `predict xb/variance`, GED estimated & fixed, Student-$t$), cross-checked against `stats::arima` and R MLE oracles.
