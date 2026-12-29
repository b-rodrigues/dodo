# Command spec: `finregress` (`capm`, `fmb`) and postestimation

- **Manual references:**
  - <https://www.stata.com/manuals/finfinregresscapm.pdf>
  - <https://www.stata.com/manuals/finfinregresscapmpostestimation.pdf>
  - <https://www.stata.com/manuals/finfinregressfmb.pdf>
  - <https://www.stata.com/manuals/finfinregressfmbpostestimation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`estat grstest` is `r-class`)

## Summary: `finregress capm`

| Dimension | Specification |
| --- | --- |
| Syntax | `finregress capm depvars [= [indepvars]] [if] [in] [weight] [, options]` |
| Prefixes | `collect`, `quietly`, `noisily`, `capture` |
| Options | `rfrate(varname)`, `adjust`, `adjust(varlist)`, `noconstant`, `vce(robust \| unadjusted \| cluster clustvar \| hac kernel [# \| opt [#]])`, `level(#)`, display options, `coeflegend` |
| Data effects | None (`e(sample)` marks estimation sample) |
| Printed output | Header (`Capital asset pricing model`, `Sample`, `Number of obs`), multi-equation table keyed by each `depvar` with `Coefficient`, `std. err.`, `z`, `P>|z|`, `[level% conf. interval]`, adjustment notes |
| Returned results | `e(N)`, `e(k_dv)`, `e(k_indepvars)`, `e(tmin)`, `e(tmax)`, `e(cmd)="finregress"`, `e(subcmd)="capm"`, `e(cmdline)`, `e(depvar)`, `e(indepvars_unadj)`, `e(indepvars_adj)`, `e(wtype)`, `e(wexp)`, `e(title)`, `e(vcetype)`, `e(vce)`, `e(rfrate)`, `e(tmins)`, `e(tmaxs)`, `e(tvar)`, `e(properties)="b V"`, `e(estat_cmd)`, `e(predict)`, `e(b)`, `e(V)`, `e(alpha)`, `e(sample)`, `r(table)` |
| Errors | Missing `tsset` (`r(459)`), missing `=` or depvars (`r(198)`), `adjust` without `rfrate()` (`r(198)`), invalid `vce()` (`r(198)`), insufficient observations (`r(2000)`/`r(2001)`) |

### `finregress capm` postestimation
- `predict [type] newvar [if] [in] [, xb | residuals equation(eqspec)]`
  - `xb` (default) predicts in **total return** units by adding back $r_{ft}$ to the excess-return linear prediction: $\hat r_{it} = r_{ft} + \tilde x_t'\hat b_i$.
  - `residuals` computes $r_{it} - \hat r_{it}$.
  - `equation()` accepts `#1`, `#2`, ... or an equation (depvar) name; defaults to `#1`.
- `estat grstest [, finite]`
  - Default: Wald test of $H_0: \alpha_1 = \dots = \alpha_K = 0$ using the joint intercept block $V_{\alpha\alpha}$ from `e(V)`: $\chi^2(K) = \hat\alpha' V_{\alpha\alpha}^{-1} \hat\alpha$. Stores `r(N)`, `r(k_dv)`, `r(k_indepvars)`, `r(df)`, `r(chi2)`, `r(p)`.
  - `finite`: Gibbons–Ross–Shanken (1989) exact $F$ test with $M$ factors and $T$ periods:
    $$\hat\Sigma = \frac{1}{T - M - 1} E'E, \quad F = \frac{T(T - K - M)}{K(T - M - 1)} (1 + \bar x'\Omega^{-1}\bar x)^{-1} \hat\alpha'\hat\Sigma^{-1}\hat\alpha \sim F(K, T-K-M)$$
    (Note: the divisor in $\hat\Sigma$ is $T - M - 1$, matching Stata's actual output $F(5, 773) = 1.321, p = 0.2532$.) Stores `r(N)`, `r(k_dv)`, `r(k_indepvars)`, `r(F)`, `r(df)` (denominator df $T-K-M$), `r(df_r)` (numerator df $K$), `r(p)`.
- Standard postestimation: `estat summarize`, `estat vce`, `estimates`, `etable`, `lincom`, `nlcom`, `test`, `testnl`.

## Summary: `finregress fmb`

| Dimension | Specification |
| --- | --- |
| Syntax | `finregress fmb depvars = [indepvars] [if] [in] [, options]` |
| Options | `rfrate(varname)`, `adjust`, `adjust(varlist)`, `noconstant`, `small`, `dfk`, `gls`, `generate(newvars \| stub*)`, `shanken`, `level(#)`, display options, `coeflegend` |
| Data effects | None unless `generate()` adds period-by-period price-of-risk variables |
| Printed output | Header (`Fama-MacBeth regression`, `Sample`, `Number of obs`, `Method: OLS/GLS`, `Number of depvars`), coefficient table with `beta` equation for factor prices of risk and `_cons` for zero-beta return, list of dependent variables, adjustment notes |
| Returned results | `e(N)`, `e(k_indepvars)`, `e(hastscons)`, `e(k_dv)`, `e(dfk)`, `e(shanken)`, `e(df_m)`/`e(df_r)` (`small` only), `e(tmin)`, `e(tmax)`, `e(cmd)="finregress"`, `e(subcmd)="fmb"`, `e(cmdline)`, `e(depvar)`, `e(indepvars_unadj)`, `e(indepvars_adj)`, `e(rfrate)`, `e(small)`, `e(model)`, `e(title)`, `e(tmins)`, `e(tmaxs)`, `e(tvar)`, `e(properties)="b V"`, `e(b)`, `e(V)`, `e(Sigma_e)`, `e(beta)`, `e(sample)`, `r(table)` |
| Postestimation | `estat summarize`, `estat vce`, `estimates`, `etable`, `lincom`, `nlcom`, `test`, `testnl` |

## Detailed semantics

- **`finregress capm` VCE**: Default/`vce(robust)` uses joint GMM HC0 sandwich $V_{jk} = (X'X)^{-1} (\sum_t x_t x_t' e_{jt} e_{kt}) (X'X)^{-1}$. `vce(unadjusted)` uses $\hat\sigma_{jk}(X'X)^{-1}$ with $\hat\sigma_{jk} = T^{-1}\sum_t e_{jt}e_{kt}$. `vce(cluster)` and `vce(hac)` form cross-equation sandwiches on stacked scores $e_t \otimes x_t$.
- **`finregress fmb`**:
  1. First stage: time-series OLS of each (excess) depvar on (adjusted) factors (plus intercept unless `noconstant`) yielding $K \times M$ loadings $\hat B$ and residual covariance $\Sigma_e = T^{-1} E'E$.
  2. Second stage: for each period $t = 1,\dots,T$, regress $r_t$ on $Z = [\hat B, \mathbf{1}_K]$ via OLS or GLS (weighting matrix $\Sigma_e^{-1}$), yielding $\hat\theta_t = (\hat\lambda_t', \hat\gamma_t)'$.
  3. Point estimate $\hat\theta = T^{-1}\sum_t \hat\theta_t$; covariance $V = d^{-1}\sum_t (\hat\theta_t-\hat\theta)(\hat\theta_t-\hat\theta)'$ with $d = T(T-1)$ when `dfk` else $T^2$.
  4. When `shanken` is specified, $c = \hat\lambda'\Sigma_x^{-1}\hat\lambda$ where $\Sigma_x = T^{-1}\sum_t (x_t-\bar x)(x_t-\bar x)'$, and $\tilde V = T^{-1}((1+c)(TV - \tilde\Sigma_x) + \tilde\Sigma_x)$ where $\tilde\Sigma_x$ pads $\Sigma_x$ with zero row/col for `_cons`.
  5. When `small` is specified, tests and CIs use $t_{T-1}$.

## Verification test cases

- `tests/r/manual-fin/test-003-finregresscapm.R` (Examples 1–2 + options + R oracle)
- `tests/r/manual-fin/test-004-finregresscapmpostestimation.R` (Example 1 + `predict` + postest + R oracle)
- `tests/r/manual-fin/test-005-finregressfmb.R` (Examples 1–3 + `gls`/`dfk`/`small`/`shanken`/`generate()` + R oracle)
- `tests/r/manual-fin/test-006-finregressfmbpostestimation.R` (postestimation + R oracle)
