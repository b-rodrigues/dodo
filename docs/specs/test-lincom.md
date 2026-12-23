# Command Specification: `test` and `lincom`

- **Official manuals:** `[R] test` (<https://www.stata.com/manuals/rtest.pdf>), `[R] lincom` (<https://www.stata.com/manuals/rlincom.pdf>)
- **Target Stata version:** Stata 19

## Syntax

```stata
lincom exp [, level(#) or eform]
test varlist
test exp = exp
test (exp = exp) (exp = exp) ...
```

## Semantics & Stored Results

- **`lincom`**: evaluates a linear combination `c0 + c' b` of the active estimation's coefficients using its variance-covariance matrix `V`:
  - `se = sqrt(c' V c)`, `t = est / se` (for OLS/`areg` with `df_r > 0`) or `z = est / se` (for `logit`/`probit`), two-sided `p`-value, and `(1 - alpha)` confidence interval `[lb, ub]`.
  - With `, or` or `, eform`, reports `exp(est)`, delta-method `se = exp(est) * se`, and `[exp(lb), exp(ub)]`.
  - Stores `r(estimate)`, `r(se)`, `r(t)` or `r(z)`, `r(df)`, `r(p)`, `r(lb)`, `r(ub)`, `r(level)`.
- **`test`**: performs single or joint Wald tests `H0: R b = q` with `W = (Rb - q)' (R V R')^(-1) (Rb - q)`:
  - When `e(df_r)` is defined (`regress`, `areg`): `r(F) = W / df`, `r(df)`, `r(df_r)`, `r(p)` from `F(df, df_r)`.
  - When `e(df_r)` is absent (`logit`, `probit`): `r(chi2) = W`, `r(df)`, `r(p)` from `chi2(df)`.
