# Command Specification: `prtest`

- **Official manual:** `[R] prtest` — <https://www.stata.com/manuals/rprtest.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
prtest varname == #p [if] [in] [, level(#)]
prtest varname [if] [in], by(groupvar) [level(#)]
```

## Semantics & Stored Results

- **One-sample test (`varname == #p`)**: computes sample proportion `P = mean(varname)` over nonmissing observations (`0` = failure, `1` = success), `z = (P - p0) / sqrt(p0*(1 - p0)/N)`, two-sided `p = 2*(1 - Phi(|z|))`. Stores `r(N)`, `r(P)`, `r(z)`, `r(p)`, `r(p_l)`, `r(p_u)`.
- **Two-sample test (`by(groupvar)`)**: requires `groupvar` to have exactly 2 distinct nonmissing values (ordered ascending as group 1 and group 2). Computes pooled proportion `P_pool = (N_1*P_1 + N_2*P_2)/(N_1 + N_2)`, `se_0 = sqrt(P_pool*(1 - P_pool)*(1/N_1 + 1/N_2))`, `z = (P_1 - P_2) / se_0`, two-sided `p = 2*(1 - Phi(|z|))`, one-sided `p_l = Phi(z)`, `p_u = 1 - Phi(z)`.
- Stores `r(N_1)`, `r(N_2)`, `r(P_1)`, `r(P_2)`, `r(z)`, `r(p)`, `r(p_l)`, `r(p_u)`.
