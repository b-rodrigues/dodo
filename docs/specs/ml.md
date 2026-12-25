# Command spec: `ml`

- **Manual reference:** <https://www.stata.com/manuals/rml.pdf>
- **Status in Dodo:** `partial`
- **Class:** `e-class` (estimation results posted by `ml maximize`)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `ml model <method> <prog> <eq1> [<eq2> ...] [if] [in] [weight] [, options]`<br>`ml init {<vec> \| <eq>:<name>=#} [, copy skip]`<br>`ml max[imize] [, options]`<br>`ml display [, options]`<br>`ml query` / `ml clear` / `ml check` / `ml count [clear]` / `ml search` |
| Abbreviations | `ml`; subcommands `mod[el]`, `ini[t]`, `max[imize]`, `di[splay]`, `q[uery]`, `cl[ear]`, `che[ck]`, `cou[nt]`, `se[arch]` |
| Prefixes | `quietly`, `noisily`, `capture` |
| Inputs | Active dataset, evaluator (ado program or Mata `fn()`), one or more equation specs `(eqname: [depvars =] indepvars [, noconstant offset(var) exposure(var)])` or `/eqname`, optional `if`/`in`, optional `fw`/`aw`/`pw`/`iw` weights |
| Options | `ml model`: `vce(oim\|robust\|cluster var)`, `robust`, `cluster(var)`, `init(...)`, `maximize`, `nooutput`, `nolog`/`log`, `noclear`, `collinear`, `nopreserve`, `missing`, `obs(#)`, `title(str)`, `constraints(numlist\|mat)`, `search(off\|on\|quietly\|norescale)`, `iterate(#)`, `difficult`, `technique(...)`, `tolerance(#)`, `ltolerance(#)`, `nrtolerance(#)`, `gtolerance(#)`, `level(#)`, `diparm(...)` |
| Data effects | Creates temporary marker variable referenced by `$ML_samp`; does not alter user variables |
| Printed output | Iteration log (unless `nolog` or `quietly`), header (title, N, log likelihood, Wald chi2), and multi-equation coefficient table (unless `nooutput` or `quietly`) |
| Returned results | `e(b)`, `e(V)`, `e(ll)`, `e(N)`, `e(k)`, `e(k_eq)`, `e(k_eq_model)`, `e(k_aux)`, `e(k_dv)`, `e(df_m)`, `e(rank)`, `e(converged)`, `e(rc)`, `e(ic)`, `e(cmd)="ml"`, `e(ml_method)`, `e(user)`, `e(title)`, `e(depvar)`, `e(properties)="b V"`, `e(vce)`, `e(vcetype)`, `e(clustvar)`, `e(wtype)`, `e(wexp)`, `e(sample)`, `r(table)` |
| Errors | Invalid method or syntax (`r(198)`), no model defined (`r(119)`), variable/matrix not found (`r(111)`), non-conformable initial values (`r(503)`/`r(3200)`), infeasible starting values (`r(430)`), evaluator errors propagated with original `rc` |
| Edge cases | Missing values excluded unless `missing` is specified; constant-only equations (e.g., `/sigma` or `(eq:)`); empty dataset / 0 observations (`r(2000)`); non-concave regions damped during optimization; Mata `$ML_M` handle retained until `ml clear` or `noclear` omitted |

## Evaluator conventions

### Ado-file evaluators

- **`d0`**: `<prog> todo b lnf`
  - `todo` is `0` (only `lnf` requested).
  - `b` is a matrix name containing the current `1 × k` parameter vector (with equation and column stripes).
  - `lnf` is a scalar name where the evaluator stores the scalar log-likelihood value (missing if infeasible).
- **`d1`**: `<prog> todo b lnf g` — additionally stores `1 × k` gradient matrix in `g` when `todo >= 1`.
- **`d2`**: `<prog> todo b lnf g H` — additionally stores `k × k` symmetric Hessian matrix in `H` when `todo == 2`.
- **`lf`**: `<prog> lnf xb1 [xb2 ...]`
  - `lnf` is a temporary variable name to fill with observation-level log-likelihood contributions over `$ML_samp`.
  - `xb1`, `xb2`, ... are temporary variable names containing the linear predictors for each equation.
- Global macros `$ML_samp` (sample indicator variable) and `$ML_y1`, `$ML_y2`, ... (dependent variable names) are defined while the model is active.

### Mata evaluators (`<fn>()`)

When `<prog>` ends with `()`, `ml model` creates a `moptimize()` handle, binds it to a Mata global, and exposes its name via the Stata global macro `$ML_M`. Any `mata moptimize_init_userinfo($ML_M, ...)` calls issued between `ml model` and `ml maximize` operate on that live handle.

- **`lf2`**: `fn(M, todo, b, lng, S, H)` — `lng` is `N × 1`, `S` is `N × k_eq` equation scores, `H` is `k × k` Hessian.
- **`lf1`**: `fn(M, todo, b, lng, S)` — `H` is approximated by central finite differences of `g`.
- **`lf` / `lf0`**: `fn(M, todo, b, lng)` — `g` and `H` are approximated numerically.
- **`d0` / `d1` / `d2`**: standard `moptimize()` signatures returning scalar `lnf`, optional `1 × k` gradient `g`, and optional `k × k` Hessian `H`.

## Detailed semantics

1. **Optimization:** Modified Newton–Raphson with backtracking step halving (with diagonal Levenberg–Marquardt damping when the Hessian is not negative definite). Numerical gradients and Hessians use central differences with step sizes scaled by `max(1, |b_j|)`.
2. **Variance-covariance:** Default `oim` uses the generalized inverse of `-H`. `robust` and `cluster(var)` (supported for `lf`/`lf1`/`lf2` evaluators with observation-level scores) compute the sandwich estimator `V = B M B` where `B = (-H)^{-1}` and `M` is the outer product of observation (or cluster-summed) parameter score vectors.
3. **Equations:** Supports named equations `(eq: [y =] x1 x2 [, noconstant offset(v) exposure(v)])`, shorthand constant-only equations `/eq`, and bare `y x1 x2` single-equation specifications. Column stripes on `e(b)` and `e(V)` preserve equation names and `_cons` for equations with a constant.
4. **Constraints:** Supports simple fixed-value linear constraints `[eq]name = #` or `[eq]_cons = #` (zeroing corresponding step/gradient/row-col or projecting into the reduced free-parameter space).
5. **Lifecycle:** `ml maximize` clears the active model handle after posting results unless `noclear` is specified. `ml clear` clears the handle and removes `$ML_M` and `$ML_samp`.

## Verification test cases

1. `lf` ado evaluator — normal linear MLE, logit, Poisson, and multi-equation normal `(mu: y = x) /lnsigma`, compared against R `lm`/`glm`/`optim`.
2. `d0` ado evaluator — `mvmeta-ucl` (`mvmeta y V, reml` and `ml`) on `berkey.dta` and `smoking_for_mvmeta.dta`, compared against R exact multivariate REML/ML.
3. `lf2` Mata evaluator — `extreme-droodman` (`extreme gev SeaLevel` on `portpirie.dta`), compared against R exact GEV MLE (`optim`).
4. Subcommands & errors — `ml init`, `ml query`, `ml check`, `ml clear`, `ml display`, missing model error (`r(119)`), infeasible starting values (`r(430)`).
