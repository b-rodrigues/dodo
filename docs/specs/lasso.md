# Command spec: Stata 19 Lasso Suite

- **Manual reference:** <https://www.stata.com/bookstore/lasso-reference-manual/> (Stata 19 `[LASSO]`)
- **Status in Dodo:** `implemented` (32/32 Stata 19 `[LASSO]` manual entries tested under `tests/r/manual-lasso/`)
- **Class:** `e-class` (estimation commands), `r-class` (`lassoknots`, `lassocoef`, `lassoinfo`, `lassogof`, `lassoselect`), graph/data (`coefpath`, `cvplot`, `bicplot`)

## Command Inventory

### Prediction and model selection (`e-class`)
- `lasso {linear|logit|probit|poisson} depvar [(alwaysvars)] othervars [if] [in] [weight] [, options]`
- `lasso cox [(alwaysvars)] othervars [if] [in] [, options]`
- `elasticnet {linear|logit|probit|poisson} depvar [(alwaysvars)] othervars [if] [in] [weight] [, options]`
- `elasticnet cox [(alwaysvars)] othervars [if] [in] [, options]`
- `sqrtlasso depvar [(alwaysvars)] othervars [if] [in] [weight] [, options]`

### Inferential lasso models (`e-class`)
- Double selection:
  - `dsregress depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [options]`
  - `dslogit depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [options]` (default `or`; optional `coef`)
  - `dspoisson depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [options]` (default `irr`; optional `coef`)
- Partialing out:
  - `poregress depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [semi] [options]`
  - `pologit depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [options]` (default `or`; optional `coef`)
  - `popoisson depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [options]` (default `irr`; optional `coef`)
  - `poivregress depvar [exovars] (endovars = instrumvars) [if] [in], controls([(alwaysvars)] othervars) [options]`
- Cross-fit partialing out (DML):
  - `xporegress depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [semi xfolds(#) resample[(#)] technique(dml2|dml1)] [options]`
  - `xpologit depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [xfolds(#) resample[(#)] technique(dml2|dml1)] [options]`
  - `xpopoisson depvar varsofinterest [if] [in], controls([(alwaysvars)] othervars) [xfolds(#) resample[(#)] technique(dml2|dml1)] [options]`
  - `xpoivregress depvar [exovars] (endovars = instrumvars) [if] [in], controls([(alwaysvars)] othervars) [xfolds(#) resample[(#)] technique(dml2|dml1)] [options]`

### Postestimation commands
- `lassoknots [, display(di_opts) alllambdas steps nolstretch for(varspec) xfold(#) resample(#)]` (`r-class`)
- `lassocoef [estspec ...] [, display(x|u|coef [, standardized|penalized|postselection]) sort(none|names|coef [, ...]) nofvlabel nolegend nolstretch]` (`r-class`)
- `lassoinfo [namelist] [, each]` (`r-class`)
- `lassogof [namelist] [if] [in] [, penalized postselection over(varname) noweights]` (`r-class`)
- `lassoselect {id|lambda} = # [alpha = #] [, for(varspec) xfold(#) resample(#)]` (`r-class`; mutates active estimation results)
- `coefpath [, xunits(l1norm|l1normraw|lnlambda|rlnlambda) minmax rawcoefs alpha(#) for(varspec) xfold(#) resample(#) norefline lineopts() mono data(file[, replace]) twoway_opts]`
- `cvplot [, xunits(rlnlambda|lnlambda|l1norm|l1normraw) minmax alpha(#) for(varspec) xfold(#) resample(#) se nocvline nolsline [no]seline hrefline data(file[, replace]) twoway_opts]`
- `bicplot [, xunits(rlnlambda|lnlambda|l1norm|l1normraw) minmax alpha(#) for(varspec) xfold(#) resample(#) nobicline nolsline data(file[, replace]) twoway_opts]`
- `predict`:
  - After `lasso`/`elasticnet`/`sqrtlasso`: `xb` (default linear), `pr` (default logit/probit), `n` (default poisson) / `ir`, `hr` (default cox) / `basesurv` / `basechazard` / `basehc`, combined with `penalized` (default), `postselection`, and `nooffset`. Out-of-sample evaluation resolves covariates by name against the active dataset.
  - After `ds*`/`po*`/`xpo*`: linear prediction from `varsofinterest` only, with no constant.
- `estimates store`/`restore`/`save`/`use`: saves extended lasso state alongside standard `e()` data; `estimates save` writes `<name>.ster` and `<name>.stxer` and prints both confirmation lines.

## Mathematical Specification (Clean-Room Summary)

### Standardization & Weights
- Observation weights $w_i$ are normalized to $\tilde w_i = w_i / \sum_k w_k$ (default $\tilde w_i = 1/N$).
- With `cluster(clustvar)`, weights are normalized within each cluster $i \in \{1,\dots,N_{\text{clust}}\}$ and then normalized across all observations so cluster log-likelihoods sum cleanly.
- Each non-constant covariate $x_j$ is centered by its weighted mean and scaled by its **population** weighted standard deviation $\sigma_j = \sqrt{\sum_i \tilde w_i (x_{ij} - \bar x_j)^2}$ (not $N-1$).
- Factor variables in penalized positions (`othervars`, `controls()`, `instrumvars`) expand to **all** observed levels (no omitted base level). Variables inside `(...)` (`alwaysvars`) receive penalty weight $\kappa_j = 0$ and omit base levels / collinear columns.
- Exact collinear complements among penalized variables may remain in the candidate set; coordinate descent assigns zero to redundant entries up to numerical tolerance (strictly thresholded to exact 0 when inactive).

### Objective Functions
- Linear, logit, probit, Poisson (`lasso` when $\alpha = 1$, `elasticnet` for $\alpha \in [0, 1]$):
  $$Q_{\text{en}} = \sum_{i=1}^N \tilde w_i f(y_i, \beta_0 + x_i \beta') + \lambda \sum_{j=1}^p \kappa_j \left(\frac{1-\alpha}{2}\beta_j^2 + \alpha |\beta_j|\right)$$
  with loss contributions:
  - Linear: $\frac{1}{2}(y_i - \eta_i)^2$
  - Logit: $-y_i \eta_i + \ln(1 + e^{\eta_i})$
  - Probit: $-y_i \ln \Phi(\eta_i) - (1-y_i) \ln(1 - \Phi(\eta_i))$
  - Poisson: $-y_i \eta_i + e^{\eta_i}$ (with optional `offset` or `ln(exposure)` added to $\eta_i$)
- Cox (`lasso cox`, `elasticnet cox`, no intercept, Breslow ties):
  negative normalized partial log-likelihood over ordered failure times $t_{(j)}$ plus the elastic-net penalty.
- Ridge ($\alpha = 0$): differentiable L2-penalized problem solved in closed form for linear models and via IRLS for nonlinear models.
- Square-root lasso (`sqrtlasso`):
  $$Q = \sqrt{\frac{1}{N}\sum_{i=1}^N w_i (y_i - \beta_0 - x_i \beta')^2} + \frac{\lambda}{N} \sum_{j=1}^p \kappa_j |\beta_j|$$
  (replacing $N$ by $N_{\text{clust}}$ and averaging within clusters under `cluster()`).

### Penalty Grids & Stopping Rules
- Default grid: 100 log-spaced points from $\lambda_{\text{gmax}}$ down to $r \lambda_{\text{gmax}}$, with $r = 10^{-4}$ for $p < N$ and $r = 10^{-2}$ for $p \ge N$.
- `elasticnet` defaults to `alphas(0.5 0.75 1)` evaluated from largest $\alpha$ to smallest using `crossgrid(augmented)` (extending the grid upward to $\lambda_{\text{gmax}}(\alpha=1) / \min(\alpha)$ with the same log-step ratio). `crossgrid(union)` and `crossgrid(different)` are also supported.
- Relative deviance stopping rule: stop iterating to smaller $\lambda$ when $(D_{k-1} - D_k) / D_{k-1} < \text{stop}(\#)$ (default `1e-5`; `stop(0)` disables early stopping).

### Selection Methods
- `selection(cv [, folds(#) alllambdas serule stopok|strict|gridminok])`: $K$-fold CV (default $K=10$, cluster-aware when `cluster()` is specified). Linear models use MSE; GLM models use mean deviance; Cox models use van Houwelingen partial-deviance difference. Sequential minimum detection requires 3 consecutive rises (linear) or 5 rises (nonlinear) exceeding `cvtolerance(#)` (default `1e-3`).
- `selection(adaptive [, steps(#) unpenalized|ridge power(#)])`: default 2 total steps, dropping zero-coefficient variables from the prior step and weighting remaining penalized terms by $\kappa_j = 1 / |\hat\beta_j^{\text{std}}|^\delta$ (default $\delta = 1$).
- `selection(plugin [, heteroskedastic|homoskedastic])`: iterative Belloni–Chernozhukov–Hansen / Belloni–Chernozhukov–Wei / Drukker–Liu formulas with $c = 1.1$, $\gamma = 0.1 / \ln(\max\{p, N\})$, seeded from the 5 predictors most correlated with $y$. For `sqrtlasso`, Dodo implements Belloni–Chernozhukov–Wang (2014) Algorithm 1 using $\lambda_{\text{sqrt}} = c \sqrt{N}\,\Phi^{-1}(1 - \gamma / (2p))$ (omitting the stray factor of `2` printed in the published manual formula, which Stata itself omits). On `fakesurvey_vl`, the exact KKT fixed point includes all 8 variables reported in the manual plus one borderline variable (`q139`, $|\hat\beta_{\text{std}}| \approx 0.005$, score ratio $\approx 1.005$).
- `selection(bic [, alllambdas postselection stopok|strict|gridminok])`: $\text{BIC} = -2\ell + k \ln N$ with $k = \text{nonzero} + 1$ (Gaussian $\ell = -\frac{N}{2}(\ln(2\pi \cdot \text{MSE}) + 1)$), minimum requires 2 consecutive rises exceeding `bictolerance(#)` (default `1e-2`).
- `selection(none)`: fits the grid without selecting $\lambda^*$.

### Inferential Estimators
- **Double selection (`dsregress`, `dslogit`, `dspoisson`)**: select controls for $y$ and for each variable of interest $d_j$ (weighted by $G'(\tilde\eta_i)$ for logit/Poisson), take the union $\hat x$, and refit the unpenalized model on $(d, \hat x)$ reporting only $\hat\alpha$ and its VCE (`robust` default, `cluster`, `ols`/`hc2`/`hc3` for linear, `oim` for logit/Poisson).
- **Partialing out (`poregress`, `pologit`, `popoisson`, `poivregress`)**: construct orthogonalized scores using post-lasso predictions/residuals for outcome and covariates of interest (or `semi` variant for linear), solving the $J$-equation GMM system with sandwich VCE (`robust` default or `cluster`). `poivregress` runs 4-step IV partialing out with sub-lassos named `<depvar>`, `<endovars>`, `pred(<endovars>)`, and `pred(<exovars>)`.
- **Cross-fit partialing out (`xporegress`, `xpologit`, `xpopoisson`, `xpoivregress`)**: $K$-fold cross-fitting (`xfolds(10)` default) with out-of-fold nuisance predictions, DML2 (default, pooled moment equations) or DML1 (per-fold average), and optional `resample[(#)]` (default 1; bare `resample` = 10) combining within-split and between-split covariance.

### Returned Results
- Prediction models store documented `e()` scalars (`e(N)`, `e(N_clust)`, `e(k_allvars)`, `e(k_nonzero_sel)`, `e(k_nonzero_cv)`, `e(k_nonzero_serule)`, `e(k_nonzero_min)`, `e(k_nonzero_max)`, `e(k_nonzero_bic)`, `e(lambda_sel)`, `e(lambda_gmax)`, `e(lambda_gmin)`, `e(lambda_last)`, `e(lambda_cv)`, `e(lambda_serule)`, `e(lambda_bic)`, `e(ID_sel)`, `e(ID_cv)`, `e(ID_serule)`, `e(ID_bic)`, `e(cvm_min)`, `e(cvm_serule)`, `e(devratio_min)`, `e(devratio_max)`, `e(L1_min)`, `e(L1_max)`, `e(L2_min)`, `e(L2_max)`, `e(n_lambda)`, `e(n_fold)`, `e(stop)`, plus `e(alpha_sel)`/`e(alpha_cv)` for `elasticnet`), macros (`e(cmd)`, `e(cmdline)`, `e(depvar)`, `e(allvars)`, `e(allvars_sel)`, `e(alwaysvars)`, `e(othervars_sel)`, `e(post_sel_vars)`, `e(clustvar)`, `e(lasso_selection)`, `e(sel_criterion)`, `e(plugin_type)`, `e(crossgrid)`, `e(model)`, `e(title)`, `e(rngstate)`, `e(properties)`, `e(predict)`, `e(marginsnotok)`), matrices (`e(b)`, `e(b_standardized)`, `e(b_postselection)`), and `e(sample)`.
- Inferential models store documented `e()` scalars (`e(N)`, `e(N_clust)`, `e(k_varsofinterest)`, `e(k_controls)`, `e(k_controls_sel)`, `e(k_inst)`, `e(k_inst_sel)`, `e(n_xfolds)`, `e(n_resample)`, `e(df)`, `e(chi2)`, `e(p)`, `e(rank)`), macros (`e(cmd)`, `e(cmdline)`, `e(depvar)`, `e(lasso_depvars)`, `e(varsofinterest)`, `e(controls)`, `e(controls_sel)`, `e(exog)`, `e(endog)`, `e(inst)`, `e(inst_sel)`, `e(model)`, `e(title)`, `e(offset)`, `e(clustvar)`, `e(chi2type)`, `e(vce)`, `e(vcetype)`, `e(rngstate)`, `e(properties)`, `e(predict)`, `e(select_cmd)`, `e(marginsnotok)`, `e(asbalanced)`, `e(asobserved)`), matrices (`e(b)`, `e(V)`), `e(sample)`, and `r(table)` (including omitted factor base levels). In inferential models, `e(k_controls_sel)`, `e(controls_sel)`, and `lassoinfo` include omitted base levels of `alwaysvars`, whereas `lassoknots`, `cvplot`, and prediction `e(k_nonzero_sel)` count nonzero penalized/active coefficients only. Postestimation `test`, `testnl`, and `contrast` report asymptotic Wald `chi2` statistics (`df_r = 0`).
- Postestimation commands store: `lassoknots` -> `r(table)`; `lassocoef` -> `r(names)`, `r(coef)`; `lassoinfo` -> `r(names)`, `r(table)`; `lassogof` -> `r(names)`, `r(over_var)`, `r(over_levels)`, `r(table)`; `lassoselect` -> `r(varlist)`.

## Errors
- Missing data in memory: `r(3)`.
- Invalid or unknown syntax/options, missing required `controls()` on inferential commands, invalid `xunits()` / `alpha()` / `for()` / `xfold()` / `resample()`: `r(198)`.
- Missing variable: `r(111)`.
- Last estimates not found or postestimation run after incompatible estimator: `r(301)` / `r(321)`.
- `selection(cv, strict)` / `selection(bic, strict)` without identified minimum (or `stopok` when stopping criterion not met): nonzero return code with estimation results left in place for inspection via `cvplot`/`bicplot`.

## Verification Suite
All 32 command/example entries from the Stata 19 Lasso Reference Manual are tested under `tests/r/manual-lasso/` (`test-001` through `test-032`), plus regression tests in `test-033-review-regressions.R` and Rust unit tests in `src/lasso/`.
