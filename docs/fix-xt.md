This patch plan organizes every mathematical, runtime, serialization, and Stata-parity fix uncovered across `src/xt/`, `src/interpreter/xt/`, `src/expression.rs`, `src/rng.rs`, and `src/interpreter/postest.rs` into four dependency-ordered phases. Foundational seams land first so downstream estimator and postestimation tests do not fight shared parser, `.ster`, or `margins` bugs.

## Phase 1: Core Infrastructure, Expressions & Postestimation Seams

**Time-Delta, Panel Setup & Exploratory Commands (`src/xt/mod.rs`, `src/xt/explore.rs`, `src/interpreter/xt/explore.rs`)**

* **`parse_delta_spec` unit matching:** Remove `parts[1].trim_end_matches('s')` in `src/xt/mod.rs` and match full lowercase unit tokens directly (`"ms" | "msec" | "msecs" | "millisecond" | "milliseconds" => 1.0`, `"s" | "sec" | "secs" | "second" | "seconds" => 1_000.0`, `"m" | "min" | "mins" | "minute" | "minutes" => 60_000.0`, etc.) so `delta(500 ms)` evaluates to `500.0` rather than `30_000_000.0` and `delta(1 s)` succeeds.


* **Transactional `xtset` / `tsset` validation:** In `exec_xtset_v2`, validate numeric storage types (`r(109)`), integer/grid multiples (using relative tolerance `1e-6 * tdelta_val` rather than `1e-6 * tdelta_val.max(1.0)` so sub-microsecond deltas are checked), and duplicate `(panel, time)` keys (`r(451)`) before mutating `ds.variables[tc].format` or dataset characteristics; verify against Stata 19 whether a failed `xtset panelvar timevar` clears prior `xtset` characteristics.


* **Exploratory & transformation edge cases:** Exclude rows with missing `timevar` before counting observations and $T_i$ quantiles in `compute_xtdescribe`; guard `0 / 0` row percentages for destination-only states in `compute_xttrans` (and verify empty-row/column omission against Stata's `xttrans`); reject `vars.len() > 1` with `r(103)` in `exec_xttab` and `exec_xttrans`; and clear `self.e_sample` (and stale row-indexed `xt_state`) whenever `exec_xtdata` alters dataset rows.



**Expression Engine & RNG Plumbing (`src/expression.rs`, `src/rng.rs`)**

* **Coefficient & standard-error lookup (`_b[...]`, `_se[...]`):** Update `Parser::parse_prefix` in `src/expression.rs` to track nested `[...]` depth inside `_b[...]`/`_se[...]` (supporting `xtheckman` terms like `_b[/var(wage[id])]`) and allow `Token::Slash` inside `[eq]_b[...]`; in `Expr::EstCoef` and `canonicalize_est_term`, match `/param` against both `"/:param"` and `"param:_cons"`, resolve `[#k]_b[var]` by 1-based equation order, and fall back unqualified `_b[var]` / `_b[_cons]` to the first equation in multi-equation models (`[U] 13.5.2`).


* **Compound time-series operators & `_cons`:** Extend `Parser::parse_prefix` and `Expr::TimeSeriesOp` to parse compound prefixes (`LD.y`, `L2D.x`, `D2.y`, `S12.x`) into `(lag_order, diff_order, lead_order, seas_orders)` evaluated sequentially across panel/time grids, evaluate bare `_cons` in `Expr::Variable` to `Cell::Number(1.0)`, and fall back to dataset `_TSpanel` / `_TStvar` characteristics when `env.panel_var` or `env.time_var` is `None`.


* **Numeric domain, byte-string & date-literal fixes:** Return `Cell::Number(value)` for `round(value, 0)`; map non-finite results in `betaden` (at $x \in \{0, 1\}$ with shape $< 1$) and `exp`/`sinh`/`cosh` overflow to `Cell::Missing`; compute `strpos()` and `strrpos()` on `str_to_stata_bytes` byte offsets (matching `strlen()` and `substr()`); fix case-sensitive `name ==` branches inside lowercase `eval_call` arms (`nchi2`/`nchi2tail`, `invnchi2`/`invnchi2tail`, `invchi2`/`invchi2tail`, `Cofc`/`cofC`, rejecting lowercase `cofc()`); implement `%21x` hex-float formatting in `format_with_stata_fmt_in_dir`; require balanced parentheses and a leading digit in `quote_stata_date_pseudofns`; and enforce integer/range checks on `runiformint()` and `rbinomial()` while replacing `rbinomial`'s $O(n)$ trial loop for large $n$ with normal/rejection or inverse-CDF sampling.



**Serialization, Weights & Shared Postestimation (`src/interpreter/postest.rs`, `src/interpreter/xt/mod.rs`)**

* **`.ster` roundtrip & `e(sample)` safety:** Add `#[serde(with = "crate::xt::serde_panel_vec_map")]` to `XtvarResult::u_panel` so TOML serialization succeeds for `xtvar`, and propagate `toml::Value::try_from(&snap.xt_state)` errors in `SterEntry::from_snapshot` rather than swallowing them via `.ok()`; on `estimates use`, clear `sample_mask` on restored `FittedRegression` and `XtEstState` structs (plus bounds-check `mask.get(r).copied().unwrap_or(false)` in all `margins` handlers) and check `self.e_sample.is_some()` in `estimates esample`.


* **Central weight & `predict` syntax guards:** Add `validate_xt_weights(cmd, weight_clause, model, vce)` in `src/interpreter/xt/mod.rs` to return `r(101)` where Stata disallows weights instead of discarding `_w` via `let (main_no_w, _) = split_weight_clause(...)`, and wire supported weights (`xtreg, fe` `aw`/`fw`/`pw`, `xtreg, pa` & `xtgee` `iw`/`fw`/`pw`, `xtreg, mle` `iw`); add `parse_predict_newvars(vars_raw, expected)` so `[byte|int|long|float|double]` storage types are respected and extra variable names return `r(103)` (`r(198)` for `str*`) across all `[XT]` `predict` handlers.


* **`margins`, `hausman` & `estat` seams:** In `AtmeansCtx::eval_term`, evaluate `DesignTerm::Product` via `eval_inner` (product of covariate means) whether or not an override is active; strip `i.`/`ib#.` prefixes and reject continuous variables (`r(322)`) in `expand_marginlist_levels`; honor `opts.noesample` in custom `[XT]` `margins` handlers; add `reg.offset_col` (`offset` / `ln(exposure)`) to `avg_pred_rows` and continuous `dydx` in `postest.rs`; in `exec_hausman`, reject `sigmamore` + `sigmaless` (`r(198)`), require `m1.rmse > 0.0 && m2.rmse > 0.0` for sigma scaling, compute `chi2` directly from the `tol`-thresholded eigendecomposition, display `e(cmd2)` when present, and skip `xtfrontier` ancillary equations; remove the trailing `self.r_matrices.insert("V", mat)` overwrite in `exec_estat_vce` when `correlation` is requested; and include `xtintreg`'s second dependent variable and `xtheckman`'s selection equation in `exec_estat_summarize`.



## Phase 2: Linear, IV, Frontier, Dynamic GMM/VAR & Panel Time-Series

**Linear Panel Estimators (`src/xt/linear.rs`, `src/interpreter/xt/linear.rs`)**

* **TS materialization in `extract_xt_design`:** Materialize time-series operator tokens (`L.y`, `D.x`, `l(0/2).(k ys)`) onto a temporary working dataset view before `expand_rhs_design_with_cons`, remapping `DesignTerm` column references or keeping TS metadata so `xtreg`, `xtregar`, `xtgls`, `xtpcse`, `xtrc`, `xthtaylor`, and `xtfrontier` accept TS varlists directly.


* **`xtreg` (`fe`, `mle`, `cre`):** In `fit_xtreg_fe_engine` with `absorb()`, compute the restricted RSS for $H_0: u_i = 0$ after projecting `[y, x]` out of `extra_factors` via Halperin APM, return the actual iteration count from `apm_decompose_u_d_e`, scale APM convergence tolerance by `1.0 + max_abs_input`, and separate `nosigmau` from `nouitest` (omitting `sigma_u` and `rho` from `e()` when suppressed so replay hides them; verify `e(F_f)` under `nosigmau` against Stata 19); in `parse_dkraay_spec`, set `use_opt = true` for kernel-only `vce(dkraay bartlett)` and verify StataNow 19's Newey–West `opt_tuning` constant (`4.0` vs `20.0`) and un-tuned lag default; in `xtreg, mle`, omit collinear regressors pre-BFGS, support `noconstant`, and append `/sigma_u` and `/sigma_e` to `e(b)`/`e(V)`/`r(table)` for replay; and verify `xtreg, cre` `e(b)` stripe order and `margins, dydx()` mean-coupling on Stata 19.


* **`xtregar`, `xtgls` & `xtpcse`:** Fix `rhotype(nagar)` to $(\rho_{\text{dw}} N^2 + k^2)/(N^2 - k^2)$ and `rhotype(theil)` to $\rho_{\text{tscorr}}(N - k)/N$ across all three estimators; in `fit_xtregar_engine`, scale `vcov[a][k]` by $1/(1 - \hat{\rho})$ and `vcov[k][k]` by $1/(1 - \hat{\rho})^2$ in `fe`, and set `df_m` to active non-constant slopes (`rank - 1`) in `re`; in `xtgls`, omit collinear columns left-to-right instead of splitting weights via `pinv`, divide cross-panel covariance sums by `T - 1` when `|rho| >= 1` drops `t = 0`, and validate `iterate()`/`tolerance()` with `r(198)` instead of `.unwrap_or`; in `xtpcse`, compute TSS in Prais–Winsten mode by projecting onto the transformed intercept column.



**Panel IV & Stochastic Frontier (`src/xt/linear_iv_sf.rs`, `src/interpreter/xt/linear.rs`)**

* **`xtivreg` (`fe`, `fd`):** In `fit_xtivreg_engine` (`Fe`), construct the cluster/robust meat from first-stage projected regressors (`z_hat_w + z_grand`) rather than raw endogenous `z_dm`, apply Stata's small-sample cluster adjustment (verify exact multiplier against Stata 19), and pass only slope indices `0..k` (excluding `_cons`) to `wald_zero_subset` so `e(chi2)` does not collapse to `0.0` on singular $(k+1) \times (k+1)$ cluster VCEs; in `exec_xtivreg_v2` (`Fd`), support `noconstant` and fix `ensure_token` when `apply_d` wraps an existing `D.`/`LD.` token so it increments difference order (`D2.`, `LD2.`) rather than computing $D x_t - D^2 x_t$.


* **`xthtaylor` & `xtfrontier`:** In `fit_xthtaylor_engine`, check the identification order condition `k1 >= g2` (`r(481)`) and sort/align panel observations by `timevar` before building Amemiya–MaCurdy time-specific instruments; in `xtfrontier`, apply the cost-frontier sign $s = -1$ inside `xtfrontier_predict_ume` for `te` ($E[\exp(-s u_{it}) \mid \epsilon_i]$), remove parameter clamping `eta.clamp(-2.0, 2.0)` in favor of exponent clamping `(-eta * dt).clamp(-500.0, 500.0)`, return `r(459)` when `tvd` is requested without `timevar`, drop collinear columns pre-BFGS, add `noconstant`, and update `exec_xtfrontier` replay to look up `"lnsigma2:_cons"`, `"lgtgamma:_cons"`, `"mu:_cons"`, and `"eta:_cons"`.



**Dynamic Panel GMM, Panel VAR & Unit-Root / Cointegration (`src/xt/dynamic.rs`, `src/interpreter/xt/dynamic.rs`, `src/xt/tests_ur_coint.rs`, `src/interpreter/xt/tests_ur_coint.rs`)**

* **`xtabond`, `xtdpd` & `xtdpdsys`:** In `fit_dpd`, run Pass-2 regressor collinearity detection on the stacked `[diff; level]` matrix whenever `has_level_eq` is `true` and honor `spec.hascons_opt` so time-invariant covariates and user constants survive into the level equation; in `exec_xtdpd`, reject `dep_lag > 0` on `depvar` (`r(198)`); in `parse_pe`, preserve command-level `maxlags(#)` when 1-arg `lag(p)` is used, accept `lag(., m)` as `p = 0`, and reject TS lag prefixes inside `pre()`/`endogenous()`.


* **`xtvar` & `irf`:** Propagate $\text{Var}(\text{vech}(\hat{\Sigma}_u))$ into `compute_xtvar_irf` so step-0 `oirf`/`coirf` SEs are non-zero and step $\ge 1$ bands match Lütkepohl's delta-method formula; verify finite `t + 1` observations before FOD/level residual recovery in `fit_xtvar`; verify the `e(Sigma)` DoF divisor against Stata 19 and store `e(Sigma)` in `self.e_matrices`; reject `onestep vce(wcrobust)`, `lags(0)`, `minldep(0)`, and `maxldep < minldep` (`r(198)`); enforce `replace` and serialize real IRF data in `exec_xt_irf_create`; reject unknown `irf graph`/`cgraph` statistics (`r(198)`); and either materialize `L#.` columns per equation for `margins` / `estat summarize` after `xtvar` or reject `margins` cleanly.


* **`xtunitroot` & `xtcointtest`:** In `run_pedroni`, residualize `ela` ($\hat{e}_{i,t-1}$) and `ya` ($\Delta \hat{e}_{it}$) on the $p_i$ lagged-difference columns before forming `num_adf_i` and `den_adf_i`; in `run_breitung`, fix `DetSpec::Trend` detrending to subtract `(s as f64) * du_bar` rather than `(s_len as f64) * du_bar` (and verify `DetSpec::Constant` prewhitening order for `lags > 0`); unify Quadratic Spectral kernel scaling across `linear.rs` and `tests_ur_coint.rs`; reject `lags(aic 0)`, `kernel(..., 0)`, and `hadri, kernel(..., nwest)` (`r(198)`); materialize TS operators (`D.y`) in `extract_panel_series`; verify `0..=pmax` vs `1..=pmax` in `select_adf_lag_panel` against `xtunitroot.ado`; and add IPS Table 2 interpolation plus MacKinnon (1994) finite-$T$ response-surface p-values for `fisher`.



## Phase 3: Nonlinear, Multinomial, Count, Censored, Survival & Selection

**Shared Quadrature, LR Boundary Tests & `r(table)` Parity (`src/xt/gee_binary.rs`, `src/xt/count_cens_surv.rs`, `src/xt/mlogit.rs`, `src/interpreter/xt/*`)**

* **Adaptive quadrature & OIM Hessians:** Distinguish `IntMethod::Aghermite` (mode-only adaptation with unit/prior scale) from `IntMethod::Mvaghermite` (mode + curvature scale) in `adapt_panels_1d` and `adapt_2d`; freeze converged quadrature nodes/weights before calling `hess_from_grad` in `fit_xt_re_intreg` and `fit_xtheckman` (and align `gee_binary.rs` `Aghermite` `lnsig2u` score terms) so OIM Hessians differentiate a smooth fixed-grid objective.


* **Boundary `chibar2(01)` p-values & `r(table)` metadata:** Return `p_c = 1.0` when `chi2_c <= 0.0` across `count_cens_surv.rs`, `gee_binary.rs`, and `count_cens.rs`; use `0.5 * chi2_sf(chi2_c, 1.0)` in `mlogit.rs` when `df_c == 1`; suppress pooled LR test output whenever `vce(robust)` or `vce(cluster)` is active; fill `df = NaN`, `crit = zcrit`, and `eform = 0.0/1.0` in `build_r_table_cc`, `build_r_table_ml`, `build_r_table_sh`, and `dynamic_2.rs` (applying `irr`/`or` on initial `xtpoisson` and `xtlogit, re` estimation); store missing `e(p_c)`, `e(cmdline)`, `e(depvar)`, and `e(offset)` entries; and reject conflicting model flags (`fe re`, `fe pa`, `fe normal`), dual `offset()` + `exposure()`, `or` on probit/cloglog, and malformed numeric option arguments (`r(198)`).



**GEE, Binary RE/FE, Ordered RE & Multinomial (`src/xt/gee_binary.rs`, `src/interpreter/xt/nonlinear.rs`, `src/xt/mlogit.rs`, `src/interpreter/xt/mlogit.rs`)**

* **`xtgee` stability & sorting:** Sort panel observations by `(panel_id, time_val)` in `exec_xtgee_v2` before fitting time-dependent working correlations; bound `Exchangeable` $\alpha$ strictly above $-1/(n_{\max} - 1)$ and check positive-definiteness of `ri_mat` via Cholesky in `fit_xtgee_engine` (returning `r(459)`/`r(430)` on non-convergence rather than mixing `ri_mat` scores with an identity bread fallback); and deduct $p$ from correlation denominators when `nmp` is active.


* **`xtologit`/`xtoprobit` `dydx()` & `xtlogit, fe` `predict`:** Add `dydx(...)` support (continuous central differences and discrete factor level changes across outcomes/`at()`/`marginlist`) to Case A (`Ordered RE`) in `exec_xt_nonlinear_margins`; in `exec_xt_nonlinear_predict`, compute `xtlogit, fe` `pc1` and `score` across full panel groups prior to applying `if`/`in` masks (allowing `pc1` outside `e(sample)`), honor `nooffset` across all nonlinear `predict` statistics, and enforce `1` or `k_cats` output variables (`r(102)`/`r(103)`) in Ordered RE `predict`.


* **`xtmlogit` RE & FE:** Fix `chol_from_theta` for `XtmlogitCov::Exchangeable` in `mlogit_2.rs` to set `sig[k][k] = th[v_off].max(1e-12)` for every `k in 0..r` (fixing the OOB panic for $K \ge 4$ and wrong variance for $K = 3$) and ensure `panel_eb_u` has length `r` under `Shared`; guard `multinomial_count` against `u128` overflow via `checked_mul` + log-gamma saturation; thread `&mut *self.rng_state.borrow_mut()` into `fit_xtmlogit_fe` when `rseed()` is omitted so `set seed` controls `rsample()`; allow intercept-only `xtmlogit depvar` in RE mode; support multi-variable `marginlist` in `exec_xtmlogit_margins`; and verify `var(u)` vs `var(u1)` naming for `Shared`/`Identity`.



**Count, Censored, Survival & Sample Selection (`src/interpreter/xt/count_cens.rs`, `src/interpreter/xt/surv_heckman.rs`, `src/xt/count_cens_surv.rs`)**

* **`xtpoisson`, `xtnbreg`, `xttobit` & `xtintreg`:** Reject negative `depvar` values in `xtpoisson, re normal` (`r(459)`) and rows with `depvar1 > depvar2` in `xtintreg` (`r(459)`); validate `pr0(...)` bounds in both `predict` and `margins` (rejecting missing lower bounds `pr0(., b)`, negative values, non-integers, and `b < a` with `r(198)`); require two comma-separated bounds `(a, b)` for `xttobit`/`xtintreg` `pr(a,b)`/`e(a,b)`/`ystar(a,b)`; honor `nooffset` in `nu0`, `n`, and `pr0`; and verify/enable `predict, n` (`exp(xb + offset)`) for Gamma RE `xtpoisson, re`.


* **`xtstreg`, `stcurve` & `xtheckman`:** Change Weibull PH (`(SurvDist::Weibull, false)`) `predict, mean` and `margins, predict(mean)` frailty scaling from $\exp(\sigma_u^2 / 2)$ to $\exp(\sigma_u^2 / (2 p^2))$; pass `_t0` to `fit_xtstreg` and subtract $\ln S(t_{0,it} \mid u_i)$ for multi-record spells where `_t0 > 0`; rename `/ln_sig` and `/ln_gam` to `/lnsigma` and `/lngamma`; implement `distribution(gamma)` (or return a clear `r(198)` until generalized-gamma quadrature is added); parse `at*(var = val)` with optional whitespace and strict variable/number validation in `exec_stcurve`; guard `xs_sel.is_empty()` (`r(2000)`) before `ols_init` in `fit_xtheckman`; support `select(varlist_s)` shorthand in `exec_xtheckman`; and verify `predict stub*, scores` width against Stata 19.



## Phase 4: PR Sequencing & Stata 19 Oracle Verification Matrix

The rollout table below groups these changes into six reviewable PR batches; exact constants flagged in the rightmost column should be confirmed against your Stata 19 / StataNow `stata-corpus` oracle before locking golden snapshots.

| PR Batch | Primary Files Touched | Key Deliverables | Stata 19 Oracle Checks to Confirm |
| --- | --- | --- | --- |
| **PR 1: Core Seams & Expressions** | `src/xt/mod.rs`, `src/expression.rs`, `src/rng.rs`, `src/interpreter/postest.rs`, `src/interpreter/xt/mod.rs`, `src/interpreter/xt/explore.rs` | `parse_delta_spec`, transactional `xtset`, `_b[...]`/`_se[...]` multi-eq & `/param` lookup, compound TS ops, `.ster` `u_panel` + `e(sample)` safety, shared weight/`predict`/`AtmeansCtx`/`hausman`/`estat` fixes | Whether failed `xtset id t` (`r(451)`) clears prior `xtset` characteristics; `xttrans` empty origin/destination row handling

 |
| **PR 2: Linear, IV & Frontier** | `src/xt/linear.rs`, `src/xt/linear_iv_sf.rs`, `src/interpreter/xt/linear.rs` | TS varlists in `extract_xt_design`, `absorb()` $F$-test & scaled APM, `rhotype(theil/nagar)`, `xtregar` `_cons` SE & `df_m`, `xtivreg, fe` projected cluster VCE & slope `chi2`, `xtivreg, fd` compound `D.`, `xtfrontier` cost `te` & replay | StataNow `vce(dkraay)` default `opt_tuning` (`4` vs `20`) & un-tuned lag; `xtreg, fe` `nosigmau` vs `nouitest` `e(F_f)`; `xtreg, cre` `e(b)` order & `margins, dydx()`; `xtivreg, fe` cluster DoF scale

 |
| **PR 3: Panel Unit-Root & Cointegration** | `src/xt/tests_ur_coint.rs`, `src/interpreter/xt/tests_ur_coint.rs` | Pedroni FWL ADF lags, Breitung trend index `s * du_bar`, QS kernel alignment, TS varlists, strict `lags()`/`kernel()` validation, IPS Table 2 interpolation & MacKinnon finite-$T$ p-values | `xtunitroot llc`/`ips` `lags(aic #)` min lag (`0` vs `1`) in `xtunitroot.ado`; Breitung `Constant` prewhitening order for `lags > 0`

 |
| **PR 4: Dynamic GMM & Panel VAR** | `src/xt/dynamic.rs`, `src/interpreter/xt/dynamic.rs` | System-GMM stacked collinearity & `hascons`, `xtdpd`/`parse_pe` option fixes, `xtvar` `e(Sigma)` + FOD missingness guard, Lütkepohl OIRF/COIRF SEs with $\text{Var}(\hat{\Sigma}_u)$, `irf` `replace`/stat guards | `xtvar` `e(Sigma)` DoF denominator (`N - p_eq` vs `N - N_g - p_eq`); `margins` behavior after `xtvar`

 |
| **PR 5: GEE, Binary, Ordered & `xtmlogit`** | `src/xt/gee_binary.rs`, `src/xt/mlogit.rs`, `src/interpreter/xt/nonlinear.rs`, `src/interpreter/xt/mlogit.rs` | `Aghermite` vs `Mvaghermite`, `chibar2(01)` at `0`, `xtgee` time sort + PD $R_i$ + `nmp`, `xtologit`/`xtoprobit` `dydx()`, `xtlogit, fe` panel-wide `pc1`/`score`, `xtmlogit` `Exchangeable` panic fix + `multinomial_count` + `rng_state` | `xtmlogit, re` variance parameter stripe name (`var(u)` vs `var(u1)`) under `covariance(shared)` and `covariance(identity)`

 |
| **PR 6: Count, Censored, Survival & Heckman** | `src/xt/count_cens_surv.rs`, `src/interpreter/xt/count_cens.rs`, `src/interpreter/xt/surv_heckman.rs` | Fixed-node OIM Hessians, `pr0()` & 2-arg censorship validation, `xtintreg` `y1 > y2` `r(459)`, Weibull PH `predict, mean` $\exp(\sigma_u^2 / (2p^2))$, multi-record `_t0` survival likelihood, `/lnsigma` & `/lngamma`, `stcurve` `at()`, `xtheckman` guards | Gamma RE `xtpoisson, re` `predict, n` and default `margins` target; `xtheckman` `predict stub*, scores` variable count

 |


Below are the drop-in Rust patches and unit tests for **PR 1 (Core Seams, Expressions, `.ster` Serialization & Shared Postestimation)**. Three minor Stata 19 behavioral nuances are marked with inline `// TODO(oracle):` notes to confirm against your `stata-corpus` runner.

---

### 1. `src/xt/mod.rs` & `src/xt/dynamic.rs`

#### `src/xt/mod.rs` — Fix `parse_delta_spec` unit matching

Replace `parse_delta_spec` so `"ms"` and `"s"` are matched before any plural stripping instead of collapsing `"ms"` into `"m"` (minutes) or `"s"` into `""`.

```rust
pub fn parse_delta_spec(raw: &str, unit: &str) -> Result<f64, String> {
    let mut trimmed = raw.trim();
    // Unwrap balanced outer parentheses, e.g. `delta((60000))`
    if trimmed.starts_with('(') && trimmed.ends_with(')') {
        let inner = &trimmed[1..trimmed.len() - 1];
        let mut depth = 0i32;
        let balanced = inner.chars().all(|c| {
            if c == '(' {
                depth += 1;
            } else if c == ')' {
                depth -= 1;
            }
            depth >= 0
        }) && depth == 0;
        if balanced {
            trimmed = inner.trim();
        }
    }
    let parts: Vec<&str> = trimmed.split_whitespace().collect();
    match parts.as_slice() {
        [num_s] => {
            let v = num_s
                .parse::<f64>()
                .map_err(|_| crate::errors::rc_err(198, format!("invalid delta({raw})")))?;
            if !v.is_finite() || v <= 0.0 {
                return Err(crate::errors::rc_err(
                    198,
                    "delta() must be a positive number",
                ));
            }
            Ok(v)
        }
        [num_s, u_raw] => {
            let num = num_s
                .parse::<f64>()
                .map_err(|_| crate::errors::rc_err(198, format!("invalid delta({raw})")))?;
            if !num.is_finite() || num <= 0.0 {
                return Err(crate::errors::rc_err(
                    198,
                    "delta() must be a positive number",
                ));
            }
            let u = u_raw.to_ascii_lowercase();
            let mult = match (unit, u.as_str()) {
                ("clock" | "Clock", "ms" | "msec" | "msecs" | "millisecond" | "milliseconds") => {
                    1.0
                }
                ("clock" | "Clock", "s" | "sec" | "secs" | "second" | "seconds") => 1_000.0,
                ("clock" | "Clock", "m" | "min" | "mins" | "minute" | "minutes") => 60_000.0,
                ("clock" | "Clock", "h" | "hr" | "hrs" | "hour" | "hours") => 3_600_000.0,
                ("clock" | "Clock", "d" | "day" | "days") => 86_400_000.0,
                ("clock" | "Clock", "w" | "wk" | "wks" | "week" | "weeks") => 604_800_000.0,
                ("daily" | "business", "d" | "day" | "days") => 1.0,
                ("daily", "w" | "wk" | "wks" | "week" | "weeks") => 7.0,
                ("weekly", "w" | "wk" | "wks" | "week" | "weeks") => 1.0,
                ("monthly", "m" | "mon" | "mons" | "month" | "months") => 1.0,
                ("monthly", "q" | "qtr" | "qtrs" | "quarter" | "quarters") => 3.0,
                ("monthly", "y" | "yr" | "yrs" | "year" | "years") => 12.0,
                ("quarterly", "q" | "qtr" | "qtrs" | "quarter" | "quarters") => 1.0,
                ("quarterly", "y" | "yr" | "yrs" | "year" | "years") => 4.0,
                ("halfyearly", "h" | "halfyear" | "halfyears") => 1.0,
                ("halfyearly", "y" | "yr" | "yrs" | "year" | "years") => 2.0,
                ("yearly", "y" | "yr" | "yrs" | "year" | "years") => 1.0,
                (_, "u" | "unit" | "units") => 1.0,
                _ => {
                    return Err(crate::errors::rc_err(
                        198,
                        format!("invalid time-delta unit '{u_raw}' for {unit} time variable"),
                    ));
                }
            };
            Ok(num * mult)
        }
        _ => Err(crate::errors::rc_err(198, format!("invalid delta({raw})"))),
    }
}

```

#### `src/xt/dynamic.rs` — String-keyed TOML serde adapter on `XtvarResult::u_panel`

TOML map keys must serialize as strings; attach the existing `serde_panel_vec_map` adapter (already used on `XtmlogitMeta::panel_eb_u`) so `estimates save` after `xtvar` serializes `XtEstState` cleanly.

```rust
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct XtvarResult {
    // ... existing fields ...
    #[serde(with = "crate::xt::serde_panel_vec_map")]
    pub u_panel: HashMap<PanelKey, Vec<f64>>,
    // ... remaining fields ...
}

```

---

### 2. `src/xt/explore.rs` & `src/interpreter/xt/explore.rs`

#### `src/xt/explore.rs` — Filter missing `timevar` rows in `compute_xtdescribe`

At the top of `compute_xtdescribe`, require `ds.rows[r][tc].as_number().is_some()` whenever `tcol` is `Some(tc)` so `total_obs`, `n_panels`, and `t_quantiles` exclude rows with missing time values just like the pattern histogram.

```rust
let row_valid = |r: usize| -> bool {
    if !mask.get(r).copied().unwrap_or(false) {
        return false;
    }
    if ds.rows[r][pcol].is_missing() {
        return false;
    }
    if let Some(tc) = tcol {
        if ds.rows[r][tc].as_number().is_none() {
            return false;
        }
    }
    true
};

```

#### `src/interpreter/xt/explore.rs` — Transactional `exec_xtset_v2`, arity checks & `xtdata` invalidation

1. **Validate `xtset` on a sorted index permutation before mutating formats, row order, or characteristics, and fix the dimensionless `ratio` tolerance** (lines 238–354; previously `(ratio - ratio.round()).abs() > 1e-6 * tdelta_val.max(1.0)` multiplied an already-divided ratio by `tdelta_val`, making `%tc` minute/hour deltas skip non-multiple validation):



```rust
        // Validate numeric types and time values BEFORE mutating variable formats, row order, or characteristics.
        // TODO(oracle): verify against Stata 19 `xtset.ado` whether a failed `xtset id t` (r(451))
        // clears previously active `_TSpanel` / `_TStvar` characteristics or preserves prior state.
        let tdelta_val = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            if is_string_var(&ds.variables[pcol].storage_type) {
                return Err(rc_err(109, "string variables not allowed for panelvar"));
            }
            if let Some(tc) = tcol {
                if is_string_var(&ds.variables[tc].storage_type) {
                    return Err(rc_err(109, "string variables not allowed for timevar"));
                }
            }
            if let Some(tc) = tcol {
                let fmt_for_unit = format_opt
                    .clone()
                    .unwrap_or_else(|| ds.variables[tc].format.clone());
                let (unit, _, _) = time_unit_info_from_fmt(&fmt_for_unit);
                let delta_v = match &delta_raw {
                    Some(raw) => Self::parse_xt_delta(raw, unit)?,
                    None => 1.0,
                };

                let mut order: Vec<usize> = (0..ds.row_count()).collect();
                order.sort_by(|&a, &b| {
                    crate::dataset::compare_cells(&ds.rows[a][pcol], &ds.rows[b][pcol])
                        .then_with(|| crate::dataset::compare_cells(&ds.rows[a][tc], &ds.rows[b][tc]))
                });

                if delta_raw.is_none() {
                    for &r in &order {
                        if let Some(tv) = ds.rows[r][tc].as_number() {
                            if (tv - tv.round()).abs() > 1e-9 {
                                return Err(rc_err(451, "time variable must contain only integer values"));
                            }
                        }
                    }
                }
                let mut cur_pk: Option<PanelKey> = None;
                let mut prev_t: Option<f64> = None;
                for &r in &order {
                    let Some(pk) = PanelKey::from_cell(&ds.rows[r][pcol]) else {
                        continue;
                    };
                    let Some(tv) = ds.rows[r][tc].as_number() else {
                        continue;
                    };
                    if cur_pk.as_ref() == Some(&pk) {
                        if let Some(prev) = prev_t {
                            let diff = tv - prev;
                            if diff.abs() <= 1e-12 * delta_v.max(1.0) {
                                return Err(rc_err(451, "repeated time values within panel"));
                            }
                            if diff < delta_v - 1e-9 * delta_v {
                                return Err(rc_err(
                                    451,
                                    "time values with period less than delta() found",
                                ));
                            }
                            let ratio = diff / delta_v;
                            if (ratio - ratio.round()).abs() > 1e-6 {
                                return Err(rc_err(
                                    451,
                                    "time values with period less than delta() or not multiples of delta() found",
                                ));
                            }
                        }
                        prev_t = Some(tv);
                    } else {
                        cur_pk = Some(pk);
                        prev_t = Some(tv);
                    }
                }
                delta_v
            } else {
                1.0
            }
        };

        {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            if let (Some(tc), Some(ref fmt)) = (tcol, &format_opt) {
                ds.variables[tc].format = fmt.clone();
            }
            let mut keys = vec![(pcol, true)];
            if let Some(tc) = tcol {
                keys.push((tc, true));
            }
            ds.sort_rows(&keys);
        }

```

2. **Reject extra variables in `exec_xttab` and `exec_xttrans`, guard zero-origin rows in `exec_xttrans`, and clear row-indexed estimation masks in `exec_xtdata`**:



```rust
        // In exec_xttab (right after `let vars = expand_xt_varlist(ds, &main_clean)?;`):
        if vars.len() > 1 {
            return Err(rc_err(103, "too many variables specified"));
        }

        // In exec_xttrans (right after `let vars = expand_xt_varlist(ds, &main_clean)?;`):
        if vars.len() > 1 {
            return Err(rc_err(103, "too many variables specified"));
        }

        // In exec_xttrans row printing (lines 580-586):
        // TODO(oracle): verify whether Stata 19 `xttrans` omits zero-origin rows / zero-destination columns.
        let row_pct_tot = if res.row_totals[i] > 0 { 100.00 } else { 0.00 };
        println!("{line} | {row_pct_tot:>8.2}");

        // In exec_xtdata (line 862, right after `self.dataset = Some(new_ds);`):
        self.e_sample = None;
        self.clear_xt_sample_masks();
        if let Some(ref mut reg) = self.last_regression {
            reg.sample_mask.clear();
        }

```

---

### 3. `src/interpreter/xt/mod.rs` & Custom `[XT]` `margins` / `predict` Call Sites

Update `src/interpreter/xt/mod.rs` (`mod_2.rs`) to fix `AtmeansCtx::eval_term`, support factor prefixes in `expand_marginlist_levels`, store and honor `noesample` with bounds-safe row selection, and add shared weight, `predict` `[type] newvar`, and sample-mask helpers.

```rust
// 1. Add `noesample: bool` to `XtMarginsOpts` (around line 72) and record it in `parse_xt_margins_opts`:
#[derive(Clone, Debug, Default)]
pub(super) struct XtMarginsOpts {
    pub dydx_raw: Option<String>,
    pub predict_raw: Option<String>,
    pub expression_raw: Option<String>,
    pub at_specs_raw: Vec<String>,
    pub atmeans: bool,
    pub noesample: bool,
    pub post: bool,
    pub level: f64,
}

// Inside `parse_xt_margins_opts`:
        if low == "noesample" {
            out.noesample = true;
            continue;
        }

// 2. Fix `AtmeansCtx::eval_term` (lines 279-285) so polynomial and interaction terms
// evaluate at the product of covariate means regardless of whether an `at()` override is active:
    pub(super) fn eval_term(&self, _idx: usize, term: &DesignTerm, ovs: &[(usize, f64)]) -> f64 {
        self.eval_inner(term, ovs)
    }

// 3. Strip `i.` / `ib#.` prefixes and reject `c.` continuous prefixes in `expand_marginlist_levels`:
pub(super) fn strip_marginlist_factor_prefix(tok: &str) -> Result<&str, String> {
    let t = tok.trim();
    if let Some((pfx, rest)) = t.split_once('.') {
        let pl = pfx.trim().to_ascii_lowercase();
        if pl == "c" || pl == "co" {
            return Err(rc_err(
                198,
                format!("{t}: continuous variables not allowed in marginlist"),
            ));
        }
        if pl == "i" || pl.starts_with("ib") || pl.starts_with("in") {
            let v = rest.trim();
            if v.is_empty() {
                return Err(rc_err(198, format!("invalid factor specification '{t}'")));
            }
            return Ok(v);
        }
    }
    Ok(t)
}

pub(super) fn expand_marginlist_levels(
    ds: &Dataset,
    main_vars: &str,
    est_rows: &[usize],
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    let mut mvars = Vec::new();
    for raw_tok in split_names(main_vars.trim()) {
        let cleaned = strip_marginlist_factor_prefix(&raw_tok)?;
        if !cleaned.is_empty() {
            mvars.push(cleaned.to_string());
        }
    }
    if mvars.is_empty() {
        return Ok(vec![(Vec::new(), "_cons".to_string())]);
    }
    let mut grids: Vec<(Vec<(usize, f64)>, Vec<String>)> = vec![(Vec::new(), Vec::new())];
    for mv in &mvars {
        let col = ds.column_index(mv)?;
        let canon = &ds.variables[col].name;
        let mut lvls: Vec<f64> = Vec::new();
        for &r in est_rows {
            if let Some(v) = ds.rows[r][col].as_number() {
                if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                    lvls.push(v);
                }
            }
        }
        lvls.sort_by(|a, b| a.total_cmp(b));
        if lvls.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let mut next = Vec::new();
        for (ov, lbls) in &grids {
            for &v in &lvls {
                let mut o2 = ov.clone();
                o2.push((col, v));
                let mut l2 = lbls.clone();
                l2.push(format!("{}.{canon}", fmt_margin_num(v)));
                next.push((o2, l2));
            }
        }
        grids = next;
    }
    Ok(grids
        .into_iter()
        .map(|(ov, l)| (ov, l.join("#")))
        .collect())
}

// 4. Shared helpers on `Interpreter` in `src/interpreter/xt/mod.rs`:
impl Interpreter {
    /// Bounds-safe row selection for custom `[XT]` `margins` handlers that respects `noesample`
    /// and cleared `e(sample)` after `estimates use`.
    pub(super) fn select_xt_margins_rows(
        &self,
        ds: &Dataset,
        qualifiers: &Qualifiers,
        meta_mask: &[bool],
        noesample: bool,
    ) -> Result<Vec<usize>, String> {
        let qual_mask = self.selected_mask(ds, qualifiers)?;
        if noesample {
            let rows: Vec<usize> = (0..ds.row_count())
                .filter(|&r| qual_mask.get(r).copied().unwrap_or(false))
                .collect();
            if rows.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            return Ok(rows);
        }
        if self.e_sample.is_none() && meta_mask.is_empty() {
            return Err(rc_err(
                301,
                "e(sample) does not identify the estimation sample",
            ));
        }
        let active_mask: &[bool] = self.e_sample.as_deref().unwrap_or(meta_mask);
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| {
                active_mask.get(r).copied().unwrap_or(false)
                    && qual_mask.get(r).copied().unwrap_or(false)
            })
            .collect();
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        Ok(rows)
    }

    /// Clear row-indexed `[XT]` masks/scores when `estimates use` or `xtdata` invalidates row positions.
    pub(super) fn clear_xt_sample_masks(&mut self) {
        if let Some(ref mut m) = self.last_quadchk {
            m.mask.clear();
        }
        if let Some(ref mut m) = self.last_xt_nonlinear {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtmlogit {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xt_count_cens {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtstreg {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtheckman {
            m.sample_mask.clear();
            m.row_scores.clear();
        }
        if let Some(ref mut m) = self.last_dpd {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtvar {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xt_absorb {
            m.obs_d.clear();
        }
    }
}

/// Guard against silently discarding `[weight=exp]` clauses in unweighted `[XT]` estimators.
pub(super) fn check_xt_weights<T>(
    cmd: &str,
    stata_allows_weights: bool,
    weight_clause: &Option<T>,
) -> Result<(), String> {
    if weight_clause.is_some() {
        if stata_allows_weights {
            return Err(rc_err(198, format!("weights not yet supported in {cmd}")));
        }
        return Err(rc_err(101, "weights not allowed"));
    }
    Ok(())
}

/// Parse `[type] newvarlist` for `[XT]` `predict` commands, rejecting `str*` storage types.
pub(super) fn parse_xt_predict_vars(vars_raw: &str) -> Result<(VariableType, Vec<String>), String> {
    let toks = split_names(vars_raw.trim());
    if toks.is_empty() {
        return Err(rc_err(102, "too few variables specified"));
    }
    let first_low = toks[0].to_ascii_lowercase();
    if first_low == "strl"
        || (first_low.starts_with("str")
            && first_low[3..].chars().all(|c| c.is_ascii_digit())
            && first_low.len() > 3)
    {
        return Err(rc_err(198, "string storage type not allowed in predict"));
    }
    let (vtype, start) = match first_low.as_str() {
        "byte" => (VariableType::Byte, 1),
        "int" => (VariableType::Int, 1),
        "long" => (VariableType::Long, 1),
        "float" => (VariableType::Float, 1),
        "double" => (VariableType::Double, 1),
        _ => (VariableType::Double, 0),
    };
    let names = toks[start..].to_vec();
    if names.is_empty() {
        return Err(rc_err(102, "too few variables specified"));
    }
    Ok((vtype, names))
}

pub(super) fn parse_xt_single_predict_var(vars_raw: &str) -> Result<(VariableType, String), String> {
    let (vtype, mut names) = parse_xt_predict_vars(vars_raw)?;
    if names.len() > 1 {
        return Err(rc_err(103, "too many variables specified"));
    }
    Ok((vtype, names.remove(0)))
}

```

Then wire those three one-line hooks across the `[XT]` interpreter files:

* **Row selection in custom `[XT]` `margins`:** Replace manual `(0..ds.row_count()).filter(|&r| meta.sample_mask[r] && qual_mask[r])` loops in `count_cens.rs` (line 1230), `mlogit.rs` (line 1117), `nonlinear.rs` (line 2068), and `surv_heckman.rs` (lines 1076, 1378) with `let est_rows = self.select_xt_margins_rows(ds, &qualifiers, &meta.sample_mask, opts.noesample)?;`, and replace `mlogit.rs` lines 1455–1492 single-var lookup with `expand_marginlist_levels(ds, &main_vars, &est_rows)?`.


* **Weight & `predict` parsing:** Call `check_xt_weights("<cmd>", <allows>, &w)?;` right after `let (main_no_w, w) = split_weight_clause(...)?;` across `linear.rs`, `nonlinear.rs` (except `xtlogit, fe` which already consumes `weight_raw`), `mlogit.rs`, `count_cens.rs`, and `surv_heckman.rs`, and call `parse_xt_single_predict_var(&vars_raw)?` in single-variable `predict` handlers (`linear.rs` line 1669, `count_cens.rs` line 1058, `dynamic.rs` line 1419, `nonlinear.rs` non-Ordered `predict`, and `surv_heckman.rs` lines 543, 988).


* **`xtvar` TS materialization for `estat summarize` (`src/interpreter/xt/linear.rs` line 2016):** Include `"xtvar"` in `prepare_xt_ts_dataset_for_margins` and strip equation prefixes before parsing TS tokens:



```rust
        if !matches!(
            cmd,
            "xtabond" | "xtdpd" | "xtdpdsys" | "xtivreg" | "xtvar"
        ) {
            return Ok(None);
        }
        let strip_eq = |s: &str| s.split_once(':').map(|(_, r)| r).unwrap_or(s);
        let has_ts = reg
            .term_names
            .iter()
            .any(|t| crate::dataset::parse_ts_op(strip_eq(t)).is_some())
            || crate::dataset::parse_ts_op(&reg.depvar_name).is_some();
        // ... and in the token materialization loop, match `crate::dataset::parse_ts_op(strip_eq(&tn))`
        // and key `ts_cols` by `strip_eq(&tn).to_string()`.

```

---

### 4. `src/expression.rs`

Apply the following targeted updates in `src/expression.rs`:

#### A. Dataset `_TSpanel` / `_TStvar` fallback & compound TS polynomial evaluator

Add `effective_panel_var` / `effective_time_var` on `EvalEnv`, generalize `Expr::TimeSeriesOp` to `ops: Vec<(char, usize)>`, and add `parse_ts_prefix_ops` + `eval_compound_ts_ops`:

```rust
impl<'a> EvalEnv<'a> {
    pub fn effective_panel_var(&self) -> Option<&'a str> {
        if let Some(p) = self.panel_var {
            return Some(p);
        }
        let ds = self.dataset?;
        ds.characteristics
            .iter()
            .find(|c| {
                matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(c.name(), "_TSpanel" | "iis")
            })
            .map(|c| c.value().trim())
            .filter(|s| !s.is_empty())
    }

    pub fn effective_time_var(&self) -> Option<&'a str> {
        if let Some(t) = self.time_var {
            return Some(t);
        }
        let ds = self.dataset?;
        ds.characteristics
            .iter()
            .find(|c| {
                matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(c.name(), "_TStvar" | "tis")
            })
            .map(|c| c.value().trim())
            .filter(|s| !s.is_empty())
    }
}

// Change `Expr::TimeSeriesOp` variant (around line 295) to:
    TimeSeriesOp {
        ops: Vec<(char, usize)>,
        var: String,
    },

fn parse_ts_prefix_ops(prefix: &str) -> Option<Vec<(char, usize)>> {
    if prefix.is_empty() {
        return None;
    }
    let bytes = prefix.as_bytes();
    let mut i = 0usize;
    let mut ops = Vec::new();
    while i < bytes.len() {
        let op = (bytes[i] as char).to_ascii_uppercase();
        if !matches!(op, 'L' | 'F' | 'D' | 'S') {
            return None;
        }
        i += 1;
        let d_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let order = if i == d_start {
            1usize
        } else {
            prefix[d_start..i].parse::<usize>().ok()?
        };
        ops.push((op, order));
    }
    (!ops.is_empty()).then_some(ops)
}

fn eval_compound_ts_ops(
    dataset: &Dataset,
    row: usize,
    panel_var: Option<&str>,
    time_var: Option<&str>,
    col: usize,
    ops: &[(char, usize)],
) -> Result<Cell, String> {
    if ops.len() == 1 && ops[0].1 > 0 {
        return crate::dataset::eval_ts_op(
            dataset, row, panel_var, time_var, col, ops[0].0, ops[0].1,
        );
    }
    // Validate timevar (and panelvar, if set) on current row
    let tvar = time_var.ok_or_else(|| "time variable not set".to_string())?;
    let tcol = dataset.column_index(tvar)?;
    if dataset.rows[row][tcol].as_number().is_none() {
        return Ok(Cell::Missing);
    }
    if let Some(pv) = panel_var {
        let pcol = dataset.column_index(pv)?;
        if dataset.rows[row][pcol].is_missing() {
            return Ok(Cell::Missing);
        }
    }

    // Expand compound (L, F, D, S) operators into a Laurent polynomial in lag shifts `k`
    // where shift `k > 0` corresponds to `L^k` and `k < 0` corresponds to `F^{-k}`.
    let mut poly: std::collections::BTreeMap<isize, f64> = std::collections::BTreeMap::new();
    poly.insert(0, 1.0);
    for &(op, order) in ops {
        match op {
            'L' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k + m, w)).collect();
            }
            'F' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k - m, w)).collect();
            }
            'D' => {
                for _ in 0..order {
                    let mut next = std::collections::BTreeMap::new();
                    for (k, w) in poly {
                        *next.entry(k).or_insert(0.0) += w;
                        *next.entry(k + 1).or_insert(0.0) -= w;
                    }
                    poly = next;
                }
            }
            'S' => {
                if order == 0 {
                    return Ok(Cell::Number(0.0));
                }
                let m = order as isize;
                let mut next = std::collections::BTreeMap::new();
                for (k, w) in poly {
                    *next.entry(k).or_insert(0.0) += w;
                    *next.entry(k + m).or_insert(0.0) -= w;
                }
                poly = next;
            }
            _ => return Err(format!("unsupported time-series operator '{op}'")),
        }
    }

    let mut acc = 0.0_f64;
    for (shift, weight) in poly {
        if weight == 0.0 {
            continue;
        }
        let cell = if shift > 0 {
            crate::dataset::eval_ts_op(dataset, row, panel_var, time_var, col, 'L', shift as usize)?
        } else if shift < 0 {
            crate::dataset::eval_ts_op(
                dataset,
                row,
                panel_var,
                time_var,
                col,
                'F',
                (-shift) as usize,
            )?
        } else {
            dataset.get_value(row, col).cloned().unwrap_or(Cell::Missing)
        };
        let Some(v) = cell.as_number() else {
            return Ok(Cell::Missing);
        };
        acc += weight * v;
    }
    Ok(if acc.is_finite() {
        Cell::Number(acc)
    } else {
        Cell::Missing
    })
}

```

In `Parser::parse_prefix` (lines 768–792), replace the single-letter TS check with `parse_ts_prefix_ops`:

```rust
                } else if matches!(self.peek(), Some(Token::Dot)) {
                    if let Some(ops) = parse_ts_prefix_ops(&name) {
                        self.next(); // consume '.'
                        let Some(Token::Ident(var)) = self.next() else {
                            return Err(format!("expected variable name after '{name}.'"));
                        };
                        Ok(Expr::TimeSeriesOp { ops, var })
                    } else {
                        Ok(Expr::Variable(name))
                    }

```

And in `eval_expr` (`Expr::TimeSeriesOp` and `"tin" | "twithin"`), pass `env.effective_panel_var()` and `env.effective_time_var()` (calling `eval_compound_ts_ops` for `Expr::TimeSeriesOp`).

#### B. Safe `quote_stata_date_pseudofns`

Replace `quote_stata_date_pseudofns` (lines 370–418) so nested function calls or string literals inside `tc(...)`/`td(...)` are never corrupted:

```rust
fn quote_stata_date_pseudofns(text: &str) -> String {
    if !text.contains("td(")
        && !text.contains("tm(")
        && !text.contains("tq(")
        && !text.contains("tc(")
        && !text.contains("tC(")
    {
        return text.to_string();
    }
    let chars: Vec<char> = text.chars().collect();
    let mut out = String::with_capacity(text.len() + 8);
    let mut in_str = false;
    let mut i = 0;
    while i < chars.len() {
        let ch = chars[i];
        if ch == '"' {
            in_str = !in_str;
            out.push(ch);
            i += 1;
            continue;
        }
        if !in_str
            && ch == 't'
            && i + 2 < chars.len()
            && matches!(chars[i + 1], 'd' | 'm' | 'q' | 'c' | 'C')
            && chars[i + 2] == '('
            && (i == 0 || (!chars[i - 1].is_ascii_alphanumeric() && chars[i - 1] != '_'))
        {
            let mut scan = i + 3;
            while scan < chars.len() && chars[scan].is_whitespace() {
                scan += 1;
            }
            if chars.get(scan).is_some_and(|c| c.is_ascii_digit()) {
                let rel_close_opt = chars[i + 3..]
                    .iter()
                    .take_while(|&&c| c != '(' && c != '"')
                    .position(|&c| c == ')');
                if let Some(rel_close) = rel_close_opt {
                    let inner: String = chars[i + 3..i + 3 + rel_close].iter().collect();
                    let trimmed = inner.trim();
                    out.push('t');
                    out.push(chars[i + 1]);
                    out.push('(');
                    out.push('"');
                    out.push_str(trimmed);
                    out.push('"');
                    out.push(')');
                    i += 3 + rel_close + 1;
                    continue;
                }
            }
        }
        out.push(ch);
        i += 1;
    }
    out
}

```

#### C. Nested-bracket `_b[...]` / `[eq]_b[...]` parsing, multi-equation / `/param` lookup & bare `_cons`

1. In `Parser::parse_prefix` (lines 691–722 and 791–854), track nested `[...]` depth and allow `/` and `+`:

```rust
                    if name == "_b" || name == "_se" || name == "_coef" {
                        let is_se = name == "_se";
                        let mut term_parts = String::new();
                        let mut b_depth = 1usize;
                        while let Some(tok) = self.next() {
                            match tok {
                                Token::LBracket => {
                                    b_depth += 1;
                                    term_parts.push('[');
                                }
                                Token::RBracket => {
                                    b_depth -= 1;
                                    if b_depth == 0 {
                                        break;
                                    }
                                    term_parts.push(']');
                                }
                                Token::Ident(s) => term_parts.push_str(&s),
                                Token::Dot => term_parts.push('.'),
                                Token::Hash => term_parts.push('#'),
                                Token::At => term_parts.push('@'),
                                Token::Slash => term_parts.push('/'),
                                Token::Colon => term_parts.push(':'),
                                Token::Minus => term_parts.push('-'),
                                Token::Plus => term_parts.push('+'),
                                Token::LParen => term_parts.push('('),
                                Token::RParen => term_parts.push(')'),
                                Token::Comma => term_parts.push(','),
                                Token::Number(n) => {
                                    if n.fract() == 0.0 && n.abs() < 1e15 {
                                        term_parts.push_str(&format!("{n:.0}"));
                                    } else {
                                        term_parts.push_str(&format!("{n}"));
                                    }
                                }
                                other => {
                                    return Err(format!(
                                        "unexpected token {other:?} inside {name}[...]"
                                    ));
                                }
                            }
                        }
                        if b_depth != 0 {
                            return Err(format!("expected ']' after {name}[..."));
                        }
                        return Ok(Expr::EstCoef {
                            is_se,
                            term: term_parts,
                        });
                    }

```

And in the `Token::LBracket` arm (`[eq]_b[var]` / `[eq]_se[var]` / `[eq]_cons`, lines 791–854), add `Token::Slash => eq_parts.push("/".to_string())` and `Token::Plus => eq_parts.push("+".to_string())` in `eq_parts`, and track `v_depth = 1usize` with `Token::LBracket` / `Token::RBracket` / `Token::Slash` / `Token::Plus` in `var_parts` (Formatting `Token::Number(n)` with `{n:.0}` when `n.fract() == 0.0 && n.abs() < 1e15`).

2. In `eval_expr` -> `Expr::Variable(name)` (line 909), add bare `_cons` right before `_pi`:

```rust
            if name == "_cons" {
                return Ok(Cell::Number(1.0));
            }

```

3. Replace `Expr::EstCoef { is_se, term }` (lines 998–1025) with `resolve_est_coef`:

```rust
        Expr::EstCoef { is_se, term } => match resolve_est_coef(*is_se, term, env) {
            Some(v) => Ok(Cell::Number(v)),
            None => Err(format!("coefficient [{term}] not found")),
        },

```

```rust
fn resolve_est_coef(is_se: bool, term: &str, env: &EvalEnv<'_>) -> Option<f64> {
    let raw_term = term.trim();
    if raw_term.is_empty() {
        return None;
    }

    // Collect distinct equation names in deterministic order from e(b) or last_regression.
    let mut eq_order: Vec<String> = Vec::new();
    if let Some(b_mat) = env.e_matrices.and_then(|m| m.get("b")) {
        for eq in &b_mat.col_eqs {
            let e = eq.trim();
            if !e.is_empty() && e != "_" && !eq_order.iter().any(|x| x == e) {
                eq_order.push(e.to_string());
            }
        }
    }
    if eq_order.is_empty() {
        if let Some(reg) = env.last_regression {
            for pn in reg.param_names() {
                if let Some((eq, _)) = pn.split_once(':') {
                    let e = eq.trim();
                    if !e.is_empty() && e != "_" && !eq_order.iter().any(|x| x == e) {
                        eq_order.push(e.to_string());
                    }
                }
            }
        }
    }

    // Expand `#k:var` equation shorthand if present.
    let expanded_hash_eq: Option<String> =
        raw_term.split_once(':').and_then(|(eq_raw, rest)| {
            let idx_str = eq_raw.trim().strip_prefix('#')?;
            let k = idx_str.parse::<usize>().ok().filter(|&k| k >= 1)?;
            if eq_order.is_empty() {
                (k == 1).then(|| rest.trim().to_string())
            } else {
                eq_order.get(k - 1).map(|eq| format!("{eq}:{}", rest.trim()))
            }
        });
    let primary = expanded_hash_eq.as_deref().unwrap_or(raw_term);

    // Build ordered candidate keys covering Stata ancillary (`/foo`, `/:foo`, `foo:_cons`)
    // and `[U] 13.5.2` first-equation fallback for unqualified `_b[varname]`.
    let mut candidates: Vec<String> = vec![primary.to_string()];
    if let Some(anc) = primary.strip_prefix("/:") {
        candidates.push(format!("/{anc}"));
        candidates.push(format!("{anc}:_cons"));
    } else if let Some(anc) = primary.strip_prefix('/') {
        if !anc.contains(':') && !anc.contains('#') {
            candidates.push(format!("/:{anc}"));
            candidates.push(format!("{anc}:_cons"));
        }
    } else if let Some(anc) = primary.strip_suffix(":_cons") {
        if !anc.is_empty() && !anc.contains(':') {
            candidates.push(format!("/{anc}"));
            candidates.push(format!("/:{anc}"));
        }
    }
    if !primary.contains(':') && !primary.starts_with('/') {
        for eq in &eq_order {
            if eq != "/" {
                candidates.push(format!("{eq}:{primary}"));
                break;
            }
        }
    }

    let map = if is_se { env.se_coefs } else { env.b_coefs };
    if let Some(m) = map {
        for cand in &candidates {
            if let Some(&v) = m.get(cand.as_str()) {
                return Some(v);
            }
            let target_canon = canonicalize_est_term(cand);
            let mut matched: Option<(&str, f64)> = None;
            for (k, &v) in m {
                if k.eq_ignore_ascii_case(cand) || canonicalize_est_term(k) == target_canon {
                    if matched.is_none_or(|(prev_k, _)| k < prev_k) {
                        matched = Some((k.as_str(), v));
                    }
                }
            }
            if let Some((_, v)) = matched {
                return Some(v);
            }
        }
    }

    // Fallback directly to e(b) / e(V) matrices (supports `ereturn post` without b_coefs map).
    let b_mat = env.e_matrices.and_then(|m| m.get("b"))?;
    let v_mat = if is_se {
        Some(env.e_matrices.and_then(|m| m.get("V"))?)
    } else {
        None
    };
    let n_cols = b_mat.cols;
    for cand in &candidates {
        let target_canon = canonicalize_est_term(cand);
        for j in 0..n_cols {
            let eq = b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
            let nm = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
            let full = if !eq.is_empty() && eq != "_" {
                format!("{eq}:{nm}")
            } else {
                nm.to_string()
            };
            if full == *cand
                || full.eq_ignore_ascii_case(cand)
                || canonicalize_est_term(&full) == target_canon
            {
                return if let Some(vm) = v_mat {
                    vm.data
                        .get(j * vm.cols + j)
                        .map(|&vv| vv.max(0.0).sqrt())
                } else {
                    b_mat.data.get(j).copied()
                };
            }
        }
    }
    None
}

```

#### D. Numeric overflow/`NaN` guards, byte-indexed `strpos`/`strrpos`, `%21x`, `runiformint` & exact $O(\log n)$ `rbinomial`

Update the corresponding arms in `eval_call` and `format_with_stata_fmt_in_dir`:

```rust
        "exp" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) => {
                let v = value.exp();
                Ok(if v.is_finite() && v.abs() < crate::mata::MISSING {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
        },
        "sinh" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => {
                let v = x.sinh();
                Ok(if v.is_finite() && v.abs() < crate::mata::MISSING {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
        },
        "cosh" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => {
                let v = x.cosh();
                Ok(if v.is_finite() && v.abs() < crate::mata::MISSING {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
        },
        "round" => {
            let Some(value) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let unit = if values.len() > 1 {
                match numeric_arg(&values, 1)? {
                    Some(unit) => unit,
                    None => return Ok(Cell::Missing),
                }
            } else {
                1.0
            };
            if unit == 0.0 {
                return Ok(Cell::Number(value));
            }
            let out = (value / unit).round() * unit;
            Ok(if out.is_finite() && out.abs() < crate::mata::MISSING {
                Cell::Number(out)
            } else {
                Cell::Missing
            })
        }
        "betaden" => {
            if values.len() != 3 {
                return Err("betaden() requires 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(a), Some(b), Some(x)) if a > 0.0 && b > 0.0 => {
                    if !(0.0..=1.0).contains(&x) {
                        Ok(Cell::Number(0.0))
                    } else if x == 0.0 {
                        if a > 1.0 {
                            Ok(Cell::Number(0.0))
                        } else if (a - 1.0).abs() == 0.0 {
                            Ok(Cell::Number(b))
                        } else {
                            Ok(Cell::Missing)
                        }
                    } else if x == 1.0 {
                        if b > 1.0 {
                            Ok(Cell::Number(0.0))
                        } else if (b - 1.0).abs() == 0.0 {
                            Ok(Cell::Number(a))
                        } else {
                            Ok(Cell::Missing)
                        }
                    } else {
                        let log_b =
                            ln_gamma_scalar(a) + ln_gamma_scalar(b) - ln_gamma_scalar(a + b);
                        let v = ((a - 1.0) * x.ln() + (b - 1.0) * (1.0 - x).ln() - log_b).exp();
                        Ok(if v.is_finite() {
                            Cell::Number(v)
                        } else {
                            Cell::Missing
                        })
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        // In "nchi2" | "nchi2tail", "invnchi2" | "invnchi2tail", and "invchi2" | "invchi2tail",
        // replace `if name == "..."` with `if lower == "..."`.

        // In "cofc" (replace lines 1618-1645):
        "cofc" => {
            if name != "Cofc" && name != "cofC" {
                return Err(crate::errors::rc_err(
                    133,
                    format!("unknown function {name}()"),
                ));
            }
            match numeric_arg(&values, 0)? {
                Some(tc_unadj) if name == "Cofc" => {
                    let mut offset = 0.0_f64;
                    for &ls_day in UTC_LEAP_SECOND_DAYS {
                        let ls_ms = (ls_day + 1.0) * 86_400_000.0;
                        if tc_unadj >= ls_ms {
                            offset += 1000.0;
                        }
                    }
                    Ok(Cell::Number(tc_unadj + offset))
                }
                Some(tc) => {
                    let mut offset = 0.0_f64;
                    for (i, &ls_day) in UTC_LEAP_SECOND_DAYS.iter().enumerate() {
                        let start = (ls_day + 1.0) * 86_400_000.0 + (i as f64) * 1000.0;
                        let end = start + 1000.0;
                        if tc >= end {
                            offset += 1000.0;
                        } else if tc >= start {
                            return Ok(Cell::Number((ls_day + 1.0) * 86_400_000.0));
                        }
                    }
                    Ok(Cell::Number(tc - offset))
                }
                None => Ok(Cell::Missing),
            }
        }

        // Byte-indexed `strpos` / `index` and `strrpos`, separated from char-indexed `ustrrpos`:
        "strpos" | "index" => {
            if values.len() != 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let haystack = str_to_stata_bytes(string_arg(&values, 0)?);
            let needle = str_to_stata_bytes(string_arg(&values, 1)?);
            let pos = if needle.is_empty() || needle.len() > haystack.len() {
                0
            } else {
                haystack
                    .windows(needle.len())
                    .position(|w| w == needle.as_slice())
                    .map(|idx| idx + 1)
                    .unwrap_or(0)
            };
            Ok(Cell::Number(pos as f64))
        }
        "strrpos" => {
            if values.len() != 2 {
                return Err("strrpos() requires 2 arguments".to_string());
            }
            let haystack = str_to_stata_bytes(string_arg(&values, 0)?);
            let needle = str_to_stata_bytes(string_arg(&values, 1)?);
            let pos = if needle.is_empty() || needle.len() > haystack.len() {
                0
            } else {
                haystack
                    .windows(needle.len())
                    .rposition(|w| w == needle.as_slice())
                    .map(|idx| idx + 1)
                    .unwrap_or(0)
            };
            Ok(Cell::Number(pos as f64))
        }
        "ustrrpos" => {
            if values.len() < 2 || values.len() > 3 {
                return Err("ustrrpos() requires 2 or 3 arguments".to_string());
            }
            let haystack = string_arg(&values, 0)?;
            let needle = string_arg(&values, 1)?;
            if needle.is_empty() {
                return Ok(Cell::Number(0.0));
            }
            let max_char: Option<usize> = if values.len() == 3 {
                match numeric_arg(&values, 2)? {
                    Some(v) if v >= 1.0 => Some(v.trunc() as usize),
                    Some(_) => None,
                    None => return Ok(Cell::Number(0.0)),
                }
            } else {
                None
            };
            let mut best = 0usize;
            for (byte_idx, _) in haystack.match_indices(needle) {
                let char_pos = haystack[..byte_idx].chars().count() + 1;
                if max_char.is_none_or(|lim| char_pos <= lim) {
                    best = char_pos;
                } else {
                    break;
                }
            }
            Ok(Cell::Number(best as f64))
        }

        // `[FN] runiformint(a, b)`: floor(a) and floor(b) over [-2^53, 2^53]
        "runiformint" => {
            if values.len() != 2 {
                return Err("runiformint() expects 2 arguments".to_string());
            }
            const MAX_INT53: f64 = 9_007_199_254_740_992.0; // 2^53
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(b))
                    if (-MAX_INT53..=MAX_INT53).contains(&a)
                        && (-MAX_INT53..=MAX_INT53).contains(&b) =>
                {
                    let lo = a.floor() as i64;
                    let hi = b.floor() as i64;
                    if hi < lo {
                        Ok(Cell::Missing)
                    } else if let Some(cell) = env.rng_state {
                        Ok(cell
                            .borrow_mut()
                            .uniform_int(lo, hi)
                            .map(Cell::Number)
                            .unwrap_or(Cell::Missing))
                    } else {
                        let span = (hi as i128 - lo as i128 + 1) as f64;
                        let u = next_uniform(None);
                        let v = (lo as f64 + (u * span).floor()).min(hi as f64);
                        Ok(Cell::Number(v))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rnormal" => {
            let u1 = next_uniform(env.rng_state).max(1e-300);
            let u2 = next_uniform(env.rng_state);
            let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
            let mean = if !values.is_empty() {
                match numeric_arg(&values, 0)? {
                    Some(m) => m,
                    None => return Ok(Cell::Missing),
                }
            } else {
                0.0
            };
            let sd = if values.len() > 1 {
                match numeric_arg(&values, 1)? {
                    Some(s) if s >= 0.0 => s,
                    _ => return Ok(Cell::Missing),
                }
            } else {
                1.0
            };
            Ok(Cell::Number(mean + sd * z))
        }
        // `[FN] rbinomial(n, p)`: integer n in [1, 1e11], O(log n) exact sampler.
        // TODO(oracle): verify whether existing corpus tests rely on boundary p in {0, 1}
        // vs Stata's strict `1e-8 <= p <= 1 - 1e-8` domain.
        "rbinomial" => {
            if values.len() != 2 {
                return Err("rbinomial() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(n_f), Some(p))
                    if n_f.is_finite()
                        && (1.0..=1e11).contains(&n_f)
                        && n_f.fract() == 0.0
                        && (0.0..=1.0).contains(&p) =>
                {
                    Ok(Cell::Number(sample_binomial(env.rng_state, n_f as u64, p) as f64))
                }
                _ => Ok(Cell::Missing),
            }
        }

```

Add `sample_binomial` and `format_stata_hex_float` (and wire `'x' => format_stata_hex_float(val)` in `format_with_stata_fmt_in_dir` right after `'e'`):

```rust
/// Exact Binomial(n, p) sampler in O(log n) time via Relles / Ahrens–Dieter
/// Beta order-statistic recursion, geometric waiting-time jumps, and Bernoulli base case.
fn sample_binomial(rng_state: Option<&RefCell<crate::rng::Mt64>>, mut n: u64, mut p: f64) -> u64 {
    let mut acc = 0u64;
    let mut flipped = false;
    loop {
        if n == 0 || p <= 0.0 {
            return if flipped { acc } else { acc };
        }
        if p >= 1.0 {
            return if flipped { acc } else { acc + n };
        }
        let q = p.min(1.0 - p);
        if n <= 64 {
            let mut k = 0u64;
            for _ in 0..n {
                if next_uniform(rng_state) < q {
                    k += 1;
                }
            }
            let add = if p <= 0.5 { k } else { n - k };
            return if flipped { acc - add } else { acc + add };
        }
        if (n as f64) * q < 25.0 {
            // Exact geometric waiting-time jumps in O(n * q) expected steps
            let ln_1m_q = (-q).ln_1p();
            let mut rem = n;
            let mut k = 0u64;
            if ln_1m_q < 0.0 {
                loop {
                    let u = next_uniform(rng_state).max(1e-300);
                    let skip_f = (u.ln() / ln_1m_q).floor();
                    if !skip_f.is_finite() || skip_f < 0.0 || skip_f >= (rem as f64) {
                        break;
                    }
                    let skip = skip_f as u64;
                    k += 1;
                    rem -= skip + 1;
                    if rem == 0 {
                        break;
                    }
                }
            }
            let add = if p <= 0.5 { k } else { n - k };
            return if flipped { acc - add } else { acc + add };
        }
        // Recursive median order statistic: B ~ Beta(m, n - m + 1) with m = n/2 + 1
        let m = (n / 2) + 1;
        let a = m as f64;
        let b_shape = (n - m + 1) as f64;
        let g1 = sample_gamma(rng_state, a);
        let g2 = sample_gamma(rng_state, b_shape);
        let b_draw = (g1 / (g1 + g2).max(1e-300)).clamp(0.0, 1.0);
        if b_draw <= p {
            if flipped {
                acc -= m;
            } else {
                acc += m;
            }
            n -= m;
            p = if b_draw < 1.0 {
                ((p - b_draw) / (1.0 - b_draw)).clamp(0.0, 1.0)
            } else {
                0.0
            };
        } else {
            n = m - 1;
            p = if b_draw > 0.0 {
                (p / b_draw).clamp(0.0, 1.0)
            } else {
                0.0
            };
        }
    }
}

fn format_stata_hex_float(val: f64) -> String {
    if !val.is_finite() {
        return ".".to_string();
    }
    if val == 0.0 {
        return "+0.0000000000000X+000".to_string();
    }
    let bits = val.to_bits();
    let sign = if (bits >> 63) != 0 { '-' } else { '+' };
    let biased_exp = ((bits >> 52) & 0x7ff) as i32;
    let mant = bits & 0x000f_ffff_ffff_ffff;
    if biased_exp == 0 {
        let shift = mant.leading_zeros() - 11;
        let norm_mant = (mant << shift) & 0x000f_ffff_ffff_ffff;
        let exp = -1022 - (shift as i32);
        format!("{sign}1.{norm_mant:013x}X-{:03x}", exp.unsigned_abs())
    } else {
        let exp = biased_exp - 1023;
        let exp_sign = if exp < 0 { '-' } else { '+' };
        format!("{sign}1.{mant:013x}X{exp_sign}{:03x}", exp.unsigned_abs())
    }
}

```

---

### 5. `src/interpreter/postest.rs`

#### A. Propagate `.ster` serialization errors & clear stale masks on `estimates use` / `estimates esample`

1. Change `SterEntry::from_snapshot(snap: &StoredEclass) -> Result<Self, String>` (lines 3190–3238) so TOML serialization failures on `xt_state` or `regression` return an explicit `Err` rather than silently dropping estimation state:



```rust
    fn from_snapshot(snap: &StoredEclass) -> Result<Self, String> {
        // ... existing scalars, strings, matrices loops ...
        let xt_state = if snap.xt_state.is_empty() {
            None
        } else {
            Some(
                toml::Value::try_from(&snap.xt_state)
                    .map_err(|e| format!("estimates save (xt_state): {e}"))?,
            )
        };
        let regression = snap
            .regression
            .as_ref()
            .map(toml::Value::try_from)
            .transpose()
            .map_err(|e| format!("estimates save (regression): {e}"))?;
        Ok(Self {
            scalars,
            strings,
            matrices,
            fmm: snap.fmm.as_ref().and_then(|f| toml::Value::try_from(f).ok()),
            erm: snap.erm.as_ref().map(crate::erm::SterErm::from),
            xt_state,
            regression,
        })
    }

```

Update line 2929 to `let entry = SterEntry::from_snapshot(&self.snapshot_eclass())?;` (and `.expect("from_snapshot")` in `xt_ster_tests` on line 3972), and in `SterEntry::to_snapshot` (lines 3311–3345) insert first-equation bare names and `/param` aliases when reconstructing `b_coefs`/`se_coefs`:

```rust
                let first_eq = b_mat
                    .col_eqs
                    .iter()
                    .map(String::as_str)
                    .find(|e| !e.is_empty() && *e != "_" && *e != "/");
                for j in 0..k {
                    let eq = b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
                    let nm = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
                    let bv = b_mat.data.get(j).copied().unwrap_or(f64::NAN);
                    let sv = v_mat
                        .and_then(|v| v.data.get(j * k + j).copied())
                        .map(|x| x.max(0.0).sqrt())
                        .unwrap_or(f64::NAN);
                    if !eq.is_empty() && eq != "_" {
                        bm.insert(format!("{eq}:{nm}"), bv);
                        sm.insert(format!("{eq}:{nm}"), sv);
                        if eq == "/" {
                            bm.entry(format!("/{nm}")).or_insert(bv);
                            sm.entry(format!("/{nm}")).or_insert(sv);
                        }
                    } else {
                        bm.insert(nm.to_string(), bv);
                        sm.insert(nm.to_string(), sv);
                    }
                    if !has_multi_eq || first_eq == Some(eq) {
                        bm.entry(nm.to_string()).or_insert(bv);
                        sm.entry(nm.to_string()).or_insert(sv);
                    }
                }

```

2. In `exec_estimates` `"use"` (lines 2989–2991), clear row-bound masks alongside `self.e_sample = None`:

```rust
                self.restore_eclass(snap);
                self.e_sample = None;
                self.clear_xt_sample_masks();
                if let Some(ref mut reg) = self.last_regression {
                    reg.sample_mask.clear();
                }

```

3. In `exec_estimates` `"esample"` and `"esample:"` (lines 3082 and 3113), replace `let is_set = self.e_sample.is_some() || self.last_regression.is_some();` with:

```rust
                let has_active_obs = |m: &[bool]| m.iter().any(|&b| b);
                let is_set = self.e_sample.as_deref().is_some_and(has_active_obs)
                    || (self.e_sample.is_none()
                        && self
                            .last_regression
                            .as_ref()
                            .is_some_and(|r| has_active_obs(&r.sample_mask)));

```

#### B. `exec_margins` — `xtvar` guard, bounds-safe `est_rows`, and `offset()` / `exposure()` / `nooffset`

1. At the top of `exec_margins` (right after line 105), reject `xtvar` cleanly (`[XT] xtvar postestimation` does not support `margins`):

```rust
        if matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "xtvar") {
            return Err(rc_err(321, "margins not appropriate after xtvar"));
        }

```

2. In `exec_margins` option parsing, add `let mut margins_nooffset = false;` (`else if opt.eq_ignore_ascii_case("nooffset") || opt.eq_ignore_ascii_case("nooff") { margins_nooffset = true; }`), and clamp `reg.sample_mask` iteration on line 492 to `dataset.row_count()` (returning `rc_err(301, "e(sample) does not identify the estimation sample")` when `!noesample && self.e_sample.is_none() && reg.sample_mask.is_empty()`):

```rust
        if !noesample && self.e_sample.is_none() && reg.sample_mask.is_empty() {
            return Err(rc_err(
                301,
                "e(sample) does not identify the estimation sample",
            ));
        }
        let est_rows: Vec<usize> = if noesample {
            // ... unchanged ...
        } else {
            let mask_src: &[bool] = self.e_sample.as_deref().unwrap_or(&reg.sample_mask);
            mask_src
                .iter()
                .take(dataset.row_count())
                .enumerate()
                .filter_map(|(i, &sel)| {
                    if !sel {
                        return None;
                    }
                    if let Some(ref qm) = qual_mask {
                        if !qm[i] {
                            return None;
                        }
                    }
                    Some(i)
                })
                .collect()
        };

```

3. Define `eval_row_offset` and `atmeans_offset` once before `avg_pred_rows` and add the offset term in `avg_pred_rows`, `obs_preds_rows`, `eval_custom_expr_row`, and `dydx`:

```rust
        let eval_row_offset = |row: &[Cell]| -> Option<f64> {
            if margins_nooffset || predict_low == "ir" {
                return Some(0.0);
            }
            let Some(oc) = reg.offset_col else {
                return Some(0.0);
            };
            let v = row.get(oc).and_then(Cell::as_number)?;
            if reg.offset_is_log {
                (v > 0.0).then(|| v.ln())
            } else {
                Some(v)
            }
        };
        let atmeans_offset: f64 = if atmeans && !margins_nooffset && predict_low != "ir" {
            if let Some(oc) = reg.offset_col {
                let mut s = 0.0;
                let mut cnt = 0usize;
                for &r in &est_rows {
                    if let Some(ov) = eval_row_offset(&dataset.rows[r]) {
                        s += ov;
                        cnt += 1;
                    }
                }
                if cnt > 0 { s / (cnt as f64) } else { 0.0 }
            } else {
                0.0
            }
        } else {
            0.0
        };

```

Add `eta += atmeans_offset;` in the `atmeans` linear-predictor blocks (lines 925, 1158, 1236) and `let Some(off_v) = eval_row_offset(&row) else { continue; /* or return None */ }; eta += off_v;` in `row_eta` (line 681), `avg_pred_rows` (line 985), `obs_preds_rows` (line 1046), and continuous `dydx` `eval_at` (line 1214).

#### C. `exec_hausman`, `exec_estat_vce` & `exec_estat_summarize`

1. **`exec_hausman` (`postest.rs` lines 1689–1835)** — reject conflicting `sigmamore` + `sigmaless`, guard `m2.rmse > 0.0`, prefer `cmd2`, exclude `xtfrontier`/`xtstreg` ancillary equations, and use the `tol`-thresholded eigen-pseudoinverse directly:



```rust
        if sigmamore && sigmaless {
            return Err(rc_err(
                198,
                "sigmamore and sigmaless cannot both be specified",
            ));
        }
        // In `resolve_cmd` (lines 1720-1735), check `cmd2` before `cmd`:
        let resolve_cmd = |name: &str, m: &FittedRegression| -> String {
            m.extra_e
                .get("cmd2")
                .or_else(|| m.extra_e.get("cmd"))
                .and_then(|c| match c {
                    Cell::String(s) if !s.is_empty() => Some(s.clone()),
                    _ => None,
                })
                .or_else(|| {
                    if name == "." {
                        self.e_results
                            .get("cmd2")
                            .or_else(|| self.e_results.get("cmd"))
                            .and_then(|c| match c {
                                Cell::String(s) if !s.is_empty() => Some(s.clone()),
                                _ => None,
                            })
                    } else {
                        None
                    }
                })
                .unwrap_or_else(|| ".".to_string())
        };
        let is_ancillary_param = |name: &str| -> bool {
            let nl = name.to_ascii_lowercase();
            nl.starts_with('/')
                || nl.starts_with("var(")
                || nl.starts_with("cov(")
                || nl.starts_with("lnsig")
                || nl.starts_with("lnalpha")
                || nl.starts_with("lgtgamma:")
                || nl.starts_with("mu:")
                || nl.starts_with("eta:")
                || nl.starts_with("ln_p:")
                || nl.starts_with("ln_gam:")
                || nl.starts_with("sigma2_u:")
        };
        // Guard both m1.rmse > 0.0 and m2.rmse > 0.0:
        let valid_rmse =
            m1.rmse.is_finite() && m2.rmse.is_finite() && m1.rmse > 0.0 && m2.rmse > 0.0;
        let scale1 = if sigmamore && valid_rmse {
            (m2.rmse / m1.rmse).powi(2)
        } else {
            1.0
        };
        let scale2 = if sigmaless && valid_rmse {
            (m1.rmse / m2.rmse).powi(2)
        } else {
            1.0
        };
        // Compute chi2 directly from the `tol`-thresholded eigendecomposition so near-zero
        // eigenvalues below `tol` cannot inflate chi2 while being excluded from `rank`:
        symmetrize_average(&mut vdiff);
        let (eigvals, eigvecs) = crate::regression::jacobi_eigen_symmetric(&vdiff);
        let max_abs_eig = eigvals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
        let tol = (k as f64) * 1e-12 * max_abs_eig;
        let is_pd = max_abs_eig > 0.0 && eigvals.iter().all(|&v| v > tol);
        let rank = eigvals.iter().filter(|&&v| v.abs() > tol).count();
        let mut chi2 = 0.0;
        for m in 0..k {
            let lam = eigvals[m];
            if lam.abs() > tol {
                let proj: f64 = (0..k).map(|a| eigvecs[a][m] * diff[a]).sum();
                chi2 += (proj * proj) / lam;
            }
        }

```

2. **`exec_estat_vce` (`postest.rs` lines 3027–3130)** — clear `r_results`/`r_matrices` up front and remove the trailing `self.r_matrices.insert("V".to_string(), mat);` on line 3129 that overwrote `r(V)` with the correlation matrix:



```rust
        let r_key = if correlation { "C" } else { "V" };
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert(r_key.to_string(), mat.clone());
        if !quiet {
            // ... existing display block ...
        }
        Ok(())

```

3. **`exec_estat_summarize` (`postest.rs` lines 2767–2824)** — summarize multi-equation `xtvar` dependent variables, `xtintreg` `depvar2`, and `xtheckman` selection variables:



```rust
        let mut seen = std::collections::HashSet::new();
        let dep_names: Vec<String> = if cmd_name == "xtvar" {
            self.e_results
                .get("depvar")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                    _ => None,
                })
                .unwrap_or_else(|| vec![reg.depvar_name.clone()])
        } else {
            let mut v = vec![reg.depvar_name.clone()];
            if cmd_name == "xtintreg" {
                if let Some(ref d2) = self
                    .last_xt_count_cens
                    .as_ref()
                    .and_then(|m| m.depvar2.clone())
                {
                    v.push(d2.clone());
                }
            }
            v
        };
        for dname in dep_names {
            if let Ok(dcol) = ds.column_index(&dname) {
                if seen.insert(dname.clone()) {
                    let dep_vals: Vec<f64> = reg
                        .sample_mask
                        .iter()
                        .take(ds.row_count())
                        .enumerate()
                        .filter_map(|(r, &s)| s.then(|| ds.rows[r][dcol].as_number()).flatten())
                        .collect();
                    record_stats(&dname, &dname, &dep_vals);
                }
            }
        }
        // ... after the `if !reg.terms.is_empty() { ... }` block (around line 2806), add:
        if cmd_name == "xtheckman" {
            if let Some(ref hk) = self.last_xtheckman {
                if seen.insert(hk.selvar.clone()) {
                    if let Ok(scol) = ds.column_index(&hk.selvar) {
                        let svals: Vec<f64> = reg
                            .sample_mask
                            .iter()
                            .take(ds.row_count())
                            .enumerate()
                            .filter_map(|(r, &s)| s.then(|| ds.rows[r][scol].as_number()).flatten())
                            .collect();
                        record_stats(&hk.selvar, &hk.selvar, &svals);
                    }
                }
                for (tname, term) in hk.s_term_names.iter().zip(hk.s_terms.iter()) {
                    if tname == "_cons" || !seen.insert(tname.clone()) {
                        continue;
                    }
                    let vals: Vec<f64> = reg
                        .sample_mask
                        .iter()
                        .take(ds.row_count())
                        .enumerate()
                        .filter_map(|(r, &s)| s.then(|| term.eval(&ds.rows[r])).flatten())
                        .collect();
                    record_stats(tname, tname, &vals);
                }
            }
        }

```

---

### 6. PR 1 Unit Tests

Append these unit tests to `src/expression.rs` (`mod tests`), `src/xt/mod.rs`, and `src/interpreter/postest.rs` (`mod xt_ster_tests`):

```rust
// --- In src/expression.rs (`mod tests`) ---
#[test]
fn pr1_estcoef_nested_brackets_multieq_and_ancillary_aliases() {
    let mut b_coefs = HashMap::new();
    b_coefs.insert("wage:x1".to_string(), 1.25);
    b_coefs.insert("wage:_cons".to_string(), -0.5);
    b_coefs.insert("select:z1".to_string(), 0.75);
    b_coefs.insert("/:lnsig2u".to_string(), -1.1);
    b_coefs.insert("/:var(wage[id])".to_string(), 0.42);

    let mut b_mat = StataMatrix::new(1, 5, vec![1.25, -0.5, 0.75, -1.1, 0.42]);
    b_mat.col_eqs = vec![
        "wage".into(),
        "wage".into(),
        "select".into(),
        "/".into(),
        "/".into(),
    ];
    b_mat.col_names = vec![
        "x1".into(),
        "_cons".into(),
        "z1".into(),
        "lnsig2u".into(),
        "var(wage[id])".into(),
    ];
    let mut e_mats = HashMap::new();
    e_mats.insert("b".to_string(), b_mat);

    let mut env = EvalEnv::scalar("tester", Path::new("."))
        .with_est_coefs(Some(&b_coefs), None);
    env.e_matrices = Some(&e_mats);

    // [U] 13.4 bare _cons == 1, while _b[_cons] resolves to first equation intercept
    assert_eq!(evaluate("_cons", &env).unwrap(), Cell::Number(1.0));
    assert_eq!(evaluate("_b[_cons]", &env).unwrap(), Cell::Number(-0.5));
    assert_eq!(evaluate("_b[x1]", &env).unwrap(), Cell::Number(1.25));
    assert_eq!(evaluate("[#1]_b[x1]", &env).unwrap(), Cell::Number(1.25));
    assert_eq!(evaluate("[#2]_b[z1]", &env).unwrap(), Cell::Number(0.75));
    assert_eq!(evaluate("_b[/lnsig2u]", &env).unwrap(), Cell::Number(-1.1));
    assert_eq!(evaluate("_b[/:lnsig2u]", &env).unwrap(), Cell::Number(-1.1));
    assert_eq!(
        evaluate("_b[/var(wage[id])]", &env).unwrap(),
        Cell::Number(0.42)
    );
}

#[test]
fn pr1_numeric_overflow_byte_strpos_hex_fmt_and_rng_domains() {
    assert_eq!(eval("exp(1000)").unwrap(), Cell::Missing);
    assert_eq!(eval("sinh(1000)").unwrap(), Cell::Missing);
    assert_eq!(eval("cosh(1000)").unwrap(), Cell::Missing);
    assert_eq!(eval("betaden(0.5, 2, 0)").unwrap(), Cell::Missing);
    assert_eq!(eval("betaden(2, 0.5, 1)").unwrap(), Cell::Missing);
    assert_eq!(eval_num("round(3.75, 0)"), 3.75);

    // Byte-indexed strpos/strrpos align with substr/strlen, while ustrrpos is code-point indexed
    assert_eq!(eval_num(r#"strpos("café_1", "_")"#), 6.0);
    assert_eq!(eval_str(r#"substr("café_1", strpos("café_1", "_"), 2)"#), "_1");
    assert_eq!(eval_num(r#"strrpos("café_a_b", "_")"#), 8.0);
    assert_eq!(eval_num(r#"ustrrpos("café_a_b", "_")"#), 7.0);

    // %21x IEEE-754 hex float formatting
    assert_eq!(eval_str(r#"string(1, "%21x")"#), "+1.0000000000000X+000");
    assert_eq!(eval_str(r#"string(-2.5, "%21x")"#), "-1.4000000000000X+001");

    // Cofc / cofC casing
    assert!(eval("cofc(0)").is_err());
    assert_eq!(eval_num("Cofc(0)"), 0.0);

    // runiformint floors nonintegral bounds; rbinomial handles large n without O(n) hang
    let rng = RefCell::new(crate::rng::Mt64::new(12345));
    let env = EvalEnv::scalar("tester", Path::new(".")).with_rng(&rng);
    assert_eq!(
        evaluate("runiformint(1.9, 1.9)", &env).unwrap(),
        Cell::Number(1.0)
    );
    assert_eq!(evaluate("rbinomial(0, 0.5)", &env).unwrap(), Cell::Missing);
    assert_eq!(evaluate("rbinomial(5.5, 0.5)", &env).unwrap(), Cell::Missing);
    let draw = evaluate("rbinomial(1e10, 0.25)", &env)
        .unwrap()
        .as_number()
        .unwrap();
    assert!((2.49e9..=2.51e9).contains(&draw), "unexpected draw {draw}");
}

// --- In src/xt/mod.rs (`mod tests`) ---
#[test]
fn parse_delta_spec_clock_units() {
    assert_eq!(parse_delta_spec("500 ms", "clock").unwrap(), 500.0);
    assert_eq!(parse_delta_spec("1 s", "clock").unwrap(), 1_000.0);
    assert_eq!(parse_delta_spec("2 seconds", "Clock").unwrap(), 2_000.0);
    assert_eq!(parse_delta_spec("5 minutes", "clock").unwrap(), 300_000.0);
    assert_eq!(parse_delta_spec("2 weeks", "daily").unwrap(), 14.0);
    assert!(parse_delta_spec("-1 s", "clock").is_err());
}

```

Here are the patches and regression tests for **PR 2 (Linear, Panel IV & Stochastic Frontier)**, covering `src/interpreter/xt/linear.rs`, `src/xt/linear.rs`, and `src/xt/linear_iv_sf.rs`. Where Stata 19 / StataNow internal conventions can vary slightly across sub-estimators, inline `// TODO(oracle):` markers note the exact constant to confirm against `stata-corpus`.

---

### 1. `src/interpreter/xt/linear.rs`

#### A. Compound TS materialization in `extract_xt_design` & postestimation

In `src/interpreter/xt/linear.rs`, `expand_xt_varlist` currently expands grouped TS tokens while holding an immutable `&Dataset`, causing TS operators on `depvar` or `indepvars` to fail column lookup unless pre-created. Add a zero-copy fast path when no TS operators are present, and materialize compound TS columns (`L.`, `F.`, `D.`, `S.`, `LD.`, `L2D.`, `D2.`) onto a temporary working dataset otherwise:

```rust
/// Parse a single or compound Stata TS prefix (`L`, `L2`, `D`, `D2`, `LD`, `L2D`, `F`, `S12`)
/// into ordered `(op, order)` pairs plus canonical display prefix.
fn parse_compound_ts_prefix(prefix: &str) -> Option<(Vec<(char, usize)>, String)> {
    if prefix.is_empty() {
        return None;
    }
    let bytes = prefix.as_bytes();
    let mut i = 0usize;
    let mut ops = Vec::new();
    let mut canon = String::new();
    while i < bytes.len() {
        let op = (bytes[i] as char).to_ascii_uppercase();
        if !matches!(op, 'L' | 'F' | 'D' | 'S') {
            return None;
        }
        i += 1;
        let d_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let order = if i == d_start {
            1usize
        } else {
            prefix[d_start..i].parse::<usize>().ok()?
        };
        ops.push((op, order));
        canon.push(op);
        if order != 1 {
            canon.push_str(&order.to_string());
        }
    }
    (!ops.is_empty()).then_some((ops, canon))
}

fn eval_compound_ts_col(
    ds: &Dataset,
    panel_var: Option<&str>,
    time_var: Option<&str>,
    base_col: usize,
    ops: &[(char, usize)],
) -> Result<Vec<Cell>, String> {
    let n = ds.row_count();
    if ops.len() == 1 && ops[0].1 > 0 {
        let mut out = Vec::with_capacity(n);
        for r in 0..n {
            out.push(crate::dataset::eval_ts_op(
                ds, r, panel_var, time_var, base_col, ops[0].0, ops[0].1,
            )?);
        }
        return Ok(out);
    }
    // Expand compound (L, F, D, S) operators into a Laurent polynomial in lag shifts `k`
    let mut poly: BTreeMap<isize, f64> = BTreeMap::new();
    poly.insert(0, 1.0);
    for &(op, order) in ops {
        match op {
            'L' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k + m, w)).collect();
            }
            'F' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k - m, w)).collect();
            }
            'D' => {
                for _ in 0..order {
                    let mut next = BTreeMap::new();
                    for (k, w) in poly {
                        *next.entry(k).or_insert(0.0) += w;
                        *next.entry(k + 1).or_insert(0.0) -= w;
                    }
                    poly = next;
                }
            }
            'S' => {
                if order == 0 {
                    return Ok(vec![Cell::Number(0.0); n]);
                }
                let m = order as isize;
                let mut next = BTreeMap::new();
                for (k, w) in poly {
                    *next.entry(k).or_insert(0.0) += w;
                    *next.entry(k + m).or_insert(0.0) -= w;
                }
                poly = next;
            }
            _ => return Err(rc_err(198, format!("invalid time-series operator '{op}'"))),
        }
    }
    let mut out = Vec::with_capacity(n);
    for r in 0..n {
        let mut acc = 0.0_f64;
        let mut missing = false;
        for (&shift, &weight) in &poly {
            if weight == 0.0 {
                continue;
            }
            let c = if shift > 0 {
                crate::dataset::eval_ts_op(ds, r, panel_var, time_var, base_col, 'L', shift as usize)?
            } else if shift < 0 {
                crate::dataset::eval_ts_op(
                    ds,
                    r,
                    panel_var,
                    time_var,
                    base_col,
                    'F',
                    (-shift) as usize,
                )?
            } else {
                ds.rows[r][base_col].clone()
            };
            if let Some(v) = c.as_number() {
                acc += weight * v;
            } else {
                missing = true;
                break;
            }
        }
        out.push(if !missing && acc.is_finite() {
            Cell::Number(acc)
        } else {
            Cell::Missing
        });
    }
    Ok(out)
}

fn remap_ts_design_term(term: &mut DesignTerm, col_map: &HashMap<usize, usize>) {
    match term {
        DesignTerm::Continuous(c) => {
            if let Some(&orig) = col_map.get(c) {
                *c = orig;
            }
        }
        DesignTerm::Indicator { col, .. } => {
            if let Some(&orig) = col_map.get(col) {
                *col = orig;
            }
        }
        DesignTerm::Product(parts) => {
            for p in parts {
                remap_ts_design_term(p, col_map);
            }
        }
    }
}

```

Inside `extract_xt_design` (lines 68–178 of `linear_2.rs`), materialize TS tokens onto an ephemeral `Cow<'_, Dataset>` when needed and restore canonical TS names and base column indices on exit:

```rust
    let expanded_rhs = expand_xt_varlist(ds, rhs_tokens)?;
    let token_needs_ts = |tok: &str| -> bool {
        tok.split('#').any(|part| {
            let clean = part
                .strip_prefix("c.")
                .or_else(|| part.strip_prefix("C."))
                .unwrap_or(part);
            clean
                .split_once('.')
                .is_some_and(|(pfx, _)| parse_compound_ts_prefix(pfx).is_some())
        })
    };
    let has_any_ts = token_needs_ts(depvar) || expanded_rhs.iter().any(|t| token_needs_ts(t));

    let mut owned_ds: Option<Dataset> = None;
    let mut ts_name_map: HashMap<String, String> = HashMap::new();
    let mut tmp_to_base_col: HashMap<usize, usize> = HashMap::new();
    let mut depvar_eff = depvar.to_string();
    let mut rhs_eff = expanded_rhs.clone();

    if has_any_ts {
        if time_var.is_none() {
            return Err(rc_err(459, "time variable not set; use xtset"));
        }
        let mut wds = ds.clone();
        let mut cache: HashMap<String, String> = HashMap::new();
        let mut mat_part = |part: &str| -> Result<String, String> {
            let (c_pfx, body) = if let Some(r) = part.strip_prefix("c.") {
                ("c.", r)
            } else if let Some(r) = part.strip_prefix("C.") {
                ("C.", r)
            } else {
                ("", part)
            };
            if let Some((ts_pfx, base_raw)) = body.split_once('.') {
                if let Some((ops, canon_pfx)) = parse_compound_ts_prefix(ts_pfx) {
                    let bcol = wds.column_index(base_raw)?;
                    let base_canon = wds.variables[bcol].name.clone();
                    let disp = format!("{canon_pfx}.{base_canon}");
                    let tmp = if let Some(existing) = cache.get(&disp) {
                        existing.clone()
                    } else {
                        let vals = eval_compound_ts_col(
                            &wds,
                            Some(panel_var),
                            time_var,
                            bcol,
                            &ops,
                        )?;
                        let tname = format!("__xtts_{}", cache.len());
                        let tidx = wds.variables.len();
                        wds.add_variable(tname.clone(), VariableType::Double, vals)?;
                        tmp_to_base_col.insert(tidx, bcol);
                        ts_name_map.insert(tname.clone(), disp.clone());
                        cache.insert(disp, tname.clone());
                        tname
                    };
                    return Ok(format!("{c_pfx}{tmp}"));
                }
            }
            Ok(part.to_string())
        };
        let mut mat_tok = |tok: &str| -> Result<String, String> {
            if tok.contains('#') {
                let parts: Vec<String> = tok
                    .split('#')
                    .map(&mut mat_part)
                    .collect::<Result<_, _>>()?;
                Ok(parts.join("#"))
            } else {
                mat_part(tok)
            }
        };
        depvar_eff = mat_tok(depvar)?;
        rhs_eff = expanded_rhs
            .iter()
            .map(|t| mat_tok(t))
            .collect::<Result<_, _>>()?;
        owned_ds = Some(wds);
    }

    let work_ds = owned_ds.as_ref().unwrap_or(ds);
    let dep_work_col = work_ds.column_index(&depvar_eff)?;
    let dep_col = tmp_to_base_col
        .get(&dep_work_col)
        .copied()
        .unwrap_or(dep_work_col);
    let dep_name = ts_name_map
        .get(&work_ds.variables[dep_work_col].name)
        .cloned()
        .unwrap_or_else(|| work_ds.variables[dep_work_col].name.clone());
    // ... evaluate `expand_rhs_design_with_cons(work_ds, &rhs_eff, &sel_rows, true)` and row loop on `work_ds` ...
    // Before returning `(dep_col, dep_name, term_names, terms, ...)`:
    let term_names: Vec<String> = raw_term_names
        .into_iter()
        .map(|tn| {
            tn.split('#')
                .map(|pt| {
                    let (pfx, core) = pt
                        .split_once('.')
                        .map_or(("", pt), |(a, b)| (a, b));
                    if !pfx.is_empty() {
                        if let Some(disp) = ts_name_map.get(core) {
                            return format!("{pfx}.{disp}");
                        }
                    }
                    ts_name_map.get(pt).cloned().unwrap_or_else(|| pt.to_string())
                })
                .collect::<Vec<_>>()
                .join("#")
        })
        .collect();
    let mut terms = raw_terms;
    if !tmp_to_base_col.is_empty() {
        for t in &mut terms {
            remap_ts_design_term(t, &tmp_to_base_col);
        }
    }

```

Then in `exec_xttest0` (line 903) and `exec_estat_mundlak` (line 998), materialize any TS columns on `reg` before evaluating `reg.terms` (`let mut reg = reg; let ts_ds = self.prepare_xt_ts_dataset_for_margins(&mut reg)?; let ds = ts_ds.as_ref().or(self.dataset.as_ref())...`), and update `eval_term_xt` (line 1732) and `prepare_xt_ts_dataset_for_margins` (line 2016) to use `parse_compound_ts_prefix` + `eval_compound_ts_col` across all linear `[XT]` commands.

#### B. `parse_dkraay_spec` — Kernel-only `vce(dkraay bartlett)` & trailing-token validation

Replace `parse_dkraay_spec` (lines 259–300 of `linear_2.rs`) so specifying a kernel without an explicit lag (`vce(dkraay bartlett)`) enables Newey–West automatic lag selection (`use_opt = true`) rather than falling through to `T - 2` lags, and rejects invalid tuning values or extra tokens:

```rust
fn parse_dkraay_spec(raw: &str) -> Result<(HacKernel, Option<usize>, bool, Option<f64>), String> {
    let toks: Vec<&str> = raw.split_whitespace().collect();
    if toks.is_empty() {
        return Ok((HacKernel::Bartlett, None, true, None));
    }
    if toks.len() == 1 {
        if let Ok(fixed_lag) = toks[0].parse::<usize>() {
            return Ok((HacKernel::Bartlett, Some(fixed_lag), false, None));
        }
    }
    let kl = toks[0].to_ascii_lowercase();
    let kernel = if matches!(kl.as_str(), "bartlett" | "nwest" | "nw" | "neweywest") {
        HacKernel::Bartlett
    } else if matches!(kl.as_str(), "parzen" | "gallant") {
        HacKernel::Parzen
    } else if matches!(kl.as_str(), "quadraticspectral" | "qs" | "andrews") {
        HacKernel::QuadraticSpectral
    } else {
        return Err(rc_err(198, format!("unknown dkraay kernel '{kl}'")));
    };
    match toks.get(1).map(|s| s.to_ascii_lowercase()).as_deref() {
        None => Ok((kernel, None, true, None)),
        Some("opt") => {
            if toks.len() > 3 {
                return Err(rc_err(198, format!("invalid vce(dkraay {raw})")));
            }
            let tuning = match toks.get(2) {
                Some(ts) => {
                    let v = ts
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid dkraay opt tuning '{ts}'")))?;
                    if !v.is_finite() || v <= 0.0 {
                        return Err(rc_err(198, format!("invalid dkraay opt tuning '{ts}'")));
                    }
                    Some(v)
                }
                None => None,
            };
            Ok((kernel, None, true, tuning))
        }
        Some(lag_s) => {
            if toks.len() > 2 {
                return Err(rc_err(198, format!("invalid vce(dkraay {raw})")));
            }
            let l = lag_s
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid dkraay lag '{lag_s}'")))?;
            Ok((kernel, Some(l), false, None))
        }
    }
}

```

#### C. `exec_xtreg_v2` — Separate `nosigmau` vs `nouitest`, `xtreg, mle` `noconstant` + `/sigma_u` & `/sigma_e` stripes, and `xtgls` option validation

1. **In `exec_xtreg_v2` option parsing & engine call (lines 395–615)**:


* Parse `noconstant` (`nocons` / `nocon`), forwarding it to `pa_passthrough` for `pa`, passing it to `fit_xtreg_mle_engine(&y, &x, &pkeys, noconstant)` for `mle`, and returning `rc_err(198, "option noconstant not allowed")` for `fe`, `be`, `re`, and `cre` (plus rejecting `noconstant` on replay).
* Pass `(nosigmau, nouitest)` separately into `fit_xtreg_fe_engine(&y, &x, &pkeys, fe_vce, ef_ref, nosigmau, nouitest)?`, and omit `sigma_u`, `rho`, and `corr` from `extra` (`e()`) when `is_fe && (nosigmau || nouitest)` so replay does not print suppressed variance components:



```rust
        let suppress_fe_u = is_fe && (nosigmau || nouitest);
        let mut extra = vec![
            ("model".to_string(), Cell::String(out.model.to_string())),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("Tcon".to_string(), Cell::Number(if out.t_con { 1.0 } else { 0.0 })),
            ("r2_w".to_string(), Cell::Number(out.r2_w)),
            ("r2_b".to_string(), Cell::Number(out.r2_b)),
            ("r2_o".to_string(), Cell::Number(out.r2_o)),
            ("sigma_e".to_string(), Cell::Number(out.sigma_e)),
            ("rank".to_string(), Cell::Number(out.rank as f64)),
            ("df_a".to_string(), Cell::Number(out.df_a as f64)),
            ("predict".to_string(), Cell::String("xtreg_p".to_string())),
        ];
        if !suppress_fe_u {
            extra.push(("sigma_u".to_string(), Cell::Number(out.sigma_u)));
            extra.push(("rho".to_string(), Cell::Number(out.rho)));
            extra.push(("corr".to_string(), Cell::Number(out.corr)));
        }

```

* For `is_mle`, append `"/sigma_u"` and `"/sigma_e"` to `param_names` (matching `out.coefs`/`out.ses`/`out.vcov` from `fit_xtreg_mle_engine`), store `("k_aux", Cell::Number(2.0))` and `("se_rho", Cell::Number(out.se_rho.unwrap_or(0.0)))` in `extra`, and in replay (`active_model == "ml" || active_model == "mle"`, lines 505–532) skip `term_names` starting with `'/'` in the slope loop and render the `/sigma_u`, `/sigma_e`, `rho` block plus `LR test of sigma_u=0: chibar2(01) = {:.2}   Prob >= chibar2 = {:.3}`.
* For `is_cre`, reorder `param_names` (and `fit_xtreg_cre_engine` rows/cols) so the `xit_vars` equation is contiguous (`[xit_vars:x1..xk, xit_vars:_cons, xt_means:x1..xk]`), with `cons_idx = k` in `exec_xt_predict` and `prepare_xt_ts_dataset_for_margins`.

2. **In `exec_xtgls_v2` (lines 1075–1081)** — replace silent `.unwrap_or(...)` fallbacks on `iterate()` and `tolerance()`:



```rust
            } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
                let it = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?;
                if it == 0 {
                    return Err(rc_err(198, "iterate() must be positive"));
                }
                max_iter = it;
                iter_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
                let tv = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid tolerance({inner})")))?;
                if !tv.is_finite() || tv <= 0.0 {
                    return Err(rc_err(198, "tolerance() must be positive"));
                }
                tol = tv;
                tol_set = true;

```

#### D. `exec_xtivreg_v2` (`fd` compound `D.` + `noconstant`) & `exec_xtfrontier` (replay + `noconstant`)

1. **In `exec_xtivreg_v2` (lines 998–1265)**:


* Add `let mut noconstant = false;` (`if matches!(low.as_str(), "noconstant" | "nocons" | "nocon") { noconstant = true; }`), reject `noconstant` unless `matches!(model, XtivregModel::Fd)` (and reject on replay), and pass `noconstant` to `fit_xtivreg_engine`.
* Replace the `apply_d` branch inside `ensure_token` (lines 1094–1139) with `parse_compound_ts_prefix` + `eval_compound_ts_col` so differencing `D.x` under `xtivreg, fd` computes $D^2 x_t$ (`D2.x`) rather than $D x_t - D^2 x_t = \Delta x_{t-1}$:



```rust
                if let Some((ts_pfx, base)) = tok.split_once('.') {
                    if let Some((mut ops, canon_pfx)) = parse_compound_ts_prefix(ts_pfx) {
                        let bcol = work_ds.column_index(base)?;
                        let base_canon = work_ds.variables[bcol].name.clone();
                        let disp = if apply_d {
                            // Apply outer D1: `D` -> `D2`, `L` -> `LD`, `L2` -> `L2D`, etc.
                            let mut outer = vec![('D', 1usize)];
                            outer.extend(ops);
                            ops = outer;
                            if canon_pfx == "D" {
                                format!("D2.{base_canon}")
                            } else if let Some(ord_s) = canon_pfx.strip_prefix('D') {
                                if let Ok(d_ord) = ord_s.parse::<usize>() {
                                    format!("D{}.{base_canon}", d_ord + 1)
                                } else {
                                    format!("D{canon_pfx}.{base_canon}")
                                }
                            } else {
                                format!("{canon_pfx}D.{base_canon}")
                            }
                        } else {
                            format!("{canon_pfx}.{base_canon}")
                        };
                        if let Some(existing) = ts_col_map.get(&disp) {
                            return Ok((existing.clone(), disp));
                        }
                        let tmp = format!("__xtiv_ts_{}", added_tmps.len());
                        let vals = eval_compound_ts_col(
                            &work_ds,
                            Some(&panel_var),
                            tv_for_ts.as_deref(),
                            bcol,
                            &ops,
                        )?;
                        let tmp_idx = work_ds.variables.len();
                        work_ds.add_variable(tmp.clone(), VariableType::Double, vals)?;
                        tmp_col_to_base_col.insert(tmp_idx, bcol);
                        added_tmps.push(tmp.clone());
                        ts_col_map.insert(disp.clone(), tmp.clone());
                        ts_disp_map.insert(tmp.clone(), disp.clone());
                        return Ok((tmp, disp));
                    }
                }

```

2. **In `exec_xtfrontier` (lines 1473–1655) & `exec_xt_predict` (lines 1705–1845)**:


* Add `noconstant` (`nocons` / `nocon`) parsing to `exec_xtfrontier` (rejecting it on replay), pass `noconstant` to `fit_xtfrontier_engine`, and only push `format!("{dep_name}:_cons")` when `!noconstant`.
* Fix the `exec_xtfrontier` replay block (lines 1536–1572) to match `"lnsigma2:_cons"`, `"lgtgamma:_cons"`, `"mu:_cons"`, and `"eta:_cons"` and compute delta-method standard errors for `sigma_u2` and `sigma_v2`:



```rust
                    let is_anc_fr = |nm: &str| {
                        matches!(nm, "lnsigma2:_cons" | "lgtgamma:_cons" | "mu:_cons" | "eta:_cons")
                    };
                    for j in 0..reg.term_names.len() {
                        if is_anc_fr(&reg.term_names[j]) {
                            continue;
                        }
                        let lbl = reg.term_names[j]
                            .split_once(':')
                            .map(|(_, r)| r)
                            .unwrap_or(&reg.term_names[j]);
                        let b = reg.coefs[j];
                        let se = reg.ses[j];
                        if b == 0.0 && se == 0.0 {
                            print_omitted_row(lbl);
                            continue;
                        }
                        let z = if se > 0.0 { b / se } else { 0.0 };
                        let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                        print_coef_row(lbl, b, se, z, pv, b - crit * se, b + crit * se);
                    }
                    for (anc_key, anc_lbl) in [
                        ("mu:_cons", "/mu"),
                        ("eta:_cons", "/eta"),
                        ("lnsigma2:_cons", "/lnsigma2"),
                        ("lgtgamma:_cons", "/lgtgamma"),
                    ] {
                        if let Some(idx) = reg.term_names.iter().position(|n| n == anc_key) {
                            let b = reg.coefs[idx];
                            let se = reg.ses[idx];
                            if b == 0.0 && se == 0.0 && anc_key == "eta:_cons" {
                                print_omitted_row(anc_lbl);
                            } else {
                                let z = if se > 0.0 { b / se } else { 0.0 };
                                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                                print_coef_row(anc_lbl, b, se, z, pv, b - crit * se, b + crit * se);
                            }
                        }
                    }
                    println!("{}", "-".repeat(78));
                    if let (Some(i1), Some(i2)) = (
                        reg.term_names.iter().position(|n| n == "lnsigma2:_cons"),
                        reg.term_names.iter().position(|n| n == "lgtgamma:_cons"),
                    ) {
                        let lns2 = reg.coefs[i1];
                        let lns2_se = reg.ses[i1];
                        let lgtg = reg.coefs[i2];
                        let lgtg_se = reg.ses[i2];
                        let sigma2 = lns2.exp();
                        let se_sigma2 = sigma2 * lns2_se;
                        let gamma = 1.0 / (1.0 + (-lgtg).exp());
                        let dg = gamma * (1.0 - gamma);
                        let se_gamma = dg * lgtg_se;
                        let sigma_u2 = sigma2 * gamma;
                        let sigma_v2 = sigma2 * (1.0 - gamma);
                        let v11 = reg.vcov[i1][i1];
                        let v12 = reg.vcov[i1][i2];
                        let v22 = reg.vcov[i2][i2];
                        let gu = [sigma_u2, sigma2 * dg];
                        let gv = [sigma_v2, -sigma2 * dg];
                        let se_su2 = (gu[0] * gu[0] * v11 + 2.0 * gu[0] * gu[1] * v12 + gu[1] * gu[1] * v22)
                            .max(0.0)
                            .sqrt();
                        let se_sv2 = (gv[0] * gv[0] * v11 + 2.0 * gv[0] * gv[1] * v12 + gv[1] * gv[1] * v22)
                            .max(0.0)
                            .sqrt();
                        let lo_g = 1.0 / (1.0 + (-(lgtg - crit * lgtg_se)).exp());
                        let hi_g = 1.0 / (1.0 + (-(lgtg + crit * lgtg_se)).exp());
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "sigma2", sigma2, se_sigma2, (lns2 - crit * lns2_se).exp(), (lns2 + crit * lns2_se).exp()
                        );
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "gamma", gamma, se_gamma, lo_g, hi_g
                        );
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "sigma_u2", sigma_u2, se_su2, sigma_u2 - crit * se_su2, sigma_u2 + crit * se_su2
                        );
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "sigma_v2", sigma_v2, se_sv2, sigma_v2 - crit * se_sv2, sigma_v2 + crit * se_sv2
                        );
                        println!("{}", "-".repeat(78));
                    }

```

* In `exec_xt_predict` (`xtfrontier` branch, lines 1705–1712 and 1831–1839), index ancillary parameters from `anc_base = k + usize::from(!reg.noconstant)` rather than assuming `_cons` is present at `k`:

```rust
        let has_cons = !reg.noconstant && reg.coefs.len() > k;
        // ... and inside `else if cmd == "xtfrontier" && matches!(stat.as_str(), "u" | "m" | "te")`:
        let anc_base = k + usize::from(!reg.noconstant);
        let lns2 = reg.coefs[anc_base];
        let lgtg = reg.coefs[anc_base + 1];
        let mu = reg.coefs[anc_base + 2];
        let eta = if is_tvd && reg.coefs.len() > anc_base + 3 {
            reg.coefs[anc_base + 3]
        } else {
            0.0
        };

```

---

### 2. `src/xt/linear.rs` (Engine Fixes)

Apply the following mathematical fixes in `src/xt/linear.rs`:

#### A. Scaled Halperin APM tolerance, real `apm_iters_u`, and restricted RSS for `xtreg, fe absorb()`

1. **Scale the Halperin APM stopping criterion by input magnitude** so large-magnitude series ($\sim 10^9$) do not stall below `f64` machine precision, and return `(u_panel, d_extra, e_res, iters, converged)` from `apm_decompose_u_d_e`:

```rust
fn apm_scaled_tol(vec: &[f64], base_tol: f64) -> f64 {
    let max_abs = vec
        .iter()
        .copied()
        .map(f64::abs)
        .fold(0.0_f64, f64::max);
    (base_tol * max_abs.max(1.0)).max(32.0 * f64::EPSILON * max_abs)
}

```

Inside `apm_halperin_residual(v, factors, levels, max_iter, base_tol)` (default `base_tol = 1e-8`, matching `[XT] xtreg` `tolerance(1e-8)`), check `max_diff <= apm_scaled_tol(v, base_tol)`.

2. **Project `[y, x]` out of `extra_factors` under $H_0: u_i = 0$ when computing `F_f` with `absorb()`**, and separate `nosigmau` from `nouitest`:

```rust
// Inside `fit_xtreg_fe_engine(..., extra_factors: Option<(&[Vec<usize>], &[usize])>, nosigmau: bool, nouitest: bool)`:
// TODO(oracle): confirm on StataNow 19 whether `xtreg y x, fe absorb(z) nosigmau`
// still reports `e(F_f)` (as without absorb) or suppresses both `sigma_u` and `e(F_f)`.
let compute_f_u = !nouitest && matches!(vce, XtregFeVce::Conventional);
if compute_f_u {
    let df_u = n_g.saturating_sub(1);
    if df_u > 0 && df_r > 0 && rss > 0.0 {
        let rss_restricted = if let Some((ef_vecs, ef_lvls)) = extra_factors {
            // Under H0: all u_i = 0, extra absorbed factors remain in the restricted model.
            let (y_ef, _, _) = apm_halperin_residual(y, ef_vecs, ef_lvls, 50, 1e-8);
            let mut x_ef_cols: Vec<Vec<f64>> = Vec::with_capacity(active_idx.len());
            for &j in &active_idx {
                let col: Vec<f64> = x.iter().map(|r| r[j]).collect();
                let (c_ef, _, _) = apm_halperin_residual(&col, ef_vecs, ef_lvls, 50, 1e-8);
                x_ef_cols.push(c_ef);
            }
            let mut x_ef_rows = vec![vec![0.0; active_idx.len()]; n_obs];
            for (c_idx, col) in x_ef_cols.iter().enumerate() {
                for i in 0..n_obs {
                    x_ef_rows[i][c_idx] = col[i];
                }
            }
            ols_rss_no_cons(&y_ef, &x_ef_rows)
        } else {
            ols_rss_with_cons(y, x, &active_idx)
        };
        let num = ((rss_restricted - rss).max(0.0)) / (df_u as f64);
        let den = rss / (df_r as f64);
        let ff = num / den;
        f_f = Some(ff);
        p_f = Some(crate::regression::f_sf(ff, df_u as f64, df_r as f64));
    }
}

```

3. **Driscoll–Kraay default lag & Newey–West tuning (`driscoll_kraay_vcov` & `newey_west_opt_lag`)**:
* In `newey_west_opt_lag`, check StataNow 19's default `opt_tuning` constant (`let c = opt_tuning.unwrap_or(4.0);` — `// TODO(oracle): verify 4.0 vs 20.0 against StataNow 19 xtreg, fe vce(dkraay)`), and in `driscoll_kraay_vcov` fall back to Newey–West automatic lag selection (`floor(4 * (T / 100)^(2/9))` for Bartlett) rather than `t_len.saturating_sub(2)` whenever `lag_opt` is `None`.



#### B. Shared `rhotype(theil)` / `rhotype(nagar)` & `xtregar` / `xtgls` / `xtpcse` / `xtreg, mle`

1. **Unify `rhotype` formulas** across `estimate_ar1_rho_within` (`xtregar`) and `estimate_panel_rho_ar1` (`xtgls`):
* Given Durbin–Watson $d$, sample autocorrelation $\rho_{\text{tscorr}}$, observation count $N$, and active parameter count $k$:

$$\rho_{\text{dw}} = 1 - \frac{d}{2}, \qquad \rho_{\text{nagar}} = \begin{cases} \dfrac{\rho_{\text{dw}} N^2 + k^2}{N^2 - k^2} & \text{if } N > k \\ \rho_{\text{dw}} & \text{otherwise} \end{cases}, \qquad \rho_{\text{theil}} = \rho_{\text{tscorr}} \frac{N.saturating\_sub(k) \text{ as } f64}{N \text{ as } f64}$$


* `// TODO(oracle): confirm whether Stata 19's xtregar rhotype(theil) scales rho_regress or rho_tscorr by (N - k)/N.`


2. **Fix `xtregar` `_cons` VCE in `fe` and `df_m` in `re` (`fit_xtregar_engine`)**:

```rust
// 1. In `fit_xtregar_engine` (`is_fe == true`):
// After computing slope covariance `vcov_b` (k x k), transformed grand means `xbar_star` (len k),
// transformed residual variance `sig_nu2`, and `n_star = y_star.len() as f64`:
let one_m_rho = 1.0 - rho_ar;
let inv_omr = if one_m_rho.abs() > 1e-12 {
    1.0 / one_m_rho
} else {
    0.0
};
let cons = (ybar_star - dot(&xbar_star, &beta)) * inv_omr;
let mut vcov = vec![vec![0.0; k + 1]; k + 1];
for a in 0..k {
    for b in 0..k {
        vcov[a][b] = vcov_b[a][b];
    }
}
// Cov(beta, cons) = -1/(1 - rho_ar) * V_beta * xbar_star'
// Var(cons)       = 1/(1 - rho_ar)^2 * (sig_nu2 / N* + xbar_star * V_beta * xbar_star')
let mut v_xbar = vec![0.0; k];
for a in 0..k {
    let mut s = 0.0;
    for b in 0..k {
        s += vcov_b[a][b] * xbar_star[b];
    }
    v_xbar[a] = s;
    vcov[a][k] = -inv_omr * s;
    vcov[k][a] = -inv_omr * s;
}
let quad_xbar: f64 = xbar_star.iter().zip(&v_xbar).map(|(x, vx)| x * vx).sum();
vcov[k][k] = inv_omr * inv_omr * (sig_nu2 / n_star.max(1.0) + quad_xbar);

// 2. In `fit_xtregar_engine` (`is_fe == false`, RE branch):
let active_slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
let (chi2_val, df_m, p_val) = wald_zero_subset(&coefs, &vcov, &active_slopes);

```

3. **Collinearity & Prais–Winsten / `|rho| >= 1` fixes in `xtreg, mle`, `xtgls`, and `xtpcse`**:
* In `fit_xtreg_mle_engine(&y, &x, &pkeys, noconstant)` and `fit_xtgls_engine`, run QR/Cholesky left-to-right collinearity detection on the active design matrix first, zeroing omitted columns before BFGS / GLS inversion so duplicate columns are omitted left-to-right rather than producing singular Hessians or `pinv` coefficient splits.
* In `fit_xtgls_engine` (`XtglsPanelsMode::Correlated`), when `|rho| >= 1.0` drops the $t = 0$ Prais–Winsten row, divide each cross-panel residual inner product by `(t_common - 1)` (or `n_common_ij - nmk_deduct`) rather than `t_common`.
* In `fit_xtpcse_engine`, when `corr_mode != XtglsCorrMode::Independent` and `!noconstant`, compute $R^2$ using the TSS from projecting the Prais–Winsten transformed outcome $y^*$ onto the transformed intercept column $c^*$ ($\text{TSS} = \Vert{}y^*\Vert{}^2 - \frac{( (c^*)' y^* )^2}{\Vert{}c^*\Vert{}^2}$) rather than centering around the unweighted arithmetic mean of $y^*$.



---

### 3. `src/xt/linear_iv_sf.rs` (Engine Fixes)

#### A. `fit_xtivreg_engine` (`Fe`) — First-stage projected cluster meat & slope-only Wald test

Replace the `Fe` cluster/robust VCE and Wald $\chi^2$ block in `fit_xtivreg_engine`:

```rust
// Given within-demeaned instruments `x_dm` (n_obs x l) and within-demeaned regressors `z_dm` (n_obs x k):
// `z_hat_w` (n_obs x k) is the first-stage within projection X_dm (X_dm' X_dm)^+ X_dm' Z_dm,
// `bread_b` (k x k) is (z_hat_w' z_hat_w)^+, `beta` (len k) = bread_b * z_hat_w' y_dm,
// `res_w[i] = y_dm[i] - dot(&z_dm[i], &beta)`, and `cons = y_grand - dot(&z_grand, &beta)`.

let vcov = if let Some(ckeys) = cluster_keys {
    if !crate::xt::linear::are_keys_nested(pkeys, ckeys) {
        return Err(crate::errors::rc_err(
            498,
            "panels are not nested within clusters",
        ));
    }
    let c_groups = crate::xt::linear::group_indices(ckeys);
    let n_c = c_groups.len();
    if n_c < 2 {
        return Err(crate::errors::rc_err(
            498,
            "insufficient clusters to compute cluster-robust VCE",
        ));
    }
    // Cluster scores use first-stage projected within regressors `z_hat_w`, NOT raw endogenous `z_dm`!
    let mut meat_b = vec![vec![0.0; k]; k];
    for (_, idxs) in &c_groups {
        let mut sc = vec![0.0; k];
        for &i in idxs {
            let e = res_w[i];
            for j in 0..k {
                if !omitted[j] {
                    sc[j] += z_hat_w[i][j] * e;
                }
            }
        }
        for a in 0..k {
            for b in 0..k {
                meat_b[a][b] += sc[a] * sc[b];
            }
        }
    }
    // TODO(oracle): confirm small-sample cluster multiplier for `xtivreg, fe vce(cluster)`
    // with and without `small` against Stata 19 (`n_c / (n_c - 1)` vs `(n_c / (n_c - 1)) * ((n - 1) / (n - k_act - 1))`).
    let k_act = (0..k).filter(|&j| !omitted[j]).count();
    let dof_scale = if small && n_obs > n_g + k_act {
        ((n_c as f64) / ((n_c - 1) as f64))
            * (((n_obs - 1) as f64) / ((n_obs - k_act - 1) as f64))
    } else {
        (n_c as f64) / ((n_c - 1) as f64)
    };
    let mut v_b = sandwich_sym(&bread_b, &meat_b, dof_scale);
    // Assemble full (k + 1) x (k + 1) VCE with _cons = y_grand - z_grand' * beta
    let mut v_full = vec![vec![0.0; k + 1]; k + 1];
    for a in 0..k {
        for b in 0..k {
            v_full[a][b] = v_b[a][b];
        }
    }
    let mut vz = vec![0.0; k];
    for a in 0..k {
        let mut s = 0.0;
        for b in 0..k {
            s += v_b[a][b] * z_grand[b];
        }
        vz[a] = s;
        v_full[a][k] = -s;
        v_full[k][a] = -s;
    }
    let z_vz: f64 = z_grand.iter().zip(&vz).map(|(z, v)| z * v).sum();
    v_full[k][k] = z_vz;
    n_clust = Some(n_c);
    v_full
} else {
    // ... existing conventional within-2SLS VCE: sig_e2 * bread_full ...
};

// Test ONLY active slope indices `0..k` (excluding `_cons` at index `k`, where cluster VCE has rank k)!
let slope_idx: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
let (chi2_raw, df_m, chi2_p) = crate::xt::linear::wald_zero_subset(&coefs, &vcov, &slope_idx);
let (fn_val, fn_p) = if small && df_m > 0 && df_rz > 0 {
    let fv = chi2_raw / (df_m as f64);
    (Some(fv), Some(crate::regression::f_sf(fv, df_m as f64, df_rz as f64)))
} else {
    (None, None)
};

```

#### B. `fit_xthtaylor_engine` — Identification order condition & time-sorted Amemiya–MaCurdy instruments

At the start of `fit_xthtaylor_engine(&y, &x1, &x2, &z1, &z2, &pkeys, time_vals, amacurdy)` (threading `time_vals: Option<&[f64]>` from `exec_xthtaylor`):

```rust
let k1 = x1.first().map_or(0, Vec::len);
let g2 = z2.first().map_or(0, Vec::len);
if g2 == 0 && x2.first().map_or(0, Vec::len) == 0 {
    return Err(crate::errors::rc_err(
        198,
        "endog() required; no endogenous variables specified",
    ));
}
if k1 < g2 {
    return Err(crate::errors::rc_err(
        481,
        "model not identified; number of time-varying exogenous variables must be at least the number of time-invariant endogenous variables",
    ));
}
if amacurdy {
    let Some(tvals) = time_vals else {
        return Err(crate::errors::rc_err(
            459,
            "time variable required for option amacurdy; use xtset",
        ));
    };
    // Sort each panel's observation indices by `tvals` and verify balanced aligned periods
    let first_len = groups[0].1.len();
    let mut ref_times: Option<Vec<f64>> = None;
    for (_, g) in &mut groups {
        if g.len() != first_len {
            return Err(crate::errors::rc_err(
                498,
                "amacurdy requires balanced panels",
            ));
        }
        g.sort_by(|&a, &b| tvals[a].total_cmp(&tvals[b]));
        let cur_t: Vec<f64> = g.iter().map(|&i| tvals[i]).collect();
        if let Some(ref rt) = ref_times {
            if cur_t.iter().zip(rt).any(|(a, b)| (a - b).abs() > 1e-9) {
                return Err(crate::errors::rc_err(
                    498,
                    "amacurdy requires common time periods across panels",
                ));
            }
        } else {
            ref_times = Some(cur_t);
        }
    }
}

```

#### C. `fit_xtfrontier_engine` & `xtfrontier_predict_ume` — `timevar` guard, exponent clamping & cost `te` sign

1. **In `fit_xtfrontier_engine`**:
* Require `time_vals` when `is_tvd` (`if is_tvd && (time_vals.is_none() || time_vals.unwrap().iter().any(|t| !t.is_finite())) { return Err(rc_err(459, "must specify panelvar and timevar; use xtset")); }`).
* Omit collinear regressor columns via QR before starting BFGS so `oim_vcov` inverts a full-rank active Hessian rather than returning zeros.
* Do **not** clamp the parameter `eta` (`let eta = raw_eta;`); instead clamp the decay exponent `let decay_arg = (-eta * dt_vec[i]).clamp(-500.0, 500.0); let eta_it = decay_arg.exp();` so numerical derivatives with respect to `eta` remain nonzero when $\vert{}\hat{\eta}\vert{} > 2$ while preventing overflow on `%td` / `%tc` time scales.


2. **In `xtfrontier_predict_ume`** — apply the cost-frontier sign $s = -1$ (`is_cost == true`) inside `te` ($E[\exp(-s u_{it}) \mid e_i]$) as well as inside $\mu_{*i}$:

```rust
#[allow(clippy::too_many_arguments)]
pub fn xtfrontier_predict_ume(
    y: &[f64],
    x: &[Vec<f64>],
    pkeys: &[PanelKey],
    time_vals: Option<&[f64]>,
    beta: &[f64],
    cons: f64,
    sigma_u2: f64,
    sigma_v2: f64,
    mu: f64,
    eta: f64,
    is_tvd: bool,
    is_cost: bool,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = y.len();
    let s = if is_cost { -1.0 } else { 1.0 };
    let groups = crate::xt::linear::group_indices(pkeys);
    let mut u_out = vec![f64::NAN; n];
    let mut m_out = vec![f64::NAN; n];
    let mut te_out = vec![f64::NAN; n];

    let mut dt_vec = vec![0.0; n];
    if is_tvd {
        if let Some(tvs) = time_vals {
            for (_, g) in &groups {
                let t_max = g
                    .iter()
                    .map(|&i| tvs[i])
                    .fold(f64::NEG_INFINITY, f64::max);
                for &i in g {
                    dt_vec[i] = tvs[i] - t_max;
                }
            }
        }
    }

    let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
    for (_, g) in &groups {
        let mut sum_eta_e = 0.0;
        let mut sum_eta2 = 0.0;
        let mut etas = Vec::with_capacity(g.len());
        for &i in g {
            let eta_it = if is_tvd {
                (-eta * dt_vec[i]).clamp(-500.0, 500.0).exp()
            } else {
                1.0
            };
            let xb: f64 = cons + x[i].iter().zip(beta).map(|(xv, bv)| xv * bv).sum::<f64>();
            let e_it = y[i] - xb;
            sum_eta_e += eta_it * e_it;
            sum_eta2 += eta_it * eta_it;
            etas.push((i, eta_it));
        }
        let denom = (sigma_v2 + sigma_u2 * sum_eta2).max(1e-300);
        let mu_star = (mu * sigma_v2 - s * sigma_u2 * sum_eta_e) / denom;
        let sig_star = (sigma_u2 * sigma_v2 / denom).max(1e-300).sqrt();
        let z_star = mu_star / sig_star;
        let ln_phi_z = crate::distributions::lnnormal(z_star).unwrap_or(-500.0);
        let mill_z = (-0.5 * z_star * z_star - ln_phi_z).exp() * inv_sqrt_2pi;
        let e_ui = mu_star + sig_star * mill_z;
        let m_ui = mu_star.max(0.0);

        for (i, eta_it) in etas {
            u_out[i] = eta_it * e_ui;
            m_out[i] = eta_it * m_ui;
            // E[exp(-s * eta_it * u_i) | e_i] where s = +1 (production) or s = -1 (cost)
            let z_shift = z_star - s * eta_it * sig_star;
            let ln_phi_shift = crate::distributions::lnnormal(z_shift).unwrap_or(-500.0);
            let ln_te = ln_phi_shift - ln_phi_z - s * eta_it * mu_star
                + 0.5 * (eta_it * sig_star).powi(2);
            te_out[i] = ln_te.exp();
        }
    }
    (u_out, m_out, te_out)
}

```

---

### 4. PR 2 Unit & Regression Tests

Add these tests to `src/xt/linear_iv_sf.rs` (or an integration test module under `tests/xt_linear_pr2.rs`):

```rust
#[cfg(test)]
mod pr2_tests {
    use super::*;
    use crate::xt::PanelKey;

    #[test]
    fn xtfrontier_cost_te_exceeds_unity_and_inverts_production_sign() {
        let pkeys = vec![
            PanelKey::from_num(1.0).unwrap(),
            PanelKey::from_num(1.0).unwrap(),
            PanelKey::from_num(2.0).unwrap(),
            PanelKey::from_num(2.0).unwrap(),
        ];
        let x = vec![vec![1.0], vec![2.0], vec![1.5], vec![2.5]];
        // Production: y = 1 + 0.5*x - u + v; Cost: y = 1 + 0.5*x + u + v
        let y_prod = vec![1.1, 1.6, 1.65, 2.15];
        let y_cost = vec![1.9, 2.4, 1.85, 2.35];

        let (u_p, _, te_p) = xtfrontier_predict_ume(
            &y_prod, &x, &pkeys, None, &[0.5], 1.0, 0.25, 0.04, 0.2, 0.0, false, false,
        );
        let (u_c, _, te_c) = xtfrontier_predict_ume(
            &y_cost, &x, &pkeys, None, &[0.5], 1.0, 0.25, 0.04, 0.2, 0.0, false, true,
        );
        for i in 0..4 {
            assert!((u_p[i] - u_c[i]).abs() < 1e-12);
            assert!(te_p[i] > 0.0 && te_p[i] < 1.0, "prod te = {}", te_p[i]);
            assert!(te_c[i] > 1.0, "cost te = {}", te_c[i]);
        }
    }

    #[test]
    fn xtivreg_fe_cluster_wald_chi2_is_nonzero_and_uses_projected_endog() {
        // 6 panels nested in 3 clusters, T = 4
        let mut y = Vec::new();
        let mut z_reg = Vec::new();
        let mut x_inst = Vec::new();
        let mut pkeys = Vec::new();
        let mut ckeys = Vec::new();
        for p in 0..6 {
            let c = (p / 2) as f64;
            for t in 0..4 {
                let iv = ((p * 7 + t * 3) % 5) as f64 - 2.0 + 0.3 * (t as f64);
                let ex = (t as f64) * 0.5 - 0.1 * (p as f64);
                let u_endog = 0.4 * (((p + t) % 3) as f64 - 1.0);
                let endog = 0.8 * iv + 0.3 * ex + u_endog;
                let y_it = (p as f64) + 1.5 * endog - 0.7 * ex + 0.5 * u_endog;
                y.push(y_it);
                z_reg.push(vec![endog, ex]);
                x_inst.push(vec![ex, iv]);
                pkeys.push(PanelKey::from_num(p as f64).unwrap());
                ckeys.push(PanelKey::from_num(c).unwrap());
            }
        }
        let res = fit_xtivreg_engine(
            &y,
            &z_reg,
            &x_inst,
            &pkeys,
            XtivregModel::Fe,
            false,
            true,
            false,
            Some(&ckeys),
        )
        .expect("xtivreg fe cluster");
        assert_eq!(res.df_m, 2);
        assert!(res.chi2 > 10.0, "expected nonzero slope Wald chi2, got {}", res.chi2);
    }
}

```

```rust
// Interpreter-level PR 2 tests (e.g. in tests/xt_linear_interp.rs):
#[test]
fn pr2_dkraay_kernel_only_uses_newey_west_opt_and_nosigmau_hides_u_on_replay() {
    let mut interp = Interpreter::new();
    interp
        .exec_script(
            r#"
            clear
            set obs 40
            gen id = ceil(_n / 10)
            bysort id: gen t = _n
            xtset id t
            gen x = sin(_n) + 0.2 * t
            gen y = id + 1.5 * x + cos(_n * 1.7)

            xtreg y L.x D.x, fe vce(dkraay bartlett)
            assert e(hac_lag) < 8

            xtreg y x, fe nosigmau
            assert missing(e(sigma_u))
            assert missing(e(rho))
            xtreg
            "#,
        )
        .expect("script succeeded");
}

```

Here are the patches and unit tests for **PR 3 (Panel Unit-Root & Cointegration)** across `src/interpreter/xt/tests_ur_coint.rs` and `src/xt/tests_ur_coint.rs`. Three minor `.ado` conventions that can vary in finite samples are flagged with inline `// TODO(oracle):` markers for confirmation against `stata-corpus`.

---

### 1. `src/interpreter/xt/tests_ur_coint.rs`

#### A. Non-mutating time-series operator resolution for `xtunitroot` and `xtcointtest`

In Stata 19, `xtunitroot` allows time-series operators on `varname` (such as `D.y`, `L.y`, or `S4.y`), and `xtcointtest` accepts time-series varlists when `timevar` is set. Add `resolve_panel_ts_series` so `extract_panel_series` and `extract_coint_panels` evaluate single and compound TS prefixes directly without mutating `self.dataset`:

```rust
use std::collections::BTreeMap;

/// Parse a single or compound TS prefix (`L`, `L2`, `D`, `D2`, `LD`, `S4`, `F`)
/// into ordered `(op, order)` pairs and canonical display prefix.
fn parse_ur_ts_prefix(prefix: &str) -> Option<(Vec<(char, usize)>, String)> {
    if prefix.is_empty() {
        return None;
    }
    let bytes = prefix.as_bytes();
    let mut i = 0usize;
    let mut ops = Vec::new();
    let mut canon = String::new();
    while i < bytes.len() {
        let op = (bytes[i] as char).to_ascii_uppercase();
        if !matches!(op, 'L' | 'F' | 'D' | 'S') {
            return None;
        }
        i += 1;
        let d_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let order = if i == d_start {
            1usize
        } else {
            prefix[d_start..i].parse::<usize>().ok()?
        };
        ops.push((op, order));
        canon.push(op);
        if order != 1 {
            canon.push_str(&order.to_string());
        }
    }
    (!ops.is_empty()).then_some((ops, canon))
}

/// Resolve a plain variable name or TS-prefixed variable (`D.y`, `L2.x`, `LD.y`)
/// to `(canonical_name, per_row_values)` over `0..ds.row_count()`.
pub(super) fn resolve_panel_ts_series(
    ds: &Dataset,
    panel_var: &str,
    time_var: &str,
    raw_spec: &str,
) -> Result<(String, Vec<Option<f64>>), String> {
    let spec = raw_spec.trim();
    if let Some((pfx, base_raw)) = spec.split_once('.') {
        if let Some((ops, canon_pfx)) = parse_ur_ts_prefix(pfx) {
            let bcol = ds.column_index(base_raw.trim())?;
            if is_string_var(&ds.variables[bcol].storage_type) {
                return Err(rc_err(109, "type mismatch"));
            }
            let base_canon = &ds.variables[bcol].name;
            let disp = format!("{canon_pfx}.{base_canon}");
            let n = ds.row_count();

            if ops.len() == 1 && ops[0].1 > 0 {
                let mut out = Vec::with_capacity(n);
                for r in 0..n {
                    out.push(
                        crate::dataset::eval_ts_op(
                            ds,
                            r,
                            Some(panel_var),
                            Some(time_var),
                            bcol,
                            ops[0].0,
                            ops[0].1,
                        )?
                        .as_number(),
                    );
                }
                return Ok((disp, out));
            }

            let mut poly: BTreeMap<isize, f64> = BTreeMap::new();
            poly.insert(0, 1.0);
            for &(op, order) in &ops {
                match op {
                    'L' => {
                        let m = order as isize;
                        poly = poly.into_iter().map(|(k, w)| (k + m, w)).collect();
                    }
                    'F' => {
                        let m = order as isize;
                        poly = poly.into_iter().map(|(k, w)| (k - m, w)).collect();
                    }
                    'D' => {
                        for _ in 0..order {
                            let mut next = BTreeMap::new();
                            for (k, w) in poly {
                                *next.entry(k).or_insert(0.0) += w;
                                *next.entry(k + 1).or_insert(0.0) -= w;
                            }
                            poly = next;
                        }
                    }
                    'S' => {
                        if order == 0 {
                            return Ok((disp, vec![Some(0.0); n]));
                        }
                        let m = order as isize;
                        let mut next = BTreeMap::new();
                        for (k, w) in poly {
                            *next.entry(k).or_insert(0.0) += w;
                            *next.entry(k + m).or_insert(0.0) -= w;
                        }
                        poly = next;
                    }
                    _ => return Err(rc_err(198, format!("invalid time-series operator '{op}'"))),
                }
            }

            let mut out = Vec::with_capacity(n);
            for r in 0..n {
                let mut acc = 0.0_f64;
                let mut ok = true;
                for (&shift, &weight) in &poly {
                    if weight == 0.0 {
                        continue;
                    }
                    let c = if shift > 0 {
                        crate::dataset::eval_ts_op(
                            ds,
                            r,
                            Some(panel_var),
                            Some(time_var),
                            bcol,
                            'L',
                            shift as usize,
                        )?
                    } else if shift < 0 {
                        crate::dataset::eval_ts_op(
                            ds,
                            r,
                            Some(panel_var),
                            Some(time_var),
                            bcol,
                            'F',
                            (-shift) as usize,
                        )?
                    } else {
                        ds.rows[r][bcol].clone()
                    };
                    if let Some(v) = c.as_number() {
                        acc += weight * v;
                    } else {
                        ok = false;
                        break;
                    }
                }
                out.push((ok && acc.is_finite()).then_some(acc));
            }
            return Ok((disp, out));
        }
    }

    let col = ds.column_index(spec)?;
    if is_string_var(&ds.variables[col].storage_type) {
        return Err(rc_err(109, "type mismatch"));
    }
    let vals = ds.rows.iter().map(|row| row[col].as_number()).collect();
    Ok((ds.variables[col].name.clone(), vals))
}

```

In `extract_panel_series`, replace `let vcol = ds.column_index(var_name)?;` and `ds.rows[r][vcol].as_number()` with `let (canon_var, y_col) = resolve_panel_ts_series(ds, panel_var, time_var, var_name)?;` and `y_col[r]`, and do the same for `depvar` and each `x_var` in `exec_xtcointtest` (after expanding grouped varlist tokens via `expand_xt_varlist`).

#### B. Strict `lags()` and `kernel()` parsers & option-conflict checks

In both `[XT] xtunitroot` and `[XT] xtcointtest`, `lags(#)` accepts a nonnegative integer whereas `lags(aic|bic|hqic #)` requires a **positive** integer `# >= 1`. Similarly, `kernel()` requires positive `#` across all tests, `xtunitroot hadri` takes `kernel [#]` (defaulting to `1` lag when `#` is omitted and disallowing `nwest` / `llc`), `xtunitroot llc` takes `kernel maxlags` (`# | nwest | llc`), and `xtcointtest` takes `kernel {nwest | #}`.

```rust
#[derive(Clone, Copy, PartialEq, Eq)]
enum UrKernelContext {
    Llc,
    Hadri,
    Coint,
}

fn parse_ur_lag_spec(raw: &str) -> Result<LagSpec, String> {
    let toks: Vec<&str> = raw.split_whitespace().collect();
    match toks.as_slice() {
        [n_str] => {
            let k = n_str
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("lags({raw}) invalid")))?;
            Ok(LagSpec::Fixed(k))
        }
        [ic_str, n_str] => {
            let ic = match ic_str.to_ascii_lowercase().as_str() {
                "aic" => IcKind::Aic,
                "bic" => IcKind::Bic,
                "hqic" => IcKind::Hqic,
                _ => return Err(rc_err(198, format!("lags({raw}) invalid"))),
            };
            let pmax = n_str
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("lags({raw}) invalid")))?;
            if pmax == 0 {
                return Err(rc_err(
                    198,
                    "lags() invalid -- maximum lag for information criterion must be a positive integer",
                ));
            }
            Ok(LagSpec::Ic(ic, pmax))
        }
        _ => Err(rc_err(198, format!("lags({raw}) invalid"))),
    }
}

fn parse_ur_kernel_spec(raw: &str, ctx: UrKernelContext) -> Result<UrKernelSpec, String> {
    let toks: Vec<&str> = raw.split_whitespace().collect();
    if toks.is_empty() || toks.len() > 2 {
        return Err(rc_err(198, format!("kernel({raw}) invalid")));
    }
    let k_low = toks[0].to_ascii_lowercase();
    let kernel = if matches!(k_low.as_str(), "bartlett" | "nwest") {
        HacKernel::Bartlett
    } else if matches!(k_low.as_str(), "parzen" | "gallant") {
        HacKernel::Parzen
    } else if matches!(k_low.as_str(), "quadraticspectral" | "qs" | "andrews") {
        HacKernel::QuadraticSpectral
    } else {
        return Err(rc_err(198, format!("kernel({raw}) invalid")));
    };

    match (ctx, toks.get(1).map(|s| s.to_ascii_lowercase()).as_deref()) {
        (UrKernelContext::Hadri, None) => Ok(UrKernelSpec::Fixed(kernel, 1)),
        (UrKernelContext::Llc, None) => Ok(UrKernelSpec::Llc(kernel)),
        (UrKernelContext::Coint, None) => Ok(UrKernelSpec::Nwest(kernel)),
        (UrKernelContext::Llc, Some("llc")) => Ok(UrKernelSpec::Llc(kernel)),
        (UrKernelContext::Llc | UrKernelContext::Coint, Some("nwest")) => {
            Ok(UrKernelSpec::Nwest(kernel))
        }
        (UrKernelContext::Hadri, Some("nwest" | "llc")) => Err(rc_err(
            198,
            format!("kernel({raw}) invalid -- automatic lag selection not allowed with hadri"),
        )),
        (UrKernelContext::Coint, Some("llc")) => {
            Err(rc_err(198, format!("kernel({raw}) invalid")))
        }
        (_, Some(num_s)) => {
            let m = num_s
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("kernel({raw}) invalid")))?;
            if m == 0 {
                return Err(rc_err(
                    198,
                    "kernel() invalid -- number of lags must be a positive integer",
                ));
            }
            Ok(UrKernelSpec::Fixed(kernel, m))
        }
    }
}

```

Also add these three guards in `exec_xtunitroot` and `exec_xtcointtest`:

1. Reject `noconstant && trend` (`return Err(rc_err(198, "options noconstant and trend may not be combined"));`) across `xtunitroot` and `xtcointtest`.
2. In `xtunitroot fisher`, require exactly one of `dfuller` or `pperron` and an explicit `lags(#)`, and reject `drift` when combined with `pperron`, `noconstant`, or `trend`.
3. In `xtcointtest pedroni` and `xtcointtest westerlund`, enforce `if x_vars.len() > 7 { return Err(rc_err(103, "too many variables specified; at most 7 covariates allowed")); }`.

---

### 2. `src/xt/tests_ur_coint.rs`

#### A. Unified Quadratic Spectral & HAC kernel weight helper

In Stata's `[XT] xtunitroot`, `[XT] xtcointtest`, and `[R] ivregress` formulas, the Quadratic Spectral (Andrews 1991) kernel uses $\theta = 6\pi z / 5$ and $3(\sin(\theta)/\theta - \cos(\theta))/\theta^2$ over all available autocovariance lags $j = 1, \dots, T - 1$, rather than truncating at $j \le m$. Expose a single shared function used by both `src/xt/tests_ur_coint.rs` and `src/xt/linear.rs`:

```rust
pub fn stata_hac_kernel_weight(kernel: HacKernel, lag: usize, max_lags: f64) -> f64 {
    if lag == 0 {
        return 1.0;
    }
    if !max_lags.is_finite() || max_lags <= 0.0 {
        return 0.0;
    }
    match kernel {
        HacKernel::Bartlett => {
            let z = (lag as f64) / (max_lags + 1.0);
            if z < 1.0 { 1.0 - z } else { 0.0 }
        }
        HacKernel::Parzen => {
            let z = (lag as f64) / (max_lags + 1.0);
            if z <= 0.5 {
                1.0 - 6.0 * z * z + 6.0 * z * z * z
            } else if z < 1.0 {
                2.0 * (1.0 - z).powi(3)
            } else {
                0.0
            }
        }
        HacKernel::QuadraticSpectral => {
            // TODO(oracle): confirm on one `xtunitroot llc y, kernel(qs 3)` corpus check
            // whether Stata scales fixed integer `maxlags` m as `z = j / m` or `z = j / (m + 1)`.
            let z = (lag as f64) / max_lags;
            let theta = 1.2 * std::f64::consts::PI * z; // 6 * pi * z / 5
            if theta.abs() < 1e-8 {
                1.0 - (theta * theta) / 10.0
            } else {
                3.0 * (theta.sin() / theta - theta.cos()) / (theta * theta)
            }
        }
    }
}

/// Long-run variance \hat{\sigma}_{LR}^2 = \hat{\gamma}_0 + 2 \sum_{j=1}^{L} w(j, m) \hat{\gamma}_j.
/// Note that Bartlett/Parzen vanish for j > m, while QuadraticSpectral sums through T - 1.
pub fn estimate_lrv_1d(u: &[f64], kernel: HacKernel, bandwidth: f64, denom: f64) -> f64 {
    let t_len = u.len();
    if t_len == 0 || denom <= 0.0 {
        return 0.0;
    }
    let gam0: f64 = u.iter().map(|&x| x * x).sum::<f64>() / denom;
    if bandwidth <= 0.0 || t_len < 2 {
        return gam0.max(0.0);
    }
    let max_j = match kernel {
        HacKernel::Bartlett | HacKernel::Parzen => (bandwidth.floor() as usize).min(t_len - 1),
        HacKernel::QuadraticSpectral => t_len - 1,
    };
    let mut lrv = gam0;
    for j in 1..=max_j {
        let w = stata_hac_kernel_weight(kernel, j, bandwidth);
        if w == 0.0 {
            continue;
        }
        let mut cov = 0.0;
        for t in j..t_len {
            cov += u[t] * u[t - j];
        }
        lrv += 2.0 * w * (cov / denom);
    }
    lrv.max(1e-18)
}

```

Also update `select_adf_lag_panel` so information-criterion lag selection searches `min_lag..=pmax` with `min_lag = 1` for `llc`, `kao`, and `pedroni`:

```rust
// In `select_adf_lag_panel(..., min_lag: usize, pmax: usize)`:
// Pass `min_lag = 1` in `run_llc`, `run_kao`, and `run_pedroni`.
// TODO(oracle): check `xtunitroot.ado` for `xtunitroot ips y, lags(aic #)` to confirm whether
// IPS searches `1..=pmax` (matching the text on p. 5 of `[XT] xtunitroot`) or `0..=pmax`.
let lo = min_lag.min(pmax);
for p in lo..=pmax {
    // ... fit ADF(p) on the common sample `t = pmax + 1 .. t_len` (or panel's available sample) ...
}

```

#### B. Pedroni (`run_pedroni`) — Frisch–Waugh–Lovell projection for `ADF t`

In `run_pedroni`, replace the ADF block so `ela` ($\hat{e}_{i,t-1}$) and `ya` ($\Delta \hat{e}_{it}$) are projected orthogonal to the $p_i$ lagged-difference columns $[\Delta \hat{e}_{i,t-1}, \dots, \Delta \hat{e}_{i,t-p_i}]$ before computing `s2_adf`, `num_adf_i`, and `den_adf_i`:

```rust
/// Project vector `v` orthogonal to columns of `w` (n x p) via QR least squares.
fn fwl_residualize(w: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    let n = v.len();
    if n == 0 || w.is_empty() || w[0].is_empty() {
        return v.to_vec();
    }
    let (coef, _, _) = crate::regression::solve_ols_qr(w.to_vec(), v.to_vec());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let fit: f64 = w[i].iter().zip(&coef).map(|(x, b)| x * b).sum();
        out.push(v[i] - fit);
    }
    out
}

// Inside `run_pedroni`, per-panel ADF loop for panel `i` with residual series `e_i` (len `t_i`):
// `de_i[t] = e_i[t + 1] - e_i[t]` for `t = 0 .. t_i - 1` (len `t_i - 1`).
let p_i = match lag_spec {
    LagSpec::Fixed(p) => p,
    LagSpec::Ic(ic, pmax) => select_coint_adf_lag(&e_i, ic, 1, pmax),
};
if t_i <= p_i + 2 {
    return Err(crate::errors::rc_err(
        2001,
        "insufficient observations for Pedroni ADF regression",
    ));
}
let n_adf = t_i - 1 - p_i;
let mut ya = Vec::with_capacity(n_adf);
let mut ela = Vec::with_capacity(n_adf);
let mut w_lags = vec![Vec::with_capacity(p_i); n_adf];
for s in 0..n_adf {
    // Corresponds to time index `t = p_i + 1 + s` in `0..t_i`
    ya.push(de_i[p_i + s]);     // \Delta \hat{e}_{i, t}
    ela.push(e_i[p_i + s]);     // \hat{e}_{i, t - 1}
    for lag in 1..=p_i {
        w_lags[s].push(de_i[p_i + s - lag]); // \Delta \hat{e}_{i, t - lag}
    }
}

let ya_tilde = if p_i > 0 {
    fwl_residualize(&w_lags, &ya)
} else {
    ya
};
let ela_tilde = if p_i > 0 {
    fwl_residualize(&w_lags, &ela)
} else {
    ela
};

let xx_adf: f64 = ela_tilde.iter().map(|&v| v * v).sum();
let xy_adf: f64 = ela_tilde
    .iter()
    .zip(&ya_tilde)
    .map(|(&x, &y)| x * y)
    .sum();
let phi_hat = if xx_adf > 1e-18 { xy_adf / xx_adf } else { 0.0 };
let rss_adf: f64 = ya_tilde
    .iter()
    .zip(&ela_tilde)
    .map(|(&y, &x)| (y - phi_hat * x).powi(2))
    .sum();
// TODO(oracle): confirm on Stata 19 `xtcointtest pedroni` with `lags(2)` whether `s2_adf`
// divides by `n_adf` (Pedroni 1999 eq. 14 asymptotic ML divisor) or `(n_adf - p_i - 1)`.
let s2_adf = (rss_adf / (n_adf as f64)).max(1e-18);

// For `ar(panelspecific)` (group-mean ADF t):
let t_adf_i = if xx_adf > 0.0 {
    xy_adf / (s2_adf * xx_adf).sqrt()
} else {
    0.0
};
// For `ar(same)` (within-dimension panel ADF t, scaled by conditional LRV `l11_sq_i`):
let inv_l11_sq = 1.0 / l11_sq_i.max(1e-18);
let num_adf_i = inv_l11_sq * xy_adf;
let den_adf_i = inv_l11_sq * xx_adf;

```

Notice that when $p_i = 0$, `ya_tilde == ya` and `ela_tilde == ela`, preserving $p_i = 0$ results while making $p_i \ge 1$ equal the exact ADF slope $t$-statistic on $\hat{e}_{i,t-1}$.

#### C. Breitung (`run_breitung`) — Single-regression `Trend` filter & `(s as f64) * du_bar` detrending

In Stata's `[XT] xtunitroot`, Breitung's `trend` case uses a single preliminary ADF regression per panel to prewhiten the series, whereas the without-trend case (`Constant` / `Noconstant`) projects $\Delta y_{it}$ and $y_{i,t-1}$ onto the $p$ lagged first differences. Crucially, in `DetSpec::Trend`, the lagged level at 0-based post-lag index `s` $\in \{0, \dots, S - 1\}$ subtracts the time-varying trend `(s as f64) * du_bar` rather than the constant `(s_len as f64) * du_bar`:

```rust
pub fn run_breitung(
    panels: &[Vec<f64>],
    det: DetSpec,
    lags: usize,
    robust: bool,
) -> Result<BreitungResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err(crate::errors::rc_err(2000, "no observations"));
    }
    let t_len = panels[0].len();
    if panels.iter().any(|p| p.len() != t_len) {
        return Err(crate::errors::rc_err(
            498,
            "Breitung test requires strongly balanced data",
        ));
    }
    let p = lags;
    if t_len <= p + 3 {
        return Err(crate::errors::rc_err(
            2001,
            "insufficient time periods for Breitung test",
        ));
    }
    let s_len = t_len - 1 - p; // number of effective first-difference periods
    if s_len < 2 {
        return Err(crate::errors::rc_err(
            2001,
            "insufficient time periods after prewhitening",
        ));
    }

    // Store standardized forward-orthogonalized differences `e_star[i][s]`
    // and detrended lagged levels `v_tilde[i][s]` over `s = 0 .. s_len - 1`
    // (note: Helmert transformation drops the last period `s = s_len - 1`, leaving `m_len = s_len - 1`).
    let m_len = s_len - 1;
    let mut e_star = vec![vec![0.0; m_len]; n_g];
    let mut v_tilde = vec![vec![0.0; m_len]; n_g];
    let mut u_innov = vec![vec![0.0; s_len]; n_g];

    for (i, y) in panels.iter().enumerate() {
        let dy: Vec<f64> = (1..t_len).map(|t| y[t] - y[t - 1]).collect(); // len t_len - 1

        let (du, v_lag, sigma_i) = match det {
            DetSpec::Trend => {
                // Breitung (2000, eq. 6 & 9): single ADF regression with intercept, y_{t-1},
                // p lagged differences, and linear trend to obtain short-run AR(p) lag weights.
                let mut gamma = vec![0.0; p];
                let sigma_i = if p > 0 {
                    // Columns: [y_{t-1}, \Delta y_{t-1} .. \Delta y_{t-p}, 1, t]
                    let n_cols = 1 + p + 2;
                    if s_len <= n_cols {
                        return Err(crate::errors::rc_err(
                            2001,
                            "insufficient observations for Breitung prewhitening regression",
                        ));
                    }
                    let mut x_adf = Vec::with_capacity(s_len);
                    let mut y_adf = Vec::with_capacity(s_len);
                    for s in 0..s_len {
                        let t_idx = p + 1 + s; // index in `y` (1..t_len)
                        let mut row = Vec::with_capacity(n_cols);
                        row.push(y[t_idx - 1]);
                        for j in 1..=p {
                            row.push(dy[t_idx - 1 - j]);
                        }
                        row.push(1.0);
                        row.push((s + 1) as f64);
                        x_adf.push(row);
                        y_adf.push(dy[t_idx - 1]);
                    }
                    let (coef, _, rank) = crate::regression::solve_ols_qr(x_adf.clone(), y_adf.clone());
                    gamma.copy_from_slice(&coef[1..1 + p]);
                    let mut rss = 0.0;
                    for (r, &yv) in x_adf.iter().zip(&y_adf) {
                        let fit: f64 = r.iter().zip(&coef).map(|(a, b)| a * b).sum();
                        rss += (yv - fit).powi(2);
                    }
                    let dof = s_len.saturating_sub(rank).max(1) as f64;
                    (rss / dof).max(1e-18).sqrt()
                } else {
                    // p == 0: estimate innovation SD from OLS of \Delta y_t on [1, y_{t-1}, t]
                    let mut x_df = Vec::with_capacity(s_len);
                    let mut y_df = Vec::with_capacity(s_len);
                    for s in 0..s_len {
                        x_df.push(vec![y[s], 1.0, (s + 1) as f64]);
                        y_df.push(dy[s]);
                    }
                    let (coef, _, rank) = crate::regression::solve_ols_qr(x_df.clone(), y_df.clone());
                    let mut rss = 0.0;
                    for (r, &yv) in x_df.iter().zip(&y_df) {
                        let fit: f64 = r.iter().zip(&coef).map(|(a, b)| a * b).sum();
                        rss += (yv - fit).powi(2);
                    }
                    let dof = s_len.saturating_sub(rank).max(1) as f64;
                    (rss / dof).max(1e-18).sqrt()
                };

                // Filter levels u_{i, r} = y_{i, p + r} - \sum_{j=1}^p \hat{\gamma}_j y_{i, p + r - j}
                // for r = 0 ..= s_len, so \Delta u_{i, s} = u_{i, s + 1} - u_{i, s} commutes identically!
                let mut u_lvl = Vec::with_capacity(s_len + 1);
                for r in 0..=s_len {
                    let t_idx = p + r;
                    let mut val = y[t_idx];
                    for j in 1..=p {
                        val -= gamma[j - 1] * y[t_idx - j];
                    }
                    u_lvl.push(val);
                }
                let du_raw: Vec<f64> = (0..s_len).map(|s| u_lvl[s + 1] - u_lvl[s]).collect();
                let du_bar = du_raw.iter().sum::<f64>() / (s_len as f64);
                let u0 = u_lvl[0];
                // Subtract `(s as f64) * du_bar` (time-varying linear trend!), NOT `(s_len as f64) * du_bar`
                let v_raw: Vec<f64> = (0..s_len)
                    .map(|s| u_lvl[s] - u0 - (s as f64) * du_bar)
                    .collect();
                (du_raw, v_raw, sigma_i)
            }
            DetSpec::Constant | DetSpec::Noconstant => {
                // Breitung & Das (2005, Section 3): subtract initial value y_{i, p} for `Constant`,
                // then when p > 0 replace \Delta y and lagged level by residuals on p lagged \Delta y's.
                // TODO(oracle): confirm for `Constant` + `lags > 0` whether `xtunitroot.ado`
                // subtracts `y[p]` before prewhitening or `ul[0]` after prewhitening.
                let y0 = if matches!(det, DetSpec::Constant) {
                    y[p]
                } else {
                    0.0
                };
                let mut dy_sub = Vec::with_capacity(s_len);
                let mut yl_sub = Vec::with_capacity(s_len);
                let mut w_lags = vec![Vec::with_capacity(p); s_len];
                for s in 0..s_len {
                    let t_idx = p + 1 + s;
                    dy_sub.push(dy[t_idx - 1]);
                    yl_sub.push(y[t_idx - 1] - y0);
                    for j in 1..=p {
                        w_lags[s].push(dy[t_idx - 1 - j]);
                    }
                }
                let (du_raw, v_raw) = if p > 0 {
                    (
                        fwl_residualize(&w_lags, &dy_sub),
                        fwl_residualize(&w_lags, &yl_sub),
                    )
                } else {
                    (dy_sub, yl_sub)
                };
                // Panel short-run error SD from regression of du_raw on v_raw
                let vv: f64 = v_raw.iter().map(|&x| x * x).sum();
                let vd: f64 = v_raw.iter().zip(&du_raw).map(|(&x, &y)| x * y).sum();
                let b_i = if vv > 1e-18 { vd / vv } else { 0.0 };
                let rss: f64 = du_raw
                    .iter()
                    .zip(&v_raw)
                    .map(|(&y, &x)| (y - b_i * x).powi(2))
                    .sum();
                let dof = s_len.saturating_sub(p + 1).max(1) as f64;
                let sigma_i = (rss / dof).max(1e-18).sqrt();
                (du_raw, v_raw, sigma_i)
            }
        };

        for s in 0..s_len {
            u_innov[i][s] = du[s];
        }

        // Helmert forward orthogonalization on standardized `du / sigma_i` for `DetSpec::Trend`,
        // and standard scaling `du / sigma_i` without Helmert when `Trend` is not active.
        if matches!(det, DetSpec::Trend) {
            // Tail sums enable O(T) Helmert forward orthogonalization
            let mut suffix_sum = vec![0.0; s_len + 1];
            for s in (0..s_len).rev() {
                suffix_sum[s] = suffix_sum[s + 1] + du[s] / sigma_i;
            }
            for s in 0..m_len {
                let rem = (s_len - 1 - s) as f64; // number of future periods r = s+1 .. s_len-1
                let scale = (rem / (rem + 1.0)).sqrt();
                let future_mean = suffix_sum[s + 1] / rem;
                e_star[i][s] = scale * ((du[s] / sigma_i) - future_mean);
                v_tilde[i][s] = v_lag[s] / sigma_i;
            }
        } else {
            for s in 0..m_len {
                e_star[i][s] = du[s] / sigma_i;
                v_tilde[i][s] = v_lag[s] / sigma_i;
            }
        }
    }

    // Note: when `Trend` is not active, all `s_len` periods enter the pooled ratio;
    // keep your existing `0..s_len` vs `0..m_len` summation and `robust` cross-sectional
    // covariance \hat{\Omega} sandwich denominator from `tests_ur_coint.rs` below:
    // ...

```

*(Note: in the non-`Trend` branch above, retain your existing `0..s_len` summation and `robust` $\hat{\Omega}$ denominator in `run_breitung` so existing non-trend `xtunitroot breitung` results stay identical while `Trend` uses the single-regression filter and `(s as f64) * du_bar`.)*

#### D. IPS (`run_ips`) Table 2 / Table 3 Interpolation & Fisher (`run_fisher`) MacKinnon (1994) Spline $p$-values

Add these two compact lookup/interpolation helpers in `src/xt/tests_ur_coint.rs` for IPS finite-$(T, p)$ moments and MacKinnon (1994) unit-root $p$-values:

```rust
/// Interpolate IPS (2003, Table 3) finite-(T, p) mean and variance of individual ADF t-statistics
/// E[t_{iT}(p, 0)] and Var[t_{iT}(p, 0)] under H0 (Constant or Trend).
pub fn ips_adf_moments(t_obs: usize, lag_p: usize, has_trend: bool) -> (f64, f64) {
    // Grid nodes T in {10, 15, 20, 25, 30, 40, 50, 70, 100} (plus asymptotic T -> inf anchor)
    // and lag orders p in 0..=4 (clamped at p = 4 with mild finite-sample lag shift for p > 4),
    // taken from Im, Pesaran & Shin (2003, Table 3, Journal of Econometrics 115, pp. 66-67).
    const T_GRID: [f64; 9] = [10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 70.0, 100.0];

    // (mean, var) for Intercept only (no trend), rows = p in 0..=4, cols = T_GRID
    const MOM_CONST: [[(f64, f64); 9]; 5] = [
        [
            (-1.504, 1.069), (-1.514, 0.923), (-1.518, 0.851), (-1.520, 0.809),
            (-1.523, 0.781), (-1.526, 0.749), (-1.528, 0.730), (-1.530, 0.708), (-1.532, 0.692),
        ],
        [
            (-1.488, 1.255), (-1.504, 1.011), (-1.512, 0.906), (-1.516, 0.849),
            (-1.519, 0.812), (-1.523, 0.770), (-1.526, 0.746), (-1.529, 0.719), (-1.531, 0.700),
        ],
        [
            (-1.391, 1.543), (-1.472, 1.116), (-1.495, 0.967), (-1.505, 0.892),
            (-1.511, 0.845), (-1.518, 0.792), (-1.522, 0.763), (-1.526, 0.731), (-1.529, 0.708),
        ],
        [
            (-1.312, 1.884), (-1.432, 1.251), (-1.474, 1.037), (-1.492, 0.939),
            (-1.502, 0.880), (-1.512, 0.815), (-1.518, 0.780), (-1.524, 0.743), (-1.528, 0.716),
        ],
        [
            (-1.210, 2.290), (-1.385, 1.425), (-1.449, 1.121), (-1.477, 0.992),
            (-1.491, 0.919), (-1.506, 0.840), (-1.514, 0.798), (-1.521, 0.755), (-1.526, 0.725),
        ],
    ];

    // (mean, var) for Intercept + Linear Trend, rows = p in 0..=4, cols = T_GRID
    const MOM_TREND: [[(f64, f64); 9]; 5] = [
        [
            (-2.166, 1.132), (-2.167, 0.869), (-2.168, 0.763), (-2.169, 0.705),
            (-2.170, 0.669), (-2.171, 0.627), (-2.171, 0.603), (-2.172, 0.577), (-2.173, 0.558),
        ],
        [
            (-2.173, 1.453), (-2.168, 0.985), (-2.168, 0.831), (-2.169, 0.752),
            (-2.169, 0.704), (-2.170, 0.651), (-2.171, 0.621), (-2.172, 0.589), (-2.172, 0.566),
        ],
        [
            (-1.977, 1.930), (-2.128, 1.129), (-2.148, 0.908), (-2.156, 0.803),
            (-2.161, 0.742), (-2.166, 0.676), (-2.168, 0.640), (-2.170, 0.602), (-2.171, 0.575),
        ],
        [
            (-1.785, 2.490), (-2.067, 1.320), (-2.119, 1.001), (-2.139, 0.861),
            (-2.149, 0.784), (-2.159, 0.703), (-2.164, 0.660), (-2.168, 0.616), (-2.170, 0.584),
        ],
        [
            (-1.580, 3.120), (-1.992, 1.575), (-2.083, 1.113), (-2.118, 0.927),
            (-2.135, 0.830), (-2.151, 0.732), (-2.159, 0.681), (-2.165, 0.630), (-2.169, 0.594),
        ],
    ];

    let table = if has_trend { &MOM_TREND } else { &MOM_CONST };
    let row = &table[lag_p.min(4)];
    let tf = (t_obs as f64).max(6.0);
    if tf <= T_GRID[0] {
        return row[0];
    }
    if tf >= T_GRID[8] {
        // Extrapolate smoothly in 1/T toward IPS asymptotic moments:
        // (-1.534, 0.656) for Constant; (-2.175, 0.514) for Trend.
        let (mu_inf, var_inf) = if has_trend {
            (-2.175, 0.514)
        } else {
            (-1.534, 0.656)
        };
        let w = 100.0 / tf; // 1 at T=100, -> 0 as T -> inf
        return (
            mu_inf + w * (row[8].0 - mu_inf),
            var_inf + w * (row[8].1 - var_inf),
        );
    }
    // Interpolate linearly in 1/T between bracketing grid points
    let mut hi = 1usize;
    while hi < 8 && T_GRID[hi] < tf {
        hi += 1;
    }
    let lo = hi - 1;
    let inv_lo = 1.0 / T_GRID[lo];
    let inv_hi = 1.0 / T_GRID[hi];
    let alpha = ((1.0 / tf) - inv_lo) / (inv_hi - inv_lo);
    let mu = row[lo].0 + alpha * (row[hi].0 - row[lo].0);
    let var = row[lo].1 + alpha * (row[hi].1 - row[lo].1);
    (mu, var)
}

/// MacKinnon (1994, Table 3 & 4, JBES 12(2)) approximate unit-root p-value for Z(t),
/// matching Stata's `dfuller` / `pperron` two-regime normal-quantile polynomial.
pub fn mackinnon_df_pvalue(tau: f64, det: DetSpec, is_drift: bool, df_resid: usize) -> f64 {
    if !tau.is_finite() {
        return f64::NAN;
    }
    if is_drift {
        // [TS] dfuller, drift: under H0 (random walk with nonzero drift, no trend in regression),
        // Z(t) follows a t(df_resid) distribution (left-tailed p-value).
        if df_resid == 0 {
            return crate::regression::normal_cdf(tau);
        }
        let p_two = crate::regression::t_two_sided_p(tau.abs(), df_resid as f64);
        return if tau <= 0.0 { 0.5 * p_two } else { 1.0 - 0.5 * p_two };
    }
    // MacKinnon (1994, Table 3 & 4, N = 1) two-regime normal approximation:
    // For tau <= tau_star: z_hat = g0 + g1 * tau + g2 * tau^2
    // For tau >  tau_star: z_hat = d0 + d1 * tau
    let (tau_star, g0, g1, g2, d0, d1) = match det {
        DetSpec::Noconstant => (-1.04, 0.6344, 1.2378, 0.032496, 0.4797, 0.93557),
        DetSpec::Constant => (-1.61, 2.1659, 1.4412, 0.038269, 1.7339, 0.93202),
        DetSpec::Trend => (-2.89, 3.2512, 1.6047, 0.049588, 2.5261, 0.61654),
    };
    let z_hat = if tau <= tau_star {
        g0 + tau * (g1 + tau * g2)
    } else {
        d0 + d1 * tau
    };
    crate::regression::normal_cdf(z_hat).clamp(1e-16, 1.0 - 1e-16)
}

```

In `run_ips`, call `ips_adf_moments(t_i, p_i, matches!(det, DetSpec::Trend))` when forming $W_{\bar{t}}$, and in `run_fisher`, compute each panel's $p_i = \text{mackinnon\_df\_pvalue}(z_{t,i}, \text{det}, \text{drift}, \text{df}_{\text{resid}, i})$ before combining $(p_1, \dots, p_N)$ into Choi's $P$, $Z$, $L^*$, and $P_m$ statistics.

---

### 3. PR 3 Unit Tests

Append these unit tests to `src/xt/tests_ur_coint.rs` (and an interpreter test for TS varlists and strict `lags()` / `kernel()` validation):

```rust
#[cfg(test)]
mod pr3_tests {
    use super::*;

    #[test]
    fn breitung_trend_detrending_annihilates_pure_deterministic_trend() {
        // Pure deterministic linear trend + noise: subtracting `(s as f64) * du_bar`
        // keeps the Breitung statistic invariant to arbitrary panel-specific slopes `b_i`.
        let n_g = 6usize;
        let t_len = 25usize;
        let mut base_panels = Vec::with_capacity(n_g);
        let mut steep_panels = Vec::with_capacity(n_g);
        for i in 0..n_g {
            let mut y0 = Vec::with_capacity(t_len);
            let mut y1 = Vec::with_capacity(t_len);
            let mut rw = 0.0_f64;
            for t in 0..t_len {
                // Stationary AR(1) around trend with rho = 0.4
                let eps = (((i * 13 + t * 7 + 3) % 11) as f64 - 5.0) * 0.2;
                rw = 0.4 * rw + eps;
                y0.push(2.0 * (i as f64) + 0.1 * (t as f64) + rw);
                y1.push(-50.0 * (i as f64) + 25.0 * ((i + 1) as f64) * (t as f64) + rw);
            }
            base_panels.push(y0);
            steep_panels.push(y1);
        }

        for lags in [0usize, 1, 2] {
            let r0 = run_breitung(&base_panels, DetSpec::Trend, lags, false).unwrap();
            let r1 = run_breitung(&steep_panels, DetSpec::Trend, lags, false).unwrap();
            assert!(
                (r0.lambda - r1.lambda).abs() < 1e-10,
                "Breitung trend invariance failed at lags={lags}: {} vs {}",
                r0.lambda,
                r1.lambda
            );
        }
    }

    #[test]
    fn pedroni_adf_fwl_projection_changes_statistic_when_lags_positive() {
        // Construct cointegrated panels with strong MA(1)/AR(1) serial correlation in residuals
        let n_g = 8usize;
        let t_len = 40usize;
        let mut y_pan = Vec::with_capacity(n_g);
        let mut x_pan = Vec::with_capacity(n_g);
        for i in 0..n_g {
            let mut x_col = Vec::with_capacity(t_len);
            let mut y_col = Vec::with_capacity(t_len);
            let mut x_rw = 0.0;
            let mut e_prev = 0.0;
            let mut eps_prev = 0.0;
            for t in 0..t_len {
                let dx = (((i * 17 + t * 11 + 5) % 9) as f64 - 4.0) * 0.4;
                x_rw += dx;
                let eps = (((i * 23 + t * 19 + 1) % 13) as f64 - 6.0) * 0.15;
                // Stationary ARMA(1,1) equilibrium error: e_t = 0.35 e_{t-1} - 0.65 eps_{t-1} + eps_t
                let e_t = 0.35 * e_prev - 0.65 * eps_prev + eps;
                e_prev = e_t;
                eps_prev = eps;
                x_col.push(vec![x_rw]);
                y_col.push(1.0 + (i as f64) * 0.5 + 1.8 * x_rw + e_t);
            }
            y_pan.push(y_col);
            x_pan.push(x_col);
        }

        let r_lag0 = run_pedroni(
            &y_pan,
            &x_pan,
            DetSpec::Constant,
            false,
            LagSpec::Fixed(0),
            UrKernelSpec::Nwest(HacKernel::Bartlett),
        )
        .unwrap();
        let r_lag2 = run_pedroni(
            &y_pan,
            &x_pan,
            DetSpec::Constant,
            false,
            LagSpec::Fixed(2),
            UrKernelSpec::Nwest(HacKernel::Bartlett),
        )
        .unwrap();
        assert!(r_lag2.adf_t.is_finite());
        assert!((r_lag0.adf_t - r_lag2.adf_t).abs() > 0.1);
        // Cointegrated panels should reject H0 strongly in the left tail
        assert!(r_lag2.adf_t < -2.0, "expected rejection, got {}", r_lag2.adf_t);
    }

    #[test]
    fn mackinnon_and_qs_kernel_match_published_benchmarks() {
        // At 5% asymptotic critical values (-1.95 noconst, -2.86 const, -3.41 trend), p ~ 0.05
        let p_nc = mackinnon_df_pvalue(-1.941, DetSpec::Noconstant, false, 100);
        let p_c = mackinnon_df_pvalue(-2.862, DetSpec::Constant, false, 100);
        let p_t = mackinnon_df_pvalue(-3.412, DetSpec::Trend, false, 100);
        assert!((p_nc - 0.05).abs() < 0.004, "p_nc = {p_nc}");
        assert!((p_c - 0.05).abs() < 0.004, "p_c = {p_c}");
        assert!((p_t - 0.05).abs() < 0.004, "p_t = {p_t}");

        // Andrews QS kernel at z = 1 (lag == max_lags): theta = 6*pi/5
        let w_qs = stata_hac_kernel_weight(HacKernel::QuadraticSpectral, 3, 3.0);
        let th = 1.2 * std::f64::consts::PI;
        let expected = 3.0 * (th.sin() / th - th.cos()) / (th * th);
        assert!((w_qs - expected).abs() < 1e-15);
    }
}

```

```rust
// Interpreter validation test (e.g. in tests/xt_ur_coint_interp.rs):
#[test]
fn pr3_xtunitroot_ts_varlist_and_strict_lag_kernel_options() {
    let mut interp = Interpreter::new();
    interp
        .exec_script(
            r#"
            clear
            set obs 60
            gen id = ceil(_n / 15)
            bysort id: gen t = _n
            xtset id t
            gen y = sum(sin(_n * 1.3))

            * TS operator on varname succeeds without mutating dataset
            xtunitroot llc D.y, lags(1)
            xtunitroot hadri D.y, kernel(bartlett)
            assert r(lags) == 1

            * Invalid lags() / kernel() options return r(198)
            capture xtunitroot llc y, lags(aic 0)
            assert _rc == 198
            capture xtunitroot ips y, lags(bic 0)
            assert _rc == 198
            capture xtunitroot llc y, kernel(bartlett 0)
            assert _rc == 198
            capture xtunitroot hadri y, kernel(bartlett nwest)
            assert _rc == 198
            "#,
        )
        .expect("xtunitroot validation script succeeded");
}

```


Here are the patches and unit tests for **PR 4 (Dynamic Panel GMM, Panel VAR & IRF)** across `src/interpreter/xt/dynamic.rs` and `src/xt/dynamic.rs`. Inline `// TODO(oracle):` comments mark the two finite-sample divisor and collinearity conventions to confirm against `stata-corpus`.

---

### 1. `src/interpreter/xt/dynamic.rs`

#### A. `xtabond`, `xtdpdsys` & `xtdpd` — `depvar` TS handling, `parse_pe`, `fodeviation` guards & `r(table)` `crit`

1. **`depvar` time-series operator rules:**
* In `xtabond` and `xtdpdsys`, Stata prohibits time-series operators on `depvar`. Reject TS prefixes on `depvar` before fitting:



```rust
        // In `exec_xtabond` and `exec_xtdpdsys`, after `let vars = expand_xt_varlist(ds, &main_no_w)?;`:
        let dep_raw = vars
            .first()
            .ok_or_else(|| rc_err(198, "dependent variable required"))?;
        if dep_raw.contains('.') {
            return Err(rc_err(
                198,
                format!("{dep_raw}: time-series operators not allowed on depvar"),
            ));
        }

```

* In `xtdpd`, Stata permits time-series operators on `depvar`, `indepvars`, and instrument varlists (for example `xtdpd L(0/2).n ...`, where `expand_xt_varlist` expands `L(0/2).n` into `["n", "L.n", "L2.n"]`, or an explicit TS-prefixed outcome such as `L.y` or `D.y`). When `vars[0]` still carries a TS prefix after `expand_xt_varlist`, evaluate that TS series onto a temporary outcome column on the working dataset copy rather than discarding `dep_lag` and reading lag 0 of the base variable:

```rust
        // In `exec_xtdpd`, when resolving `dep_tok = &vars[0]`:
        let (work_ds_owned, dep_col, dep_disp_name) = if dep_tok.contains('.') {
            let (disp, vals) = super::tests_ur_coint::resolve_panel_ts_series(
                ds,
                &panel_var,
                &time_var,
                dep_tok,
            )?;
            let mut wds = ds.clone();
            let tmp = "__xtdpd_dep_ts".to_string();
            let cells = vals
                .into_iter()
                .map(|o| o.map(Cell::Number).unwrap_or(Cell::Missing))
                .collect();
            let cidx = wds.variables.len();
            wds.add_variable(tmp, VariableType::Double, cells)?;
            (Some(wds), cidx, disp)
        } else {
            let cidx = ds.column_index(dep_tok)?;
            (None, cidx, ds.variables[cidx].name.clone())
        };
        let active_ds = work_ds_owned.as_ref().unwrap_or(ds);

```

2. **`parse_pe` (`pre()` & `endogenous()` in `xtabond` / `xtdpdsys`):**
* Reject TS/factor operators inside `pre()` and `endogenous()` (`r(198)`), allow `.` for `0` regressor lags in `lag(., m)`, reject `max_inst_lags == 0` (`r(198)`), and preserve command-level `maxlags(#)` (`cmd_maxlags`) when 1-argument `lag(p)` is specified:



```rust
fn parse_pe_clause(
    ds: &Dataset,
    raw: &str,
    cmd_maxlags: Option<usize>,
) -> Result<(Vec<(usize, String)>, usize, Option<usize>), String> {
    let (vars_part, sub_opts) = split_comma(raw.trim());
    let raw_toks = split_names(vars_part.trim());
    if raw_toks.is_empty() {
        return Err(rc_err(198, "varlist required in pre()/endogenous()"));
    }
    for tok in &raw_toks {
        if tok.contains('.') {
            return Err(rc_err(
                198,
                format!("{tok}: time-series or factor operators not allowed in pre()/endogenous()"),
            ));
        }
    }
    let cols = expand_varlist_columns(ds, vars_part.trim())?;
    let vars: Vec<(usize, String)> = cols
        .into_iter()
        .map(|c| (c, ds.variables[c].name.clone()))
        .collect();

    let mut reg_lags: usize = 0;
    let mut max_inst_lags: Option<usize> = cmd_maxlags;

    for opt in split_option_tokens(sub_opts) {
        if let Some(inner) = parse_paren_option(
            &opt,
            &["lagstruct", "lagstruc", "lagstru", "lagstr", "lagst", "lags", "lag"],
        ) {
            let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
            let parse_reg_lags = |s: &str| -> Result<usize, String> {
                if s == "." {
                    Ok(0)
                } else {
                    s.parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid lagstruct({inner})")))
                }
            };
            match parts.as_slice() {
                [p_s] if !p_s.is_empty() => {
                    reg_lags = parse_reg_lags(p_s)?;
                    // Preserve `cmd_maxlags` when only 1 argument is supplied.
                }
                [p_s, m_s] if !p_s.is_empty() && !m_s.is_empty() => {
                    reg_lags = parse_reg_lags(p_s)?;
                    if *m_s == "." {
                        // Explicit `.` overrides command-level `maxlags(#)` to use all available lags.
                        max_inst_lags = None;
                    } else {
                        let m = m_s
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid lagstruct({inner})")))?;
                        if m == 0 {
                            return Err(rc_err(
                                198,
                                "maximum lags in lagstruct() must be a positive integer",
                            ));
                        }
                        max_inst_lags = Some(m);
                    }
                }
                _ => return Err(rc_err(198, format!("invalid lagstruct({inner})"))),
            }
        } else if !opt.trim().is_empty() {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }

    Ok((vars, reg_lags, max_inst_lags))
}

```

*(Note: collect raw `pre(...)` and `endogenous(...)` strings during option scanning first so `cmd_maxlags` from `maxlags(#)` is resolved regardless of option order on the command line.)*

3. **`xtdpd` `fodeviation` conflict checks & `r(table)` `crit`:**
* In `exec_xtdpd`, reject `fodeviation && !lgmmiv_specs.is_empty()` with `rc_err(198, "options fodeviation and lgmmiv() may not be combined")`.
* In `build_r_table_dyn` (used by `xtabond`, `xtdpdsys`, `xtdpd`, and `xtvar`), populate row 7 (`crit`) with `zcrit` and row 8 (`eform`) with `0.0`:



```rust
        let alpha = 1.0 - level / 100.0;
        let zcrit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        // Inside column loop `i in 0..k`:
        r_table.data[6 * k + i] = f64::NAN; // df
        r_table.data[7 * k + i] = zcrit;    // crit
        r_table.data[8 * k + i] = 0.0;      // eform

```

#### B. `exec_xtvar` & `irf` — Option validation, `e(Sigma)` storage & `.irf` safeguards

1. **Option validation & `e(Sigma)` in `exec_xtvar`:**
* Reject `onestep` combined with explicit `vce(wcrobust)` (`r(198)`), default VCE to `robust` when `onestep` is set and `wcrobust` otherwise, validate `lags >= 1`, `minldep >= 1`, and `maxldep >= minldep` (accepting `maxldep(.)` for unbounded lags), and store `e(Sigma)` in `self.e_matrices`:



```rust
        if onestep && explicit_vce.as_deref() == Some("wcrobust") {
            return Err(rc_err(
                198,
                "option vce(wcrobust) is not allowed with option onestep",
            ));
        }
        let use_wcrobust = match explicit_vce.as_deref() {
            Some("wcrobust") => true,
            Some("robust") => false,
            None => !onestep,
            Some(other) => return Err(rc_err(198, format!("vcetype '{other}' not allowed"))),
        };
        if n_lags == 0 {
            return Err(rc_err(198, "lags() must be a positive integer"));
        }
        if minldep == 0 {
            return Err(rc_err(198, "minldep() must be a positive integer"));
        }
        if let Some(mx) = maxldep_opt {
            if mx == 0 || mx < minldep {
                return Err(rc_err(
                    198,
                    "maxldep() must be greater than or equal to minldep()",
                ));
            }
        }

        // After fitting `res = fit_xtvar(...)`:
        let k_eq = dep_names.len();
        let mut sig_flat = Vec::with_capacity(k_eq * k_eq);
        for r in 0..k_eq {
            for c in 0..k_eq {
                sig_flat.push(res.sigma_u[r][c]);
            }
        }
        let mut sigma_mat = StataMatrix::new(k_eq, k_eq, sig_flat);
        sigma_mat.row_names = dep_names.clone();
        sigma_mat.col_names = dep_names.clone();
        self.e_matrices.insert("Sigma".to_string(), sigma_mat);

```

2. **`exec_xt_irf_create` & `irf_series` (`replace` checks, real TOML persistence & strict statistic matching):**
* Enforce `replace` on both `set(filename[, replace])` and existing `irf_name` entries (`r(602)` / `r(110)`), persist the serialized `BTreeMap<String, XtIrfSet>` to disk instead of overwriting `.irf` files with a 6-byte stub, and reject unknown IRF statistics (`r(198)`):



```rust
#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize)]
struct XtIrfFilePayload {
    sets: std::collections::BTreeMap<String, crate::xt::dynamic::XtIrfSet>,
}

// Inside `exec_xt_irf_create`:
        if let Some((set_raw, set_replace)) = set_opt {
            let mut path = self.resolve_path(&set_raw)?;
            if path.extension().is_none() {
                path.set_extension("irf");
            }
            if path.exists() {
                if set_replace {
                    self.xt_irf_sets.clear();
                } else {
                    // `set(filename)` without `, replace` activates an existing IRF file if valid,
                    // or errors with r(602) if `irf set filename` semantics disallow overwriting;
                    // load existing sets so `irf create newname, set(existing)` appends rather than truncating!
                    let txt = std::fs::read_to_string(&path).map_err(|e| {
                        rc_err(603, format!("could not read {}: {e}", path.display()))
                    })?;
                    let payload: XtIrfFilePayload = toml::from_str(&txt)
                        .map_err(|_| rc_err(610, format!("file {} is not a valid IRF file", path.display())))?;
                    self.xt_irf_sets = payload.sets;
                }
            } else {
                self.xt_irf_sets.clear();
            }
            self.active_irf_file = Some(path);
        }

        if self.xt_irf_sets.contains_key(&irf_name) && !replace_irf {
            return Err(rc_err(
                110,
                format!("irfname {irf_name} already exists; specify replace to overwrite"),
            ));
        }

        let irf_set = crate::xt::dynamic::compute_xtvar_irf(
            xtvar_res,
            steps,
            order_opt.as_deref(),
            nose,
        )?;
        self.xt_irf_sets.insert(irf_name.clone(), irf_set);

        if let Some(ref path) = self.active_irf_file {
            let payload = XtIrfFilePayload {
                sets: self.xt_irf_sets.clone(),
            };
            let encoded = toml::to_string(&payload)
                .map_err(|e| format!("irf create serialization error: {e}"))?;
            std::fs::write(path, encoded)
                .map_err(|e| rc_err(603, format!("could not write {}: {e}", path.display())))?;
        }

```

* Replace `irf_series` so unknown statistics return `r(198)`:

```rust
fn irf_series<'a>(
    iset: &'a crate::xt::dynamic::XtIrfSet,
    stat: &str,
) -> Result<&'a [Vec<Vec<(f64, f64)>>], String> {
    match stat.trim().to_ascii_lowercase().as_str() {
        "irf" => Ok(&iset.irf),
        "oirf" => Ok(&iset.oirf),
        "cirf" => Ok(&iset.cirf),
        "coirf" => Ok(&iset.coirf),
        "fevd" if !iset.fevd.is_empty() => Ok(&iset.fevd),
        other => Err(rc_err(
            198,
            format!("statistic '{other}' is not available in IRF results"),
        )),
    }
}

```

---

### 2. `src/xt/dynamic.rs`

#### A. `fit_dpd` — `hascons` and stacked `[diff; level]` collinearity screening

In `[XT] xtdpd`, default collinearity checks examine both levels and differences, whereas `hascons` checks for collinearity only among levels of the independent variables (allowing time-invariant covariates or full sets of time dummies + `_cons` to survive into the level equation):

```rust
/// Left-to-right QR column-pivoting collinearity detector returning `omitted[j] == true`
/// for linearly dependent or zero-norm columns.
fn detect_collinear_cols(rows: &[Vec<f64>], n_cols: usize) -> Vec<bool> {
    let n = rows.len();
    if n == 0 || n_cols == 0 {
        return vec![true; n_cols];
    }
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut omitted = vec![false; n_cols];
    for j in 0..n_cols {
        let mut col: Vec<f64> = rows.iter().map(|r| r[j]).collect();
        let orig_norm = col.iter().map(|&v| v * v).sum::<f64>().sqrt();
        if !orig_norm.is_finite() || orig_norm <= 1e-12 {
            omitted[j] = true;
            continue;
        }
        for b in &basis {
            let dot: f64 = col.iter().zip(b).map(|(x, y)| x * y).sum();
            for (c, &bv) in col.iter_mut().zip(b) {
                *c -= dot * bv;
            }
        }
        let rem_norm = col.iter().map(|&v| v * v).sum::<f64>().sqrt();
        if rem_norm <= 1e-9 * orig_norm {
            omitted[j] = true;
        } else {
            for c in &mut col {
                *c /= rem_norm;
            }
            basis.push(col);
        }
    }
    omitted
}

// Inside `fit_dpd`:
// Let `x_diff_rows` be the transformed difference/FOD design rows (n_diff x p_total),
// `x_lev_rows` be the level equation design rows (n_lev x p_total) when `has_level_eq`,
// and `x_raw_level_sample` be the raw level covariate rows over the estimation sample.
// If `!spec.noconstant`, `_cons` is at column `cons_col = p_total - 1`:
// - In difference-only models (`xtabond`, or `xtdpd` without level instruments), `_cons` enters
//   the differenced equation as `1.0` (or `dt`) when `!noconstant`.
// - In system GMM (`xtdpdsys`, or `xtdpd` with level instruments), `_cons` is `0.0` in `x_diff_rows`
//   and `1.0` in `x_lev_rows`.
// TODO(oracle): confirm on `xtdpdsys` with a time-invariant regressor whether `xtdpdsys`
// implicitly behaves like `hascons` or requires `xtdpd ..., hascons`.
let omitted = if has_level_eq && (spec.hascons_opt || spec.is_xtdpdsys) {
    // Check collinearity on the stacked `[diff; level]` (and raw level) design rather than `x_diff_rows` alone,
    // so time-invariant covariates and `_cons` are retained for the level equation.
    let mut stacked = Vec::with_capacity(x_diff_rows.len() + x_lev_rows.len());
    stacked.extend_from_slice(&x_diff_rows);
    stacked.extend_from_slice(&x_lev_rows);
    detect_collinear_cols(&stacked, p_total)
} else if has_level_eq {
    // Default `xtdpd` without `hascons`: check collinearity among BOTH levels and differences
    // (preserving `_cons` in the level check when `!spec.noconstant`).
    let om_lev = detect_collinear_cols(&x_lev_rows, p_total);
    let n_slopes = if !spec.noconstant { p_total - 1 } else { p_total };
    let om_diff_slopes = detect_collinear_cols(&x_diff_rows, n_slopes);
    let mut om = om_lev;
    for j in 0..n_slopes {
        if om_diff_slopes[j] {
            om[j] = true;
        }
    }
    om
} else {
    detect_collinear_cols(&x_diff_rows, p_total)
};

```

Also ensure `fit_dpd` rejects `spec.fodeviation` with `rc_err(498, "fodeviation is not allowed when there are gaps in the data")` whenever a panel's sorted integer time index `t_idx` has `t_idx[s + 1] - t_idx[s] != 1` inside the active span.

#### B. `fit_xtvar` — Contiguous period & finite future-row check for FOD/FD and `e(Sigma)`

Before building transformed outcomes/regressors or recovering panel fixed effects $\hat{u}_i$ and idiosyncratic residuals $\hat{e}_{it}$ in `fit_xtvar`:

1. Require that every observation $(i, t)$ entering the estimation sample has contiguous lag values $(t - 1, \dots, t - p)$ with finite endogenous and exogenous regressor values:
* For **FD** (`fd == true`), require that period $t - 1$ also has finite lags $(t - 2, \dots, t - p - 1)$ so $\Delta y_{it} = y_{it} - y_{i,t-1}$ and $\Delta y_{i,t-\ell} = y_{i,t-\ell} - y_{i,t-\ell-1}$ are defined on adjacent periods (`time_step(t) - time_step(t - 1) == 1`).
* For **FOD** (`fd == false`), compute forward means over all *available* future valid periods $s > t$ in panel $i$ (`rem_count >= 1`, requiring at least one valid future period $s > t$ with finite outcome and regressors so $c_{it} = \sqrt{\frac{m_{it}}{m_{it} + 1}}$ is well-defined and finite!).


2. After estimating $\hat{B}$ ($K$ equations $\times p_{\text{eq}}$ regressors per equation), recover untranformed level residuals $r_{it} = y_{it} - \hat{B} x_{it}$ on all valid level rows $(i, t)$ used by the estimator, demean within each panel ($\hat{u}_i = \bar{r}_i$, $\hat{e}_{it} = r_{it} - \hat{u}_i$), and form $\hat{\Sigma}_u$:

```rust
// Let `n_eff` be the number of transformed estimation observations (`res.n_obs`),
// and `e_tilde` (n_eff x K) be the FOD-transformed residuals `\tilde{y}_{it} - \hat{B} \tilde{x}_{it}`
// (or demeaned level residuals `\hat{e}_{it}` when `fd == true`).
// Note: by FOD isometric orthogonality, \sum_t \tilde{e}_{it} \tilde{e}_{it}' == \sum_t (r_{it} - \bar{r}_i)(r_{it} - \bar{r}_i)'!
// TODO(oracle): confirm on Stata 19 `xtvar` whether `e(Sigma)` divides by `n_eff` or `(n_eff - p_eq)`.
let denom_sig = (n_eff.saturating_sub(p_eq).max(1)) as f64;
let mut sigma_u = vec![vec![0.0; k_eq]; k_eq];
for row_e in &resid_for_sigma {
    for a in 0..k_eq {
        for b in a..k_eq {
            sigma_u[a][b] += row_e[a] * row_e[b];
        }
    }
}
for a in 0..k_eq {
    for b in a..k_eq {
        let v = sigma_u[a][b] / denom_sig;
        sigma_u[a][b] = v;
        sigma_u[b][a] = v;
    }
}

```

#### C. `compute_xtvar_irf` — Exact Analytical Lütkepohl (2005, Prop. 3.6) Delta-Method SEs for `irf`, `cirf`, `oirf`, `coirf`, & `fevd`

Add `fevd: Vec<Vec<Vec<(f64, f64)>>>` (with `#[serde(default)]`) to `XtIrfSet` and replace `compute_xtvar_irf` with the closed-form convolution + analytical Cholesky tangent delta-method implementation below, which propagates both $V_\alpha$ and $V_\sigma = \text{Var}(\text{vech}(\hat{\Sigma}_u))$:

```rust
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct XtIrfSet {
    pub var_names: Vec<String>,
    pub steps: usize,
    /// Indexed as `[impulse][response][step] -> (point_estimate, std_err)`
    pub irf: Vec<Vec<Vec<(f64, f64)>>>,
    pub oirf: Vec<Vec<Vec<(f64, f64)>>>,
    pub cirf: Vec<Vec<Vec<(f64, f64)>>>,
    pub coirf: Vec<Vec<Vec<(f64, f64)>>>,
    #[serde(default)]
    pub fevd: Vec<Vec<Vec<(f64, f64)>>>,
}

fn cholesky_lower_k(sig: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let k = sig.len();
    let mut l = vec![vec![0.0; k]; k];
    for r in 0..k {
        for c in 0..=r {
            let mut s = 0.5 * (sig[r][c] + sig[c][r]);
            for m in 0..c {
                s -= l[r][m] * l[c][m];
            }
            if r == c {
                if !s.is_finite() || s <= 0.0 {
                    return Err(crate::errors::rc_err(
                        506,
                        "e(Sigma) is not positive definite",
                    ));
                }
                l[r][r] = s.sqrt();
            } else {
                l[r][c] = s / l[c][c];
            }
        }
    }
    Ok(l)
}

/// Exact analytical derivative dP / d(sigma_{ab}) for lower-triangular Cholesky P P' = Sigma (a >= b).
fn cholesky_tangent_ab(p_chol: &[Vec<f64>], a: usize, b: usize) -> Vec<Vec<f64>> {
    let k = p_chol.len();
    let mut dp = vec![vec![0.0; k]; k];
    for r in 0..k {
        for c in 0..r {
            let dsig = if (r == a && c == b) || (r == b && c == a) {
                1.0
            } else {
                0.0
            };
            let mut s = dsig;
            for m in 0..c {
                s -= dp[r][m] * p_chol[c][m];
            }
            for m in 0..=c {
                s -= p_chol[r][m] * dp[c][m];
            }
            dp[r][c] = s / p_chol[c][c];
        }
        let dsig_rr = if r == a && r == b { 1.0 } else { 0.0 };
        let mut s_rr = dsig_rr;
        for m in 0..r {
            s_rr -= 2.0 * p_chol[r][m] * dp[r][m];
        }
        dp[r][r] = s_rr / (2.0 * p_chol[r][r]);
    }
    dp
}

pub fn compute_xtvar_irf(
    res: &XtvarResult,
    steps: usize,
    order_opt: Option<&[String]>,
    nose: bool,
) -> Result<XtIrfSet, String> {
    let k = res.dep_names.len();
    let p_lags = res.n_lags;
    if k == 0 || p_lags == 0 {
        return Err(crate::errors::rc_err(301, "invalid xtvar estimates"));
    }

    // Resolve optional `order(varlist)` permutation `perm` of `0..k`.
    let perm: Vec<usize> = if let Some(ord_names) = order_opt {
        if ord_names.len() != k {
            return Err(crate::errors::rc_err(
                198,
                "order() must specify all dependent variables exactly once",
            ));
        }
        let mut p_vec = Vec::with_capacity(k);
        for nm in ord_names {
            let idx = res
                .dep_names
                .iter()
                .position(|d| d.eq_ignore_ascii_case(nm))
                .ok_or_else(|| {
                    crate::errors::rc_err(111, format!("variable {nm} not in xtvar model"))
                })?;
            if p_vec.contains(&idx) {
                return Err(crate::errors::rc_err(
                    198,
                    format!("duplicate variable {nm} in order()"),
                ));
            }
            p_vec.push(idx);
        }
        p_vec
    } else {
        (0..k).collect()
    };
    let mut inv_perm = vec![0usize; k];
    for (new_pos, &orig_idx) in perm.iter().enumerate() {
        inv_perm[orig_idx] = new_pos;
    }

    // Permute Sigma_u -> Sigma_perm = Pi * Sigma_u * Pi', take Cholesky L_perm,
    // and map back P = Pi' * L_perm * Pi so P[resp][imp] uses original variable indices!
    let mut sig_perm = vec![vec![0.0; k]; k];
    for r in 0..k {
        for c in 0..k {
            sig_perm[r][c] = res.sigma_u[perm[r]][perm[c]];
        }
    }
    let l_perm = cholesky_lower_k(&sig_perm)?;
    let mut p_mat = vec![vec![0.0; k]; k];
    for r_orig in 0..k {
        for c_orig in 0..k {
            p_mat[r_orig][c_orig] = l_perm[inv_perm[r_orig]][inv_perm[c_orig]];
        }
    }

    // Locate each A_l[r][c] (equation `r`, lag `l` in 1..=p_lags, variable `c`) in `res.coefs` / `res.vcov`.
    let p_eq = res.coefs.len() / k;
    let mut ar_idx = vec![vec![vec![None; k]; k]; p_lags];
    let mut a_mats = vec![vec![vec![0.0; k]; k]; p_lags];
    for r in 0..k {
        let eq_name = &res.dep_names[r];
        for c in 0..k {
            let v_name = &res.dep_names[c];
            for l in 1..=p_lags {
                let want_a = format!("{eq_name}:L{l}.{v_name}");
                let want_b = if l == 1 {
                    Some(format!("{eq_name}:L.{v_name}"))
                } else {
                    None
                };
                let found = res.param_names.iter().position(|pn| {
                    pn.eq_ignore_ascii_case(&want_a)
                        || want_b
                            .as_deref()
                            .is_some_and(|wb| pn.eq_ignore_ascii_case(wb))
                });
                let idx = found.unwrap_or(r * p_eq + (l - 1) * k + c);
                if idx < res.coefs.len() {
                    ar_idx[l - 1][r][c] = Some(idx);
                    a_mats[l - 1][r][c] = res.coefs[idx];
                }
            }
        }
    }

    // Compute reduced-form MA matrices Phi_0..Phi_steps, cumulative Psi_0..Psi_steps,
    // orthogonalized Theta_h = Phi_h * P, cumulative Xi_h = Psi_h * P, and FEVD_h.
    let n_h = steps + 1;
    let mut phi = vec![vec![vec![0.0; k]; k]; n_h];
    for d in 0..k {
        phi[0][d][d] = 1.0;
    }
    for h in 1..n_h {
        for j in 1..=h.min(p_lags) {
            for r in 0..k {
                for m in 0..k {
                    let pm = phi[h - j][r][m];
                    if pm == 0.0 {
                        continue;
                    }
                    for c in 0..k {
                        phi[h][r][c] += pm * a_mats[j - 1][m][c];
                    }
                }
            }
        }
    }

    let mut psi = vec![vec![vec![0.0; k]; k]; n_h];
    psi[0] = phi[0].clone();
    for h in 1..n_h {
        for r in 0..k {
            for c in 0..k {
                psi[h][r][c] = psi[h - 1][r][c] + phi[h][r][c];
            }
        }
    }

    let mat_mul = |a: &[Vec<f64>], b: &[Vec<f64>]| -> Vec<Vec<f64>> {
        let mut out = vec![vec![0.0; k]; k];
        for r in 0..k {
            for m in 0..k {
                let arm = a[r][m];
                if arm == 0.0 {
                    continue;
                }
                for c in 0..k {
                    out[r][c] += arm * b[m][c];
                }
            }
        }
        out
    };

    let theta: Vec<Vec<Vec<f64>>> = (0..n_h).map(|h| mat_mul(&phi[h], &p_mat)).collect();
    let xi: Vec<Vec<Vec<f64>>> = (0..n_h).map(|h| mat_mul(&psi[h], &p_mat)).collect();

    // Allocate `[impulse][response][step]` output tensors
    let zero_grid = || vec![vec![vec![(0.0_f64, 0.0_f64); n_h]; k]; k];
    let mut irf_out = zero_grid();
    let mut oirf_out = zero_grid();
    let mut cirf_out = zero_grid();
    let mut coirf_out = zero_grid();
    let mut fevd_out = zero_grid();

    // Compute FEVD point estimates: step 0 is 0; step h >= 1 uses Theta_0 .. Theta_{h-1}.
    let mut cum_theta_sq = vec![vec![vec![0.0; k]; k]; n_h]; // [h][resp][imp] = \sum_{s=0}^{h-1} Theta_s[resp][imp]^2
    let mut mse_resp = vec![vec![0.0; k]; n_h];              // [h][resp]
    for h in 1..n_h {
        for resp in 0..k {
            let mut tot = 0.0;
            for imp in 0..k {
                let val = cum_theta_sq[h - 1][resp][imp] + theta[h - 1][resp][imp].powi(2);
                cum_theta_sq[h][resp][imp] = val;
                tot += val;
            }
            mse_resp[h][resp] = tot;
        }
    }

    for imp in 0..k {
        for resp in 0..k {
            for h in 0..n_h {
                irf_out[imp][resp][h].0 = phi[h][resp][imp];
                oirf_out[imp][resp][h].0 = theta[h][resp][imp];
                cirf_out[imp][resp][h].0 = psi[h][resp][imp];
                coirf_out[imp][resp][h].0 = xi[h][resp][imp];
                fevd_out[imp][resp][h].0 = if h == 0 || mse_resp[h][resp] <= 1e-30 {
                    0.0
                } else {
                    cum_theta_sq[h][resp][imp] / mse_resp[h][resp]
                };
            }
        }
    }

    if nose || res.vcov.is_empty() {
        return Ok(XtIrfSet {
            var_names: res.dep_names.clone(),
            steps,
            irf: irf_out,
            oirf: oirf_out,
            cirf: cirf_out,
            coirf: coirf_out,
            fevd: fevd_out,
        });
    }

    // Build active AR parameter list `(param_idx_in_vcov, lag_l, eq_r, var_c)` (length `n_a = k^2 * p_lags`)
    let mut ar_params: Vec<(usize, usize, usize, usize)> = Vec::with_capacity(k * k * p_lags);
    for l in 1..=p_lags {
        for r in 0..k {
            for c in 0..k {
                if let Some(pidx) = ar_idx[l - 1][r][c] {
                    ar_params.push((pidx, l, r, c));
                }
            }
        }
    }
    let n_a = ar_params.len();
    let mut v_alpha = vec![vec![0.0; n_a]; n_a];
    for (qa, &(ia, _, _, _)) in ar_params.iter().enumerate() {
        for (qb, &(ib, _, _, _)) in ar_params.iter().enumerate() {
            v_alpha[qa][qb] = res
                .vcov
                .get(ia)
                .and_then(|row| row.get(ib))
                .copied()
                .unwrap_or(0.0);
        }
    }

    // Build vech(Sigma_perm) covariance `v_sigma` (m_sig x m_sig) and Cholesky tangents `dp_dsig`
    // in original variable coordinates: V_sig[(a,b),(c,d)] = (Sigma_ac Sigma_bd + Sigma_ad Sigma_bc) / N_obs.
    // TODO(oracle): confirm `res.n_obs` vs `res.n_obs - p_eq` divisor in V_sigma against Stata 19 `irf create`.
    let n_obs_f = (res.n_obs.max(1)) as f64;
    let mut sig_pairs: Vec<(usize, usize)> = Vec::with_capacity(k * (k + 1) / 2);
    for a in 0..k {
        for b in 0..=a {
            sig_pairs.push((a, b));
        }
    }
    let m_sig = sig_pairs.len();
    let mut v_sigma = vec![vec![0.0; m_sig]; m_sig];
    for (u1, &(a, b)) in sig_pairs.iter().enumerate() {
        for (u2, &(c, d)) in sig_pairs.iter().enumerate() {
            v_sigma[u1][u2] =
                (sig_perm[a][c] * sig_perm[b][d] + sig_perm[a][d] * sig_perm[b][c]) / n_obs_f;
        }
    }
    let dp_dsig: Vec<Vec<Vec<f64>>> = sig_pairs
        .iter()
        .map(|&(a, b)| {
            let dl_perm = cholesky_tangent_ab(&l_perm, a, b);
            let mut dp_orig = vec![vec![0.0; k]; k];
            for r_orig in 0..k {
                for c_orig in 0..k {
                    dp_orig[r_orig][c_orig] = dl_perm[inv_perm[r_orig]][inv_perm[c_orig]];
                }
            }
            dp_orig
        })
        .collect();

    let quad_form_se = |g: &[f64], v: &[Vec<f64>]| -> f64 {
        let m = g.len();
        let mut acc = 0.0;
        for a in 0..m {
            let ga = g[a];
            if ga == 0.0 {
                continue;
            }
            let mut row_s = 0.0;
            for b in 0..m {
                row_s += v[a][b] * g[b];
            }
            acc += ga * row_s;
        }
        acc.max(0.0)
    };

    // Closed-form dPhi_h[resp][c] / dA_l[r0][c0] = \sum_{m=0}^{h-l} Phi_m[resp][r0] * Phi_{h-l-m}[c0][c]
    // Precompute `dphi[h][resp][c][q]` and cumulative `dpsi[h][resp][c][q]`
    let mut dphi = vec![vec![vec![vec![0.0; n_a]; k]; k]; n_h];
    let mut dpsi = vec![vec![vec![vec![0.0; n_a]; k]; k]; n_h];
    for h in 1..n_h {
        for (q, &(_, lag_l, r0, c0)) in ar_params.iter().enumerate() {
            if h >= lag_l {
                let rem = h - lag_l;
                for resp in 0..k {
                    for c in 0..k {
                        let mut s = 0.0;
                        for m in 0..=rem {
                            s += phi[m][resp][r0] * phi[rem - m][c0][c];
                        }
                        dphi[h][resp][c][q] = s;
                    }
                }
            }
            for resp in 0..k {
                for c in 0..k {
                    dpsi[h][resp][c][q] = dpsi[h - 1][resp][c][q] + dphi[h][resp][c][q];
                }
            }
        }
    }

    // Store gradients of Theta_h[resp][imp] wrt alpha (`dtheta_a`) and sigma (`dtheta_s`)
    // so both OIRF and FEVD SEs reuse them directly.
    let mut dtheta_a = vec![vec![vec![vec![0.0; n_a]; k]; k]; n_h];
    let mut dtheta_s = vec![vec![vec![vec![0.0; m_sig]; k]; k]; n_h];

    let mut g_a = vec![0.0; n_a];
    let mut g_s = vec![0.0; m_sig];

    for h in 0..n_h {
        for resp in 0..k {
            for imp in 0..k {
                // 1) Reduced-form IRF & CIRF SEs (depend only on alpha; step 0 is identically constant -> SE = 0)
                if h > 0 {
                    irf_out[imp][resp][h].1 =
                        quad_form_se(&dphi[h][resp][imp], &v_alpha).sqrt();
                    cirf_out[imp][resp][h].1 =
                        quad_form_se(&dpsi[h][resp][imp], &v_alpha).sqrt();
                }

                // 2) Orthogonalized OIRF: Theta_h = Phi_h * P
                g_a.fill(0.0);
                if h > 0 {
                    for c in 0..k {
                        let p_ci = p_mat[c][imp];
                        if p_ci == 0.0 {
                            continue;
                        }
                        for q in 0..n_a {
                            g_a[q] += dphi[h][resp][c][q] * p_ci;
                        }
                    }
                }
                for u in 0..m_sig {
                    let mut s = 0.0;
                    for c in 0..k {
                        s += phi[h][resp][c] * dp_dsig[u][c][imp];
                    }
                    g_s[u] = s;
                }
                dtheta_a[h][resp][imp].copy_from_slice(&g_a);
                dtheta_s[h][resp][imp].copy_from_slice(&g_s);
                let var_oirf = quad_form_se(&g_a, &v_alpha) + quad_form_se(&g_s, &v_sigma);
                oirf_out[imp][resp][h].1 = var_oirf.sqrt();

                // 3) Cumulative orthogonalized COIRF: Xi_h = Psi_h * P
                g_a.fill(0.0);
                if h > 0 {
                    for c in 0..k {
                        let p_ci = p_mat[c][imp];
                        if p_ci == 0.0 {
                            continue;
                        }
                        for q in 0..n_a {
                            g_a[q] += dpsi[h][resp][c][q] * p_ci;
                        }
                    }
                }
                for u in 0..m_sig {
                    let mut s = 0.0;
                    for c in 0..k {
                        s += psi[h][resp][c] * dp_dsig[u][c][imp];
                    }
                    g_s[u] = s;
                }
                let var_coirf = quad_form_se(&g_a, &v_alpha) + quad_form_se(&g_s, &v_sigma);
                coirf_out[imp][resp][h].1 = var_coirf.sqrt();
            }
        }
    }

    // 4) FEVD SEs for steps h >= 1 (step 0 is identically 0 with SE = 0)
    let mut dn_a = vec![vec![0.0; n_a]; k];   // [imp][q] = d(cum_theta_sq[h][resp][imp]) / d(alpha_q)
    let mut dn_s = vec![vec![0.0; m_sig]; k]; // [imp][u] = d(cum_theta_sq[h][resp][imp]) / d(sigma_u)
    let mut dd_a = vec![0.0; n_a];
    let mut dd_s = vec![0.0; m_sig];
    for resp in 0..k {
        for r in &mut dn_a {
            r.fill(0.0);
        }
        for r in &mut dn_s {
            r.fill(0.0);
        }
        for h in 1..n_h {
            dd_a.fill(0.0);
            dd_s.fill(0.0);
            for imp in 0..k {
                let two_th = 2.0 * theta[h - 1][resp][imp];
                for q in 0..n_a {
                    dn_a[imp][q] += two_th * dtheta_a[h - 1][resp][imp][q];
                    dd_a[q] += dn_a[imp][q];
                }
                for u in 0..m_sig {
                    dn_s[imp][u] += two_th * dtheta_s[h - 1][resp][imp][u];
                    dd_s[u] += dn_s[imp][u];
                }
            }
            let denom = mse_resp[h][resp];
            if denom <= 1e-30 {
                continue;
            }
            let inv_d = 1.0 / denom;
            for imp in 0..k {
                let w_fevd = fevd_out[imp][resp][h].0;
                for q in 0..n_a {
                    g_a[q] = (dn_a[imp][q] - w_fevd * dd_a[q]) * inv_d;
                }
                for u in 0..m_sig {
                    g_s[u] = (dn_s[imp][u] - w_fevd * dd_s[u]) * inv_d;
                }
                let var_fevd = quad_form_se(&g_a, &v_alpha) + quad_form_se(&g_s, &v_sigma);
                fevd_out[imp][resp][h].1 = var_fevd.sqrt();
            }
        }
    }

    Ok(XtIrfSet {
        var_names: res.dep_names.clone(),
        steps,
        irf: irf_out,
        oirf: oirf_out,
        cirf: cirf_out,
        coirf: coirf_out,
        fevd: fevd_out,
    })
}

```

---

### 3. PR 4 Unit Tests

Append these unit tests to `src/xt/dynamic.rs` (and an interpreter test covering `parse_pe`, `e(Sigma)`, and `irf` `replace` / statistic guards):

```rust
#[cfg(test)]
mod pr4_tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn cholesky_tangent_matches_central_finite_differences() {
        let sig = vec![
            vec![1.44, 0.36, -0.24],
            vec![0.36, 1.09, 0.15],
            vec![-0.24, 0.15, 0.85],
        ];
        let p0 = cholesky_lower_k(&sig).unwrap();
        let eps = 1e-7;
        for a in 0..3 {
            for b in 0..=a {
                let dp_ana = cholesky_tangent_ab(&p0, a, b);
                let mut sp = sig.clone();
                let mut sm = sig.clone();
                sp[a][b] += eps;
                sp[b][a] = sp[a][b];
                sm[a][b] -= eps;
                sm[b][a] = sm[a][b];
                let pp = cholesky_lower_k(&sp).unwrap();
                let pm = cholesky_lower_k(&sm).unwrap();
                for r in 0..3 {
                    for c in 0..3 {
                        let fd = (pp[r][c] - pm[r][c]) / (2.0 * eps);
                        assert!(
                            (dp_ana[r][c] - fd).abs() < 1e-9,
                            "mismatch at ({a},{b}) -> ({r},{c}): {} vs {}",
                            dp_ana[r][c],
                            fd
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn xtvar_oirf_step0_has_nonzero_se_on_lower_triangle_and_zero_above_diagonal() {
        // Bivariate VAR(1) with N = 100, Sigma = [[4.0, 1.0], [1.0, 2.25]]
        // P = [[2.0, 0.0], [0.5, sqrt(2.0)]]
        // Analytical step-0 SE(P_00) = sqrt(sigma_00 / (2 * N)) = sqrt(4 / 200) = sqrt(0.02)
        let res = XtvarResult {
            dep_names: vec!["y1".into(), "y2".into()],
            n_lags: 1,
            param_names: vec![
                "y1:L.y1".into(),
                "y1:L.y2".into(),
                "y2:L.y1".into(),
                "y2:L.y2".into(),
            ],
            coefs: vec![0.5, 0.1, -0.2, 0.4],
            ses: vec![0.05; 4],
            vcov: vec![
                vec![0.0025, 0.0, 0.0, 0.0],
                vec![0.0, 0.0025, 0.0, 0.0],
                vec![0.0, 0.0, 0.0025, 0.0],
                vec![0.0, 0.0, 0.0, 0.0025],
            ],
            sigma_u: vec![vec![4.0, 1.0], vec![1.0, 2.25]],
            u_panel: HashMap::new(),
            sample_mask: vec![true; 100],
            n_obs: 100,
            n_groups: 20,
            g_min: 5,
            g_avg: 5.0,
            g_max: 5,
            n_instruments: 8,
            j_stat: Some(3.2),
            j_df: Some(4),
            j_p: Some(0.52),
        };

        let irf = compute_xtvar_irf(&res, 4, None, false).unwrap();
        // Step 0 OIRF[imp=0][resp=0]: point = 2.0, SE = sqrt(4.0 / 200.0)
        let (p00, se00) = irf.oirf[0][0][0];
        assert!((p00 - 2.0).abs() < 1e-12);
        assert!((se00 - (0.02_f64).sqrt()).abs() < 1e-12, "se00 = {se00}");
        // Step 0 OIRF[imp=1][resp=0] (upper triangle of P): point = 0.0, SE = 0.0
        let (p01, se01) = irf.oirf[1][0][0];
        assert_eq!(p01, 0.0);
        assert_eq!(se01, 0.0);
        // Step 0 OIRF[imp=0][resp=1] & OIRF[imp=1][resp=1] have positive SEs
        assert!(irf.oirf[0][1][0].1 > 0.0);
        assert!(irf.oirf[1][1][0].1 > 0.0);

        // FEVD rows sum to 1 across impulses for every step h >= 1 and response
        for resp in 0..2 {
            assert_eq!(irf.fevd[0][resp][0], (0.0, 0.0));
            for h in 1..=4 {
                let sum_w = irf.fevd[0][resp][h].0 + irf.fevd[1][resp][h].0;
                assert!((sum_w - 1.0).abs() < 1e-12, "FEVD sum at h={h}: {sum_w}");
            }
        }
    }
}

```

```rust
// Interpreter validation test (e.g. in tests/xt_dynamic_interp.rs):
#[test]
fn pr4_xtvar_esigma_irf_replace_and_xtabond_parse_pe() {
    let mut interp = Interpreter::new();
    interp
        .exec_script(
            r#"
            clear
            set obs 80
            gen id = ceil(_n / 8)
            bysort id: gen t = _n
            xtset id t
            gen w = sin(_n * 1.1) + 0.3 * id
            gen y1 = 0.4 * cond(t > 1, sin((_n - 1) * 0.7), 0) + 0.5 * w + cos(_n * 1.9)
            gen y2 = 0.3 * y1 + sin(_n * 2.3)

            * pre() lag(., 2) succeeds; TS operator in pre() or on xtabond depvar returns r(198)
            xtabond y1, pre(w, lag(., 2))
            capture xtabond L.y1 w
            assert _rc == 198
            capture xtabond y1, pre(L.w)
            assert _rc == 198

            * xtvar rejects onestep + vce(wcrobust) and stores e(Sigma)
            capture xtvar y1 y2, onestep vce(wcrobust)
            assert _rc == 198
            xtvar y1 y2, lags(1)
            assert rowsof(e(Sigma)) == 2
            assert colsof(e(Sigma)) == 2

            * irf create enforces replace and rejects bogus statistic names
            irf create pvar1, step(4)
            capture irf create pvar1, step(4)
            assert _rc == 110
            irf create pvar1, step(4) replace
            capture irf table bogus_stat
            assert _rc == 198
            "#,
        )
        .expect("dynamic GMM and xtvar validation script succeeded");
}

```

Here are the patches and unit tests for **PR 5 (GEE, Binary RE/FE, Ordered RE & `xtmlogit`)**, covering `src/xt/gee_binary.rs`, `src/interpreter/xt/nonlinear.rs`, `src/xt/mlogit.rs`, and `src/interpreter/xt/mlogit.rs`. Two minor Stata 19 stripe-naming details are marked with inline `// TODO(oracle):` notes to confirm against `stata-corpus`.

---

### 1. `src/xt/gee_binary.rs`

#### A. Frozen-grid adaptive quadrature (`Aghermite` vs `Mvaghermite`), OIM Hessian smoothness & boundary `chibar2(01)`

In 1D random-effects binary and ordered models (`xtlogit, re`, `xtprobit, re`, `xtcloglog, re`, `xtologit`, `xtoprobit`), updating the panel posterior modes and scales `(m_i, s_i)` inside finite-difference Hessian perturbations introduces non-smooth grid jitter into `oim_vcov`, while `IntMethod::Aghermite` and `IntMethod::Mvaghermite` need distinct scale updates and a consistent `lnsig2u` score term.

1. **Separate `Mvaghermite` and `Aghermite` panel adaptation, and evaluate `ll_and_grad` on a fixed `panels_grid: &[(f64, f64)]`:**
* Let $(z_q, w_q^{\text{std}})$ be standard-normal Gauss–Hermite nodes and weights ($\int g(z)\phi(z)\,dz \approx \sum_q w_q^{\text{std}} g(z_q)$, where $z_q = \sqrt{2} x_q^{\text{phys}}$ and $w_q^{\text{std}} = w_q^{\text{phys}} / \sqrt{\pi}$).
* For `IntMethod::Ghermite`, $u_{iq} = \sigma_u z_q$, so $\frac{\partial u_{iq}}{\partial \ln \sigma_u^2} = \frac{1}{2} u_{iq}$ and the Gaussian prior cancels $\phi(z_q)$, giving log-node term $\ell_{iq} = \sum_t \ln f_{it}(x_{it}\beta + u_{iq})$ and gradient wrt $\tau = \ln \sigma_u^2$ equal to $\frac{1}{2} u_{iq} \sum_t \frac{\partial \ln f_{it}}{\partial \eta_{it}}$.
* For `IntMethod::Mvaghermite` and `IntMethod::Aghermite` with frozen outer grid $(m_i, s_i)$, $u_{iq} = m_i + s_i z_q$ does not depend on $(\beta, \tau)$ during inner score/Hessian evaluation:

$$\ell_{iq}(\beta, \tau) = \ln s_i - \frac{1}{2}\tau + \frac{1}{2} z_q^2 - \frac{u_{iq}^2}{2 e^{\tau}} + \sum_t \ln f_{it}(x_{it}\beta + u_{iq}), \qquad \frac{\partial \ell_{iq}}{\partial \tau} = -\frac{1}{2} + \frac{u_{iq}^2}{2 e^{\tau}}$$


* Update `(m_i, s_i)` in an outer adaptive loop (3–5 outer passes, setting $s_i = (-\partial^2 \ln g_i / \partial u^2\vert{}_{m_i})^{-1/2}$ for `Mvaghermite` and $s_i = \sigma_u$ at mode $m_i$ for mode-only `Aghermite`, or Naylor–Smith prior-initialized curvature—`// TODO(oracle): to verify against Stata 19 whether legacy intmethod(aghermite) fixes s_i = sigma_u at the posterior mode or uses Naylor-Smith curvature without inner re-centering`), then **keep `panels_grid` frozen** when computing `hess_from_grad` at convergence:



```rust
/// Compute 1D adaptive quadrature grid `(mode_i, scale_i)` for each panel at current `theta`.
fn adapt_panels_1d_grid<F>(
    n_panels: usize,
    sigma_u: f64,
    method: IntMethod,
    panel_log_cond: F, // Fn(panel_idx, u) -> (ll_cond, d1_u, d2_u)
) -> Vec<(f64, f64)>
where
    F: Fn(usize, f64) -> (f64, f64, f64),
{
    if matches!(method, IntMethod::Ghermite) {
        return vec![(0.0, sigma_u); n_panels];
    }
    let inv_sig2 = 1.0 / (sigma_u * sigma_u).max(1e-18);
    let mut grid = Vec::with_capacity(n_panels);
    for i in 0..n_panels {
        let mut u = 0.0_f64;
        let mut curv = inv_sig2;
        for _ in 0..15 {
            let (_ll, d1_c, d2_c) = panel_log_cond(i, u);
            let g1 = d1_c - u * inv_sig2;
            let neg_h = (-d2_c + inv_sig2).max(1e-10);
            curv = neg_h;
            let step = (g1 / neg_h).clamp(-3.0 * sigma_u.max(1.0), 3.0 * sigma_u.max(1.0));
            u += step;
            if step.abs() <= 1e-10 * (1.0 + u.abs()) {
                break;
            }
        }
        let scale = match method {
            IntMethod::Mvaghermite => (1.0 / curv).sqrt().clamp(1e-6, 1e4),
            IntMethod::Aghermite => sigma_u.clamp(1e-6, 1e4),
            IntMethod::Ghermite => sigma_u,
        };
        grid.push((u, scale));
    }
    grid
}

/// Evaluate panel log-likelihood and analytical gradient wrt `(beta_and_cuts..., lnsig2u)`
/// on a FIXED `panels_grid` so BFGS line searches and OIM finite-difference Hessians are C^2 smooth.
fn panel_quad_ll_grad_1d<F>(
    panel_idx: usize,
    grid_ms: (f64, f64),
    lnsig2u: f64,
    method: IntMethod,
    std_nodes: &[(f64, f64)], // (z_q, w_q_std) with \sum w_q_std * g(z_q) \approx E[g(Z)]
    n_lin_params: usize,
    mut eval_obs_sum: F, // FnMut(panel_idx, u_q, &mut grad_lin_buf) -> (ll_cond, d_ll_du)
    grad_total: &mut [f64],
) -> f64
where
    F: FnMut(usize, f64, &mut [f64]) -> (f64, f64),
{
    let sig2 = lnsig2u.clamp(-30.0, 30.0).exp();
    let sig = sig2.sqrt();
    let n_q = std_nodes.len();
    let mut log_terms = vec![f64::NEG_INFINITY; n_q];
    let mut node_grads = vec![vec![0.0; n_lin_params + 1]; n_q];
    let mut lin_buf = vec![0.0; n_lin_params];

    for (q, &(z_q, w_std)) in std_nodes.iter().enumerate() {
        if w_std <= 0.0 {
            continue;
        }
        lin_buf.fill(0.0);
        if matches!(method, IntMethod::Ghermite) {
            let u_q = sig * z_q;
            let (ll_c, d_du) = eval_obs_sum(panel_idx, u_q, &mut lin_buf);
            if !ll_c.is_finite() {
                continue;
            }
            log_terms[q] = w_std.ln() + ll_c;
            node_grads[q][..n_lin_params].copy_from_slice(&lin_buf);
            node_grads[q][n_lin_params] = 0.5 * u_q * d_du;
        } else {
            let (m_i, s_i) = grid_ms;
            let u_q = m_i + s_i * z_q;
            let (ll_c, _d_du) = eval_obs_sum(panel_idx, u_q, &mut lin_buf);
            if !ll_c.is_finite() {
                continue;
            }
            let log_jac_prior =
                s_i.ln() - 0.5 * lnsig2u + 0.5 * z_q * z_q - 0.5 * (u_q * u_q) / sig2;
            log_terms[q] = w_std.ln() + log_jac_prior + ll_c;
            node_grads[q][..n_lin_params].copy_from_slice(&lin_buf);
            node_grads[q][n_lin_params] = -0.5 + 0.5 * (u_q * u_q) / sig2;
        }
    }

    let max_lt = log_terms
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    if !max_lt.is_finite() {
        return f64::NEG_INFINITY;
    }
    let mut sum_exp = 0.0_f64;
    for &lt in &log_terms {
        if lt.is_finite() {
            sum_exp += (lt - max_lt).exp();
        }
    }
    if sum_exp <= 0.0 || !sum_exp.is_finite() {
        return f64::NEG_INFINITY;
    }
    let panel_ll = max_lt + sum_exp.ln();
    for q in 0..n_q {
        if log_terms[q].is_finite() {
            let w_post = ((log_terms[q] - max_lt).exp()) / sum_exp;
            for j in 0..=n_lin_params {
                grad_total[j] += w_post * node_grads[q][j];
            }
        }
    }
    panel_ll
}

```

2. **Boundary `chibar2(01)` $p$-value when `chi2_c <= 0.0`:**
In both `fit_xt_re_binary` and `fit_xt_re_ordered`, compute:

```rust
let chi2_c = (2.0 * (ll - ll_pooled)).max(0.0);
let p_c = if chi2_c <= 0.0 {
    1.0
} else {
    0.5 * crate::regression::chi2_sf(chi2_c, 1.0)
};

```

#### B. `fit_xtgee_engine` — Exchangeable $\alpha$ lower bound, SPD Cholesky check on $R_i$, `nmp` & `rgf`

In `fit_xtgee_engine` (`src/xt/gee_binary.rs`):

1. **Strict SPD Cholesky solve on $R_i$ (no silent identity-matrix fallback):**
* Bound `Exchangeable` $\alpha$ strictly above $-1 / (n_{\max} - 1)$ when $n_{\max} \ge 2$:
```rust
let alpha_min = if n_max > 1 {
    -1.0 / ((n_max - 1) as f64) + 1e-6
} else {
    -1.0 + 1e-6
};
alpha = alpha.clamp(alpha_min, 1.0 - 1e-6);

```


* Solve $R_i^{-1} M$ via a strict SPD Cholesky helper `chol_solve_spd(&ri_mat, &rhs)` instead of falling back to the identity matrix when `invert_matrix` fails. If $R_i$ is not positive definite (common with infeasible `stationary`, `nonstationary`, `unstructured`, or user `fixed` matrices), return `Err(crate::errors::rc_err(459, "working correlation matrix not positive definite; convergence not achieved"))`:



```rust
fn cholesky_spd(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = 0.5 * (a[i][j] + a[j][i]);
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if !s.is_finite() || s <= 1e-13 {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

fn chol_solve_vec(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i][k] * y[k];
        }
        y[i] = s / l[i][i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in (i + 1)..n {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

```

2. **`nmp` in correlation parameter denominators & `rgf` on Gaussian robust VCE:**
* Let `p_act` be the number of non-omitted regression parameters (`rank`), and `deduct = if spec.nmp { p_act as f64 } else { 0.0 }`:
* **Dispersion $\hat{\phi}$:** `phi = sum_pearson_sq / ((n_obs as f64 - deduct).max(1.0))` (unless overridden by `scale(dev)` or `scale(#)` or fixed at `1.0` for Bernoulli/Poisson without `scale(x2)`).
* **Exchangeable $\alpha$:** `denom_exch = (sum_ni_ni_minus_1 - deduct) * phi` (where `sum_ni_ni_minus_1 = \sum_i n_i (n_i - 1)`, or `0.5 * sum_ni_ni_minus_1 - deduct` when summing upper-triangle pairs $t < s$: $\hat{\alpha} = \frac{\sum_i \sum_{t < s} r_{it} r_{is}}{\hat{\phi} \left(\sum_i \frac{1}{2} n_i (n_i - 1) - \text{deduct}\right)}$).
* **AR($m$) / Stationary($m$):** For lag $k \in 1..=m$, divide $\sum_i \sum_{t} r_{it} r_{i,t-k}$ by $\hat{\phi} \left(\sum_i (n_i - k)_+ - \text{deduct}\right)$ (matching Liang & Zeger 1986 and `[XT] xtgee` Methods and formulas).
* **`rgf` multiplier:** When `spec.rgf` is true (only valid with `family(gaussian)` and `vce(robust)`), multiply the sandwich VCE by `(n_obs as f64 - 1.0) / ((n_obs.saturating_sub(p_act).max(1)) as f64)`.





---

### 2. `src/interpreter/xt/nonlinear.rs`

#### A. `exec_xtgee_v2` — Sort observations within panels by `(panel_order, time_val)` & strict option validation

1. **Sort collected estimation rows by `(panel_rank, time_val)` before building lags or calling `fit_xtgee_engine`:**
In `exec_xtgee_v2`, datasets using `i(ivar) t(tvar)` or loaded unsorted can have out-of-order rows within panels. Sort the valid sample row indices `sample_rows` before populating `(y, x, off, denom, pkeys, tvals)` while keeping `sample_mask[orig_row]` keyed to original dataset row positions:

```rust
        // Validate conflicting options before fitting:
        if offset_var.is_some() && exposure_var.is_some() {
            return Err(rc_err(
                198,
                "only one of offset() or exposure() can be specified",
            ));
        }
        if rgf && (!matches!(family, GeeFamily::Gaussian) || !vce_robust) {
            return Err(rc_err(
                198,
                "option rgf allowed only with family(gaussian) and vce(robust)",
            ));
        }

        // Sort `sample_rows` by (panel_first_seen_order, time_val_if_present, orig_row)
        // so time-dependent working correlations (ar, stationary, nonstationary, unstructured)
        // always see chronological within-panel observations even when the dataset is unsorted.
        let mut panel_order_map: HashMap<PanelKey, usize> = HashMap::new();
        for &r in &sample_rows {
            if let Some(pk) = PanelKey::from_cell(&ds.rows[r][pcol]) {
                let next_id = panel_order_map.len();
                panel_order_map.entry(pk).or_insert(next_id);
            }
        }
        if let Some(tc) = tcol {
            sample_rows.sort_by(|&a, &b| {
                let pa = PanelKey::from_cell(&ds.rows[a][pcol]).and_then(|k| panel_order_map.get(&k)).copied().unwrap_or(usize::MAX);
                let pb = PanelKey::from_cell(&ds.rows[b][pcol]).and_then(|k| panel_order_map.get(&k)).copied().unwrap_or(usize::MAX);
                pa.cmp(&pb)
                    .then_with(|| {
                        let ta = ds.rows[a][tc].as_number().unwrap_or(f64::INFINITY);
                        let tb = ds.rows[b][tc].as_number().unwrap_or(f64::INFINITY);
                        ta.total_cmp(&tb)
                    })
                    .then_with(|| a.cmp(&b))
            });
        } else {
            sample_rows.sort_by(|&a, &b| {
                let pa = PanelKey::from_cell(&ds.rows[a][pcol]).and_then(|k| panel_order_map.get(&k)).copied().unwrap_or(usize::MAX);
                let pb = PanelKey::from_cell(&ds.rows[b][pcol]).and_then(|k| panel_order_map.get(&k)).copied().unwrap_or(usize::MAX);
                pa.cmp(&pb).then_with(|| a.cmp(&b))
            });
        }

```

2. **Strict numeric option parsing & model-flag validation across `exec_xtgee_v2`, `exec_xtlogit_probit_cloglog`, and `exec_xtologit_oprobit`:**
* Reject conflicting model flags (`if (is_fe as u8 + is_re as u8 + is_pa as u8) > 1 { return Err(rc_err(198, "only one of fe, re, or pa is allowed")); }`), dual `offset()` + `exposure()` (`r(198)`), and `or` on `xtprobit`, `xtcloglog`, and `xtoprobit` (`r(198)`).
* Replace `.unwrap_or(...)` on `family(nbinomial #)`, `family(binomial #)`, `link(power #)`, `link(opower #)`, `corr(ar #)`, `corr(stationary #)`, `corr(nonstationary #)`, `intpoints(#)`, `iterate(#)`, and `tolerance(#)` with `.parse().map_err(|_| rc_err(198, ...))?` (requiring `intpoints >= 1`, `corr_lag >= 1`, `nbinomial_alpha > 0.0`, `tolerance > 0.0`).
* Store `("p_c", Cell::Number(res.p_c))` alongside `chi2_c` in `e_results` for RE binary and RE ordered models, suppress printing the `LR test of sigma_u=0` / `LR test vs. ologit/oprobit model` line whenever `matches!(vce, VceMode::Robust | VceMode::Cluster(_))`, and build `r(table)` with `eform = show_or` (`df = f64::NAN`, `crit = zcrit`, `eform = if show_or { 1.0 } else { 0.0 }`) on initial estimation as well as replay.



#### B. `exec_xt_nonlinear_margins` — Implement `dydx(...)` for Ordered RE (`xtologit` / `xtoprobit`)

In Case A (`XtNonlinearKind::OrderedRe`) of `exec_xt_nonlinear_margins`, check `if let Some(ref dydx_raw) = opts.dydx_raw` before building predictive margins so `margins, dydx(...)` after `xtologit` and `xtoprobit` computes average or `atmeans` marginal effects across the requested outcome(s):

```rust
        // Inside Case A (`OrderedRe`) of `exec_xt_nonlinear_margins`:
        // `eval_ord_prob(th, row_idx, ovs, cat_idx, use_atmeans, atmeans_ctx)` evaluates
        // Pr(y = cat[cat_idx]) integrated over u_i ~ N(0, exp(th[lnsig2u_idx])) (or u_i = 0 for `pu0`)
        // or linear prediction `xb` when `predict(xb)` is requested.
        if let Some(ref dydx_raw) = opts.dydx_raw {
            let dvars = resolve_xt_dydx_vars(ds, dydx_raw, &meta.term_names)?;
            let target_outcomes: Vec<(usize, String)> = if is_xb_pred {
                vec![(0, String::new())]
            } else if let Some(ci) = specific_cat_idx {
                vec![(ci, fmt_margin_num(meta.categories[ci]))]
            } else {
                meta.categories
                    .iter()
                    .enumerate()
                    .map(|(ci, &cv)| (ci, fmt_margin_num(cv)))
                    .collect()
            };
            let multi_out = target_outcomes.len() > 1;
            let multi_at = at_grid.len() > 1;
            let multi_m = m_grid.len() > 1;

            let mut labels: Vec<String> = Vec::new();
            let mut estimates: Vec<f64> = Vec::new();
            let mut grads: Vec<Vec<f64>> = Vec::new();

            for dv in &dvars {
                let dcol = ds.column_index(dv)?;
                let factor_lvls = detect_factor_levels_in_terms(ds, dcol, dv, &meta.term_names, &est_rows);

                if !factor_lvls.is_empty() {
                    let base_lv = factor_lvls[0];
                    for &lv in &factor_lvls[1..] {
                        let f_disp = format!("{}.{dv}", fmt_margin_num(lv));
                        for (ci, out_lbl) in &target_outcomes {
                            for (ai, (at_ov, _)) in at_grid.iter().enumerate() {
                                for (m_ov, m_lbl) in &m_grid {
                                    let mut base_ov = at_ov.clone();
                                    for &(mc, mv) in m_ov {
                                        base_ov.retain(|&(c, _)| c != mc);
                                        base_ov.push((mc, mv));
                                    }
                                    let eval_me = |th: &[f64]| -> f64 {
                                        let mut o1 = base_ov.clone();
                                        o1.retain(|&(c, _)| c != dcol);
                                        o1.push((dcol, lv));
                                        let mut o0 = base_ov.clone();
                                        o0.retain(|&(c, _)| c != dcol);
                                        o0.push((dcol, base_lv));
                                        if opts.atmeans {
                                            eval_ord_atmeans(th, &o1, *ci) - eval_ord_atmeans(th, &o0, *ci)
                                        } else {
                                            let mut s = 0.0;
                                            let mut cnt = 0usize;
                                            for &r in &est_rows {
                                                if let (Some(p1), Some(p0)) = (
                                                    eval_ord_row(th, r, &o1, *ci),
                                                    eval_ord_row(th, r, &o0, *ci),
                                                ) {
                                                    s += p1 - p0;
                                                    cnt += 1;
                                                }
                                            }
                                            if cnt > 0 { s / (cnt as f64) } else { f64::NAN }
                                        }
                                    };
                                    let est = eval_me(&meta.theta_full);
                                    let grad = num_grad(&meta.theta_full, &eval_me);
                                    labels.push(format_ord_dydx_label(
                                        &f_disp,
                                        multi_out.then_some(out_lbl.as_str()),
                                        multi_at.then_some(ai + 1),
                                        multi_m.then_some(m_lbl.as_str()),
                                    ));
                                    estimates.push(est);
                                    grads.push(grad);
                                }
                            }
                        }
                    }
                } else {
                    for (ci, out_lbl) in &target_outcomes {
                        for (ai, (at_ov, _)) in at_grid.iter().enumerate() {
                            for (m_ov, m_lbl) in &m_grid {
                                let mut base_ov = at_ov.clone();
                                for &(mc, mv) in m_ov {
                                    base_ov.retain(|&(c, _)| c != mc);
                                    base_ov.push((mc, mv));
                                }
                                let eval_me = |th: &[f64]| -> f64 {
                                    if opts.atmeans {
                                        let x0 = base_ov
                                            .iter()
                                            .find(|&&(c, _)| c == dcol)
                                            .map(|&(_, v)| v)
                                            .unwrap_or_else(|| atmeans_ctx.col_mean(dcol));
                                        let h = 1e-5 * x0.abs().max(1.0);
                                        let mut op = base_ov.clone();
                                        op.retain(|&(c, _)| c != dcol);
                                        op.push((dcol, x0 + h));
                                        let mut om = base_ov.clone();
                                        om.retain(|&(c, _)| c != dcol);
                                        om.push((dcol, x0 - h));
                                        (eval_ord_atmeans(th, &op, *ci) - eval_ord_atmeans(th, &om, *ci))
                                            / (2.0 * h)
                                    } else {
                                        let mut s = 0.0;
                                        let mut cnt = 0usize;
                                        for &r in &est_rows {
                                            let Some(x0) = base_ov
                                                .iter()
                                                .find(|&&(c, _)| c == dcol)
                                                .map(|&(_, v)| v)
                                                .or_else(|| ds.rows[r][dcol].as_number())
                                            else {
                                                continue;
                                            };
                                            let h = 1e-5 * x0.abs().max(1.0);
                                            let mut op = base_ov.clone();
                                            op.retain(|&(c, _)| c != dcol);
                                            op.push((dcol, x0 + h));
                                            let mut om = base_ov.clone();
                                            om.retain(|&(c, _)| c != dcol);
                                            om.push((dcol, x0 - h));
                                            if let (Some(fp), Some(fm)) = (
                                                eval_ord_row(th, r, &op, *ci),
                                                eval_ord_row(th, r, &om, *ci),
                                            ) {
                                                s += (fp - fm) / (2.0 * h);
                                                cnt += 1;
                                            }
                                        }
                                        if cnt > 0 { s / (cnt as f64) } else { f64::NAN }
                                    }
                                };
                                let est = eval_me(&meta.theta_full);
                                let grad = num_grad(&meta.theta_full, &eval_me);
                                labels.push(format_ord_dydx_label(
                                    dv,
                                    multi_out.then_some(out_lbl.as_str()),
                                    multi_at.then_some(ai + 1),
                                    multi_m.then_some(m_lbl.as_str()),
                                ));
                                estimates.push(est);
                                grads.push(grad);
                            }
                        }
                    }
                }
            }

            return self.finish_xt_margins_output(
                if m_grid.len() > 1 || at_grid.len() > 1 {
                    "Conditional marginal effects"
                } else {
                    "Average marginal effects"
                },
                &expr_label,
                Some(&dvars),
                est_rows.len(),
                &meta.vcov_full,
                &labels,
                &estimates,
                &grads,
                &opts,
                quiet,
            );
        }

```

#### C. `exec_xt_nonlinear_predict` — Panel-wide `xtlogit, fe` `pc1`/`score`, `nooffset` & Ordered RE arity

1. **`nooffset` wired everywhere:** Pass `let use_offset = !nooffset;` into `eval_xb(r, use_offset)` across Ordered RE (`xb`, `pr`, `pu0`), FE Logit (`xb`, `pc1`, `pu0`, `score`), RE Binary (`xb`, `pr`, `pu0`), and GEE (`mu`, `rate`, `xb`, `score`—keeping `rate` at `eval_xb(r, false)` per `[XT] xtgee postestimation`).
2. **`xtlogit, fe` `pc1` and `score` computed on full panels before applying `if`/`in` `mask[r]`:**

```rust
        // Inside `XtNonlinearKind::FeLogit`:
        "pc1" => {
            // Group ALL non-missing observations of each panel across `0..n_rows`
            // (do NOT pre-filter by `mask[r]` or `meta.sample_mask`, so subsetting `if t == 2`
            // or predicting on constant-outcome panels still uses the complete panel denominator!).
            let pcol = ds.column_index(&meta.ivar)?;
            let mut panel_rows: HashMap<PanelKey, Vec<(usize, f64)>> = HashMap::new();
            for r in 0..n_rows {
                let Some(pk) = PanelKey::from_cell(&ds.rows[r][pcol]) else {
                    continue;
                };
                if let Some(xb) = eval_xb(r, !nooffset) {
                    panel_rows.entry(pk).or_default().push((r, xb));
                }
            }
            let mut pc1_all = vec![None; n_rows];
            for entries in panel_rows.values() {
                let max_xb = entries
                    .iter()
                    .map(|&(_, v)| v)
                    .fold(f64::NEG_INFINITY, f64::max);
                let denom: f64 = entries.iter().map(|&(_, v)| (v - max_xb).exp()).sum();
                if denom > 0.0 && denom.is_finite() {
                    for &(r, xb) in entries {
                        pc1_all[r] = Some((xb - max_xb).exp() / denom);
                    }
                }
            }
            for r in 0..n_rows {
                if mask[r] {
                    if let Some(p) = pc1_all[r] {
                        out[r] = Cell::Number(p);
                    }
                }
            }
        }
        "score" => {
            // Compute conditional likelihood scores u_{it} = y_{it} - P(Y_{it}=1 | \sum_s Y_{is} = k_i)
            // using each panel's complete estimation-sample group before masking output rows by `mask[r]`.
            let pcol = ds.column_index(&meta.ivar)?;
            let dcol = ds.column_index(&meta.depvar)?;
            let mut panel_obs: HashMap<PanelKey, Vec<(usize, bool, f64)>> = HashMap::new();
            for r in 0..n_rows {
                if !meta.sample_mask.get(r).copied().unwrap_or(true) {
                    continue;
                }
                let Some(pk) = PanelKey::from_cell(&ds.rows[r][pcol]) else {
                    continue;
                };
                let Some(yv) = ds.rows[r][dcol].as_number() else {
                    continue;
                };
                let Some(xb) = eval_xb(r, !nooffset) else {
                    continue;
                };
                panel_obs.entry(pk).or_default().push((r, yv != 0.0, xb));
            }
            let mut score_all = vec![None; n_rows];
            for entries in panel_obs.values() {
                let k_pos = entries.iter().filter(|&&(_, y, _)| y).count();
                if k_pos == 0 || k_pos == entries.len() {
                    // Constant-outcome panels contribute 0 to clogit conditional log-likelihood
                    continue;
                }
                let etas: Vec<f64> = entries.iter().map(|&(_, _, xb)| xb).collect();
                let cond_probs = clogit_conditional_marginal_probs(&etas, k_pos);
                for (idx, &(r, y_pos, _)) in entries.iter().enumerate() {
                    let y_num = if y_pos { 1.0 } else { 0.0 };
                    score_all[r] = Some(y_num - cond_probs[idx]);
                }
            }
            for r in 0..n_rows {
                if mask[r] {
                    if let Some(s) = score_all[r] {
                        out[r] = Cell::Number(s);
                    }
                }
            }
        }

```

3. **Ordered RE `predict` output-variable count validation:**
Use `let (vtype, out_vars) = parse_xt_predict_vars(&vars_raw)?;`:
* If `stat == "xb" || stat == "stdp" || outcome_opt.is_some()`, require `out_vars.len() == 1` (returning `rc_err(103, "too many variables specified")` if `> 1`).
* If `(stat == "pr" || stat == "pu0") && outcome_opt.is_none()`, allow `out_vars.len() == k_cats` (generating all $K$ outcome probabilities) or `out_vars.len() == 1` (defaulting to outcome `#1`), and return `rc_err(102, "too few variables specified")` when `1 < out_vars.len() < k_cats` or `rc_err(103, "too many variables specified")` when `out_vars.len() > k_cats`.



---

### 3. `src/xt/mlogit.rs` & `src/interpreter/xt/mlogit.rs`

#### A. Fix `chol_from_theta` `Exchangeable` OOB panic & `Shared` EB length (`src/interpreter/xt/mlogit.rs` & `src/xt/mlogit.rs`)

1. **Replace `XtmlogitCov::Exchangeable` in `chol_from_theta` (`src/interpreter/xt/mlogit.rs`)** so every diagonal entry reads the single common variance `th[v_off]` instead of indexing `th[v_off + k]` (which overwrote `sig[1][1]` with the covariance for $K = 3$ and panicked out of bounds for $K \ge 4$):

```rust
        XtmlogitCov::Exchangeable => {
            let var_u = th[v_off].max(1e-12);
            let raw_cov = if v_off + 1 < th.len() {
                th[v_off + 1]
            } else {
                0.0
            };
            // Keep Sigma_u strictly SPD: -(1 / (r - 1)) * var_u < cov_u < var_u
            let lo = if r > 1 {
                -var_u / ((r - 1) as f64) + 1e-9 * var_u
            } else {
                -var_u + 1e-9 * var_u
            };
            let hi = var_u - 1e-9 * var_u;
            let cov_u = raw_cov.clamp(lo, hi);
            for k in 0..r {
                sig[k][k] = var_u;
                for j in 0..k {
                    sig[k][j] = cov_u;
                    sig[j][k] = cov_u;
                }
            }
        }

```

2. **Safe `Shared` random-effect indexing in `exec_xtmlogit_predict` & `fit_xtmlogit_re`:**
* When computing empirical Bayes modes `panel_eb_u` under `XtmlogitCov::Shared` (latent dimension `dim = 1`), expand the scalar mode $\hat{u}_i$ to `vec![u_hat_i; r]` in `fit_xtmlogit_re`, and in `exec_xtmlogit_predict` read `let u_k = u_eb.get(k).or_else(|| u_eb.first()).copied().unwrap_or(0.0);` so deserialized `.ster` files with 1-element `u_eb` vectors cannot panic either.




3. **`chibar2(01)` $p$-value & variance stripe names in `fit_xtmlogit_re`:**
* When `df_c == 1` (`XtmlogitCov::Shared` or `XtmlogitCov::Identity`), the single variance parameter lies on the $[0, \infty)$ boundary, so the pooled LR test follows a 50:50 $\bar{\chi}^2_{01}$ mixture:



```rust
let chi2_c = (2.0 * (ll - ll_pooled)).max(0.0);
let p_c = if chi2_c <= 0.0 {
    1.0
} else if df_c == 1 {
    0.5 * crate::regression::chi2_sf(chi2_c, 1.0)
} else {
    // TODO(oracle): to verify against Stata 19 `xtmlogit, re` for J >= 3 under `independent`
    // whether Stata reports exact chibar2 mixture weights or conservative chi2(df_c).
    crate::regression::chi2_sf(chi2_c, df_c as f64)
};

```

* `// TODO(oracle): to verify against Stata 19 xtmlogit, re covariance(shared) and covariance(identity) whether the variance parameter stripe in e(b) is "/:var(u)" or "/:var(u1)"` (note that with PR 1's `resolve_est_coef`, you can also accept `_b[/var(u)]` as an alias if needed).

#### B. Overflow-safe `multinomial_count`, `Mt64` `rsample()` seeding & Stata 19 `xtmlogit` option parity

1. **Overflow-safe `multinomial_count` (`src/xt/mlogit.rs`):**
For a panel of length $T_i$ with outcome counts $(c_1, \dots, c_J)$, $K_i = \frac{T_i!}{\prod_{j=1}^J c_j!} = \prod_{j=1}^J \binom{\sum_{m=1}^j c_m}{c_j}$. Compute each binomial factor with exact GCD cancellation and `u128::checked_mul`, saturating at `u128::MAX` instead of overflowing in debug or wrapping in release:

```rust
fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn checked_binom_u128(n: usize, k: usize) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    let k = k.min(n - k);
    if k == 0 {
        return Some(1);
    }
    let mut num = 1u128;
    for i in 1..=k {
        let mut mul = (n - k + i) as u128;
        let mut div = i as u128;
        let g1 = gcd_u128(mul, div);
        mul /= g1;
        div /= g1;
        let g2 = gcd_u128(num, div);
        num /= g2;
        div /= g2;
        debug_assert_eq!(div, 1);
        num = num.checked_mul(mul)?;
    }
    Some(num)
}

pub fn multinomial_count(counts: &[usize]) -> u128 {
    let mut total_n = 0usize;
    let mut prod = 1u128;
    for &c in counts {
        if c == 0 {
            continue;
        }
        total_n += c;
        let Some(b) = checked_binom_u128(total_n, c) else {
            return u128::MAX;
        };
        let Some(next) = prod.checked_mul(b) else {
            return u128::MAX;
        };
        prod = next;
    }
    prod
}

```

2. **Wire session `Mt64` (`self.rng_state`) and Stata 19 `rsample()` rules into `exec_xtmlogit` & `fit_xtmlogit_fe`:**
Per `[XT] xtmlogit` (p. 6):
* `rsample(#[, rseed(#s)])` requires `0 < # < 100` (or `<= 100`), requires a time variable set via `xtset` (`if rsample_pct.is_some() && time_var.is_none() { return Err(rc_err(459, "time variable must be xtset when option rsample() is specified")); }`), sorts each panel's observations by `time_var`, defaults VCE to `vce(robust)` (clustered on `panel_var`) when no explicit `vce()` was specified, draws $L_i = \lceil (\# / 100) K_i \rceil$ sampled permutations **plus** the observed outcome sequence ($L_i + 1$ total), and uses the interpreter's active `Mt64` stream (`&mut *self.rng_state.borrow_mut()`, reseeding it first when `rseed(#s)` is given):





```rust
        // In `exec_xtmlogit`:
        // 1) Allow intercept-only RE models (`xtmlogit depvar`), rejecting empty `rhs_tokens` ONLY for `is_fe`:
        if is_fe && rhs_tokens.is_empty() {
            return Err(rc_err(102, "too few variables specified"));
        }
        // 2) When `rsample()` is specified on `xtmlogit, fe`:
        if rsample_opt.is_some() && time_var.is_none() {
            return Err(rc_err(
                459,
                "time variable required with option rsample(); use xtset",
            ));
        }
        let eff_vce = match explicit_vce {
            Some(v) => v,
            None if is_fe && rsample_opt.is_some() => VceMode::Cluster(panel_var.clone()),
            None => VceMode::Oim,
        };
        if let Some((_, Some(seed_val))) = rsample_opt {
            self.rng_state.borrow_mut().reseed(seed_val);
        }
        // Sort panel observations chronologically when `time_var` is present before calling `fit_xtmlogit_fe(..., &mut *self.rng_state.borrow_mut())`.

```

3. **`r(table)`, pooled LR footer & multi-variable `margins` in `src/interpreter/xt/mlogit.rs`:**
* In `build_r_table_ml`, populate `df = f64::NAN`, `crit = zcrit`, and `eform = if rrr { 1.0 } else { 0.0 }` (leaving variance/covariance rows un-exponentiated with `eform = 0.0`).
* Suppress the `LR test vs. multinomial logit` footer line when `matches!(vce, VceMode::Robust | VceMode::Cluster(_))`.
* In `exec_xtmlogit_margins`, replace the single-variable `main_vars.split_whitespace().next()` lookup with PR 1's `expand_marginlist_levels(ds, &main_vars, &est_rows)?` and `self.select_xt_margins_rows(ds, &qualifiers, &meta.sample_mask, opts.noesample)?`.



---

### 4. PR 5 Unit Tests

Append these unit tests to `src/xt/mlogit.rs`, `src/xt/gee_binary.rs`, and an interpreter integration test module:

```rust
// --- In src/xt/mlogit.rs (`mod pr5_tests`) ---
#[cfg(test)]
mod pr5_tests {
    use super::*;

    #[test]
    fn multinomial_count_exact_and_saturates_without_overflow() {
        // 4! / (2! 1! 1!) = 12
        assert_eq!(multinomial_count(&[2, 1, 1]), 12);
        // 10! / (3! 3! 4!) = 4200
        assert_eq!(multinomial_count(&[3, 3, 4]), 4200);
        // Large panel (60 obs across 4 categories = 60! / (15!)^4 > 2^107, or 100 across 5 > 2^128)
        // must saturate cleanly to u128::MAX instead of panicking or wrapping!
        assert_eq!(multinomial_count(&[25, 25, 25, 25, 25]), u128::MAX);
    }
}

```

```rust
// --- Interpreter-level PR 5 tests (e.g. in tests/xt_nonlinear_mlogit_pr5.rs) ---
#[test]
fn pr5_xtmlogit_exchangeable_4cat_no_panic_and_fe_rsample_uses_set_seed() {
    let mut interp = Interpreter::new();
    interp
        .exec_script(
            r#"
            clear
            set seed 20261230
            set obs 120
            gen id = ceil(_n / 6)
            bysort id: gen t = _n
            xtset id t
            gen x = sin(_n * 1.3) + 0.2 * t
            * 4 outcomes (R = 3 non-base equations) previously panicked in Exchangeable chol_from_theta!
            gen y = 1 + mod(_n + floor(2 * (x > 0)), 4)

            xtmlogit y x, re covariance(exchangeable) intpoints(5)
            margins, dydx(x)
            predict p1 p2 p3 p4, pr

            xtmlogit y x, re covariance(shared) intpoints(5)
            predict ps1 ps2 ps3 ps4, pr

            * Intercept-only RE xtmlogit is valid
            xtmlogit y, re intpoints(5)

            * xtmlogit, fe rsample() draws reproducibly from session `set seed`
            set seed 98765
            xtmlogit y x, fe rsample(40)
            scalar b1 = _b[x]
            set seed 98765
            xtmlogit y x, fe rsample(40)
            assert reldif(b1, _b[x]) < 1e-12
            "#,
        )
        .expect("xtmlogit PR 5 checks succeeded");
}

#[test]
fn pr5_xtologit_margins_dydx_xtlogit_fe_pc1_subset_and_xtgee_unsorted_ar1() {
    let mut interp = Interpreter::new();
    interp
        .exec_script(
            r#"
            clear
            set obs 80
            gen id = ceil(_n / 5)
            bysort id: gen t = _n
            xtset id t
            gen x = cos(_n * 0.9) + 0.15 * t
            gen y_ord = 1 + (x + sin(id) > -0.3) + (x + sin(id) > 0.6)
            gen y_bin = (x + 0.4 * sin(id * 1.7) > 0)

            * 1) xtologit margins, dydx(x) returnsdy/dx rather than predictive margins
            xtologit y_ord x, intpoints(7)
            margins, dydx(x) predict(outcome(3))
            assert r(derivatives) == "dy/dx"
            matrix B = r(b)
            * Positive slope on x must yield positive dy/dx on highest outcome!
            assert (_b[x] > 0 & B[1,1] > 0) | (_b[x] < 0 & B[1,1] < 0)

            * 2) xtlogit, fe predict pc1 with `if` subset matches full-panel pc1 on selected rows
            xtlogit y_bin x, fe
            predict double pc_full, pc1
            predict double pc_sub if t == 2, pc1
            gen double diff_pc = abs(pc_full - pc_sub) if t == 2
            quietly summarize diff_pc
            assert r(max) < 1e-12

            * 3) xtgee corr(ar 1) gives identical estimates regardless of dataset sort order
            xtgee y_ord x, family(gaussian) corr(ar 1)
            scalar b_sorted = _b[x]
            gen double rev_t = -t
            sort id rev_t
            xtgee y_ord x, family(gaussian) corr(ar 1) i(id) t(t)
            assert reldif(b_sorted, _b[x]) < 1e-12
            "#,
        )
        .expect("nonlinear PR 5 checks succeeded");
}

```

Here are the patches and unit tests for **PR 6 (Count, Censored, Survival & Sample Selection)** across `src/xt/count_cens_surv.rs`, `src/interpreter/xt/count_cens.rs`, and `src/interpreter/xt/surv_heckman.rs`, completing the 6-PR rollout. Inline `// TODO(oracle):` markers note the two postestimation conventions to verify against `stata-corpus`.

---

### 1. `src/xt/count_cens_surv.rs`

#### A. Frozen-grid 1D/2D adaptive quadrature (`Aghermite` vs `Mvaghermite`), smooth OIM Hessians & boundary `chibar2(01)`

Re-running Newton mode/curvature searches inside finite-difference Hessian evaluations introduces grid jitter into `oim_vcov`. Update the 1D quadrature models (`fit_xtpoisson_normal`, `fit_xt_re_intreg`, `fit_xtstreg`) and the 2D quadrature model (`fit_xtheckman`) so `(mode, scale)` grids are adapted in outer passes and **frozen** during BFGS line searches and when calling `hess_from_grad`:

```rust
/// 2D adaptive quadrature panel transform `u = mode + chol * z` for `xtheckman`.
#[derive(Clone, Copy, Debug)]
struct PanelGrid2D {
    mode: [f64; 2],
    chol: [[f64; 2]; 2], // lower-triangular: [[l00, 0.0], [l10, l11]]
    log_det_chol: f64,
}

fn cholesky_2x2(a00: f64, a10: f64, a11: f64) -> Option<([[f64; 2]; 2], f64)> {
    if !a00.is_finite() || a00 <= 1e-15 {
        return None;
    }
    let l00 = a00.sqrt();
    let l10 = a10 / l00;
    let rem = a11 - l10 * l10;
    if !rem.is_finite() || rem <= 1e-15 {
        return None;
    }
    let l11 = rem.sqrt();
    Some(([[l00, 0.0], [l10, l11]], (l00 * l11).ln()))
}

fn adapt_panels_2d_grid<F>(
    n_panels: usize,
    prior_cov: [[f64; 2]; 2],
    method: IntMethod,
    panel_cond_ll: F, // Fn(panel_idx, u1, u2) -> f64
) -> Vec<PanelGrid2D>
where
    F: Fn(usize, f64, f64) -> f64,
{
    let (prior_chol, prior_log_det) =
        cholesky_2x2(prior_cov[0][0], prior_cov[1][0], prior_cov[1][1])
            .unwrap_or(([[1.0, 0.0], [0.0, 1.0]], 0.0));
    if matches!(method, IntMethod::Ghermite) {
        return vec![
            PanelGrid2D {
                mode: [0.0, 0.0],
                chol: prior_chol,
                log_det_chol: prior_log_det,
            };
            n_panels
        ];
    }

    let det_p = (prior_cov[0][0] * prior_cov[1][1] - prior_cov[1][0].powi(2)).max(1e-15);
    let p_inv = [
        [prior_cov[1][1] / det_p, -prior_cov[1][0] / det_p],
        [-prior_cov[1][0] / det_p, prior_cov[0][0] / det_p],
    ];

    let mut grids = Vec::with_capacity(n_panels);
    let h = 1e-4;
    for i in 0..n_panels {
        let mut u = [0.0_f64, 0.0_f64];
        let mut neg_h = p_inv;
        let eval_post = |u0: f64, u1: f64| -> f64 {
            let ll = panel_cond_ll(i, u0, u1);
            let prior_q = 0.5
                * (p_inv[0][0] * u0 * u0 + 2.0 * p_inv[0][1] * u0 * u1 + p_inv[1][1] * u1 * u1);
            ll - prior_q
        };
        for _ in 0..12 {
            let f0 = eval_post(u[0], u[1]);
            if !f0.is_finite() {
                break;
            }
            let fp0 = eval_post(u[0] + h, u[1]);
            let fm0 = eval_post(u[0] - h, u[1]);
            let fp1 = eval_post(u[0], u[1] + h);
            let fm1 = eval_post(u[0], u[1] - h);
            let fpp = eval_post(u[0] + h, u[1] + h);
            let fpm = eval_post(u[0] + h, u[1] - h);
            let fmp = eval_post(u[0] - h, u[1] + h);
            let fmm = eval_post(u[0] - h, u[1] - h);

            let g0 = (fp0 - fm0) / (2.0 * h);
            let g1 = (fp1 - fm1) / (2.0 * h);
            let h00 = -((fp0 - 2.0 * f0 + fm0) / (h * h));
            let h11 = -((fp1 - 2.0 * f0 + fm1) / (h * h));
            let h01 = -((fpp - fpm - fmp + fmm) / (4.0 * h * h));
            let det_h = h00 * h11 - h01 * h01;
            if h00 <= 1e-10 || det_h <= 1e-12 || !det_h.is_finite() {
                break;
            }
            neg_h = [[h00, h01], [h01, h11]];
            let step0 = ((h11 * g0 - h01 * g1) / det_h).clamp(-2.0, 2.0);
            let step1 = ((-h01 * g0 + h00 * g1) / det_h).clamp(-2.0, 2.0);
            u[0] += step0;
            u[1] += step1;
            if step0.hypot(step1) <= 1e-8 * (1.0 + u[0].hypot(u[1])) {
                break;
            }
        }
        let (chol, log_det_chol) = match method {
            IntMethod::Mvaghermite => {
                let det_h = (neg_h[0][0] * neg_h[1][1] - neg_h[0][1].powi(2)).max(1e-15);
                let inv00 = neg_h[1][1] / det_h;
                let inv10 = -neg_h[0][1] / det_h;
                let inv11 = neg_h[0][0] / det_h;
                cholesky_2x2(inv00, inv10, inv11).unwrap_or((prior_chol, prior_log_det))
            }
            IntMethod::Aghermite | IntMethod::Ghermite => (prior_chol, prior_log_det),
        };
        grids.push(PanelGrid2D {
            mode: u,
            chol,
            log_det_chol,
        });
    }
    grids
}

```

At convergence of `fit_xtpoisson_normal`, `fit_xt_re_intreg`, `fit_xtstreg`, and `fit_xtheckman`, refresh `panels_grid` one final time, run a short fixed-grid BFGS polish (`max_iter = 25`), and compute `hess_from_grad` holding `panels_grid` **constant**. Also guard the pooled LR boundary across all RE estimators in `count_cens_surv.rs`:

```rust
let chi2_c = (2.0 * (ll - ll_pooled)).max(0.0);
let p_c = if chi2_c <= 0.0 {
    1.0
} else {
    0.5 * crate::regression::chi2_sf(chi2_c, 1.0)
};

```

And at the top of `fit_xtheckman`, guard empty selected subsamples before calling `ols_init`:

```rust
if xs_sel.is_empty() {
    return Err(crate::errors::rc_err(2000, "no selected observations"));
}

```

#### B. Multi-record `_t0` survival likelihood & 2-parameter `SurvDist::Gamma` (`/logs`) in `fit_xtstreg`

In Stata 19's `xtstreg` (and `mestreg` / `gsem`), each survival record has trivariate response $(t_0, t, d)$ with log-likelihood contribution $\ell(t, t_0, d) = d \ln f(t) + (1 - d) \ln S(t) - \ln S(t_0)$, and `distribution(gamma)` is the 2-parameter Gamma survival model parameterized by mean $\mu = \exp(z)$ and log-scale `/logs` ($s = \exp(\text{logs})$, shape $k = s^{-2}$).

```rust
/// Stable log upper-tail incomplete gamma ln Q(k, w) = ln(gammaptail(k, w)) for k > 0, w >= 0.
pub fn ln_gammaptail_stable(k: f64, w: f64) -> f64 {
    if w <= 0.0 {
        return 0.0;
    }
    if let Some(q) = crate::distributions::gammaptail(k, w) {
        if q > 1e-250 && q.is_finite() {
            return q.ln();
        }
    }
    // Asymptotic expansion for large w >> k:
    // Q(k, w) ~ w^{k - 1} e^{-w} / Gamma(k) * [1 + (k - 1)/w + (k - 1)(k - 2)/w^2]
    let lg = crate::regression::ln_gamma(k);
    let inv_w = 1.0 / w;
    let corr = (1.0 + (k - 1.0) * inv_w * (1.0 + (k - 2.0) * inv_w)).max(1e-30);
    (k - 1.0) * w.ln() - w - lg + corr.ln()
}

/// Evaluate `(ln_f(t), ln_S(t))` for `t > 0` given linear predictor `eta = xb + offset + u_i`
/// and shape/scale ancillary `anc1` (`/ln_p`, `/lnsigma`, `/lngamma`, or `/logs`).
pub fn surv_log_f_and_log_s(
    dist: SurvDist,
    use_time: bool,
    t: f64,
    eta: f64,
    anc1: f64,
) -> (f64, f64) {
    let ln_t = t.ln();
    match (dist, use_time) {
        (SurvDist::Exponential, false) => {
            // PH: h(t) = exp(eta), S(t) = exp(-exp(eta) * t)
            let lam = eta.clamp(-500.0, 500.0).exp();
            let h_cum = lam * t;
            (eta - h_cum, -h_cum)
        }
        (SurvDist::Exponential, true) => {
            // AFT: h(t) = exp(-eta), S(t) = exp(-exp(-eta) * t)
            let lam = (-eta).clamp(-500.0, 500.0).exp();
            let h_cum = lam * t;
            (-eta - h_cum, -h_cum)
        }
        (SurvDist::Weibull, false) => {
            // PH: S(t) = exp(-exp(eta) * t^p), f(t) = p * exp(eta) * t^{p-1} * S(t), p = exp(ln_p)
            let ln_p = anc1.clamp(-20.0, 20.0);
            let p = ln_p.exp();
            let log_h_cum = (eta + p * ln_t).clamp(-500.0, 500.0);
            let h_cum = log_h_cum.exp();
            (ln_p + eta + (p - 1.0) * ln_t - h_cum, -h_cum)
        }
        (SurvDist::Weibull, true) => {
            // AFT: S(t) = exp(-(exp(-eta) * t)^p), p = exp(ln_p)
            let ln_p = anc1.clamp(-20.0, 20.0);
            let p = ln_p.exp();
            let log_h_cum = (p * (ln_t - eta)).clamp(-500.0, 500.0);
            let h_cum = log_h_cum.exp();
            (ln_p - p * eta + (p - 1.0) * ln_t - h_cum, -h_cum)
        }
        (SurvDist::Lognormal, _) => {
            // AFT: anc1 = /lnsigma, s = exp(lnsigma)
            let ln_s = anc1.clamp(-20.0, 20.0);
            let s = ln_s.exp();
            let z = (ln_t - eta) / s;
            let ln_f = -0.5 * (2.0 * std::f64::consts::PI).ln() - ln_s - ln_t - 0.5 * z * z;
            let ln_surv = crate::distributions::lnnormal(-z).unwrap_or(-0.5 * z * z);
            (ln_f, ln_surv)
        }
        (SurvDist::Loglogistic, _) => {
            // AFT: anc1 = /lngamma, gamma = exp(lngamma)
            let ln_g = anc1.clamp(-20.0, 20.0);
            let g = ln_g.exp();
            let z = (ln_t - eta) / g;
            // ln(1 + e^z) computed stably
            let softplus = if z > 35.0 { z } else { z.exp().ln_1p() };
            let ln_surv = -softplus;
            let ln_f = -ln_g - ln_t + z - 2.0 * softplus;
            (ln_f, ln_surv)
        }
        (SurvDist::Gamma, _) => {
            // 2-parameter Gamma AFT: anc1 = /logs, s = exp(logs), shape k = s^{-2} = exp(-2 * logs)
            let logs = anc1.clamp(-15.0, 15.0);
            let k = (-2.0 * logs).exp();
            let ln_w = (-2.0 * logs + ln_t - eta).clamp(-500.0, 500.0);
            let w = ln_w.exp();
            let ln_f = k * ln_w - w - ln_t - crate::regression::ln_gamma(k);
            let ln_surv = ln_gammaptail_stable(k, w);
            (ln_f, ln_surv)
        }
    }
}

/// Single-record or multi-record spell log-likelihood contribution `l(t, t0, d)`.
#[inline]
pub fn surv_record_ll(
    dist: SurvDist,
    use_time: bool,
    t0: f64,
    t: f64,
    failed: bool,
    eta: f64,
    anc1: f64,
) -> f64 {
    let (ln_f, ln_s) = surv_log_f_and_log_s(dist, use_time, t, eta, anc1);
    let base = if failed { ln_f } else { ln_s };
    if t0 > 0.0 {
        let (_, ln_s0) = surv_log_f_and_log_s(dist, use_time, t0, eta, anc1);
        base - ln_s0
    } else {
        base
    }
}

```

Thread `t0: &[f64]` into `fit_xtstreg(t0, t, d, x, off, pkeys, ...)` and evaluate `surv_record_ll(dist, use_time, t0[idx], t[idx], d[idx], eta, anc1)` in both the comparison pooled model (`u_i = 0`) and the random-effects quadrature likelihood!

---

### 2. `src/interpreter/xt/count_cens.rs`

#### A. Conflicting option & data validation, `e()` metadata, boundary `p_c` & `r(table)` `irr`

1. **Option and data validation in `exec_xtnbreg`, `exec_xtpoisson`, and `exec_xttobit_intreg`:**
* Reject conflicting model flags (`if (is_fe as u8 + is_re as u8 + is_pa as u8) > 1 { return Err(rc_err(198, "only one of fe, re, or pa is allowed")); }`), `is_normal && (is_fe || is_pa)` in `exec_xtpoisson` (`r(198)`), and `offset_var.is_some() && exposure_var.is_some()` (`r(198)`).
* In `exec_xtpoisson`, reject negative counts in all modes (`if yv < 0.0 { return Err(rc_err(459, format!("{dep_name} must be greater than or equal to zero"))); }`).
* In `exec_xttobit_intreg` (`is_intreg == true`), reject inverted intervals (`if let (Some(a), Some(b)) = (y1_opt, y2_opt) { if a > b { return Err(rc_err(459, "observations with depvar1 > depvar2 not allowed")); } }`).
* Store `("cmdline", Cell::String(cmdline))` in `self.e_results` across `xtnbreg`, `xtpoisson`, `xttobit`, and `xtintreg`; store `("offset", Cell::String(off_name))` on `xttobit` and `xtintreg` when `offset()` is specified; set `p_c = 1.0` when `chi2_c <= 0.0` in Gamma RE `xtpoisson`; suppress pooled LR test lines whenever `matches!(vce, VceMode::Robust | VceMode::Cluster(_))`; and populate `df = f64::NAN`, `crit = zcrit`, `eform = 1.0/0.0` in `build_r_table_cc` (passing `show_irr` on initial estimation as well as replay).



#### B. Separate `pr0(...)` and 2-argument `(a, b)` censorship bound parsers + `nooffset` & Gamma RE `predict, n`

Replace the shared `parse_two_bounds` helper in `src/interpreter/xt/count_cens.rs` so `pr0()` and `pr(a,b)`/`e(a,b)`/`ystar(a,b)` each enforce Stata 19's exact rules in both `predict` and `margins`:

```rust
#[derive(Clone, Debug)]
enum BoundArg {
    Unbounded, // `.`
    Const(f64),
    Var(usize),
}

impl BoundArg {
    fn eval(&self, row: &[Cell]) -> Option<f64> {
        match *self {
            BoundArg::Unbounded => None,
            BoundArg::Const(v) => Some(v),
            BoundArg::Var(c) => row.get(c).and_then(Cell::as_number),
        }
    }

    fn is_missing_row(&self, row: &[Cell]) -> bool {
        matches!(*self, BoundArg::Var(c) if row.get(c).is_none_or(Cell::is_missing))
    }
}

fn check_nonneg_int(v: f64) -> Result<u64, String> {
    if !v.is_finite() || v < 0.0 || (v - v.round()).abs() > 1e-9 {
        return Err(rc_err(
            198,
            "argument to pr0() must be a nonnegative integer",
        ));
    }
    Ok(v.round() as u64)
}

/// Parse `pr0(n)` or `pr0(a, b)` for `xtnbreg, re` and `xtpoisson, re`.
fn parse_count_pr0_spec(ds: &Dataset, raw: &str) -> Result<(BoundArg, Option<BoundArg>), String> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(rc_err(198, "pr0() requires one or two arguments"));
    }
    let parse_one = |tok: &str, allow_dot: bool| -> Result<BoundArg, String> {
        let t = tok.trim();
        if t.is_empty() {
            return Err(rc_err(198, format!("invalid pr0({raw})")));
        }
        if t == "." || (t.starts_with('.') && t.len() == 2 && t.as_bytes()[1].is_ascii_lowercase())
        {
            return if allow_dot {
                Ok(BoundArg::Unbounded)
            } else {
                Err(rc_err(198, format!("pr0({raw}) syntax error: missing lower bound not allowed")))
            };
        }
        if let Ok(v) = t.parse::<f64>() {
            let k = check_nonneg_int(v)?;
            return Ok(BoundArg::Const(k as f64));
        }
        let col = ds.column_index(t)?;
        if is_string_var(&ds.variables[col].storage_type) {
            return Err(rc_err(109, "type mismatch in pr0()"));
        }
        Ok(BoundArg::Var(col))
    };

    if let Some((a_s, b_s)) = s.split_once(',') {
        if b_s.contains(',') {
            return Err(rc_err(198, format!("invalid pr0({raw})")));
        }
        let a = parse_one(a_s, false)?; // `pr0(., b)` is a syntax error!
        let b = parse_one(b_s, true)?;  // `pr0(a, .)` means Pr(y >= a)
        if let (BoundArg::Const(av), BoundArg::Const(bv)) = (&a, &b) {
            if bv < av {
                return Err(rc_err(
                    198,
                    format!("invalid pr0({raw}): upper bound must be >= lower bound"),
                ));
            }
        }
        Ok((a, Some(b)))
    } else {
        let n = parse_one(s, false)?;
        Ok((n, None))
    }
}

/// Parse two-argument `(a, b)` bounds for `xttobit` / `xtintreg` `pr(a,b)`, `e(a,b)`, `ystar(a,b)`.
fn parse_cens_two_bounds(ds: &Dataset, raw: &str, opt_name: &str) -> Result<(BoundArg, BoundArg), String> {
    let Some((a_s, b_s)) = raw.trim().split_once(',') else {
        return Err(rc_err(
            198,
            format!("{opt_name}({raw}) invalid -- two arguments separated by a comma required"),
        ));
    };
    if b_s.contains(',') {
        return Err(rc_err(198, format!("invalid {opt_name}({raw})")));
    }
    let parse_one = |tok: &str| -> Result<BoundArg, String> {
        let t = tok.trim();
        if t.is_empty() {
            return Err(rc_err(198, format!("invalid {opt_name}({raw})")));
        }
        if t == "." || (t.starts_with('.') && t.len() == 2 && t.as_bytes()[1].is_ascii_lowercase())
        {
            return Ok(BoundArg::Unbounded);
        }
        if let Ok(v) = t.parse::<f64>() {
            if !v.is_finite() {
                return Err(rc_err(198, format!("invalid {opt_name}({raw})")));
            }
            return Ok(BoundArg::Const(v));
        }
        let col = ds.column_index(t)?;
        if is_string_var(&ds.variables[col].storage_type) {
            return Err(rc_err(109, format!("type mismatch in {opt_name}()")));
        }
        Ok(BoundArg::Var(col))
    };
    let a = parse_one(a_s)?;
    let b = parse_one(b_s)?;
    if let (BoundArg::Const(av), BoundArg::Const(bv)) = (&a, &b) {
        if av > bv {
            return Err(rc_err(
                198,
                format!("invalid {opt_name}({raw}): lower bound exceeds upper bound"),
            ));
        }
    }
    Ok((a, b))
}

```

Then in `exec_xt_count_cens_predict` and `exec_xt_count_cens_margins`:

* Use `let use_offset = !nooffset;` in `eval_xb(r, use_offset)` for `nu0`, `n`, `pr0`, `xb`, `pr`, `e`, and `ystar` (leaving `iru0` and `rate` at `eval_xb(r, false)`).
* Enable `predict, n` and `margins, predict(n)` for **both** Gamma RE and Normal RE `xtpoisson` (in Gamma RE, $E[\exp(\nu_i)] = 1$, so `n` evaluates $\exp(\eta)$ just like `nu0`, whereas in Normal RE `n` evaluates $\exp(\eta + \frac{1}{2}\sigma_u^2)$ — `// TODO(oracle): confirm whether bare margins without predict() after Gamma RE xtpoisson defaults to linear prediction xb or n`).

---

### 3. `src/interpreter/xt/surv_heckman.rs`

#### A. Weibull PH `predict, mean` & `margins, predict(mean)` frailty scaling + `SurvDist::Gamma`

Replace the hardcoded `(0.5 * sigma2_u).exp()` multiplier in **both** `exec_xtstreg_predict` and `exec_xtstreg_margins` with `xtstreg_marginal_mean`, which applies $\exp\left(\frac{\sigma_u^2}{2 p^2}\right)$ for Weibull PH (`(SurvDist::Weibull, false)`) and supports `SurvDist::Gamma`:

```rust
fn xtstreg_cond_mean_u0(dist: SurvDist, use_time: bool, eta0: f64, anc1: f64) -> Option<f64> {
    match (dist, use_time) {
        (SurvDist::Exponential, false) => Some((-eta0).exp()),
        (SurvDist::Exponential, true) => Some(eta0.exp()),
        (SurvDist::Weibull, false) => {
            let p = anc1.exp();
            let g = crate::regression::ln_gamma(1.0 + 1.0 / p).exp();
            Some(g * (-eta0 / p).exp())
        }
        (SurvDist::Weibull, true) => {
            let p = anc1.exp();
            let g = crate::regression::ln_gamma(1.0 + 1.0 / p).exp();
            Some(g * eta0.exp())
        }
        (SurvDist::Lognormal, _) => {
            let s = anc1.exp();
            Some((eta0 + 0.5 * s * s).exp())
        }
        (SurvDist::Loglogistic, _) => {
            let gam = anc1.exp();
            if gam >= 1.0 {
                None // mean is infinite for gamma >= 1
            } else {
                let pi_g = std::f64::consts::PI * gam;
                Some((pi_g / pi_g.sin()) * eta0.exp())
            }
        }
        (SurvDist::Gamma, _) => Some(eta0.exp()),
    }
}

fn xtstreg_marginal_mean(
    dist: SurvDist,
    use_time: bool,
    eta0: f64,
    anc1: f64,
    sigma2_u: f64,
) -> Option<f64> {
    let mean0 = xtstreg_cond_mean_u0(dist, use_time, eta0, anc1)?;
    let frailty_factor = match (dist, use_time) {
        // Weibull PH: E[T | x, u_i] = Gamma(1 + 1/p) * exp(-(eta0 + u_i) / p)
        // => E[exp(-u_i / p)] = exp(sigma2_u / (2 * p^2))
        (SurvDist::Weibull, false) => {
            let p = anc1.exp();
            (0.5 * sigma2_u / (p * p)).exp()
        }
        _ => (0.5 * sigma2_u).exp(),
    };
    let out = mean0 * frailty_factor;
    out.is_finite().then_some(out)
}

fn xtstreg_cond_median_u0(dist: SurvDist, use_time: bool, eta0: f64, anc1: f64) -> Option<f64> {
    let ln2 = std::f64::consts::LN_2;
    let v = match (dist, use_time) {
        (SurvDist::Exponential, false) => ln2 * (-eta0).exp(),
        (SurvDist::Exponential, true) => ln2 * eta0.exp(),
        (SurvDist::Weibull, false) => {
            let p = anc1.exp();
            ln2.powf(1.0 / p) * (-eta0 / p).exp()
        }
        (SurvDist::Weibull, true) => {
            let p = anc1.exp();
            ln2.powf(1.0 / p) * eta0.exp()
        }
        (SurvDist::Lognormal, _) | (SurvDist::Loglogistic, _) => eta0.exp(),
        (SurvDist::Gamma, _) => {
            let k = (-2.0 * anc1).exp();
            let q50 = inv_lower_gamma_reg(k, 0.5)?;
            (eta0.exp() / k) * q50
        }
    };
    v.is_finite().then_some(v)
}

fn inv_lower_gamma_reg(a: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || a <= 0.0 || !(0.0..1.0).contains(&p) {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    let mut lo = 0.0_f64;
    let mut hi = (a + 10.0 * a.sqrt()).max(10.0);
    while crate::expression::reg_lower_gamma(a, hi) < p && hi < 1e150 {
        hi *= 2.0;
    }
    for _ in 0..90 {
        let mid = 0.5 * (lo + hi);
        if crate::expression::reg_lower_gamma(a, mid) < p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

```

#### B. Multi-record `_t0` wiring & Stata 19 ancillary stripe names in `exec_xtstreg`

1. Extract `_t0` alongside `_t` and `_d` (defaulting `_t0` to `0.0` when `_t0` does not exist in single-record `stset` data), enforce `0.0 <= t0_val < t_val`, and pass `&t0_vec` to `fit_xtstreg`.
2. Map each distribution's shape/scale ancillary stripe to Stata 19's exact name:
```rust
let anc_stripe_name = match dist {
    SurvDist::Exponential => None,
    SurvDist::Weibull => Some("/ln_p"),
    SurvDist::Lognormal => Some("/lnsigma"),
    SurvDist::Loglogistic => Some("/lngamma"),
    SurvDist::Gamma => Some("/logs"),
};

```


(And store `("p_c", Cell::Number(res.p_c))` in `self.e_results`, hiding the `LR test vs. ... model` line when `matches!(vce, VceMode::Robust | VceMode::Cluster(_))`).

#### C. Whitespace-tolerant & strict `at()` parsing in `exec_stcurve`

Replace the `for tok in spec.split_whitespace()` loop in `exec_stcurve` so `at1(drug = 0)` and `at2(drug = 1, age = 50)` parse cleanly and typos return `r(111)` / `r(198)` instead of silently plotting the mean curve:

```rust
fn parse_stcurve_at_spec(ds: &Dataset, spec: &str) -> Result<Vec<(usize, f64)>, String> {
    let mut ovs: Vec<(usize, f64)> = Vec::new();
    let s = spec.trim();
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        while i < bytes.len() && (bytes[i].is_ascii_whitespace() || bytes[i] == b',') {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let v_start = i;
        while i < bytes.len()
            && !bytes[i].is_ascii_whitespace()
            && bytes[i] != b'='
            && bytes[i] != b','
        {
            i += 1;
        }
        let vname = s[v_start..i].trim();
        if vname.is_empty() {
            return Err(rc_err(198, format!("invalid at({spec}) specification")));
        }
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'=' {
            return Err(rc_err(
                198,
                format!("invalid at({spec}): expected '=' after '{vname}'"),
            ));
        }
        i += 1; // consume '='
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let n_start = i;
        while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b',' {
            i += 1;
        }
        let num_s = s[n_start..i].trim();
        if num_s.is_empty() {
            return Err(rc_err(
                198,
                format!("invalid at({spec}): missing value for '{vname}'"),
            ));
        }
        let col = ds.column_index(vname)?;
        if is_string_var(&ds.variables[col].storage_type) {
            return Err(rc_err(109, format!("string variable '{vname}' not allowed in at()")));
        }
        let val = num_s
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| rc_err(198, format!("invalid numeric value '{num_s}' in at({spec})")))?;
        ovs.retain(|&(c, _)| c != col);
        ovs.push((col, val));
    }
    if ovs.is_empty() {
        return Err(rc_err(198, format!("invalid empty at({spec})")));
    }
    Ok(ovs)
}

```

#### D. `exec_xtheckman` — Optional `[depvar_s =]` shorthand, `e(depvar)` / `e(cmdline)`, 2-arg `predict` bounds & `r(table)`

1. **In `exec_xtheckman`:**
* Support both `[XT] xtheckman`'s `select(depvar_s = varlist_s [, sel_options])` and `[R] heckman`'s `select(varlist_s [, sel_options])` shorthand:
```rust
let (sel_main, sel_opts_raw) = split_comma(&select_raw);
let (sel_var_opt, sel_rhs_str) = if let Some((lhs, rhs)) = sel_main.split_once('=') {
    let sv = lhs.trim();
    if sv.is_empty() {
        return Err(rc_err(198, "invalid select() specification"));
    }
    (Some(sv.to_string()), rhs.trim())
} else {
    (None, sel_main.trim())
};

```


When `sel_var_opt` is `None`, mark row `r` selected iff `!ds.rows[r][dep_col].is_missing()` and label the selection equation `"select"`.
* Store `("depvar", Cell::String(dep_name.clone()))` and `("cmdline", Cell::String(cmdline))` in `self.e_results`.
* In `build_r_table_sh`, set row 6 (`df`) to `f64::NAN`, row 7 (`crit`) to `zcrit`, and row 8 (`eform`) to `if show_eform && i < n_main { 1.0 } else { 0.0 }`.
* In `exec_xtheckman_predict`, validate `pr(a,b)`, `e(a,b)`, and `ystar(a,b)` with `parse_cens_two_bounds` (`pr(a,b)` integrates over total outcome variance $\sigma_{\text{tot}}^2 = \sigma_{1\nu}^2 + \sigma_1^2$), honor `nooffset`, and add `// TODO(oracle): confirm parameter-level vs equation-level variable count for 'predict stub*, scores' after xtheckman on Stata 19`.



---

### 4. PR 6 Unit Tests

Append these unit tests to `src/xt/count_cens_surv.rs` and an interpreter test module:

```rust
// --- In src/xt/count_cens_surv.rs (`mod pr6_tests`) ---
#[cfg(test)]
mod pr6_tests {
    use super::*;

    #[test]
    fn weibull_ph_frailty_mean_uses_sigma2_over_2p2_matching_quadrature() {
        // Check analytical E_u[E[T | x, u]] against 32-point Gauss-Hermite integration
        // for Weibull PH with p = 2.5 (ln_p = ln(2.5)) and sigma2_u = 0.8.
        let ln_p = 2.5_f64.ln();
        let p = 2.5_f64;
        let eta0 = -1.2_f64;
        let sigma2_u = 0.8_f64;
        let sigma_u = sigma2_u.sqrt();

        let exact = crate::regression::ln_gamma(1.0 + 1.0 / p).exp()
            * (-eta0 / p).exp()
            * (0.5 * sigma2_u / (p * p)).exp();

        let gh = gauss_hermite_std_nodes(24);
        let num_int: f64 = gh
            .iter()
            .map(|&(z, w)| {
                let u = sigma_u * z;
                let cond_m =
                    crate::regression::ln_gamma(1.0 + 1.0 / p).exp() * (-(eta0 + u) / p).exp();
                w * cond_m
            })
            .sum();

        assert!(
            (exact - num_int).abs() / exact < 1e-12,
            "Weibull PH marginal mean mismatch: {exact} vs {num_int}"
        );
        // Old formula exp(0.5 * sigma2_u) would have been off by exp(0.4) / exp(0.4 / 6.25) ~ 1.40x!
        let wrong = crate::regression::ln_gamma(1.0 + 1.0 / p).exp()
            * (-eta0 / p).exp()
            * (0.5 * sigma2_u).exp();
        assert!((exact - wrong).abs() > 0.3 * exact);
    }

    #[test]
    fn multirecord_surv_record_ll_splits_spell_identically() {
        // Splitting a single spell (0, T, d=1) with constant covariates into two contiguous
        // records (0, t1, d=0) + (t1, T, d=1) must yield the exact same log-likelihood!
        let eta = 0.35;
        for (dist, use_time, anc1) in [
            (SurvDist::Exponential, false, 0.0),
            (SurvDist::Weibull, false, 0.45),
            (SurvDist::Weibull, true, 0.45),
            (SurvDist::Lognormal, true, -0.3),
            (SurvDist::Loglogistic, true, -0.5),
            (SurvDist::Gamma, true, -0.2),
        ] {
            let single = surv_record_ll(dist, use_time, 0.0, 5.0, true, eta, anc1);
            let part1 = surv_record_ll(dist, use_time, 0.0, 2.0, false, eta, anc1);
            let part2 = surv_record_ll(dist, use_time, 2.0, 5.0, true, eta, anc1);
            assert!(
                (single - (part1 + part2)).abs() < 1e-12,
                "spell-splitting identity failed for {dist:?} (time={use_time}): {single} vs {}",
                part1 + part2
            );
        }
    }
}

```

```rust
// --- Interpreter-level PR 6 tests (e.g. in tests/xt_count_surv_pr6.rs) ---
#[test]
fn pr6_count_cens_bounds_xtintreg_validation_stcurve_at_and_xtstreg_gamma() {
    let mut interp = Interpreter::new();
    interp
        .exec_script(
            r#"
            clear
            set obs 60
            gen id = ceil(_n / 5)
            bysort id: gen t = _n
            xtset id t
            gen x = sin(_n * 1.1) + 0.2 * t
            gen y_cnt = floor(exp(0.3 + 0.4 * x))

            * 1) xtpoisson / xtnbreg pr0() bound validation & Gamma RE predict, n
            xtpoisson y_cnt x, re
            predict double n_hat, n
            capture predict bad1, pr0(., 5)
            assert _rc == 198
            capture predict bad2, pr0(-1)
            assert _rc == 198
            capture margins, predict(pr0(., 5))
            assert _rc == 198
            predict double p_ge2, pr0(2, .)
            assert p_ge2 >= 0 & p_ge2 <= 1

            * 2) xttobit requires 2-arg pr(a,b); xtintreg rejects y1 > y2 with r(459)
            gen double y_cen = max(0, 1.0 + 0.8 * x + cos(_n))
            xttobit y_cen x, ll(0) intpoints(7)
            capture predict bad_pr, pr(0)
            assert _rc == 198
            predict double ok_pr, pr(0, .)
            assert ok_pr >= 0 & ok_pr <= 1

            gen double y_lo = y_cen
            gen double y_hi = y_cen + 1
            replace y_lo = 10 in 1
            replace y_hi = 5 in 1
            capture xtintreg y_lo y_hi x
            assert _rc == 459

            * 3) xtstreg distribution(gamma) (/logs) & stcurve whitespace-around-'=' parsing
            gen double dur = 0.5 + exp(0.4 + 0.3 * x + 0.2 * sin(id))
            gen byte fail = mod(_n, 4) != 0
            stset dur, failure(fail)
            xtstreg x, distribution(gamma) intpoints(7)
            assert !missing(_b[/logs])
            assert !missing(_b[/sigma2_u])
            predict double m_gam, mean

            stcurve, survival at1(x = -1) at2(x = 1)
            capture stcurve, survival at1(no_such_var = 0)
            assert _rc == 111
            "#,
        )
        .expect("count, censored, and survival PR 6 checks succeeded");
}

```

---

### Consolidated Oracle Check Checklist (`stata-corpus`)

With all six PR batches laid out, running one short `.do` script through `stata-corpus` will lock down the remaining empirical Stata 19 / StataNow tie-breakers flagged across the patches:

1. **`xtset` failure rollback (PR 1):** Does a failed `xtset id bad_t` (`r(451)`) clear prior `_TSpanel`/`_TStvar` characteristics or preserve the previous `xtset` state?
2. **`xtreg` `vce(dkraay)` & `nosigmau` (PR 2):** Confirm StataNow 19's default `opt_tuning` constant (`4` vs `20`) on `vce(dkraay)` and whether `xtreg y x, fe absorb(z) nosigmau` still stores `e(F_f)`.
3. **`xtunitroot ips` IC lag lower bound & `xtcointtest pedroni` ADF variance divisor (PR 3):** Confirm `1..=pmax` vs `0..=pmax` in `xtunitroot ips, lags(aic #)` and `n_adf` vs `n_adf - p_i - 1` in Pedroni's `s2_adf`.
4. **`xtvar` `e(Sigma)` & `V_sigma` DoF divisor (PR 4):** Confirm `N_obs` vs `N_obs - p_eq` in `e(Sigma)` and asymptotic `oirf` step-0 standard errors.
5. **`xtmlogit, re` scalar variance stripe (PR 5):** Confirm `/:var(u)` vs `/:var(u1)` under `covariance(shared)` and `covariance(identity)`.
6. **`xtpoisson, re` default `margins` & `xtheckman` `scores` (PR 6):** Confirm whether bare `margins` after Gamma RE `xtpoisson` defaults to `xb` or `n`, and the variable count of `predict stub*, scores` after `xtheckman`.

