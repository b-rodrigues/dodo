# Command spec: `sem` postestimation (`estat *` and `predict`)

- **Manual reference:** <https://www.stata.com/manuals/semsempostestimation.pdf>
- **Status in Dodo:** `in progress`
- **Class:** `r-class` (`estat *`) / dataset-mutating (`predict`)

## Summary

| Subcommand | Purpose & Key Returned Results |
| --- | --- |
| `estat gof [, stats(all\|chi2\|rmsea\|ic\|indices\|residuals) nodescribe]` | Overall goodness of fit: `r(chi2_ms)`, `r(df_ms)`, `r(p_ms)`, `r(chi2_bs)`, `r(df_bs)`, `r(p_bs)`, `r(rmsea)`, `r(lb90_rmsea)`, `r(ub90_rmsea)`, `r(pclose)`, `r(aic)`, `r(bic)`, `r(cfi)`, `r(tli)`, `r(srmr)`, `r(cd)` (plus SB-scaled variants under `vce(sbentler)`) |
| `estat ggof` | Group-level goodness of fit: `chi2`, `SRMR`, `CD` per group |
| `estat eqgof` | Equation-level goodness of fit: fitted/predicted/residual variance, `R2`, `mc`, `mc2` |
| `estat eqtest` | Equation-level Wald $\chi^2$ tests for each endogenous variable |
| `estat framework [, standardized fitted compact format()]` | Displays RAM/framework matrices; stores `r(Beta)`, `r(Gamma)`, `r(Psi)`, `r(Phi)`, `r(alpha)`, `r(kappa)`, `r(Sigma)`, `r(mu)` |
| `estat residuals [, normalized standardized sample format()]` | Mean & covariance residuals (raw, normalized, standardized) |
| `estat mindices [, showpclass() minchi2(#)]` | Modification indices (LM score tests), df, p-value, EPC, std EPC |
| `estat scoretests [, minchi2(#)]` | Lagrange multiplier score tests for constrained parameters |
| `estat ginvariant [, showpclass() class()]` | Cross-group Wald and score tests of parameter invariance |
| `estat stable` | Eigenvalue stability test for nonrecursive models; `r(modulus)` |
| `estat teffects [, compact standardized nolabel nodirect noindirect nototal]` | Direct, indirect, and total effects via $(I - B)^{-1}$ with delta-method SEs |
| `estat stdize: <postest_cmd>` | Temporarily substitutes `e(b_std)`/`e(V_std)` while running `test`/`lincom`/`nlcom`/`testnl` |
| `estat summarize` / `estat vce` / `estat ic` | Estimation-sample summary, parameter VCE, AIC/BIC |
| `predict [type] newvarlist [if] [in] [, xb\|xblatent\|latent\|scores]` | Linear predictions, regression factor scores $\hat{\eta} = \mu_\eta + \Sigma_{\eta z}\Sigma_{zz}^{-1}(z-\mu_z)$, and parameter scores |

## Detailed semantics

- All `estat` subcommands dispatch cleanly when `e(cmd) == "sem"` and `self.last_sem.is_some()`.
- `margins` after `sem` supports `xb(varname)` and defaults to observed endogenous variables.
- Standard `test`, `testnl`, `lincom`, `nlcom`, `lrtest`, `estimates`, `etable` operate directly on `e(b)` and `e(V)`.
