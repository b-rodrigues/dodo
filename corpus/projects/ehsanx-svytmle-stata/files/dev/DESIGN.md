# svytmle for Stata — design notes

> Status note (2026-10-12): this file records the v0.1 design. v0.2 added `estimator(aipw)`
> (cross-fitted AIPW on the same folds), fold-balance diagnostics and `strictfolds`; v0.2.1 made
> the IRLS steps QR-based. Current behaviour: `svytmle.sthlp`; differences from R: `R_VS_STATA.md`;
> certification: 909/909 (`cert/`). The v0.1 text below is kept as the original design record.

## v0.1 design (minimal scope)

**Scope (author decision, 2026-10-12):** a minimal, working Stata command for the PRIMARY
estimator of the R package `svytmle` (arms = "cf": survey-weighted, PSU-level cross-fitted
TMLE of the population ATE, binary outcome, design-based linearization variance, t reference
with design df), usable on existing svyset data such as NHANES. NOT in v0.1: simulation/DGP,
AIPW comparator, comparison arms (fa/pa/na/cv), replicate-weight variance, multiple-imputation
wrapper, gaussian outcomes, ML learners beyond logistic regression.

## Syntax

```stata
svyset SDMVPSU [pw=WTMEC_POOLED], strata(SDMVSTRA)
svytmle depvar, Treatment(varname) COVariates(fvvarlist)
        [ SUBpop([varname] [if])  Folds(#)  FOLDVar(varname)  SEED(#)
          GBound(#)  NUISance(unweighted|survey)  Level(#)  RR  OR
          GENerate(stub)  REPLACE ]
```

* Data MUST be `svyset` with a `pweight`. The command reads the settings (first-stage PSU,
  strata, pweight); it never calls `svy:` and never changes the user's svyset.
* `if`/`in` are REJECTED with a message pointing to `subpop()` (a domain must be selected by
  subsetting the design, not the data — same rule as the R package's `subset=`).
* `subpop()` follows `svy`'s syntax: a 0/1 variable and/or an `if` condition.

## Algorithm (mirrors R `svytmle(..., learners = "SL.glm", arms = "cf")`; exact spec in SPEC.md)

1. Design sample D = observations with nonmissing pweight/PSU/strata. Strata keyed by
   `egen group(strata)`, PSUs keyed on the (stratum, PSU) PAIR (`egen group(strata psu)`), so
   NHANES-style PSU ids (1,2 within each stratum) are nested correctly.
   Checks: every stratum of D has >= 2 PSUs; FPC ignored with a warning; later stages ignored
   (first stage only, with a note); calibration/post-stratification rejected.
2. Domain = subpop ∩ D. depvar and treatment must be 0/1 and nonmissing on the domain;
   covariates nonmissing on the domain (error otherwise — no listwise deletion, no imputation).
   A missing subpop() variable within the design, or a domain row with a missing design
   variable, is an error (R errors on NA in `subset`; svy would silently drop them).
3. Covariates are expanded with `fvexpand ... if domain` (base = lowest level present, as R's
   droplevels); the FULL marked list goes to fvrevar (partial level lists re-base silently)
   and base/omitted terms are excluded by position. No domain-level collinearity screen:
   as R's glm, each training-fold fit drops constant columns and resolves exact collinearity
   once, in natural column order (ordered invsym sweep -> the later column is aliased).
4. Folds: whole PSUs within strata; V_eff = max(2, min(V, min_h m_h)) (m_h = domain PSUs in h);
   within each stratum a random permutation of rep_len(1..V_eff, m_h). `foldvar()` injects
   folds (used for R-equivalence certification); must be constant within PSU.
5. Out-of-fold nuisances by logistic regression (native Mata IRLS replicating R's glm.fit):
   Q(A,W) = logit(Y ~ A + W), g(W) = logit(A ~ W); unweighted (default) or survey-weighted with
   the m_h/m_train,h training-fold correction, normalised to mean 1 (`nuisance(survey)`).
   Predictions: g in [gbound, 1-gbound]; Q0, Q1 in [1e-3, 1-1e-3].
6. Targeting (replicates tmle 2.1.1): lower-only bound gb = 5/sqrt(n)/log(n) applied to g and
   1-g independently; Q bounded to [5e-4, 0.9995]; two-parameter logistic fluctuation on
   H0 = (1-A)/g0den, H1 = A/g1den with offset logit(Q_A), survey weights as observation weights.
7. psi = Hajek mean (raw weights) of Q1* - Q0*; per-arm PO means psi1, psi0; per-unit
   (unweighted) EIFs eif1, eif0, eif = eif1 - eif0.
8. Variance: stratified first-stage with-replacement linearization of the domain Hajek mean
   of (eif1, eif0) computed in Mata (2x2 covariance Σ); V(ATE, PO1, PO0) = A Σ A'. df = R's
   survey::degf rule on the subset design (see SPEC.md). CI: t with design df.
9. RR/OR (options): delta method on log scale from Σ, t reference.

## Results

`e(b)`/`e(V)`: columns `ATE POmean1 POmean0` (V singular by construction). `e(df_r)` =
max(1, design df) (R floors the t df at 1); `e(df_design)` the raw design df; `e(N)` design-sample
obs; `e(N_sub)` domain obs; `e(N_strata)`/`e(N_clust)` full design; `*_sub` domain; `*_df` the
counts entering the df. NOT `e(N_psu)`: storing it makes Stata's is_svy() route lincom to the
legacy svy path (r(504)). Propensity range is `e(ps_min)`/`e(ps_max)` (g_min/g_max are Stata's
group-size names; mi estimate misreads them). `e(rngstate)`/`e(rng)` stored when folds are drawn.
Markers: `e(predict) _no_predict`, `e(marginsnotok) _ALL`, `e(estat_cmd) estat_vce_only`,
`e(vcetype) Linearized`. Program property `mi`: `mi estimate:` works without cmdok.

## Files

* `svytmle.ado` — parsing, design read, checks, covariate expansion, display, ereturn; Mata
  functions defined inline at the bottom (compiled on load; no .mlib to version-manage).
* `svytmle.sthlp` — help. `svytmle.pkg`, `stata.toc` — net install.
* `cert/` — R fixture generator (17 cases) + Stata certification do-file (R-equivalence with
  injected folds, invariance/postestimation checks, error paths): 471/471 pass in Stata 15.1.
