# svytmle (Stata/Mata port) — implementation spec of the primary `cf` arm

> Status note (2026-10-16): this is the R-side specification written before the Stata port.
> The Stata code follows it with two documented changes: its IRLS steps are QR least squares
> (as R's `glm.fit`), and it drops an aliased column at a residual-variance share of about 1e-9
> rather than the 1e-13 of `ref_cf.R` (see the help file and `R_VS_STATA.md`, D37). The case
> labels below (C6, C6w, ...) are this spec's own, not the `cert/` cases. Current behaviour:
> `svytmle.sthlp`; certification: `cert/`.

Executable form: `dev/ref_cf.R` (base R only; every step below is tagged with the
same `[S#]`). Certification: `dev/check_ref_vs_svytmle.R` (17 cases) and
`dev/edge_probes.R`. Reference stack: svytmle 0.1.2, tmle 2.1.1, survey 4.4-8,
SuperLearner 2.0-29, R 4.5.1. Target estimator: `svytmle(design, outcome, treatment,
covariates, learners = "SL.glm", arms = "cf")` plus `riskratio()` / `oddsratio()`.

**Certification result (injected folds):** max |ref − svytmle| over b, se, df, lcl, ucl,
RR/OR (est, se_log, lo, hi) and the out-of-fold propensity vector = **6.9e-14** across
17 cases (binomial/gaussian × unweighted/survey × whole-sample/domain/nested ids/zero-domain
PSU/single-domain-PSU stratum/n=80/2-PSU strata/rank-deficient training fold/zero weights).

Citations: `engine.R:NN`, `svytmle.R:NN`, `design-utils.R:NN`, `estimands-rr-or.R:NN` are
files under `svytmle/R/`. tmle / survey / stats functions are cited by name (installed
packages carry no srcref); quoted code fragments are verbatim.

---------------------------------------------------------------------------------------

## P. Before the engine (svytmle.R `.prepare_engine_input`, design-utils.R)

P1. **Design columns.** strata, first-stage PSU id, and RAW weight are re-evaluated from the
    `svydesign()` call (`design-utils.R:59-129`), not taken from survey's internals
    (survey relabels nested ids and stores `prob = 1/w`). Stata: read `svyset`
    (stage-1 `su`, `strata`, `pweight`). No strata → one stratum; no PSU → each row its own PSU.
    Multi-stage → first stage only. FPC → ignored with a warning (`design-utils.R:49`).
    PPS / calibrated → error.

P2. **≥ 2 PSUs in every stratum of the FULL design** (not the domain), PSUs keyed on the
    (stratum, PSU) pair; otherwise error (`svytmle.R:86-94`). This guarantees n_h ≥ 2 in [S8].

P3. **Domain** (`design-utils.R:157-175`): `subset` is a one-sided formula or full-length
    logical. NA anywhere in the indicator → error; no TRUE → error; **all TRUE → treated
    as no subset** (whole-sample path). Rows outside the domain are never used except in
    the variance step [S8] (where they define n_h).

P4. **Nested PSU ids** (`svytmle.R:100-101`): if no subset and some PSU id occurs in ≥ 2
    strata, the engine is run on the domain path with an all-TRUE domain. This is
    numerically identical to the whole-sample path (cases C2w; E7). Stata: always key on
    the (stratum, PSU) pair (`egen group(strata psu)`) and there is only one path.

P5. **Outcome / treatment coding** (`design-utils.R:178-203`): numeric 0/1, logical, or a
    two-level factor (SECOND level = 1). Any NA on the domain → error; any value ∉ {0,1}
    on the domain → error. Values outside the domain are unchecked.

P6. **Covariates** (`svytmle.R:111-125`): `covdf <- droplevels(data[domain, covariates])`;
    any NA on the domain → error (NA outside the domain is allowed — E5c);
    `X <- model.matrix(~ ., covdf)[, -1]` = R default treatment contrasts:
    * numeric → as is (no centring/scaling);
    * factor → one 0/1 indicator per level except the FIRST level **present in the domain**
      (droplevels runs first); level order = factor level order (character columns become
      factors with `sort()`ed levels — locale collation; Stata `i.` bases on the lowest
      value: equivalent for numeric codes, document for strings);
    * logical → one column `xTRUE`;
    * **ordered factors → `contr.poly` (orthogonal polynomial columns), NOT indicators**
      (Stata has no analogue; reject or document).
    * fewer than 2 encoded columns → error (`svytmle.R:120`).
    Column order: covariates in the order given, each expanded in place. The design
    matrices [S2] add an intercept in front.

P7. Argument checks: `0 < g_bound < 0.5`, `0 < level < 1` (`svytmle.R:356-359`); cf_folds V
    default 5.

P8. **RNG:** nothing between the user's `set.seed()` and `make_cf_folds` consumes random
    numbers (svytmle.R header). See section R.

---------------------------------------------------------------------------------------

## S. The estimator

Notation: domain rows i = 1..n in DATA ORDER (`which(inpop)`), Y_i, A_i ∈ {0,1}, covariate
row W_i (P6), raw weight w_i, stratum s_i, PSU p_i. `expit(x) = exp(x)/(1+exp(x))`.

**[S1] Domain.** n = number of domain rows, INCLUDING rows with w_i = 0 (`engine.R:212-214`).

**[S2] Nuisance design matrices** (`engine.R:215-217`; SL.glm = `glm(Y ~ ., data = X)`):
`XQ = [1, A, W]` (outcome model), `XQ1 = [1, 1, W]`, `XQ0 = [1, 0, W]`, `Xg = [1, W]`.

**[S3] Folds** (`engine.R:137-152`). Units are whole PSUs = distinct (stratum, PSU) pairs
among DOMAIN rows. m_h = number of such PSUs in stratum h (domain only).
`V_eff = max(2, min(V, min_h m_h))`. Within each stratum the vector
`rep_len(1:V_eff, m_h)` (= 1,2,…,V_eff,1,2,…) is randomly permuted and assigned to the
stratum's PSUs. Consequences: a stratum with a single domain PSU forces V_eff = 2 and its
PSU is ALWAYS fold 1 (`rep_len(1:2, 1) = 1`); with 3 PSUs and V_eff = 2 the split is 2–1.
For certification the fold vector is injected (one integer per domain row, constant
within PSU); see section R for R's exact stream.

**[S4] Out-of-fold nuisance fits** (`engine.R:286-293`). For each fold v in increasing
order: training rows T = {fold ≠ v}, held-out rows H = {fold = v}.

* Training weights (`engine.R:161-175`):
  * `nuisance = unweighted` (default): all 1.
  * `nuisance = survey`: `wt_i = w_i · m_h / m_tr,h` for i ∈ T (h = s_i; m_h from [S3];
    m_tr,h = distinct PSUs of stratum h among the training rows), then `wt = wt / mean(wt)`
    over T. A stratum with no training PSU in fold v only triggers a warning (its rows
    are still predicted, from a fit without them).
* Q fit: logistic regression of Y on XQ over T with prior weights wt (gaussian family:
  linear regression). g fit: logistic regression of A on Xg over T with the SAME wt.
* Predictions for i ∈ H: `Q1o = expitR(XQ1 β_Q)`, `Q0o = expitR(XQ0 β_Q)`,
  `g1o = expitR(Xg β_g)` (gaussian Q: identity link, no expit).
  `expitR` = R's C `logit_linkinv`: `t = (η < −30) ? DBL_EPSILON : (η > 30 ? 1/DBL_EPSILON : exp(η)); t/(1+t)`.
* **The fitter must be the glm.fit replica `IRLS(X, y, wt, offset)`** below; a
  fully converged MLE (e.g. Stata `logit` at its default tolerances) differs from R's
  returned iterate by up to 9e-9 in g and 2.5e-9 in b in the certification cases
  (`full_d_b`, `full_d_g` columns), and arbitrarily under separation.
* SuperLearner with the single learner SL.glm returns the glm prediction EXACTLY
  (NNLS weight `c/sum(c)` = 1; verified |SL − glm| = 0). One exception: if the
  training outcome is all 0 the NNLS weight is 0 and SuperLearner predicts exactly 0
  (`method.NNLS$computePred`); after [S5]'s 1e-3 truncation this equals the glm
  path (E3). (gaussian: a non-positive NNLS weight would also zero the predictions —
  pathological; not reproduced.)

**IRLS(X, y, w, offset; family) — exact replica of `stats::glm.fit`** (`ref_cf.R: ref_irls`):

```
binomial: mustart = (w*y + 0.5)/(w + 1);  eta = log(mustart/(1-mustart))
gaussian: eta = y
mu = linkinv(eta);  devold = sum(devres(y, mu, w));  coefold = none
for iter = 1..25:
    me   = mu.eta(eta)        binomial C: (|eta|>30) ? DBL_EPSILON : exp(eta)/(1+exp(eta))^2 ; gaussian 1
    good = (w > 0) & (me != 0)
    z    = (eta - offset) + (y - mu)/me                 [good rows]
    ww   = w * me^2 / V(mu)       V = mu(1-mu) | 1      [good rows]
    beta = WLS(z ~ X, ww)         (collinear columns -> coefficient 0, see below)
    eta  = X beta + offset;  mu = linkinv(eta);  dev = sum(devres(y, mu, w))
    while (dev not finite and coefold exists): beta = (beta+coefold)/2, recompute eta, mu, dev
    if |dev - devold| / (|dev| + 0.1) < 1e-8: converged, stop
    devold = dev; coefold = beta
return beta    (after 25 iterations R warns "did not converge" and RETURNS the last beta)
devres binomial = 2 w [ylogy(y,mu) + ylogy(1-y,1-mu)], ylogy(y,mu) = (y != 0) ? y log(y/mu) : 0
devres gaussian = w (y - mu)^2
```
WLS: `X'WX β = X'Wz` (Cholesky). Collinearity: process columns in order; drop column k
when its residual SS after projecting on the earlier KEPT columns is ≤ 1e-13 × its own
SS (weighted); dropped coefficient = 0. This reproduces glm's NA coefficient (which
`predict.glm` ignores, warning "prediction from rank-deficient fit") for all-zero dummies
and dummy sets that sum to the intercept within a training fold (cases C7/C7s).
R uses Householder QR (`Cdqrls`, tol 1e-11); the normal-equation solve agrees to ~1e-14
on the certification cases.

**[S5] Out-of-fold bounds** (`engine.R:222, 294-295`):
`g1o ← min(max(g1o, gbound), 1 − gbound)` (gbound default 0.05).
binomial: `Q0o, Q1o ← min(max(·, 1e-3), 1 − 1e-3)`. gaussian: no Q truncation.

**[S6] Targeting = `tmle::tmle(Y, A, W, family, obsWeights = w, Q = cbind(Q0o, Q1o), g1W = g1o)`**
(`engine.R:296-297`; all other tmle arguments at defaults). What tmle 2.1.1 does with these
inputs:

1. `obsWeights ← w / sum(w) · n` (tmle body: `obsWeights/sum(obsWeights) * n`).
2. `gb = 5 / sqrt(n) / log(n)` (`gbound <- 5/sqrt(sum(Delta))/log(sum(Delta))`, Delta ≡ 1);
   turned into the LOWER-ONLY bound `c(gb, 1)` (`gbound <- c(min(gbound), 1)`; same when A
   is constant). `g.Delta` ≡ 1 exactly (estimateG returns 1s for a constant Delta), so
   `g1den = max(g1o, gb)`, `g0den = max(1 − g1o, gb)` — bounded INDEPENDENTLY
   (`.bound(g$g1W * g.Delta, g$bound)`, `.bound((1-g$g1W) * g.Delta, g$bound)`).
   gb > 0.05 (so it can bind after [S5]) iff n ≤ 305; at n = 80, gb = 0.1276 and it
   bound on 41 of 80 rows (C4).
3. `.initStage1` (maptoYstar = TRUE because fluctuation = "logistic"):
   binomial: Qbounds forced to c(0,1); `ab = range(Y)` = (0,1) whenever both outcomes occur;
   `Ystar = (Y − ab1)/(ab2 − ab1)` = Y. gaussian: see section G.
   `QAW = (1−A)·Q0o + A·Q1o`. Then `Qbounds ← c(alpha, 1 − alpha)`, alpha = 0.9995.
4. `estimateQ` (Q supplied, so no fit): `Q ← .bound(Q, c(0.9995, 0.0005))` i.e. all three
   columns into [5e-4, 0.9995], then `qlogis`. Call the results L0, L1, LA = (1−A)L0 + A·L1.
5. Fluctuation: `glm(Ystar ~ -1 + offset(LA) + H0W + H1W, family = "binomial",
   weights = obsWeights)` with `H0W = (1−A)/g0den`, `H1W = A/g1den` (target.gwt = FALSE).
   → `eps = IRLS(X = [H0W H1W], y = Ystar, w = obsWeights, offset = LA)`;
   `epsilon[is.na(epsilon)] <- 0` (a column of zeros → coefficient 0).
   Because H0W and H1W have disjoint support the WLS step decouples into two scalars:
   `ε_k = Σ ww H_k z / Σ ww H_k²`. **Use the glm.fit start and stopping rule** — a fully
   converged Newton from ε = 0 differs from tmle's ε by up to 4.0e-9 (b by 2.6e-9, case
   C7s; separation case E4: ε1 = 7.63 vs 25.34, b by 1.8e-9). With the replica:
   |ε − tmle ε| ≤ 4.4e-16 on all cases.
6. `Q0* = expit(L0 + ε0/g0den)·(ab2−ab1) + ab1`, `Q1* = expit(L1 + ε1/g1den)·(ab2−ab1) + ab1`
   (`stats::plogis`; binomial: ·1 + 0).
   tmle's own psi / IC / CI are NOT used (svytmle recomputes everything below).

**[S7] Estimates and influence functions** (`engine.R:78-103`, `.eif_from_tmle`, using the
fit's own bounds `fit$g$bound` = c(gb, 1) → the same g1den, g0den as [S6]; RAW weights w):
```
psi1 = Σ w Q1* / Σ w ;  psi0 = Σ w Q0* / Σ w ;  b = psi = Σ w (Q1* − Q0*) / Σ w
eif  = (A/g1den − (1−A)/g0den)(Y − Q*_A) + (Q1* − Q0*) − psi       (Q*_A = Q1* if A=1 else Q0*)
eif1 = A/g1den (Y − Q1*) + Q1* − psi1 ;  eif0 = (1−A)/g0den (Y − Q0*) + Q0* − psi0
```
Y here is the ORIGINAL outcome (not Ystar). eif ≡ eif1 − eif0 up to rounding.

**[S8] Design variance and df** (`engine.R:108-132` `.se_des`; `estimands-rr-or.R:13-33`
`.cov2_des`). R: `svymean(~e, subset(svydesign(ids=~psu, strata=~strata, weights=~w,
nest=TRUE, data=full), inpop))` (whole-sample path: same design without nest/subset —
identical formula). Verified identity (survey 4.4-8 defaults `lonely.psu = "fail"`,
`adjust.domain.lonely = FALSE`, no FPC; `survey.use_rcpp = TRUE` gives the same numbers):

For a vector/matrix E of per-row values on the domain (E = eif for the SE; E = [eif1, eif0]
for RR/OR):
```
ebar  = Σ_dom w E / Σ_dom w                       (Hajek mean; svymean.survey.design2)
z_i   = w_i (E_i − ebar) / Σ_dom w                (domain rows; = 0 off-domain)
t_hj  = Σ_{i in PSU (h,j)} z_i                    (PSU totals; 0 for a PSU with no domain rows)
for every stratum h with ≥ 1 domain row:
   n_h  = number of distinct PSUs of stratum h in the FULL design (as.fpc sampsize,
          computed before subsetting and carried through `[.survey.design2`)
   tbar = Σ_j t_hj / n_h                          (zeros of absent PSUs included)
   V   += n_h/(n_h − 1) · Σ_{j=1..n_h} (t_hj − tbar)(t_hj − tbar)'
          (survey: onestrat pads rowsum() with n_h − m zero rows; centring = colMeans)
se = sqrt(V)   (2×2 V = Σ for RR/OR)
df = #distinct (stratum,PSU) among domain rows with w ≠ 0  −  #distinct strata among
     domain rows with w ≠ 0                       (degf.survey.design2: `inset <- weights != 0`)
```
**n_h rule:** FULL-design PSU count — PSUs with zero domain rows and PSUs whose weights
are all 0 still count and contribute a zero total to the centring. **df rule:** only
PSUs/strata that have a domain row with nonzero weight count. Evidence (section (c) of the
check output): C2 (one zero-domain PSU) se = 0.029085283738 = svymean; using the domain
PSU count would give 0.029085503366 (= "subset the data"); C2b (a stratum with ONE domain
PSU out of 3) se 0.036279 vs 0.030721 with domain counts, while "subset the data" ERRORS
(lonely PSU); df: C2 = 44 − 15 = 29 (full design 30), C2b = 40 − 14 = 26; C8 (PSU 3 has
only zero weights) df = 15 − 8 = 7 while that PSU stays in n_h = 2 of its stratum.
Strata with no domain row contribute nothing (their rows are dropped by subset()).
Stata note: do not take df from `svy: mean, subpop()` — as far as we know Stata reports the
full-design #PSU − #strata (30 for C2, not R's 29); compute df as above (to be confirmed in
the Stata certification run).

**[S9] Confidence interval** (`svytmle.R:413-415`): `crit = t_{1−(1−level)/2}(max(1, df))`;
`lcl = b − crit·se`, `ucl = b + crit·se`.

**[S10] RR / OR** (`estimands-rr-or.R:66-90`, via `riskratio()`/`oddsratio()`, same domain
semantics, `.cov2_des` = [S8] with E = [eif1, eif0]; df identical to [S8]):
```
p1 = min(max(psi1, 1e-6), 1 − 1e-6);  p0 likewise          (binomial only)
RR: log_est = log p1 − log p0,                 grad = (1/p1, −1/p0)
OR: log_est = logit p1 − logit p0,             grad = (1/(p1(1−p1)), −1/(p0(1−p0)))
se_log = sqrt(max(grad' Σ grad, 0)); est = exp(log_est);
lo/hi  = exp(log_est ∓ crit·se_log), crit from [S9] (same df, max(1, df))
```
gaussian: RR = ratio of means with the unclamped psi1, psi0 (error unless both > 0); OR undefined.

---------------------------------------------------------------------------------------

## G. family = "gaussian" (stretch; certified to 7e-15 — cases C6, C6w)

* svytmle: Q SuperLearner family = gaussian → SL.glm = OLS (IRLS gaussian above converges
  at iteration 2); predictions NOT truncated ([S5] Q truncation skipped, `engine.R:222`);
  g stays logistic and truncated as usual. Y must be numeric, no NA on the domain
  (`design-utils.R:208-217`).
* tmle `.initStage1` with family "gaussian" (Qbounds NULL, maptoYstar TRUE):
  `Qbounds = range(Y) + 0.01·c(−|min Y|, |max Y|)` (scale-dependent and asymmetric: the
  widening uses |min| and |max|, not the width; e.g. Y ∈ [6.113, 16.788] → [6.052, 16.956];
  a range starting at 0 gets no lower widening). `Ystar = .bound(Y, Qbounds) = Y`;
  `Q (QAW, Q0W, Q1W) ← .bound(Q, Qbounds)`; `ab = range(Ystar) = range(Y)`;
  `Ystar ← (Y − ab1)/(ab2 − ab1)`, `Q ← (Q − ab1)/(ab2 − ab1)` (can fall slightly outside
  [0,1]); then estimateQ bounds to [5e-4, 0.9995], qlogis, and the fluctuation is the SAME
  binomial-family IRLS on the fractional Ystar (mustart formula works for fractional y; the
  ylogy deviance handles y ∈ (0,1)). `Q* = expit(·)·(ab2 − ab1) + ab1` (original scale).
* [S7]–[S9] unchanged (Y original scale). RR = ratio of means; no OR.

---------------------------------------------------------------------------------------

## E. Edge cases (what R does → what the port should do)

| # | situation | R behaviour (probe) | port |
|---|-----------|---------------------|------|
| E1 | Y constant on the domain | tmle: `ab = range(Y)` has width 0 → NaN; svytmle ERRORS deep in tmle ("Argument mu must be a nonempty numeric vector") | error up front |
| E2 | A constant on the domain | NO error: tmle replaces an all-0 A by 1s (`if (is.null(A) \| all(A == 0)) A <- rep(1, n)`); returns a meaningless b (−0.0043 in the probe, same for A ≡ 1) | error up front |
| E3 | Y all 0 (or A constant) in a TRAINING fold | glm separates (25 iterations, warning); SuperLearner NNLS weight 0 → predicts exactly 0; after [S5] identical to the glm path (ref matched to 1e-16) | replicate IRLS; truncation absorbs it; emit a note |
| E4 | separation in the fluctuation (e.g. Y = 1 for every A = 1 row) | glm stops by the deviance rule at ε1 = 7.63 (a full Newton goes to 25.3); `epsilon[is.na] <- 0` only for all-zero columns | replicate IRLS stopping rule exactly (b then matches to 1e-16) |
| E5 | non-convergence (maxit = 25) of any glm | warning, last iterate returned (C4 hit this and matched) | same: return iterate 25, flag in e() |
| E6 | collinear / all-zero column in a training fold | glm NA coef; predict.glm ignores it ("rank-deficient fit" warning) | coefficient 0 via in-order drop (C7, C7s matched) |
| E7 | stratum with a single DOMAIN PSU | V_eff forced to 2; that PSU always fold 1; training fold 1 lacks the stratum (survey mode warns); variance: n_h = full count, so it still contributes (C2b, C3b) | same |
| E8 | stratum with no domain rows | absent from folds, training, variance and df | same |
| E9 | single-PSU stratum on the FULL design | error (P2) | error |
| E10 | zero survey weights on the domain | rows kept in n (tmle normalisation, gb), dropped by every weighted glm (w > 0 filter), contribute 0 to psi and z; excluded from df but their PSUs still count in n_h (C8, C8s matched) | same |
| E11 | missing values | NA in Y, A or a covariate on the domain → error; NA off-domain allowed; NA in the subset indicator → error; NA in design columns → survey error | same |
| E12 | eps column all zero (no A = 1 or no A = 0 rows) | coefficient NA → 0 | only reachable with constant A → E2 error |
| E13 | empty training fold for a stratum in unweighted mode | no message; held-out rows predicted from the other strata | same (warn) |

---------------------------------------------------------------------------------------

## R. RNG / fold reproduction (R side; Stata cannot reproduce R's stream)

1. Fold injection that matches svytmle exactly: `set.seed(s); f <- svytmle:::make_cf_folds(strata[dom], psu[dom], V)`,
   then `set.seed(s); svytmle(...)`. `make_cf_folds` is the first RNG consumer in
   `svytmle(arms = "cf")`; verified for all 17 cases through `g_cf` (the out-of-fold
   propensity vector differs if any fold differs). Pass the RAW strata/PSU columns of the
   domain rows in data order, with the same R type (integer vs character vs factor).
2. Stream details: PSU keys are taken in first-appearance order over the domain rows;
   `order(key$strata)` is a stable sort (radix for numeric/factor; locale collation for
   character strata — "10" < "2"); `ave()` visits strata in `factor()` level order (same
   sort) and calls `sample(rep_len(1:V_eff, m_h))` once per stratum, INCLUDING strata with
   m_h = 1 (`sample(1)` still draws a uniform). R ≥ 3.6 "Rejection" sampling, Mersenne-Twister.
3. RNG consumed after the folds (SuperLearner's internal V = 2 CV inside every `.sl` call;
   tmle's `.prescreenW.g` → `cv.glmnet` when ncol(W) is large; tmle's ATT/ATC path tries
   its default `g.SL.library` incl. dbarts) does NOT affect the cf numbers.
4. The Stata command will generate folds with Stata's RNG: identical ALGORITHM [S3],
   different stream. R-equivalence is certified only through an injected fold variable;
   `set seed` equivalence across languages is impossible.

---------------------------------------------------------------------------------------

## M. Mata notes

* All arithmetic in [S4]–[S10] is elementwise or small dense algebra; the only iterative
  pieces are the IRLS calls (2 per fold + 1 targeting). Do NOT call Stata `logit`
  (different convergence rule → ~1e-9 drift; see [S4]).
* Use the R C-code link functions literally (±30 clamps in linkinv / mu.eta).
* Sums in [S8] are order-sensitive only at ~1e-16; any summation order is fine for 1e-9.
* Store the injected/created fold vector, ε0, ε1, gb, V_eff, min/max g1o for diagnostics
  (`engine.R:312-316`).
