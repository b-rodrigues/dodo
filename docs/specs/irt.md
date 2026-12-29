# Command spec: `irt`, `irtgraph`, `diflogistic`, `difmh`

- **Manual reference:** <https://www.stata.com/bookstore/item-response-theory-reference-manual/>
- **Status in Dodo:** `in progress`
- **Class:** `e-class` (`irt`, `estat report, post`, `estat greport, post`), `r-class` (`estat report`, `estat greport`, `irtgraph icc`, `irtgraph tcc`, `diflogistic`, `difmh`), `n-class` (`irtgraph iif`, `irtgraph tif`, `predict`)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | Single-eq: `irt (1pl\|2pl\|3pl\|grm\|nrm\|pcm\|gpcm\|rsm) varlist [if] [in] [weight] [, options]`<br>Hybrid: `irt [hybrid] ([#: ]model varlist [, mopts]) (...) [if] [in] [weight] [, options]`<br>Replay: `irt [, estmetric noheader notable level(#) coeflegend display_options]`<br>Reports: `estat report [varlist] [, options]`; `estat greport [, options]`<br>Graphs: `irtgraph icc [varlist\|(spec)...] [, options]`; `irtgraph tcc [, options]`; `irtgraph iif [varlist\|(spec)...] [, options]`; `irtgraph tif [, options]`<br>DIF: `diflogistic varlist [if] [in] [fw], group(var) [options]`; `difmh varlist [if] [in] [fw], group(var) [options]` |
| Prefixes | `by`, `collect`, `svy`, `bootstrap`, `jackknife`, `statsby`, `quietly`, `capture`, `noisily` |
| Weights | `fweight`, `iweight`, `pweight` for `irt`; `fweight` for `diflogistic` and `difmh` |
| Options (`irt`) | `group(var)`, `cns(spec)`, `listwise`, `sepguessing`, `gsepguessing`, `vce(oim\|robust\|cluster var\|bootstrap\|jackknife)`, `level(#)`, `notable`, `noheader`, `intmethod(mvaghermite\|mcaghermite\|ghermite)`, `intpoints(#)` (default `7`), `startvalues(zero\|constantonly\|fixedonly\|ivloadings [, iterate(#)])`, `noestimate`, `estmetric`, `dnumerical`, `coeflegend`, `from(spec)`, `iterate(#)`, `tolerance(#)`, `ltolerance(#)`, `nrtolerance(#)`, `nolog`/`log`, display options |
| Data effects | Estimation leaves dataset unchanged; `predict` creates new variable(s); `irtgraph ..., data(file [, replace])` writes plot curve `.dta` |
| Errors | No data (`r(198)`/`r(301)`), missing `group()` in DIF (`r(198)`), unknown variable (`r(111)`), invalid constraint (`r(198)`), unequal category counts in `rsm` (`r(198)`), invalid option (`r(198)`), last estimates not found (`r(301)`) |

## Model parameterizations and transformations

All models assume a unidimensional latent trait $\theta_j \sim N(\mu_g, \sigma_g^2)$ with $\mu_0 = 0, \sigma_0^2 = 1$ fixed for the reference (smallest-valued) group under `group()`, and $\mu_g, \sigma_g^2$ freely estimated for focal groups $g \ge 1$ (optimized internally via $\eta_g = \ln \sigma_g^2$ and transformed back with delta-method Jacobian).

Missing item values are skipped per observation by default (full-information maximum likelihood over observed items); `listwise` omits any observation with any missing item.

1. **1PL / 2PL** (binary $y \in \{0,1\}$):
   $$\Pr(Y_{ij}=1|\theta_j) = \frac{\exp(\alpha_i \theta_j + \beta_i)}{1 + \exp(\alpha_i \theta_j + \beta_i)}, \qquad a_i = \alpha_i,\quad b_i = -\frac{\beta_i}{\alpha_i}.$$
   In `1pl`, $\alpha_i$ is shared across items in the equation.
2. **3PL** (binary $y \in \{0,1\}$):
   $$c_i = \frac{\exp(\gamma_i)}{1 + \exp(\gamma_i)}, \qquad \Pr(Y_{ij}=1|\theta_j) = c_i + (1-c_i)\frac{\exp(\alpha_i \theta_j + \beta_i)}{1 + \exp(\alpha_i \theta_j + \beta_i)},$$
   with $a_i = \alpha_i$, $b_i = -\beta_i/\alpha_i$. By default $\gamma_i$ is shared across all 3PL items in the equation; `sepguessing` allows item-specific $\gamma_i$, and `gsepguessing` allows group-specific $\gamma_g$.
3. **GRM** (ordinal categories $0,\dots,K$ mapped from sorted observed levels):
   $$\Pr(Y_{ij} \ge k|\theta_j) = \frac{\exp(\alpha_i \theta_j - \beta_{ik})}{1 + \exp(\alpha_i \theta_j - \beta_{ik})}, \qquad a_i = \alpha_i,\quad b_{ik} = +\frac{\beta_{ik}}{\alpha_i}.$$
   Category probabilities are $\Pr(Y_{ij}=k) = \Pr(Y_{ij}\ge k) - \Pr(Y_{ij}\ge k+1)$.
4. **NRM** (nominal categories $v_1 < \dots < v_K$, base $v_1$ with $\alpha_{i1}=\beta_{i1}=0$):
   $$\Pr(Y_{ij}=k|\theta_j) = \frac{\exp(\alpha_{ik} \theta_j + \beta_{ik})}{\sum_{h=1}^K \exp(\alpha_{ih} \theta_j + \beta_{ih})}, \qquad a_{ik} = \alpha_{ik},\quad b_{ik} = -\frac{\beta_{ik}}{\alpha_{ik}}.$$
5. **PCM / GPCM** (ordinal categories mapped to $0,\dots,K$, base $k=0$ with $\beta_{i0}=0$):
   $$\Pr(Y_{ij}=k|\theta_j) = \frac{\exp(k\alpha_i \theta_j + \beta_{ik})}{1 + \sum_{s=1}^K \exp(s\alpha_i \theta_j + \beta_{is})}, \qquad a_i = \alpha_i,\quad b_{ik} = -\frac{\beta_{ik}-\beta_{i,k-1}}{\alpha_i}.$$
   In `pcm`, $\alpha_i$ is shared across items in the equation; `gpcm` gives each item its own $\alpha_i$.
6. **RSM** (ordinal categories mapped to $0,\dots,K$ with equal category count across items; $\delta_0=\delta_K=0$):
   $$\Pr(Y_{ij}=k|\theta_j) = \frac{\exp(k\alpha \theta_j + k\beta_i + \delta_k)}{1 + \sum_{s=1}^K \exp(s\alpha \theta_j + s\beta_i + \delta_s)}, \qquad a = \alpha,\quad b_{ik} = -\frac{\beta_i + \delta_k - \delta_{k-1}}{\alpha}.$$

## Quadrature, Optimization, and Inference

- **Gauss–Hermite (`ghermite`)**: $Q$-point Hermite rule scaled to $N(0,1)$ ($x_q = \sqrt{2} x_q^*$, $w_q = w_q^* / \sqrt{\pi}$).
- **Mean–variance adaptive (`mvaghermite`, default)**: iteratively updates posterior mean $\hat\mu_u$ and variance $\hat\tau_u$ per response pattern in log-space.
- **Mode–curvature adaptive (`mcaghermite`)**: 1D Newton posterior mode $\hat\mu_u$ and inverse negative curvature $\hat\tau_u$.
- Optimization runs on free slope-intercept parameters using analytical gradients and exact Louis missing-information Hessians (or central differences under `dnumerical`) with modified Newton/LM damping and Armijo backtracking.
- `vce(oim)` inverts the negative Hessian; `vce(robust)`, `vce(cluster var)`, and `svy:` use sandwich estimators with per-observation analytical scores.
- Displayed IRT parameters and SEs use the exact analytical Jacobian $J = \partial \theta_{\text{IRT}} / \partial \psi$ and $V_{\text{IRT}} = J V_\psi J^\top$.
- `z` and `P>|z|` are omitted for GRM difficulty thresholds, 3PL pseudoguessing parameters, and latent variances `var(Theta)`.

## Constraints (`cns()`)

Supports fixed-value (`parm@#`) and symbolic equality (`parm@name`) constraints on `a`, `b`, `c`, `a1..`, `b1..`, `alpha`, `beta` (`a` aliases `a1`, `b` aliases `b1`). Constraining any `b` to a fixed value requires the corresponding `a` (and for `rsm`, all `b`'s on that item) to also be fixed. Unprefixed sub-equations under `group()` tie parameters across all groups.

## Postestimation & Graphics

- **`estat report`**: displays IRT parameters for all or selected items, supporting `sort(a|b|c [, descending])`, `byparm`, `alabel()`, `blabel()`, `clabel()`, `seqlabel`, `verbose`, `level(#)`, `coeflegend`, `post`. Stores `r(level)`, `r(table)`, `r(b)`, `r(b_pclass)`, `r(V)` (and `e(b)`, `e(V)`, `e(properties)` with `post`).
- **`estat greport`**: compact multi-group table supporting `sort()`, `byparm`, labels, `seqlabel`, `b()`, `se()`, `t()`, `p()`, `parmwidth()`, `grwidth()`, `style(oneline|columns|noline)`, `grlabel()`, `title()`, `post`. Stores `r(names)`, `r(b)`, `r(b_pclass)`, `r(V)` (and `e(b)`, `e(V)`, `e(properties)` with `post`).
- **`predict`**:
  - `latent` with `ebmeans` (default), `ebmodes`, and optional `se(newvar)`.
  - `pr` (default) or `xb` with `outcome(item [#])` / `outcome(#.item)` / `outcome(item ##)`, `conditional(ebmeans|ebmodes|fixedonly)`, `marginal`.
  - `scores` producing one score variable per column in `e(b)`.
  - Integration controls: `intpoints(#)`, `iterate(#)`, `tolerance(#)`.
  - Note: for `grm`, `xb` is $\hat\alpha_i \tilde\theta_j$ (and `0` for `marginal`/`fixedonly`); for `nrm`/`pcm`/`gpcm`/`rsm`, `xb` includes intercepts as documented in the manual.
- **`irtgraph icc|tcc|iif|tif`**:
  - `icc`: binary ICCs (positive outcome by default; `ccc` or `0.item 1.item` / `i.item` plots both) and categorical CCCs/BCCs (`blocation`/`plocation` imply `bcc`); supports `#:item`, `(spec, lineopts)`, `range()`, `n()`, `data(, replace)`, `addplot()`, `name(, replace)`, `nodraw`, `saving()`. Stores `r(xvals)` and `r(yvals)`.
  - `tcc`: expected score across $\theta$, `thetalines([#:]numlist [, refopts])`, `scorelines([#:]numlist [, refopts])`, NRM ordinal-treatment warning. Stores `r(xvals)` and `r(yvals)`.
  - `iif`: item information $I_i(\theta) = \sum_k [-\partial^2 \log p_{ik}/\partial\theta^2] p_{ik}(\theta)$.
  - `tif`: test information $I(\theta) = 1/\sigma_g^2 + \sum_i I_i(\theta)$ and optional dual-axis `se` curve $\text{se}(\theta) = 1/\sqrt{I(\theta)}$.
- **`graph combine`**: composes saved named graphs from `name(, replace)` into a multi-panel SVG grid with `col()`/`cols()`, `row()`/`rows()`, `xsize()`, `ysize()`, `title()`, `saving()`, `name()`.

## DIF Commands

- **`diflogistic`**: fits three nested binary logistic regressions per item on total score $t$ (or `total(var)`), group $g \in \{0,1\}$, and $t \times g$; reports LR $\chi^2_1$ and $p$-values for nonuniform (`LR1`) and uniform (`LR2`) DIF. Supports `items()`, `nolistwise`, `fweight`, replay with `maxp(#)` (blanking uniform columns with `.` whenever nonuniform $p \le \text{maxp}$), `sformat()`, `pformat()`. Stores `r(cmd)`, `r(cmdline)`, `r(items)`, `r(wtype)`, `r(wexp)`, `r(group)`, `r(total)`, `r(dif)`, `r(_N)`.
- **`difmh`**: stratified $2\times 2$ Mantel–Haenszel $\chi^2_1$ (with Yates correction $c=0.5$ by default, disabled via `noyates`) skipping incomplete strata (missing if $<2$ complete strata), common odds ratio oriented so $\text{OR} > 1$ favors the focal group (`group == 1`), and Robins–Breslow–Greenland / Phillips–Holland variance $\hat\sigma^2$ with Wald log-OR confidence intervals at `level(#)`. Supports `items()`, `total()`, `nolistwise`, `fweight`, replay with `maxp(#)`, `sformat()`, `pformat()`, `oformat()`. Stores `r(N)`, `r(level)`, `r(yates)`, `r(cmd)`, `r(cmdline)`, `r(items)`, `r(wtype)`, `r(wexp)`, `r(group)`, `r(total)`, `r(dif)`, `r(sigma2)`, `r(_N)`.

## Returned Results (`irt`)

- **Scalars**: `e(N)`, `e(k)`, `e(k_eq)`, `e(k_dv)`, `e(k_rc)`, `e(k_rs)`, `e(irt_k_eq)`, `e(k_items#)`, `e(sepguess#)`, `e(k_cat#)`, `e(k_out#)`, `e(ll)`, `e(N_clust)`, `e(N_groups)`, `e(n_quad)`, `e(rank)`, `e(ic)`, `e(rc)`, `e(converged)`.
- **Macros**: `e(cmd)="gsem"`, `e(cmd2)="irt"`, `e(cmdline)`, `e(model#)`, `e(items#)`, `e(depvar)`, `e(wtype)`, `e(wexp)`, `e(title)`, `e(clustvar)`, `e(groupvar)`, `e(family#)`, `e(link#)`, `e(intmethod)`, `e(vce)`, `e(vcetype)`, `e(opt)`, `e(which)`, `e(method)="ml"`, `e(properties)="b V"`, `e(estat_cmd)="irt_estat"`, `e(predict)="irt_p"`.
- **Matrices**: `e(_N)`, `e(b)`, `e(b_pclass)`, `e(cat#)`, `e(out#)`, `e(Cns)`, `e(ilog)`, `e(gradient)`, `e(V)`, `e(V_modelbased)`, `e(groupvalue)`, `e(nobs)`, plus `r(table)`.
- **Functions**: `e(sample)`.

## Verification Test Cases

All 31 table-of-contents entries (excluding non-command `Glossary`) plus independent R oracles (`mirt`, `difR`, base `stats`) live under `tests/r/manual-irt/`.
