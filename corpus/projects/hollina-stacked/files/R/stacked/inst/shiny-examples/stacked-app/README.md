# Stacked DiD Interactive Example

This Shiny app is a focused explainer for the "sign flip" that unweighted
stacked difference-in-differences can produce, and the corrective (Q) weights
that fix it. The display mirrors Panel A of the paper's main simulated figure
and Panel A of the paper's main table, and opens on the paper's sign-flip
parameterization. Every number updates live with the sliders at the bottom.

## Running the App

After installing the `stacked` package, you can launch this app with:

```r
library(stacked)
runInteractiveExample()
```

Dependencies: `shiny`, `data.table`, `ggplot2`, `fixest` (all in the package's
Suggests) plus `stacked` itself.

## Static hosting (shinylive)

The app can also be exported as a fully static site (no R server) that runs in
the browser via webR. From the package root:

```r
# one-time: install.packages("shinylive")
source("dev/export-shinylive.R")          # writes ./site
httpuv::runStaticServer("site")           # preview at the printed URL
```

The export script vendors `build_stack()` from the package sources into the
app (webR cannot install GitHub-only packages), so no r-universe/WASM build of
stacked is required. Deploy by copying `site/` to any static host (GitHub
Pages, Netlify, ...).

## Layout

Top to bottom:

1. **Three panels** (mirroring the paper figure's Panel A):
   - noise-free group-mean paths in calendar time (early adopters, late
     adopters, never treated, with adoption years marked);
   - the stacked event study with both estimators overlaid -- corrective
     (Q-weighted) circles and unweighted stacked-TWFE squares, with the true
     effect drawn as a step;
   - each cohort's ATT against the weight each estimator assigns it (a
     precision-weight square with an arrow to a corrective-weight circle),
     annotated with the two aggregates and the truth.
2. **Table 1, Panel A** built live: aggregate ATT under each estimator (with a
   standard error) and its cohort-by-cohort decomposition, one row per treated
   cohort (sub-group ATT, treated/control mass, precision and corrective
   weights), and the design-divergence measure `D`.
3. **A dynamic explainer** giving a step-by-step derivation: the corrective
   target, then how the precision and corrective weights, the two aggregate
   estimates, their gap, and the divergence `D` are each built from the table's
   sub-group ATTs, masses, and weights.
4. **Sliders** for the two treated cohorts, the never-treated group, the panel
   window, event-time bounds, control choice, and the noise sizes. Four preset
   buttons load ready-made scenarios -- "Sign flip (paper example)" (the
   default), "(Un)parallel trends," "(Un)parallel trends + sign flip," and
   "Short post-period."

## Features

The app allows you to:
- Adjust treatment effects, timing, and group sizes
- Compare stacked TWFE estimates with and without corrective (Q) weights
- See the sign flip appear and disappear as you change the design

## Credits

Written by Coady Wing and Alex Hollingsworth. Code by Kyle Butts (University of Arkansas) for TWFE Decompositions was used as a base. Thanks Kyle!
