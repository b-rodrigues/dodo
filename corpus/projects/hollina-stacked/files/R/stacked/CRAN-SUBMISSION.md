# CRAN submission checklist — `stacked`

Status legend: [x] done in-repo · [ ] you must do

## Done (verified locally, R 4.3.1, `R CMD check --as-cran`)
- [x] Package renamed to `stacked` (free on CRAN; underscore names like
      `stacked_did` are illegal on CRAN).
- [x] `R CMD check --as-cran`: **0 errors, 0 real warnings**. All tests pass
      (989 testthat assertions), all examples run, all 6 vignettes build.
- [x] Every exported function documents `@return` / `\value`.
- [x] Interactive/DuckDB examples guarded with `\dontrun{}`.
- [x] `NEWS.md`, `cran-comments.md` added.
- [x] `.Rbuildignore` excludes dev/docs/site/figure etc.
- [x] DOIs use `\doi{}` (was a NOTE).
- [x] `LICENSE` copyright holder corrected to `stacked authors`.
- [x] New dataset `unparallel` documented and added to the pkgdown index.
- [x] pkgdown `docs/` rebuilt under the new name.

## Check output — remaining flags and how to read them
`R CMD check --as-cran` reported **1 WARNING, 3 NOTEs**. Triage:

| Flag | Real? | What to do |
|---|---|---|
| WARNING `qpdf is needed…` | No — local tool missing; no PDFs in pkg | Ignore; absent on CRAN |
| NOTE future file timestamps | No — couldn't reach time server locally | Ignore |
| NOTE HTML manual (`tidy`) | No — local tool missing | Ignore |
| NOTE "New submission" | Expected | none |
| NOTE `\doi` on 2 DOIs | Fixed | — |
| NOTE invalid URLs (404) | **YES — action needed** | see below |

## Dead links — removed (your choice: "remove the dead links")
- [x] Removed the 404 `github.com/coadywing/stacked_did_package` from
      `DESCRIPTION` `URL`, deleted `BugReports`, and dropped it from the
      pkgdown navbar. Kept the live pkgdown site URL
      (`https://coadywing.github.io/stacked_did_package/`, verified 200).
- [x] Removed the two 404 `hollina/dbreg_*` links from
      `vignettes/larger-than-memory.Rmd` (now plain text; kept the live
      upstream `grantmcdermott/dbreg` link).
- [x] README install switched to `install.packages("stacked")`.
- Result: the "invalid URLs (404)" NOTE is gone; only the benign
  "New submission" NOTE plus local-tooling NOTEs remain.
- If you later make the GitHub repo public, re-add `URL`/`BugReports` and the
  navbar button and the `install_github` dev instructions.

## You must do before submitting
- [ ] Decide the maintainer of record. `Authors@R` sets `cre` = Coady Wing
      (cwing@indiana.edu). CRAN's confirmation email + any future updates go to
      that address; make sure Coady expects it.
- [ ] Run `urlchecker::url_check()` once the URLs are fixed (0 remaining).
- [ ] Recommended: test on more platforms before submitting —
      `devtools::check_win_devel()` (or the win-builder web form),
      R-hub (`rhub::rhub_check()`), and a GitHub Actions `R-CMD-check`.
- [ ] Bump/keep `Version: 0.1.0`, then submit the built tarball via
      <https://cran.r-project.org/submit.html> (or `devtools::submit_cran()`),
      pasting `cran-comments.md`. Reply to the confirmation email.

## Notes
- Local build/check needs pandoc; RStudio's bundled copy works via
  `export RSTUDIO_PANDOC="/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64"`.
- The interactive shinylive site under `site/` (94 MB, webR assets) is
  `.Rbuildignore`d and not part of CRAN. Rebuild it separately with
  `Rscript dev/export-shinylive.R` if you want the hosted demo updated to the
  new name (needs network for webR assets).
