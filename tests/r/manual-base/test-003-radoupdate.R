# Stata 19 Base Reference Manual — ado update
# https://www.stata.com/manuals/radoupdate.pdf
#
# The manual's worked commands (`ado update`, `ado update, update`,
# `ado update st0008, update`) contact remote package repositories and report
# r(pkglist) based on live network state. They cannot be run deterministically
# or offline in CI, so the topic is recorded as skipped rather than faked.

test_that("ado update: manual example requires remote package repositories", {
  skip("ado update checks remote package repositories; manual example is network-dependent.")
})

test_that("ado update: R oracle requires a live package repository", {
  skip("r(pkglist) depends on live repository state and cannot be recomputed offline in R.")
})
