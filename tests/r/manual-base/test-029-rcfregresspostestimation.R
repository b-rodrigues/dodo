# Stata 19 Base Reference Manual — cfregress postestimation
# https://www.stata.com/manuals/rcfregresspostestimation.pdf
#
# The entry documents predict and estat endogenous after cfregress and refers
# readers to example 1 of [R] cfregress for the worked endogeneity test; it
# contains no self-contained worked example with data and reported results.

test_that("cfregress postestimation: manual entry contains no standalone worked example", {
  skip("cfregress postestimation is syntax/reference documentation and defers its worked example to [R] cfregress Example 1.")
})

test_that("cfregress postestimation: R oracle has no standalone worked example to validate", {
  skip("No standalone worked example with reported results exists in this manual entry.")
})
