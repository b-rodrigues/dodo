# Stata 19 Base Reference Manual — cfprobit postestimation
# https://www.stata.com/manuals/rcfprobitpostestimation.pdf
#
# The entry documents predict and estat endogenous after cfprobit and refers
# readers to example 2 of [R] cfprobit for the worked endogeneity test; it
# contains no self-contained worked example with data and reported results.

test_that("cfprobit postestimation: manual entry contains no standalone worked example", {
  skip("cfprobit postestimation is syntax/reference documentation and defers its worked example to [R] cfprobit Example 2.")
})

test_that("cfprobit postestimation: R oracle has no standalone worked example to validate", {
  skip("No standalone worked example with reported results exists in this manual entry.")
})
