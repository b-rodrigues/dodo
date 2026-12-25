# Stata 19 Base Reference Manual — estimates title
# https://www.stata.com/manuals/restimatestitle.pdf
#
# Remarks set a title on a stored regression and show that estimates title
# without a colon displays the current title:
#   regress mpg gear turn
#   estimates store reg
#   estimates title: "My regression"
#   estimates store reg
#   estimates title

test_that("estimates title: manual example sets, displays, and clears a title", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg gear turn",
      "estimates store reg",
      'estimates title: "My regression"',
      "estimates store reg",
      "estimates title",
      "estimates table reg",
      "estimates stats reg",
      "estimates dir",
      "estimates title:",
      "estimates title"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # The stored title appears when displayed and is used by estimates table,
  # estimates stats, and estimates dir.
  expect_manual_output_match(res, "^My regression\\s*$")
  expect_manual_output_match(res, "Variable\\s+My regression")
  expect_manual_output_match(res, "Model\\s+N\\s+ll\\(null\\)\\s+ll\\(model\\)\\s+df\\s+AIC\\s+BIC")
  expect_manual_output_match(res, "My regression\\s+74")
  expect_gte(sum(grepl("My regression", res$lines)), 4L)

  # Clearing with an empty title removes it.
  expect_equal(sum(grepl("^My regression\\s*$", res$lines)), 1L)
})

test_that("estimates title: a fresh model has no title", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg gear turn",
      "estimates title",
      'estimates title: "My regression"',
      "estimates title"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(sum(grepl("My regression", res$lines)), 1L)
  expect_manual_output_match(res, "^My regression\\s*$")
})
