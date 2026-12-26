# Stata 19 Base Reference Manual — tableregression
# https://www.stata.com/manuals/rtableregression.pdf
#
#   use "nhanes2l.dta"
#   table (colname) (result), command(regress bpsystol age weight)
#   table (colname) (sex result), command(regress bpsystol age weight)
#   table (colname result) (sex), command(_r_b _r_se: regress bpsystol age weight)
#   table (colname result) (sex), command(_r_b _r_se: regress bpsystol age weight) nformat(%6.2f) sformat("(%s)" _r_se)
#   table (colname result) (sex), command(_r_b _r_se: regress bpsystol age weight) nformat(%05.3f) sformat("(%s)" _r_se) style(table-reg3)
#   table (colname result) (command), command(_r_b _r_se: regress bpsystol age weight) command(_r_b _r_se: regress bpsystol age weight iron vitaminc zinc) nformat(%6.2f) sformat("(%s)" _r_se) style(table-reg3)
#   collect label levels command 1 "Model 1" 2 "Model 2", modify
#   collect style header command, level(label)
#   collect preview
#   table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg1)

test_that("tableregression: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (colname) (result), command(regress bpsystol age weight)",
      "table (colname) (sex result), command(regress bpsystol age weight)",
      "table (colname result) (sex), command(_r_b _r_se: regress bpsystol age weight)",
      "table (colname result) (sex), command(_r_b _r_se: regress bpsystol age weight) nformat(%6.2f) sformat(\"(%s)\" _r_se)",
      "table (colname result) (sex), command(_r_b _r_se: regress bpsystol age weight) nformat(%05.3f) sformat(\"(%s)\" _r_se) style(table-reg3)",
      "table (colname result) (command), command(_r_b _r_se: regress bpsystol age weight) command(_r_b _r_se: regress bpsystol age weight iron vitaminc zinc) nformat(%6.2f) sformat(\"(%s)\" _r_se) style(table-reg3)",
      "collect label levels command 1 \"Model 1\" 2 \"Model 2\", modify",
      "collect style header command, level(label)",
      "collect preview",
      "table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg1)"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Intercept\\s+84\\.08037\\s+61\\.70456\\s+71\\.27096")
  expect_manual_output_match(res, "Coefficient\\s+\\.4789361\\s+\\.7735499\\s+\\.6379892")
  expect_manual_output_match(res, "Coefficient\\s+\\.3346106\\s+\\.4586108\\s+\\.4069041")
  expect_manual_output_match(res, "Coefficient\\s+84\\.08037\\s+61\\.70456\\s+71\\.27096")
})

test_that("tableregression: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

