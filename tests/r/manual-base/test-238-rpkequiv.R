# Stata 19 Base Reference Manual — pkequiv
# https://www.stata.com/manuals/rpkequiv.pdf
#
#   use "pkdata.dta"
#   pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)
#   pkshape id seq auc*, order(RT TR)
#   sort period id
#   list, sep(4)
#   set seed 123
#   pkequiv outcome treat period sequence id
#   pkequiv outcome treat period sequence id, classic noboot
#
#   use "chowliu.dta", clear
#   pkshape id seq period1 period2, order(RT TR)
#   set seed 123
#   pkequiv outcome treat period sequence id
#   pkequiv outcome treat period sequence id, fieller

test_that("pkequiv: manual example output", {
  res <- run_manual_example(
    c(
      "use \"pkdata.dta\"",
      "pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)",
      "pkshape id seq auc*, order(RT TR)",
      "sort period id",
      "list, sep(4)",
      "set seed 123",
      "pkequiv outcome treat period sequence id",
      "pkequiv outcome treat period sequence id, classic noboot"
    )
    , data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "ratio \\(%\\)\\s+80\\s+125\\s+91\\.087\\s+116\\.210\\s+102\\.885")
  # Approx: bootstrap equivalence probability varies slightly with RNG draw stream.
  expect_manual_row_approx(res, "Bootstrap prob\\. that confidence interval is within equivalence limits\\s*=\\s*", c(0.901), tol = 0.05, label = "boot prob")
  expect_manual_output_match(res, "Upper\\s*=\\s*-2\\.816\\s+p-value\\s*=\\s*0\\.0069")
  expect_manual_output_match(res, "Lower\\s*=\\s*3\\.638\\s+p-value\\s*=\\s*0\\.0013")
  expect_manual_output_match(res, "difference\\s+-30\\.296\\s+30\\.296\\s+-11\\.332\\s+26\\.416\\s+7\\.542")
  expect_manual_output_match(res, "ratio \\(%\\)\\s+80\\s+120\\s+92\\.519\\s+117\\.439\\s+104\\.979")
  expect_manual_output_match(res, "Upper\\s*=\\s*-2\\.123\\s+p-value\\s*=\\s*0\\.0260")
  expect_manual_output_match(res, "Lower\\s*=\\s*3\\.531\\s+p-value\\s*=\\s*0\\.0017")
})

test_that("pkequiv: manual example 2 chowliu log-scale and fieller CI", {
  res <- run_manual_example(
    c(
      'use "chowliu.dta", clear',
      "pkshape id seq period1 period2, order(RT TR)",
      "set seed 123",
      "pkequiv outcome treat period sequence id",
      "pkequiv outcome treat period sequence id, fieller"
    ),
    data = c("chowliu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Log-transformed CI.
  expect_manual_output_match(res, "Log-transformed confidence interval for bioequivalence")
  expect_manual_output_match(res, "Outcome:\\s+ln\\(outcome\\)")
  expect_manual_output_match(res, "Treatment:\\s+treat = R \\(reference\\)")
  expect_manual_output_match(res, "treat = T \\(test\\)")
  expect_manual_output_match(res, "ratio \\(%\\)\\s+80\\s+125\\s+88\\.313\\s+106\\.928\\s+97\\.175")
  # Approx: bootstrap equivalence probability varies slightly with RNG draw stream.
  expect_manual_row_approx(res, "Bootstrap prob\\. that confidence interval is within equivalence limits\\s*=\\s*", c(0.985), tol = 0.05, label = "boot prob")
  expect_manual_output_match(res, "Upper\\s*=\\s*-4\\.521\\s+p-value\\s*=\\s*0\\.0001")
  expect_manual_output_match(res, "Lower\\s*=\\s*3\\.492\\s+p-value\\s*=\\s*0\\.0010")

  # Fieller CI.
  expect_manual_output_match(res, "Confidence interval for bioequivalence based on Fieller['’]s theorem")
  expect_manual_output_match(res, "Outcome:\\s+outcome")
  expect_manual_output_match(res, "Arithmetic mean")
  expect_manual_output_match(res, "ratio \\(%\\)\\s+80\\s+120\\s+89\\.787\\s+105\\.193\\s+97\\.229")
})

