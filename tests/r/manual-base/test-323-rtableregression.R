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
#   table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg1-fv1)
#   table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg2-fv1) nformat(%6.2f)
#   collect label levels command 1 "Model 1" 2 "Model 2", modify
#   collect style header command, level(label)
#   collect style row stack, delimiter(" X ")
#   collect preview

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

test_that("tableregression: factor variables with style(table-reg1-fv1)", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg1-fv1)"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*20-\\s*29\\s+0\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*30-\\s*39\\s+1\\.195226\\s+-\\.7808968\\s*$")
  expect_manual_output_match(res, "^\\s*40-\\s*49\\s+7\\.251555\\s+2\\.749774\\s*$")
  expect_manual_output_match(res, "^\\s*50-\\s*59\\s+15\\.94216\\s+10\\.43724\\s*$")
  expect_manual_output_match(res, "^\\s*60-\\s*69\\s+22\\.83932\\s+16\\.53001\\s*$")
  expect_manual_output_match(res, "^\\s*70\\+\\s+30\\.46609\\s+23\\.3076\\s*$")
  expect_manual_output_match(res, "^\\s*Male\\s+0\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*Female\\s+1\\.040833\\s+-6\\.777535\\s*$")
  expect_manual_output_match(res, "^\\s*Weight \\(kg\\)\\s+\\.4359741\\s+\\.4242392\\s*$")
  expect_manual_output_match(res, "^\\s*30-\\s*39 # Female\\s+3\\.942553\\s*$")
  expect_manual_output_match(res, "^\\s*40-\\s*49 # Female\\s+8\\.79336\\s*$")
  expect_manual_output_match(res, "^\\s*50-\\s*59 # Female\\s+10\\.6501\\s*$")
  expect_manual_output_match(res, "^\\s*60-\\s*69 # Female\\s+12\\.20669\\s*$")
  expect_manual_output_match(res, "^\\s*70\\+ # Female\\s+13\\.51823\\s*$")
  expect_manual_output_match(res, "^\\s*Intercept\\s+86\\.71019\\s+91\\.57774\\s*$")
  expect_false(any(grepl("20-\\s*29 # Male", res$lines, perl = TRUE)))
})

test_that("tableregression: factor variables with style(table-reg2-fv1) and nformat", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg2-fv1) nformat(%6.2f)"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*20-\\s*29\\s+0\\.00\\s+0\\.00\\s*$")
  expect_manual_output_match(res, "^\\s*30-\\s*39\\s+1\\.20\\s+-0\\.78\\s*$")
  expect_manual_output_match(res, "^\\s*40-\\s*49\\s+7\\.25\\s+2\\.75\\s*$")
  expect_manual_output_match(res, "^\\s*50-\\s*59\\s+15\\.94\\s+10\\.44\\s*$")
  expect_manual_output_match(res, "^\\s*60-\\s*69\\s+22\\.84\\s+16\\.53\\s*$")
  expect_manual_output_match(res, "^\\s*70\\+\\s+30\\.47\\s+23\\.31\\s*$")
  expect_manual_output_match(res, "^\\s*Male\\s+0\\.00\\s+0\\.00\\s*$")
  expect_manual_output_match(res, "^\\s*Female\\s+1\\.04\\s+-6\\.78\\s*$")
  expect_manual_output_match(res, "^\\s*Weight \\(kg\\)\\s+0\\.44\\s+0\\.42\\s*$")
  expect_manual_output_match(res, "^\\s*30-\\s*39 # Female\\s+3\\.94\\s*$")
  expect_manual_output_match(res, "^\\s*40-\\s*49 # Female\\s+8\\.79\\s*$")
  expect_manual_output_match(res, "^\\s*50-\\s*59 # Female\\s+10\\.65\\s*$")
  expect_manual_output_match(res, "^\\s*60-\\s*69 # Female\\s+12\\.21\\s*$")
  expect_manual_output_match(res, "^\\s*70\\+ # Female\\s+13\\.52\\s*$")
  expect_manual_output_match(res, "^\\s*Intercept\\s+86\\.71\\s+91\\.58\\s*$")
})

test_that("tableregression: custom interaction delimiter via collect style row", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (colname) (command result), command(regress bpsystol i.agegrp i.sex weight) command(regress bpsystol i.agegrp##i.sex weight) style(table-reg2-fv1) nformat(%6.2f)",
      "collect label levels command 1 \"Model 1\" 2 \"Model 2\", modify",
      "collect style header command, level(label)",
      "collect style row stack, delimiter(\" X \")",
      "collect preview"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model 1\\s+Model 2")
  expect_manual_output_match(res, "^\\s*30-\\s*39 X Female\\s+3\\.94\\s*$")
  expect_manual_output_match(res, "^\\s*40-\\s*49 X Female\\s+8\\.79\\s*$")
  expect_manual_output_match(res, "^\\s*50-\\s*59 X Female\\s+10\\.65\\s*$")
  expect_manual_output_match(res, "^\\s*60-\\s*69 X Female\\s+12\\.21\\s*$")
  expect_manual_output_match(res, "^\\s*70\\+ X Female\\s+13\\.52\\s*$")
  expect_manual_output_match(res, "^\\s*Intercept\\s+86\\.71\\s+91\\.58\\s*$")
})

