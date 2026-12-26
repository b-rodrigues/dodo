# Stata 19 Base Reference Manual — reri
# https://www.stata.com/manuals/rreri.pdf
#
# All offline examples from the manual:
#   Example 1: Binomial model of risk (nitrates.dta): describe, reri binreg,
#              reri binreg ..., rr noisily, binreg tube drug##nitrate, rr
#   Example 2: Poisson model (nitrates.dta): reri poisson, reri binreg ..., ml vce(robust)
#   Example 3: Logistic model (nitrates.dta): reri logistic
#   Example 4: Negative ERRs (drugtr.dta): describe, st, summarize age, detail,
#              generate/label older, reri stcox, reri stcox ..., baselevel1(1)

rreri_slice <- function(res, start_marker, end_marker = NULL) {
  i0 <- which(res$lines == start_marker)
  if (length(i0) == 0L) {
    return(list(lines = character(), output = res$output, workdir = res$workdir, status = res$status))
  }
  i0 <- i0[[1L]] + 1L
  i1 <- if (is.null(end_marker)) {
    length(res$lines)
  } else {
    j <- which(res$lines == end_marker)
    if (length(j) == 0L) length(res$lines) else j[[1L]] - 1L
  }
  lines <- if (i0 <= i1) res$lines[i0:i1] else character()
  list(lines = lines, output = paste(lines, collapse = "\n"), workdir = res$workdir, status = res$status)
}

test_that("reri: Example 1 binomial model of risk (describe, binreg, rr noisily, multiplicative)", {
  res <- run_manual_example(
    c(
      'use "nitrates.dta", clear',
      'display "=== DESC ==="',
      "describe",
      'display "=== EX1_ERR ==="',
      "reri binreg tube drug nitrate",
      'display "R1_N=" r(N)',
      'display "R1_RERI=" %12.7f r(reri)',
      'display "R1_AP=" %12.7f r(ap)',
      'display "R1_SI=" %12.6f r(si)',
      'display "R1_LVL=" r(level)',
      'display "R1_TBL_R=" rowsof(r(reri_table))',
      'display "R1_TBL_C=" colsof(r(reri_table))',
      'display "=== EX1_RR_NOISILY ==="',
      "reri binreg tube drug nitrate, rr noisily",
      'display "R2_N=" r(N)',
      'display "R2_RERI=" %12.7f r(reri)',
      'display "R2_AP=" %12.7f r(ap)',
      'display "R2_SI=" %12.6f r(si)',
      'display "R2_LVL=" r(level)',
      'display "=== EX1_MULT ==="',
      "binreg tube drug##nitrate, rr",
      'display "=== END ==="'
    ),
    data = c("nitrates")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  desc_blk <- rreri_slice(res, "=== DESC ===", "=== EX1_ERR ===")
  expect_manual_output_match(desc_blk, "Observations:\\s+1,367")
  expect_manual_output_match(desc_blk, "Variables:\\s+6")
  expect_manual_output_match(desc_blk, "^\\s*id\\s+int\\s+%9\\.0g")
  expect_manual_output_match(desc_blk, "^\\s*tube\\s+byte\\s+%9\\.0g\\s+case")
  expect_manual_output_match(desc_blk, "^\\s*heart\\s+byte\\s+%9\\.0g\\s+case")
  expect_manual_output_match(desc_blk, "^\\s*palate\\s+byte\\s+%9\\.0g\\s+case")
  expect_manual_output_match(desc_blk, "^\\s*drug\\s+byte\\s+%9\\.0g\\s+yesno")
  expect_manual_output_match(desc_blk, "^\\s*nitrate\\s+byte\\s+%9\\.0g\\s+nitrate")
  expect_manual_output_match(desc_blk, "Sorted by:\\s+id")

  # reri binreg tube drug nitrate
  err_blk <- rreri_slice(res, "=== EX1_ERR ===", "=== EX1_RR_NOISILY ===")
  expect_manual_output_match(err_blk, "Fitting binreg \\.\\.\\.")
  expect_manual_output_match(err_blk, "Interaction of drug and nitrate on an additive scale")
  expect_manual_output_match(err_blk, "Model:\\s+Binomial generalized linear\\s+Number of observations\\s*=\\s*1,284")
  expect_manual_output_match(err_blk, "- \\+\\s+No#High")
  expect_manual_output_match(err_blk, "\\+ -\\s+Yes#Low")
  expect_manual_output_match(err_blk, "\\+ \\+\\s+Yes#High")
  expect_manual_output_match(err_blk, "ERR\\s+std\\. err\\.\\s+z\\s+P>\\|z\\|\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(err_blk, "^\\s*- \\+\\s+", c(0.1161419, 0.1571024, 0.78, 0.435, -0.1529507, 0.4707206), tol = 1e-5, label = "ex1 -+")
  expect_manual_row_approx(err_blk, "^\\s*\\+ -\\s+", c(0.2385481, 0.2392316, 1.11, 0.268, -0.1517982, 0.8085336), tol = 1e-5, label = "ex1 +-")
  expect_manual_row_approx(err_blk, "^\\s*\\+ \\+\\s+", c(0.7769424, 0.407042,  2.51, 0.012,  0.1342,    1.783922),  tol = 1e-5, label = "ex1 ++")
  expect_manual_row_approx(err_blk, "^\\s*RERI\\s+",         c(0.4222523, 0.453286,  0.93, 0.352, -0.466172,  1.310677),  tol = 1e-5, label = "ex1 RERI")
  expect_manual_row_approx(err_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.2376286, 0.2187062, 1.09, 0.277, -0.1910276, 0.6662848), tol = 1e-5, label = "ex1 AP")
  expect_manual_row_approx(err_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(2.190483,  2.034328,  0.84, 0.398,  0.3548285, 13.52263),  tol = 1e-4, label = "ex1 SI")
  expect_manual_output_match(err_blk, "Note: P>\\|z\\| for synergy index \\(SI\\) is for test H0: SI = 1\\.")

  expect_identical(manual_num(res, "R1_N"), 1284)
  expect_equal(manual_num(res, "R1_RERI"), 0.4222523, tolerance = 1e-6)
  expect_equal(manual_num(res, "R1_AP"), 0.2376286, tolerance = 1e-6)
  expect_equal(manual_num(res, "R1_SI"), 2.190483, tolerance = 1e-5)
  expect_identical(manual_num(res, "R1_LVL"), 95)
  expect_identical(manual_num(res, "R1_TBL_R"), 6)
  expect_identical(manual_num(res, "R1_TBL_C"), 6)

  # reri binreg tube drug nitrate, rr noisily
  rr_blk <- rreri_slice(res, "=== EX1_RR_NOISILY ===", "=== EX1_MULT ===")
  expect_manual_output_match(rr_blk, "Generalized\\s+linear\\s+models\\s+Number\\s+of\\s+obs\\s+=\\s+1,284")
  expect_manual_output_match(rr_blk, "Residual df\\s+=\\s+1,280")
  expect_manual_output_match(rr_blk, "Deviance\\s+=\\s+1176\\.735717")
  expect_manual_output_match(rr_blk, "Pearson\\s+=\\s+1283\\.999016")
  expect_manual_output_match(rr_blk, "BIC\\s+=\\s+-7985\\.166")
  expect_manual_row_approx(rr_blk, "^\\s*No#High\\s+",  c(1.116142, 0.1571024, 0.78, 0.435, 0.8470493, 1.470721), tol = 1e-5, label = "ex1n No#High")
  expect_manual_row_approx(rr_blk, "^\\s*Yes#Low\\s+",  c(1.238548, 0.2392316, 1.11, 0.268, 0.8482018, 1.808534), tol = 1e-5, label = "ex1n Yes#Low")
  expect_manual_row_approx(rr_blk, "^\\s*Yes#High\\s+", c(1.776942, 0.407042,  2.51, 0.012, 1.1342,    2.783922), tol = 1e-5, label = "ex1n Yes#High")
  expect_manual_row_approx(rr_blk, "^\\s*_cons\\s+",    c(0.157969, 0.013697, -21.28, 0.000, 0.1332805, 0.1872307), tol = 1e-5, label = "ex1n _cons")
  expect_manual_output_match(rr_blk, "Risk ratio\\s+std\\. err\\.\\s+z\\s+P>\\|z\\|\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(rr_blk, "^\\s*- \\+\\s+", c(1.116142, 0.1571024, 0.78, 0.435, 0.8470493, 1.470721), tol = 1e-5, label = "ex1rr -+")
  expect_manual_row_approx(rr_blk, "^\\s*\\+ -\\s+", c(1.238548, 0.2392316, 1.11, 0.268, 0.8482018, 1.808534), tol = 1e-5, label = "ex1rr +-")
  expect_manual_row_approx(rr_blk, "^\\s*\\+ \\+\\s+", c(1.776942, 0.407042,  2.51, 0.012, 1.1342,    2.783922), tol = 1e-5, label = "ex1rr ++")
  expect_manual_row_approx(rr_blk, "^\\s*RERI\\s+",         c(0.4222523, 0.453286,  0.93, 0.352, -0.466172,  1.310677),  tol = 1e-5, label = "ex1rr RERI")
  expect_manual_row_approx(rr_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.2376286, 0.2187062, 1.09, 0.277, -0.1910276, 0.6662848), tol = 1e-5, label = "ex1rr AP")
  expect_manual_row_approx(rr_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(2.190483,  2.034328,  0.84, 0.398,  0.3548285, 13.52263),  tol = 1e-4, label = "ex1rr SI")

  expect_identical(manual_num(res, "R2_N"), 1284)
  expect_equal(manual_num(res, "R2_RERI"), 0.4222523, tolerance = 1e-6)
  expect_equal(manual_num(res, "R2_AP"), 0.2376286, tolerance = 1e-6)
  expect_equal(manual_num(res, "R2_SI"), 2.190483, tolerance = 1e-5)
  expect_identical(manual_num(res, "R2_LVL"), 95)

  # binreg tube drug##nitrate, rr
  mult_blk <- rreri_slice(res, "=== EX1_MULT ===", "=== END ===")
  expect_manual_output_match(mult_blk, "Generalized\\s+linear\\s+models\\s+Number\\s+of\\s+obs\\s+=\\s+1,284")
  expect_manual_output_match(mult_blk, "Residual df\\s+=\\s+1,280")
  expect_manual_output_match(mult_blk, "Deviance\\s+=\\s+1176\\.735717")
  expect_manual_output_match(mult_blk, "Pearson\\s+=\\s+1283\\.99895")
  expect_manual_output_match(mult_blk, "BIC\\s+=\\s+-7985\\.166")
  expect_manual_row_approx(mult_blk, "^\\s*Yes\\s+",      c(1.238548, 0.2392315, 1.11, 0.268, 0.8482019, 1.808533), tol = 1e-5, label = "mult drug Yes")
  expect_manual_row_approx(mult_blk, "^\\s*High\\s+",     c(1.116142, 0.1571023, 0.78, 0.435, 0.8470494, 1.47072),  tol = 1e-5, label = "mult nitrate High")
  expect_manual_row_approx(mult_blk, "^\\s*Yes#High\\s+", c(1.285408, 0.3952681, 0.82, 0.414, 0.7035471, 2.348491), tol = 1e-5, label = "mult Yes#High")
  expect_manual_row_approx(mult_blk, "^\\s*_cons\\s+",    c(0.157969, 0.013697, -21.28, 0.000, 0.1332805, 0.1872307), tol = 1e-5, label = "mult _cons")
  expect_manual_output_match(mult_blk, "Note: _cons estimates baseline risk\\.")
})

test_that("reri: Example 2 Poisson model and binreg ml vce(robust)", {
  res <- run_manual_example(
    c(
      'use "nitrates.dta", clear',
      'display "=== EX2_POIS ==="',
      "reri poisson tube drug nitrate",
      'display "P_N=" r(N)',
      'display "P_RERI=" %12.7f r(reri)',
      'display "P_AP=" %12.7f r(ap)',
      'display "P_SI=" %12.6f r(si)',
      'display "P_LVL=" r(level)',
      'display "P_TBL_R=" rowsof(r(reri_table))',
      'display "P_TBL_C=" colsof(r(reri_table))',
      'display "=== EX2_BINML ==="',
      "reri binreg tube drug nitrate, ml vce(robust)",
      'display "B_N=" r(N)',
      'display "B_RERI=" %12.7f r(reri)',
      'display "B_AP=" %12.7f r(ap)',
      'display "B_SI=" %12.6f r(si)',
      'display "B_LVL=" r(level)',
      'display "=== END ==="'
    ),
    data = c("nitrates")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  pois_blk <- rreri_slice(res, "=== EX2_POIS ===", "=== EX2_BINML ===")
  expect_manual_output_match(pois_blk, "Fitting poisson \\.\\.\\.")
  expect_manual_output_match(pois_blk, "Interaction of drug and nitrate on an additive scale")
  expect_manual_output_match(pois_blk, "Model:\\s+Poisson\\s+Number of observations\\s*=\\s*1,284")
  expect_manual_output_match(pois_blk, "Robust")
  expect_manual_row_approx(pois_blk, "^\\s*- \\+\\s+", c(0.1161419, 0.1571636, 0.78, 0.435, -0.1530418, 0.4708787), tol = 1e-5, label = "pois -+")
  expect_manual_row_approx(pois_blk, "^\\s*\\+ -\\s+", c(0.2385481, 0.2393248, 1.11, 0.268, -0.1519233, 0.8088004), tol = 1e-5, label = "pois +-")
  expect_manual_row_approx(pois_blk, "^\\s*\\+ \\+\\s+", c(0.7769424, 0.4072075, 2.51, 0.012,  0.133993,  1.78443),   tol = 1e-5, label = "pois ++")
  expect_manual_row_approx(pois_blk, "^\\s*RERI\\s+",         c(0.4222523, 0.4534688, 0.93, 0.352, -0.4665302, 1.311035),  tol = 1e-5, label = "pois RERI")
  expect_manual_row_approx(pois_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.2376286, 0.2187937, 1.09, 0.277, -0.1911993, 0.6664564), tol = 1e-5, label = "pois AP")
  expect_manual_row_approx(pois_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(2.190483,  2.035131,  0.84, 0.399,  0.3545735, 13.53235),  tol = 1e-4, label = "pois SI")
  expect_manual_output_match(pois_blk, "Note: P>\\|z\\| for synergy index \\(SI\\) is for test H0: SI = 1\\.")

  expect_identical(manual_num(res, "P_N"), 1284)
  expect_equal(manual_num(res, "P_RERI"), 0.4222523, tolerance = 1e-6)
  expect_equal(manual_num(res, "P_AP"), 0.2376286, tolerance = 1e-6)
  expect_equal(manual_num(res, "P_SI"), 2.190483, tolerance = 1e-5)
  expect_identical(manual_num(res, "P_LVL"), 95)
  expect_identical(manual_num(res, "P_TBL_R"), 6)
  expect_identical(manual_num(res, "P_TBL_C"), 6)

  binml_blk <- rreri_slice(res, "=== EX2_BINML ===", "=== END ===")
  expect_manual_output_match(binml_blk, "Fitting binreg \\.\\.\\.")
  expect_manual_output_match(binml_blk, "Model:\\s+Binomial generalized linear\\s+Number of observations\\s*=\\s*1,284")
  expect_manual_output_match(binml_blk, "Robust")
  expect_manual_row_approx(binml_blk, "^\\s*- \\+\\s+", c(0.1161419, 0.1571636, 0.78, 0.435, -0.1530418, 0.4708787), tol = 1e-5, label = "binml -+")
  expect_manual_row_approx(binml_blk, "^\\s*\\+ -\\s+", c(0.2385481, 0.2393248, 1.11, 0.268, -0.1519233, 0.8088004), tol = 1e-5, label = "binml +-")
  expect_manual_row_approx(binml_blk, "^\\s*\\+ \\+\\s+", c(0.7769424, 0.4072075, 2.51, 0.012,  0.133993,  1.78443),   tol = 1e-5, label = "binml ++")
  expect_manual_row_approx(binml_blk, "^\\s*RERI\\s+",         c(0.4222523, 0.4534688, 0.93, 0.352, -0.4665302, 1.311035),  tol = 1e-5, label = "binml RERI")
  expect_manual_row_approx(binml_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.2376286, 0.2187937, 1.09, 0.277, -0.1911993, 0.6664564), tol = 1e-5, label = "binml AP")
  expect_manual_row_approx(binml_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(2.190483,  2.035131,  0.84, 0.399,  0.3545735, 13.53235),  tol = 1e-4, label = "binml SI")

  expect_identical(manual_num(res, "B_N"), 1284)
  expect_equal(manual_num(res, "B_RERI"), 0.4222523, tolerance = 1e-6)
  expect_equal(manual_num(res, "B_AP"), 0.2376286, tolerance = 1e-6)
  expect_equal(manual_num(res, "B_SI"), 2.190483, tolerance = 1e-5)
  expect_identical(manual_num(res, "B_LVL"), 95)
})

test_that("reri: Example 3 logistic model", {
  res <- run_manual_example(
    c(
      'use "nitrates.dta", clear',
      'display "=== EX3_LOGISTIC ==="',
      "reri logistic tube drug nitrate",
      'display "L_N=" r(N)',
      'display "L_RERI=" %12.7f r(reri)',
      'display "L_AP=" %12.7f r(ap)',
      'display "L_SI=" %12.6f r(si)',
      'display "L_LVL=" r(level)',
      'display "L_TBL_R=" rowsof(r(reri_table))',
      'display "L_TBL_C=" colsof(r(reri_table))',
      'display "=== END ==="'
    ),
    data = c("nitrates")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  log_blk <- rreri_slice(res, "=== EX3_LOGISTIC ===", "=== END ===")
  expect_manual_output_match(log_blk, "Fitting logistic \\.\\.\\.")
  expect_manual_output_match(log_blk, "Interaction of drug and nitrate on an additive scale")
  expect_manual_output_match(log_blk, "Model:\\s+Logistic\\s+Number of observations\\s*=\\s*1,284")
  expect_manual_row_approx(log_blk, "^\\s*- \\+\\s+", c(0.141003,  0.1933785, 0.78, 0.436, -0.1814898, 0.5905577), tol = 1e-5, label = "log -+")
  expect_manual_row_approx(log_blk, "^\\s*\\+ -\\s+", c(0.2965734, 0.3085999, 1.09, 0.275, -0.1867932, 1.067251),  tol = 1e-5, label = "log +-")
  expect_manual_row_approx(log_blk, "^\\s*\\+ \\+\\s+", c(1.080139,  0.6495028, 2.35, 0.019,  0.1280107, 2.835939),  tol = 1e-5, label = "log ++")
  expect_manual_row_approx(log_blk, "^\\s*RERI\\s+",         c(0.642563,  0.691611,  0.93, 0.353, -0.7129695, 1.998096),  tol = 1e-5, label = "log RERI")
  expect_manual_row_approx(log_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.3089038, 0.2594074, 1.19, 0.234, -0.1995252, 0.8173329), tol = 1e-5, label = "log AP")
  expect_manual_row_approx(log_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(2.468459,  2.456832,  0.91, 0.364,  0.3509409, 17.36273),  tol = 1e-4, label = "log SI")
  expect_manual_output_match(log_blk, "Note: P>\\|z\\| for synergy index \\(SI\\) is for test H0: SI = 1\\.")

  expect_identical(manual_num(res, "L_N"), 1284)
  expect_equal(manual_num(res, "L_RERI"), 0.642563, tolerance = 1e-6)
  expect_equal(manual_num(res, "L_AP"), 0.3089038, tolerance = 1e-6)
  expect_equal(manual_num(res, "L_SI"), 2.468459, tolerance = 1e-5)
  expect_identical(manual_num(res, "L_LVL"), 95)
  expect_identical(manual_num(res, "L_TBL_R"), 6)
  expect_identical(manual_num(res, "L_TBL_C"), 6)
})

test_that("reri: Example 4 describe, st, and summarize age, detail", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "=== DESC4 ==="',
      "describe",
      'display "=== SUM_AGE ==="',
      "summarize age, detail",
      'display "=== ST ==="',
      "st",
      'display "=== END ==="'
    ),
    data = c("drugtr")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  desc4 <- rreri_slice(res, "=== DESC4 ===", "=== SUM_AGE ===")
  expect_manual_output_match(desc4, "Observations:\\s+48")
  expect_manual_output_match(desc4, "Variables:\\s+8")

  sum_blk <- rreri_slice(res, "=== SUM_AGE ===", "=== ST ===")
  expect_manual_output_match(sum_blk, "Obs\\s+48")
  expect_manual_output_match(sum_blk, "Mean\\s+55\\.875")
  expect_manual_output_match(sum_blk, "Std\\. dev\\.\\s+5\\.659205")
  expect_manual_output_match(sum_blk, "Variance\\s+32\\.0266")
  expect_manual_output_match(sum_blk, "Skewness\\s+\\.3161066")
  expect_manual_output_match(sum_blk, "Kurtosis\\s+2\\.125197")

  st_blk <- rreri_slice(res, "=== ST ===", "=== END ===")
  expect_manual_output_match(st_blk, "stset studytime, failure\\(died\\)")
  expect_manual_output_match(st_blk, "Failure event:\\s+died!=0 & died<\\.")
  expect_manual_output_match(st_blk, "Observed time interval:\\s+\\(0, studytime\\]")
  expect_manual_output_match(st_blk, "Exit on or before:\\s+failure")
})

test_that("reri: Example 4 negative ERRs and baselevel1(1) with stcox", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      "generate older = cond(age > 56, 1, 0)",
      'label define older_lbl 0 "age<=56" 1 "age>56"',
      "label values older older_lbl",
      'display "=== STCOX_NEG ==="',
      "reri stcox drug older",
      'display "S1_N=" r(N)',
      'display "S1_RERI=" %12.7f r(reri)',
      'display "S1_AP=" %12.7f r(ap)',
      'display "S1_SI=" %12.6f r(si)',
      'display "S1_LVL=" r(level)',
      'display "=== STCOX_BASE1 ==="',
      "reri stcox drug older, baselevel1(1)",
      'display "S2_N=" r(N)',
      'display "S2_RERI=" %12.6f r(reri)',
      'display "S2_AP=" %12.7f r(ap)',
      'display "S2_SI=" %12.6f r(si)',
      'display "S2_LVL=" r(level)',
      'display "S2_TBL_R=" rowsof(r(reri_table))',
      'display "S2_TBL_C=" colsof(r(reri_table))',
      'display "=== END ==="'
    ),
    data = c("drugtr")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1_blk <- rreri_slice(res, "=== STCOX_NEG ===", "=== STCOX_BASE1 ===")
  expect_manual_output_match(s1_blk, "Fitting stcox \\.\\.\\.")
  expect_manual_output_match(s1_blk, "Model:\\s+Cox proportional hazards\\s+Number of observations\\s*=\\s*48")
  expect_manual_output_match(s1_blk, "- \\+\\s+0#age>56")
  expect_manual_output_match(s1_blk, "\\+ -\\s+1#age<=56")
  expect_manual_output_match(s1_blk, "\\+ \\+\\s+1#age>56")
  expect_manual_row_approx(s1_blk, "^\\s*- \\+\\s+", c(0.6268459,  0.7688877,  1.03, 0.303, -0.3557603,  3.108141),  tol = 1e-5, label = "s1 -+")
  expect_manual_row_approx(s1_blk, "^\\s*\\+ -\\s+", c(-0.9158604, 0.0532904, -3.91, 0.000, -0.9756843, -0.7088514), tol = 1e-5, label = "s1 +-")
  expect_manual_row_approx(s1_blk, "^\\s*\\+ \\+\\s+", c(-0.7313977, 0.1392912, -2.53, 0.011, -0.9027935, -0.2577947), tol = 1e-5, label = "s1 ++")
  expect_manual_row_approx(s1_blk, "^\\s*RERI\\s+",         c(-0.4423833, 0.7436483, -0.59, 0.552, -1.899907,   1.015141),  tol = 1e-5, label = "s1 RERI")
  expect_manual_row_approx(s1_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(-1.646983,  2.711232,  -0.61, 0.544, -6.960901,   3.666935),  tol = 1e-4, label = "s1 AP")
  expect_manual_row_approx(s1_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(2.530662,   6.713001,   0.35, 0.726,  0.0139727, 458.3401),   tol = 1e-3, label = "s1 SI")
  expect_manual_output_match(s1_blk, "Some estimates of excess relative risk are not positive\\.")

  expect_identical(manual_num(res, "S1_N"), 48)
  expect_equal(manual_num(res, "S1_RERI"), -0.4423833, tolerance = 1e-6)
  expect_equal(manual_num(res, "S1_AP"), -1.646983, tolerance = 1e-5)
  expect_equal(manual_num(res, "S1_SI"), 2.530662, tolerance = 1e-5)
  expect_identical(manual_num(res, "S1_LVL"), 95)

  s2_blk <- rreri_slice(res, "=== STCOX_BASE1 ===", "=== END ===")
  expect_manual_output_match(s2_blk, "Fitting stcox \\.\\.\\.")
  expect_manual_output_match(s2_blk, "Model:\\s+Cox proportional hazards\\s+Number of observations\\s*=\\s*48")
  expect_manual_output_match(s2_blk, "- \\+\\s+1#age>56")
  expect_manual_output_match(s2_blk, "\\+ -\\s+0#age<=56")
  expect_manual_output_match(s2_blk, "\\+ \\+\\s+0#age>56")
  expect_manual_row_approx(s2_blk, "^\\s*- \\+\\s+", c(2.192339,  1.962714,  1.89, 0.059, -0.0433052,  9.652331), tol = 1e-4, label = "s2 -+")
  expect_manual_row_approx(s2_blk, "^\\s*\\+ -\\s+", c(10.885,    7.527446,  3.91, 0.000,  2.434672,  40.12572),  tol = 1e-4, label = "s2 +-")
  expect_manual_row_approx(s2_blk, "^\\s*\\+ \\+\\s+", c(18.33507, 12.94706,   4.42, 0.000,  4.20437,   70.83291),  tol = 1e-4, label = "s2 ++")
  expect_manual_row_approx(s2_blk, "^\\s*RERI\\s+",         c(5.257728,  8.484262,  0.62, 0.535, -11.37112,  21.88658),  tol = 1e-4, label = "s2 RERI")
  expect_manual_row_approx(s2_blk, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.271927,  0.3309285, 0.82, 0.411, -0.376681,   0.920535), tol = 1e-5, label = "s2 AP")
  expect_manual_row_approx(s2_blk, "^\\s*Synergy\\s+ind\\.\\s+",  c(1.402049,  0.677738,  0.70, 0.484,  0.5436253,  3.615984), tol = 1e-5, label = "s2 SI")
  expect_manual_output_match(s2_blk, "Note: P>\\|z\\| for synergy index \\(SI\\) is for test H0: SI = 1\\.")

  expect_identical(manual_num(res, "S2_N"), 48)
  expect_equal(manual_num(res, "S2_RERI"), 5.257728, tolerance = 1e-5)
  expect_equal(manual_num(res, "S2_AP"), 0.271927, tolerance = 1e-6)
  expect_equal(manual_num(res, "S2_SI"), 1.402049, tolerance = 1e-5)
  expect_identical(manual_num(res, "S2_LVL"), 95)
  expect_identical(manual_num(res, "S2_TBL_R"), 6)
  expect_identical(manual_num(res, "S2_TBL_C"), 6)
})
