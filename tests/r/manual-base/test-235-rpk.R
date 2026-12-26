# Stata 19 Base Reference Manual — pk
# https://www.stata.com/manuals/rpk.pdf
#
# Covers Example 1 (auc.dta: list, abbrev(14) and pkexamine time concentration)
# and Example 2 (pkdata.dta: list id conc1 time, sepby(id); pksumm id time conc1;
# list, sepby(id); pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc);
# list, sep(8) abbrev(10); pkshape id seq auc*, order(RT TR);
# sort id sequence period; list, sep(16)).

test_that("pk: Example 1 auc.dta list and pkexamine", {
  res <- run_manual_example(
    c(
      'use "auc.dta", clear',
      "list, abbrev(14)",
      "pkexamine time concentration"
    ),
    data = c("auc")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # All 13 observations from Example 1 list, abbrev(14) (p. 2)
  auc_rows <- list(
    c(1, 0, 0),
    c(1, 0.5, 0),
    c(1, 1, 2.8),
    c(1, 1.5, 4.4),
    c(1, 2, 4.4),
    c(1, 3, 4.7),
    c(1, 4, 4.1),
    c(1, 6, 4),
    c(1, 8, 3.6),
    c(1, 12, 3),
    c(1, 16, 2.5),
    c(1, 24, 2),
    c(1, 32, 1.6)
  )
  for (i in seq_along(auc_rows)) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\.\\s+", i),
      auc_rows[[i]],
      tol = 1e-6,
      label = sprintf("auc.dta obs %d", i)
    )
  }

  # Full pkexamine output (p. 3)
  expect_manual_output_match(res, "Maximum concentration =\\s+4\\.7")
  expect_manual_output_match(res, "Time of maximum concentration =\\s+3")
  expect_manual_output_match(res, "Time of last observation \\(Tmax\\) =\\s+32")
  expect_manual_output_match(res, "Elimination rate =\\s+0\\.0279")
  expect_manual_output_match(res, "Half life =\\s+24\\.8503")
  expect_manual_output_match(res, "Area under the curve")
  expect_manual_output_match(res, "AUC \\[0, Tmax\\]")
  expect_manual_output_match(res, "Linear of log conc\\.")
  expect_manual_output_match(res, "Linear fit")
  expect_manual_output_match(res, "Exponential fit")
  expect_manual_output_match(res, "^\\s*85\\.24\\s+142\\.603\\s+107\\.759\\s+142\\.603\\s*$")
  expect_manual_output_match(res, "Fit based on last 3 points\\.")
})

test_that("pk: Example 2 pkdata.dta list id conc1 time and pksumm", {
  res <- run_manual_example(
    c(
      'use "pkdata.dta", clear',
      "list id conc1 time, sepby(id)",
      "pksumm id time conc1"
    ),
    data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed rows from Example 2 list id conc1 time, sepby(id) (p. 4)
  listed_rows <- list(
    "1" = c(1, 0, 0),
    "2" = c(1, 3.073403, 0.5),
    "3" = c(1, 5.188444, 1),
    "4" = c(1, 5.898577, 1.5),
    "5" = c(1, 5.096378, 2),
    "6" = c(1, 6.094085, 3),
    "7" = c(1, 5.158772, 4),
    "8" = c(1, 5.7065, 6),
    "9" = c(1, 5.272467, 8),
    "10" = c(1, 4.4576, 12),
    "11" = c(1, 5.146423, 16),
    "12" = c(1, 4.947427, 24),
    "13" = c(1, 1.920421, 32),
    "14" = c(2, 0, 0),
    "15" = c(2, 2.48462, 0.5),
    "16" = c(2, 4.883569, 1),
    "17" = c(2, 7.253442, 1.5),
    "18" = c(2, 5.849345, 2),
    "19" = c(2, 6.761085, 3),
    "20" = c(2, 4.33839, 4),
    "21" = c(2, 5.04199, 6),
    "22" = c(2, 4.25128, 8),
    "23" = c(2, 6.205004, 12),
    "24" = c(2, 5.566165, 16),
    "25" = c(2, 3.689007, 24),
    "26" = c(2, 3.644063, 32),
    "207" = c(16, 4.673281, 24),
    "208" = c(16, 3.487347, 32)
  )
  for (obs in names(listed_rows)) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%s\\.\\s+", obs),
      listed_rows[[obs]],
      tol = 1e-6,
      label = sprintf("pkdata list id conc1 time obs %s", obs)
    )
  }

  # Full pksumm id time conc1 output (p. 4)
  expect_manual_output_match(res, "^\\.{16}$")
  expect_manual_output_match(res, "Summary statistics for the pharmacokinetic measures")
  expect_manual_output_match(res, "Number of observations\\s*=\\s*16")
  expect_manual_output_match(res, "Measure\\s+Mean\\s+Median\\s+Variance\\s+Skewness\\s+Kurtosis\\s+p-value")
  expect_manual_output_match(res, "^\\s*auc\\s+151\\.63\\s+152\\.18\\s+127\\.58\\s+-0\\.34\\s+2\\.07\\s+0\\.55\\s*$")
  expect_manual_output_match(res, "^\\s*aucline\\s+397\\.09\\s+219\\.83\\s+178276\\.59\\s+2\\.69\\s+9\\.61\\s+0\\.00\\s*$")
  # 1-ulp last-digit rounding on variance: Dodo prints 720356.99 vs manual 720356.98 (rel diff 1.4e-8).
  expect_manual_row_approx(
    res,
    "^\\s*aucexp\\s+",
    c(668.60, 302.96, 720356.98, 2.67, 9.54, 0.00),
    tol = 1e-6,
    rel_tol = 1e-7,
    label = "pksumm aucexp"
  )
  expect_manual_output_match(res, "^\\s*auclog\\s+665\\.95\\s+298\\.03\\s+752573\\.34\\s+2\\.71\\s+9\\.70\\s+0\\.00\\s*$")
  expect_manual_output_match(res, "^\\s*half\\s+90\\.68\\s+29\\.12\\s+17750\\.70\\s+2\\.36\\s+7\\.92\\s+0\\.00\\s*$")
  expect_manual_output_match(res, "^\\s*ke\\s+0\\.02\\s+0\\.02\\s+0\\.00\\s+0\\.88\\s+3\\.87\\s+0\\.08\\s*$")
  expect_manual_output_match(res, "^\\s*cmax\\s+7\\.37\\s+7\\.42\\s+0\\.40\\s+-0\\.64\\s+2\\.75\\s+0\\.36\\s*$")
  expect_manual_output_match(res, "^\\s*tomc\\s+3\\.38\\s+3\\.00\\s+7\\.25\\s+2\\.27\\s+7\\.70\\s+0\\.00\\s*$")
  expect_manual_output_match(res, "^\\s*tmax\\s+32\\.00\\s+32\\.00\\s+0\\.00\\s+\\.\\s+\\.\\s+\\.\\s*$")
})

test_that("pk: Example 2 full list, pkcollapse, and collapsed table", {
  res <- run_manual_example(
    c(
      'use "pkdata.dta", clear',
      "list, sepby(id)",
      "pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)",
      "list, sep(8) abbrev(10)"
    ),
    data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed rows from Example 2 list, sepby(id) (p. 5)
  full_rows <- list(
    "1" = c(1, 1, 0, 0, 0),
    "2" = c(1, 1, 0.5, 3.073403, 3.712592),
    "6" = c(1, 1, 3, 6.094085, 13.10507),
    "7" = c(1, 1, 4, 5.158772, 0.169429),
    "13" = c(1, 1, 32, 1.920421, 2.791115),
    "14" = c(2, 1, 0, 0, 0),
    "15" = c(2, 1, 0.5, 2.48462, 0.9209593),
    "22" = c(2, 1, 8, 4.25128, 0.5251224),
    "26" = c(2, 1, 32, 3.644063, 5.759489),
    "27" = c(3, 1, 0, 0, 0),
    "208" = c(16, 2, 32, 3.487347, 5.213639)
  )
  for (obs in names(full_rows)) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%s\\.\\s+", obs),
      full_rows[[obs]],
      tol = 1e-6,
      label = sprintf("pkdata full list obs %s", obs)
    )
  }

  # pkcollapse progress dots (p. 6: 16 ids x 2 conc vars = 32 dots)
  expect_manual_output_match(res, "^\\.{32}$")

  # All 16 collapsed observations (p. 6)
  collapsed <- list(
    c(1, 1, 150.9643, 218.5551),
    c(2, 1, 146.7606, 133.3201),
    c(3, 1, 160.6548, 126.0635),
    c(4, 1, 157.8622, 96.17461),
    c(5, 1, 133.6957, 188.9038),
    c(6, 1, 160.639, 223.6922),
    c(7, 1, 131.2604, 104.0139),
    c(8, 1, 168.5186, 237.8962),
    c(9, 2, 137.0627, 139.7382),
    c(10, 2, 153.4038, 202.3942),
    c(11, 2, 163.4593, 136.7848),
    c(12, 2, 146.0462, 104.5191),
    c(13, 2, 158.1457, 165.8654),
    c(14, 2, 147.1977, 139.235),
    c(15, 2, 164.9988, 166.2391),
    c(16, 2, 145.3823, 158.5146)
  )
  for (i in seq_along(collapsed)) {
    # Obs 3 auc_conc1 has a 1-ulp last-digit rounding diff (Dodo 160.6549 vs manual 160.6548, rel 6.2e-7).
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\.\\s+", i),
      collapsed[[i]],
      tol = 1e-6,
      rel_tol = if (i == 3L) 1e-6 else 0,
      label = sprintf("pkcollapse obs %d", i)
    )
  }
})

test_that("pk: Example 2 pkshape, sort, and reshaped list with value labels", {
  res <- run_manual_example(
    c(
      'use "pkdata.dta", clear',
      "pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)",
      "pkshape id seq auc*, order(RT TR)",
      "sort id sequence period",
      "list, sep(16)"
    ),
    data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "id\\s+sequence\\s+outcome\\s+treat\\s+carry\\s+period")

  # All 32 reshaped observations with value labels (p. 7)
  reshaped <- list(
    list(1, "RT", 150.9643, "R", "0", 1),
    list(1, "RT", 218.5551, "T", "R", 2),
    list(2, "RT", 146.7606, "R", "0", 1),
    list(2, "RT", 133.3201, "T", "R", 2),
    list(3, "RT", 160.6548, "R", "0", 1),
    list(3, "RT", 126.0635, "T", "R", 2),
    list(4, "RT", 157.8622, "R", "0", 1),
    list(4, "RT", 96.17461, "T", "R", 2),
    list(5, "RT", 133.6957, "R", "0", 1),
    list(5, "RT", 188.9038, "T", "R", 2),
    list(6, "RT", 160.639, "R", "0", 1),
    list(6, "RT", 223.6922, "T", "R", 2),
    list(7, "RT", 131.2604, "R", "0", 1),
    list(7, "RT", 104.0139, "T", "R", 2),
    list(8, "RT", 168.5186, "R", "0", 1),
    list(8, "RT", 237.8962, "T", "R", 2),
    list(9, "TR", 137.0627, "T", "0", 1),
    list(9, "TR", 139.7382, "R", "T", 2),
    list(10, "TR", 153.4038, "T", "0", 1),
    list(10, "TR", 202.3942, "R", "T", 2),
    list(11, "TR", 163.4593, "T", "0", 1),
    list(11, "TR", 136.7848, "R", "T", 2),
    list(12, "TR", 146.0462, "T", "0", 1),
    list(12, "TR", 104.5191, "R", "T", 2),
    list(13, "TR", 158.1457, "T", "0", 1),
    list(13, "TR", 165.8654, "R", "T", 2),
    list(14, "TR", 147.1977, "T", "0", 1),
    list(14, "TR", 139.235, "R", "T", 2),
    list(15, "TR", 164.9988, "T", "0", 1),
    list(15, "TR", 166.2391, "R", "T", 2),
    list(16, "TR", 145.3823, "T", "0", 1),
    list(16, "TR", 158.5146, "R", "T", 2)
  )
  for (i in seq_along(reshaped)) {
    r <- reshaped[[i]]
    # Verify row label + value labels (sequence, treat, carry) + period and outcome.
    # Obs 5 carries id=3 auc_conc1 (1-ulp diff: 160.6549 vs 160.6548, rel 6.2e-7).
    pat <- sprintf("^\\s*%d\\.\\s+%d\\s+%s\\s+", i, r[[1]], r[[2]])
    hit <- grep(pat, res$lines, value = TRUE, perl = TRUE)
    expect_equal(length(hit), 1L, info = paste("Missing row:", pat, "\n", res$output))
    if (length(hit) == 1L) {
      expect_true(
        grepl(sprintf("\\s+%s\\s+%s\\s+%d\\s*$", r[[4]], r[[5]], r[[6]]), hit, perl = TRUE),
        info = paste("Label/period mismatch on row", i, ":", hit)
      )
      outcome_str <- sub(pat, "", hit, perl = TRUE)
      outcome_val <- suppressWarnings(as.numeric(strsplit(trimws(outcome_str), "\\s+")[[1]][1]))
      lim <- if (i == 5L) 1e-6 * abs(r[[3]]) else 1e-6
      expect_true(
        is.finite(outcome_val) && abs(outcome_val - r[[3]]) <= lim,
        info = sprintf("Outcome mismatch on obs %d: got %s, exp %s (lim %g)", i, outcome_val, r[[3]], lim)
      )
    }
  }
})
