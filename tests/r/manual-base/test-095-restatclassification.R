# Stata 19 Base Reference Manual — estat classification
# https://www.stata.com/manuals/restatclassification.pdf
#
# Example 1 fits logistic low age lwt i.race smoke ptl ht ui on lbw.dta and
# reports the default classification table at predicted probability >= 0.5.

test_that("estat classification: manual example 1 classification table and rates", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui",
      "estat classification"
    ),
    data = "lbw"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Logistic model for low")
  expect_manual_output_match(res, "Classified\\s+D\\s+~D\\s+Total")
  expect_manual_output_match(res, "\\+\\s+21\\s+12\\s+33")
  expect_manual_output_match(res, "-\\s+38\\s+118\\s+156")
  expect_manual_output_match(res, "Total\\s+59\\s+130\\s+189")
  expect_manual_output_match(res, "Classified \\+ if predicted Pr\\(D\\) >= \\.5")
  expect_manual_output_match(res, "True D defined as low != 0")
  expect_manual_output_match(res, "Sensitivity\\s+Pr\\( \\+\\| D\\)\\s+35\\.59%")
  expect_manual_output_match(res, "Specificity\\s+Pr\\( -\\|~D\\)\\s+90\\.77%")
  expect_manual_output_match(res, "Positive predictive value\\s+Pr\\( D\\| \\+\\)\\s+63\\.64%")
  expect_manual_output_match(res, "Negative predictive value\\s+Pr\\(~D\\| -\\)\\s+75\\.64%")
  expect_manual_output_match(res, "False \\+ rate for true ~D\\s+Pr\\( \\+\\|~D\\)\\s+9\\.23%")
  expect_manual_output_match(res, "False - rate for true D\\s+Pr\\( -\\| D\\)\\s+64\\.41%")
  expect_manual_output_match(res, "Correctly classified\\s+73\\.54%")
})

test_that("estat classification: R oracle reproduces table and rates from logit", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  d$race <- factor(as.integer(d$race), levels = 1:3,
                   labels = c("White", "Black", "Other"))
  fit <- glm(low ~ age + lwt + race + smoke + ptl + ht + ui,
             data = d, family = binomial())
  expect_equal(nobs(fit), 189)
  p <- fitted(fit)
  y <- as.numeric(d$low)
  positive <- as.numeric(p >= 0.5)

  tp <- sum(positive == 1 & y == 1)
  fp <- sum(positive == 1 & y == 0)
  fn <- sum(positive == 0 & y == 1)
  tn <- sum(positive == 0 & y == 0)
  expect_equal(c(tp, fp, fn, tn), c(21, 12, 38, 118))

  expect_equal(tp / (tp + fn) * 100, 35.59, tolerance = 5e-3)
  expect_equal(tn / (tn + fp) * 100, 90.77, tolerance = 5e-3)
  expect_equal(tp / (tp + fp) * 100, 63.64, tolerance = 5e-3)
  expect_equal(tn / (tn + fn) * 100, 75.64, tolerance = 5e-3)
  expect_equal(fp / (tn + fp) * 100, 9.23, tolerance = 5e-3)
  expect_equal(fn / (tp + fn) * 100, 64.41, tolerance = 5e-3)
  expect_equal((tp + tn) / length(y) * 100, 73.54, tolerance = 5e-3)
})
