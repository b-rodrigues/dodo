# Stata 19 Extended Regression Models Reference Manual — Intro 7
# https://www.stata.com/manuals/ermintro7.pdf
#
# Worked examples on ermexample.dta:
# - eregress y x1 x2 c.x1#c.x2 + margins at(x1=generate(x1)) at(x1=generate(x1+1))
#   contrast(at(r) nowald) and over(group)
# - eregress y x1 x2 c.x1#c.x2, vce(robust) / [pw=weight] + vce(unconditional)
# - eprobit y_p x1 + margins at(x1=generate(x1)) at(x1=generate(x1+1))
#   contrast(at(r) nowald) and over(group)

test_that("ERM manual 001 intro7: eregress margins counterfactuals match manual", {
  res <- run_manual_example(
    c(
      'use "ermexample.dta", clear',
      "eregress y x1 x2 c.x1#c.x2",
      'display "M1_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald)",
      'display "M2_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald) over(group)",
      'display "M3_BEGIN"',
      "eregress y x1 x2 c.x1#c.x2, vce(robust)",
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r)) vce(unconditional)",
      'display "M4_BEGIN"',
      "eprobit y_p x1",
      'display "M5_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald)",
      'display "M6_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald) over(group)"
    ),
    data = "ermexample"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "M1_BEGIN", "M2_BEGIN")
  expect_manual_output_match(m1, "Contrasts of predictive margins\\s+Number of obs\\s*=\\s*200")
  expect_manual_output_match(m1, "Model VCE:\\s+OIM")
  expect_manual_output_match(m1, "Average structural function mean, predict\\(\\)")
  expect_manual_row_approx(m1, "\\(2 vs 1\\)", c(1.109641, 0.1750625, 0.7665246, 1.452757), tol = 1e-3, label = "intro7 eregress overall")

  m2 <- manual_section(res, "M2_BEGIN", "M3_BEGIN")
  expect_manual_output_match(m2, "Over:\\s+group")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)\\s+0\\b", c(0.5561469, 0.1960937, 0.1718102, 0.9404835), tol = 1e-3, label = "intro7 eregress group 0")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)\\s+1\\b", c(1.123401, 0.1754062, 0.7796108, 1.46719), tol = 1e-3, label = "intro7 eregress group 1")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)\\s+2\\b", c(1.641114, 0.2153742, 1.218988, 2.063239), tol = 1e-3, label = "intro7 eregress group 2")

  m3 <- manual_section(res, "M3_BEGIN", "M4_BEGIN")
  expect_manual_output_match(m3, "Unconditional")
  expect_manual_row_approx(m3, "\\(2 vs 1\\)", c(1.109641), tol = 1e-3, label = "intro7 eregress unconditional")

  m5 <- manual_section(res, "M5_BEGIN", "M6_BEGIN")
  expect_manual_output_match(m5, "Contrasts of adjusted predictions\\s+Number of obs\\s*=\\s*200")
  expect_manual_output_match(m5, "Average structural function probability, predict\\(\\)")
  expect_manual_row_approx(m5, "\\(2 vs 1\\)", c(0.2961685, 0.0287644, 0.2397912, 0.3525458), tol = 1e-3, label = "intro7 eprobit overall")

  m6 <- manual_section(res, "M6_BEGIN")
  expect_manual_row_approx(m6, "\\(2 vs 1\\)\\s+0\\b", c(0.3857775, 0.051078, 0.2856664, 0.4858885), tol = 1e-3, label = "intro7 eprobit group 0")
  expect_manual_row_approx(m6, "\\(2 vs 1\\)\\s+1\\b", c(0.2944176, 0.0294406, 0.2367152, 0.3521201), tol = 1e-3, label = "intro7 eprobit group 1")
  expect_manual_row_approx(m6, "\\(2 vs 1\\)\\s+2\\b", c(0.2096478, 0.0202614, 0.1699363, 0.2493594), tol = 1e-3, label = "intro7 eprobit group 2")
})
