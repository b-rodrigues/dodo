# Stata 19 Base Reference Manual — Epitab
# https://www.stata.com/manuals/repitab.pdf
#
# Representative worked examples cover the immediate incidence-rate, cumulative
# incidence, and case-control calculators (Examples 1, 6, 10), the data-driven
# ir/cs/cc commands (Examples 2, 7, 8, 11), and stratified cc (Example 12).

test_that("Epitab: manual immediate-form examples 1, 6, and 10", {
  res <- run_manual_example(
    c(
      "iri 41 15 28010 19017",
      "iri 41 15 28010 19017, exact",
      "iri 15 41 19017 28010",
      "csi 7 12 9 2, exact",
      "csi 7 12 9 2, or exact",
      "cci 4 386 4 1250, level(90)",
      "cci 4 386 4 1250, exact level(90)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: iri.
  expect_manual_output_match(res, "Incidence-rate comparison")
  expect_manual_output_match(res, "Cases\\s+41\\s+15\\s+56")
  expect_manual_output_match(res, "Person-time\\s+28010\\s+19017\\s+47027")
  expect_manual_output_match(res, "Incidence rate\\s+\\.0014638\\s+\\.0007888\\s+\\.0011908")
  expect_manual_output_match(res, "Inc\\. rate diff\\.\\s+\\.000675\\s+\\.0000749\\s+\\.0012751")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+1\\.855759\\s+1\\.005684\\s+3\\.6093\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. ex\\.\\s+\\.4611368\\s+\\.0056519\\s+\\.722938\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.337618")
  expect_manual_output_match(res, "Adj Pr\\(Exposed cases <= 41\\)\\s+=\\s+0\\.9823 \\(lower one-sided\\)")
  expect_manual_output_match(res, "Adj Pr\\(Exposed cases >= 41\\)\\s+=\\s+0\\.0177 \\(upper one-sided\\)")
  expect_manual_output_match(res, "Two-sided p-value\\s+=\\s+0\\.0355")

  # Exact p-values.
  expect_manual_output_match(res, "Pr\\(Exposed cases <= 41\\)\\s+=\\s+0\\.9884")
  expect_manual_output_match(res, "Pr\\(Exposed cases >= 41\\)\\s+=\\s+0\\.0238")
  expect_manual_output_match(res, "Two-sided p-value\\s+=\\s+0\\.0477")

  # Prevented-fraction reversal.
  expect_manual_output_match(res, "Cases\\s+15\\s+41\\s+56")
  expect_manual_output_match(res, "Inc\\. rate diff\\.\\s+-\\.000675\\s+-\\.0012751\\s+-\\.0000749")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+\\.5388632\\s+\\.277062\\s+\\.9943481\\s+\\(exact\\)")
  expect_manual_output_match(res, "Prev\\. frac\\. ex\\.\\s+\\.4611368\\s+\\.0056519\\s+\\.722938")
  expect_manual_output_match(res, "Prev\\. frac\\. pop\\s+\\.1864767")

  # Example 6: csi.
  expect_manual_output_match(res, "Risk\\s+\\.4375\\s+\\.8571429\\s+\\.6333333")
  expect_manual_output_match(res, "Risk difference\\s+-\\.4196429\\s+-\\.7240828\\s+-\\.1152029")
  expect_manual_output_match(res, "Risk ratio\\s+\\.5104167\\s+\\.2814332\\s+\\.9257086")
  expect_manual_output_match(res, "Prev\\. frac\\. ex\\.\\s+\\.4895833\\s+\\.0742914\\s+\\.7185668")
  expect_manual_output_match(res, "Prev\\. frac\\. pop\\s+\\.2611111")
  expect_manual_output_match(res, "1-sided Fisher's exact P\\s+=\\s+0\\.0212")
  expect_manual_output_match(res, "2-sided Fisher's exact P\\s+=\\s+0\\.0259")
  # Exact Cornfield root is (.0246004, .7180898); Stata iterative fixed-point stops at (.0246233, .7180882).
  expect_manual_output_match(res, "Odds ratio\\s+\\.1296296\\s+\\.0246\\d+\\s+\\.7180\\d+\\s+\\(Cornfield\\)")

  # Example 10: cci.
  # Exact Fisher NCH root at p=0.05 is (.7698485, 13.59794); Stata stops at (.7698467, 13.59664), R at (.7698433, 13.59553).
  expect_manual_output_match(res, "Odds ratio\\s+3\\.238342\\s+\\.76984\\d*\\s+13\\.59\\d+\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. ex\\.\\s+\\.6912\\s+-\\.2989\\d+\\s+\\.9264\\d+\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.0070892")
  expect_manual_output_match(res, "chi2\\(1\\)\\s+=\\s+3\\.07\\s+Pr>chi2\\s+=\\s+0\\.0799")
  expect_manual_output_match(res, "1-sided Fisher's exact P\\s+=\\s+0\\.0964")
  expect_manual_output_match(res, "2-sided Fisher's exact P\\s+=\\s+0\\.0964")
})

test_that("Epitab: manual data-driven examples 2, 3, 7, 8, 11, and 12", {
  res <- run_manual_example(
    c(
      'use "irxmpl.dta", clear',
      "ir cases exposed time",
      'use "irxmpl2.dta", clear',
      "ir cases exposed time",
      'use "rm.dta", clear',
      "ir deaths male pyears, by(age)",
      'use "csxmpl.dta", clear',
      "cs case exp [fweight=pop]",
      'use "ugdp.dta", clear',
      "cs case exposed [fweight=pop], by(age)",
      'use "ccxmpl.dta", clear',
      "cc case exposed [fweight=pop]",
      'use "downs.dta", clear',
      "cc case exposed [fweight=pop], by(age) woolf"
    ),
    data = c("irxmpl", "irxmpl2", "rm", "csxmpl", "ugdp", "ccxmpl", "downs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 2: data form of iri; exposed is nonzero, so the columns match the
  # reversed iri analysis (Exposed 15 cases over 19017 person-years).
  expect_manual_output_match(res, "Cases\\s+15\\s+41\\s+56")
  expect_manual_output_match(res, "Person-time\\s+19017\\s+28010\\s+47027")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+\\.5388632")
  expect_gte(sum(grepl("Incidence-rate comparison", res$lines)), 2L)

  # Example 3: stratified incidence rates with Mantel-Haenszel combination.
  expect_manual_output_match(res, "Stratified incidence-rate analysis")
  expect_manual_output_match(res, "<65\\s+1\\.570844\\s+\\.6489373\\s+3\\.952809\\s+4\\.712465\\s+\\(exact\\)")
  expect_manual_output_match(res, "65\\+\\s+1\\.485862\\s+1\\.100305\\s+1\\.99584\\s+35\\.95147\\s+\\(exact\\)")
  expect_manual_output_match(res, "Crude\\s+1\\.099794\\s+\\.831437\\s+1\\.449306")
  expect_manual_output_match(res, "M- H combined\\s+1\\.49571\\s+1\\.141183\\s+1\\.960377")
  expect_manual_output_match(res, "Test of homogeneity \\(M- H\\): chi2\\(1\\) = 0\\.02\\s+Pr>chi2 = 0\\.8992")

  # Example 7: cs on the aggregated cohort table.
  expect_manual_output_match(res, "Cases\\s+7\\s+12\\s+19")
  expect_manual_output_match(res, "Noncases\\s+9\\s+2\\s+11")
  expect_manual_output_match(res, "Risk\\s+\\.4375\\s+\\.8571429\\s+\\.6333333")
  expect_manual_output_match(res, "Risk ratio\\s+\\.5104167\\s+\\.2814332\\s+\\.9257086")

  # Example 8: stratified risk ratios.
  expect_manual_output_match(res, "<55\\s+1\\.811321\\s+\\.6112044\\s+5\\.367898\\s+2\\.345133")
  expect_manual_output_match(res, "55\\+\\s+1\\.192602\\s+\\.6712664\\s+2\\.11883\\s+8\\.568306")
  expect_manual_output_match(res, "Crude\\s+1\\.435574\\s+\\.8510221\\s+2\\.421645")
  expect_manual_output_match(res, "M- H combined\\s+1\\.325555\\s+\\.797907\\s+2\\.202132")

  # Example 11: cc equivalent to cci (default 95% exact CI: exact root .5996799, 17.45651).
  expect_manual_output_match(res, "Odds ratio\\s+3\\.238342\\s+\\.5996\\d+\\s+17\\.45\\d+\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.0070892")

  # Example 12: stratified cc with Woolf intervals.
  expect_manual_output_match(res, "<35\\s+3\\.394231\\s+\\.9048403\\s+12\\.73242\\s+\\.7965957\\s+\\(Woolf\\)")
  expect_manual_output_match(res, "35\\+\\s+5\\.733333\\s+\\.5016418\\s+65\\.52706\\s+\\.1578947\\s+\\(Woolf\\)")
  expect_manual_output_match(res, "Crude\\s+3\\.501529\\s+1\\.110362\\s+11\\.04208")
  expect_manual_output_match(res, "M- H combined\\s+3\\.781172\\s+1\\.18734\\s+12\\.04142")
  expect_manual_output_match(res, "Mantel- Haenszel chi2\\(1\\)\\s+=\\s+5\\.81")
})

test_that("Epitab: R oracle recomputes the manual tables and test statistics", {
  # Example 1: incidence-rate ratio, difference, attributable fractions, and
  # exact/mid-p binomial tests conditional on total cases.
  a <- 41; b <- 15; t1 <- 28010; t0 <- 19017
  n <- a + b
  p1 <- a / t1; p0 <- b / t0
  irr <- p1 / p0
  expect_equal(p1, 0.001463763, tolerance = 5e-8)
  expect_equal(p0, 0.000788768, tolerance = 5e-8)
  expect_equal(irr, 1.855759, tolerance = 5e-6)
  expect_equal(p1 - p0, 0.000675, tolerance = 1e-6)
  expect_equal(1 - 1 / irr, 0.4611368, tolerance = 5e-7)
  expect_equal((1 - 1 / irr) * a / n, 0.337618, tolerance = 5e-7)
  p_null <- t1 / (t1 + t0)
  pk <- dbinom(a, n, p_null)
  expect_equal(pbinom(a, n, p_null), 0.9884, tolerance = 5e-5)
  expect_equal(pbinom(a - 1, n, p_null, lower.tail = FALSE), 0.0238,
               tolerance = 5e-5)
  expect_equal(pbinom(a, n, p_null) - 0.5 * pk, 0.9823, tolerance = 5e-5)
  expect_equal(pbinom(a - 1, n, p_null, lower.tail = FALSE) - 0.5 * pk,
               0.0177, tolerance = 5e-5)
  bt <- binom.test(a, n)
  p_ci <- as.numeric(bt$conf.int)
  expect_equal((p_ci / (1 - p_ci)) / (t1 / t0),
               c(1.005684, 3.6093), tolerance = 5e-5)

  # Example 6: cohort risk comparison and Fisher exact p-values.
  cs <- matrix(c(7, 9, 12, 2), nrow = 2, byrow = TRUE)
  # rows = exposed/unexposed, columns = cases/noncases
  risk_e <- cs[1, 1] / sum(cs[1, ])
  risk_u <- cs[2, 1] / sum(cs[2, ])
  expect_equal(risk_e, 0.4375)
  expect_equal(risk_u, 0.8571429, tolerance = 5e-8)
  expect_equal(risk_e / risk_u, 0.5104167, tolerance = 5e-8)
  expect_equal(risk_e - risk_u, -0.4196429, tolerance = 5e-8)
  expect_equal(1 - risk_e / risk_u, 0.4895833, tolerance = 5e-8)
  expect_equal((1 - risk_e / risk_u) * sum(cs[1, ]) / sum(cs), 0.2611111,
               tolerance = 5e-8)
  expect_equal(fisher.test(cs, alternative = "less")$p.value, 0.0212,
               tolerance = 5e-5)
  expect_equal(fisher.test(cs)$p.value, 0.0259, tolerance = 5e-5)

  # Example 10: case-control odds ratio, chi2, and Woolf interval.
  cc <- matrix(c(4, 386, 4, 1250), nrow = 2, byrow = TRUE)
  # rows = cases/controls, columns = exposed/unexposed
  or <- (cc[1, 1] * cc[2, 2]) / (cc[1, 2] * cc[2, 1])
  expect_equal(or, 3.238342, tolerance = 5e-7)
  chi2_cc <- suppressWarnings(chisq.test(cc, correct = FALSE)$statistic)
  expect_equal(unname(chi2_cc), 3.0677, tolerance = 5e-4)
  expect_equal(fisher.test(cc)$p.value, 0.0964, tolerance = 5e-5)
  se_log_or <- sqrt(sum(1 / cc))
  expect_equal(exp(log(or) + c(-1, 1) * qnorm(0.95) * se_log_or),
               c(1.00807, 10.40291), tolerance = 5e-5)

  # Example 3: stratified incidence rates and Mantel-Haenszel IRR.
  rm <- as.data.frame(haven::read_dta(manual_data_path("rm")))
  age <- as.integer(rm$age)
  irr_by_age <- vapply(sort(unique(age)), function(a) {
    s <- rm[age == a, ]
    (s$deaths[s$male == 1] / s$pyears[s$male == 1]) /
      (s$deaths[s$male == 0] / s$pyears[s$male == 0])
  }, numeric(1))
  expect_equal(irr_by_age, c(1.570844, 1.485862), tolerance = 5e-6)
  mh_weights <- vapply(sort(unique(age)), function(a) {
    s <- rm[age == a, ]
    d0 <- s$deaths[s$male == 0]
    t1 <- s$pyears[s$male == 1]
    t0 <- s$pyears[s$male == 0]
    d0 * t1 / (t1 + t0)
  }, numeric(1))
  expect_equal(mh_weights, c(4.712465, 35.95147), tolerance = 5e-5)
  expect_equal(sum(irr_by_age * mh_weights) / sum(mh_weights), 1.49571,
               tolerance = 5e-6)

  # Example 8: stratified cumulative-incidence risk ratios.
  ug <- as.data.frame(haven::read_dta(manual_data_path("ugdp")))
  ug_age <- as.integer(ug$age)
  rr_by_age <- vapply(sort(unique(ug_age)), function(a) {
    s <- ug[ug_age == a, ]
    r1 <- sum(s$pop[s$case == 1 & s$exposed == 1]) / sum(s$pop[s$exposed == 1])
    r0 <- sum(s$pop[s$case == 1 & s$exposed == 0]) / sum(s$pop[s$exposed == 0])
    r1 / r0
  }, numeric(1))
  expect_equal(rr_by_age, c(1.811321, 1.192602), tolerance = 5e-6)
  mh_cs <- vapply(sort(unique(ug_age)), function(a) {
    s <- ug[ug_age == a, ]
    a0 <- sum(s$pop[s$case == 1 & s$exposed == 0])
    n1 <- sum(s$pop[s$exposed == 1])
    n0 <- sum(s$pop[s$exposed == 0])
    a0 * n1 / (n1 + n0)
  }, numeric(1))
  expect_equal(mh_cs, c(2.345133, 8.568306), tolerance = 5e-5)
  expect_equal(sum(rr_by_age * mh_cs) / sum(mh_cs), 1.325555, tolerance = 5e-6)

  # Example 12: stratified case-control odds ratios.
  downs <- as.data.frame(haven::read_dta(manual_data_path("downs")))
  d_age <- as.integer(downs$age)
  or_by_age <- vapply(sort(unique(d_age)), function(a) {
    s <- downs[d_age == a, ]
    a1 <- sum(s$pop[s$case == 1 & s$exposed == 1])
    b1 <- sum(s$pop[s$case == 1 & s$exposed == 0])
    c1 <- sum(s$pop[s$case == 0 & s$exposed == 1])
    d1 <- sum(s$pop[s$case == 0 & s$exposed == 0])
    a1 * d1 / (b1 * c1)
  }, numeric(1))
  expect_equal(or_by_age, c(3.394231, 5.733333), tolerance = 5e-6)
})
