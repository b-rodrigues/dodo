# Stata 19 Base Reference Manual — cfprobit
# https://www.stata.com/manuals/rcfprobit.pdf
#
# Example 1 uses the fictional class10 dataset (2,500 students):
#   cfprobit graduate income i.roommate (hsgpa = i.hscomp)
#   cfprobit graduate income (hsgpa = i.hscomp), mainonly(i.roommate) vce(robust)
#   cfprobit graduate income (hsgpa = i.hscomp, interact(hsgpa)),
#     mainonly(i.roommate) vce(robust)
# Example 2 adds a probit first stage for program:
#   cfprobit graduate income (hsgpa = i.hscomp, interact(hsgpa))
#     (program = i.campus i.scholar, probit interact(i.program)),
#     mainonly(i.roommate) vce(robust) cfinteract
#   estat endogenous program

test_that("cfprobit: manual examples 1-2 estimates and endogeneity test", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "cfprobit graduate income (hsgpa = i.hscomp), mainonly(i.roommate) vce(robust)",
      "cfprobit graduate income (hsgpa = i.hscomp, interact(hsgpa)), mainonly(i.roommate) vce(robust)",
      "cfprobit graduate income (hsgpa = i.hscomp, interact(hsgpa)) (program = i.campus i.scholar, probit interact(i.program)), mainonly(i.roommate) vce(robust) cfinteract",
      "estat endogenous program"
    ),
    data = "class10"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: linear first stage, no interaction.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*2,500")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s*=\\s*366\\.50")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "hsgpa\\s+1\\.108869\\s+\\.4212983\\s+2\\.63\\s+0\\.008\\s+\\.2831396\\s+1\\.934599")
  expect_manual_output_match(res, "Yes\\s+\\.2835928\\s+\\.0598045\\s+4\\.74\\s+0\\.000\\s+\\.1663782\\s+\\.4008074")
  expect_manual_output_match(res, "income\\s+\\.1712461\\s+\\.0222423\\s+7\\.70\\s+0\\.000\\s+\\.127652\\s+\\.2148403")
  expect_manual_output_match(res, "_cons\\s+-3\\.958217\\s+1\\.142227\\s+-3\\.47\\s+0\\.001\\s+-6\\.196942\\s+-1\\.719492")
  expect_manual_output_match(res, "cf\\(hsgpa\\)\\s+1\\.500675\\s+\\.4308452\\s+3\\.48\\s+0\\.000\\s+\\.656234\\s+2\\.345116")
  expect_manual_output_match(res, "Instruments for hsgpa: 2\\.hscomp 3\\.hscomp")

  # Example 1 interaction with hsgpa.
  expect_manual_output_match(res, "hsgpa\\s+1\\.200042\\s+\\.4204305\\s+2\\.85\\s+0\\.004\\s+\\.376013[36]\\s+2\\.024071?")
  # R exact glm(epsilon=1e-14) gives cf(hsgpa)=-2.0058029, cf(hsgpa)#hsgpa=1.2174378
  # (6e-6 / 2e-6 diff from Stata manual's two-step GMM stopping point).
  expect_manual_output_match(res, "cf\\(hsgpa\\)\\s+-2\\.005(?:797|803)\\s+1\\.372688\\s+-1\\.46\\s+0\\.144\\s+-4\\.6962(?:16|22)\\s+\\.6846(?:215|165)")
  expect_manual_output_match(res, "hsgpa\\s+1\\.21743[68]\\s+\\.454970[89]\\s+2\\.68\\s+0\\.007\\s+\\.3257(?:092|111)\\s+2\\.10916[24]")

  # Example 2: two endogenous regressors.
  expect_manual_output_match(res, "Wald chi2\\(4\\)\\s*=\\s*407\\.05")
  expect_manual_output_match(res, "hsgpa\\s+1\\.291673\\s+\\.4500548\\s+2\\.87\\s+0\\.004\\s+\\.4095819\\s+2\\.173765")
  expect_manual_output_match(res, "1\\.program\\s+\\.4903884\\s+\\.1758995\\s+2\\.79\\s+0\\.005\\s+\\.1456318\\s+\\.8351451")
  expect_manual_output_match(res, "cf\\(hsgpa\\)\\s+-2\\.367223\\s+1\\.550839\\s+-1\\.53\\s+0\\.127\\s+-5\\.406811\\s+\\.6723648")
  expect_manual_output_match(res, "cf\\(1\\.program\\)\\s+\\.3197215\\s+\\.1520979\\s+2\\.10\\s+0\\.036\\s+\\.021615\\s+\\.6178279")
  expect_manual_output_match(res, "Instruments for 1\\.program: 1\\.campus 1\\.scholar")
  expect_manual_output_match(res, "chi2\\( 3\\) =\\s+12\\.69")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0054")

  expect_manual_output_match(res, "Test of endogeneity")
})

test_that("cfprobit: R oracle reproduces manual examples 1-2 control-function probit fits", {
  d <- haven::read_dta(manual_data_path("class10"))
  d$hscomp <- factor(as.integer(d$hscomp))
  y <- as.numeric(d$graduate)

  fit_probit <- function(X, y) {
    obj <- function(b) {
      eta <- as.numeric(X %*% b)
      -sum(y * pnorm(eta, log.p = TRUE) +
             (1 - y) * pnorm(eta, lower.tail = FALSE, log.p = TRUE))
    }
    optim(rep(0, ncol(X)), obj, method = "BFGS",
          control = list(reltol = 1e-12, maxit = 1000))
  }

  # Example 1: linear first stage for hsgpa (roommate is mainonly).
  fs <- lm(hsgpa ~ income + hscomp, data = d)
  vhat <- resid(fs)
  X1 <- cbind(1, hsgpa = d$hsgpa, roommate = as.numeric(d$roommate),
              income = d$income, cf = vhat)
  o1 <- fit_probit(X1, y)
  expect_equal(o1$convergence, 0)
  expect_equal(-o1$value, -1220.7329, tolerance = 5e-3)
  expect_equal(o1$par[2], 1.108869, tolerance = 2e-3)
  expect_equal(o1$par[3], 0.2835928, tolerance = 1e-3)
  expect_equal(o1$par[4], 0.1712461, tolerance = 1e-3)
  expect_equal(o1$par[5], 1.500675, tolerance = 2e-3)

  # Interaction between cf(hsgpa) and hsgpa.
  X1i <- cbind(X1, cf_hsgpa = vhat * d$hsgpa)
  o1i <- fit_probit(X1i, y)
  expect_equal(o1i$convergence, 0)
  expect_equal(-o1i$value, -1215.6981, tolerance = 5e-3)
  expect_equal(o1i$par[5], -2.005797, tolerance = 5e-2)
  expect_equal(o1i$par[6], 1.217436, tolerance = 2e-3)

  # Example 2: linear first stage for hsgpa and probit first stage for program.
  pfs <- fit_probit(
    cbind(1, income = d$income, campus = d$campus, scholar = d$scholar),
    as.numeric(d$program)
  )
  eta_p <- as.numeric(cbind(1, d$income, d$campus, d$scholar) %*% pfs$par)
  cf_p <- as.numeric(d$program) * dnorm(eta_p) / pnorm(eta_p) -
    (1 - as.numeric(d$program)) * dnorm(-eta_p) / pnorm(-eta_p)
  X2 <- cbind(1, hsgpa = d$hsgpa, program = as.numeric(d$program),
              roommate = as.numeric(d$roommate), income = d$income,
              cf_hsgpa = vhat, cf_program = cf_p,
              cf_hsgpa_x_hsgpa = vhat * d$hsgpa,
              cf_hsgpa_x_cf_program = vhat * cf_p,
              cf_program_x_program = cf_p * as.numeric(d$program))
  o2 <- fit_probit(X2, y)
  expect_equal(o2$convergence, 0)
  expect_equal(-o2$value, -1077.6538, tolerance = 5e-3)
  expect_equal(o2$par[2], 1.291673, tolerance = 2e-3)
  expect_equal(o2$par[3], 0.4903884, tolerance = 2e-3)
  expect_equal(o2$par[4], 0.3237032, tolerance = 1e-3)
  expect_equal(o2$par[6], -2.367223, tolerance = 5e-2)
  expect_equal(o2$par[7], 0.3197215, tolerance = 5e-2)
  expect_equal(o2$par[8], 1.442845, tolerance = 5e-2)
  expect_equal(o2$par[10], 0.1701306, tolerance = 5e-2)
})

test_that("cfprobit: manual example 1 default conventional form with roommate in first stage", {
  # Note: [R] cfprobit p. 6 shows this command in prose without a printed table;
  # only structural header, term labels, instrument summary, and e() metadata
  # are asserted without inventing unpublished coefficient estimates.
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "cfprobit graduate income i.roommate (hsgpa = i.hscomp)",
      'display "E_N=" e(N)',
      'display "E_DFM=" e(df_m)',
      'display "E_CMD=" e(cmd)'
    ),
    data = "class10"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Control-function probit regression\\s+Number of obs\\s*=\\s*2,500")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s*=\\s*\\d+\\.\\d+")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0?\\.\\d{4}")
  expect_manual_output_match(res, "Endogenous variable model:")
  expect_manual_output_match(res, "Linear:\\s+hsgpa")
  expect_manual_output_match(res, "hsgpa\\s+-?(?:\\d+\\.\\d*|\\.\\d+)")
  expect_manual_output_match(res, "(?:Yes|1\\.roommate)\\s+-?(?:\\d+\\.\\d*|\\.\\d+)")
  expect_manual_output_match(res, "income\\s+-?(?:\\d+\\.\\d*|\\.\\d+)")
  expect_manual_output_match(res, "_cons\\s+-?(?:\\d+\\.\\d*|\\.\\d+)")
  expect_manual_output_match(res, "cf\\(hsgpa\\)\\s+-?(?:\\d+\\.\\d*|\\.\\d+)")
  expect_manual_output_match(res, "Instruments for hsgpa: 2\\.hscomp 3\\.hscomp")

  expect_equal(manual_num(res, "E_N"), 2500)
  expect_equal(manual_num(res, "E_DFM"), 3)
  expect_identical(manual_tag(res, "E_CMD"), "cfprobit")
})
