# Stata 19 Multilevel Mixed-Effects Reference Manual — menl
# https://www.stata.com/manuals/memenl.pdf
#
# Worked examples (Examples 1-23 + Initial Values addendum)

test_that("ME manual 018 menl: Examples 1-5 unicorn.dta match manual", {
  res <- run_manual_example(
    c(
      'use "unicorn.dta", clear',
      'display "EX1_BEGIN"',
      'menl weight = {b1}+{U0[id]}+({b2}-{b1}-{U0[id]})*exp(-{b3}*time)',
      'display "EX2_BEGIN"',
      'menl weight = {phi1:}+({phi2}-{phi1:})*exp(-{phi3}*time), define(phi1: {b1}+{U0[id]})',
      'display "EX3_BEGIN"',
      'menl weight = {phi1:}+({phi2:}-{phi1:})*exp(-{phi3:}*time), define(phi1: {b10}+{b11}*1.female+{U0[id]}) define(phi2: {b2}) define(phi3: {b30}+{b31}*cupcake)',
      'display "EX4_BEGIN"',
      'menl weight = {phi1:}+({phi2:}-{phi1:})*exp(-{phi3:}*time), define(phi1: i.female U0[id]) define(phi2: _cons, xb) define(phi3: cupcake, xb)',
      'display "EX5_BEGIN"',
      'menl weight = {phi1:}+({phi2}-{phi1:})*exp(-{phi3:}*time), define(phi1: i.female U0[id]) define(phi3: cupcake c.cupcake#U1[id])'
    ),
    data = "unicorn"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_row_approx(ex1, "log likelihood\\s*=", -56.97576, tol = 0.05, label = "ex1 ll")
  expect_manual_row_approx(ex1, "/b1\\s+", c(4.707954, 0.1414511), tol = 5e-3, label = "ex1 b1")
  expect_manual_row_approx(ex1, "/b2\\s+", c(8.089432, 0.0260845), tol = 2e-3, label = "ex1 b2")
  expect_manual_row_approx(ex1, "/b3\\s+", c(4.13201, 0.0697547), tol = 5e-3, label = "ex1 b3")
  expect_manual_row_approx(ex1, "var\\(U0\\)", c(1.189809, 0.2180036), tol = 1e-2, label = "ex1 var U0")
  expect_manual_row_approx(ex1, "var\\(Residual\\)", c(0.0439199, 0.0023148), tol = 1e-3, label = "ex1 var res")

  ex2 <- manual_section(res, "EX2_BEGIN", "EX3_BEGIN")
  expect_manual_row_approx(ex2, "log likelihood\\s*=", -56.97576, tol = 0.05, label = "ex2 ll")

  ex3 <- manual_section(res, "EX3_BEGIN", "EX4_BEGIN")
  expect_manual_row_approx(ex3, "log likelihood\\s*=", -29.014988, tol = 0.05, label = "ex3 ll")
  expect_manual_row_approx(ex3, "/b10\\s+", c(4.072752, 0.1627414), tol = 5e-3, label = "ex3 b10")
  expect_manual_row_approx(ex3, "/b11\\s+", c(1.264407, 0.2299723), tol = 5e-3, label = "ex3 b11")
  expect_manual_row_approx(ex3, "/b31\\s+", c(-0.2007309, 0.0356814), tol = 2e-3, label = "ex3 b31")

  ex4 <- manual_section(res, "EX4_BEGIN", "EX5_BEGIN")
  expect_manual_row_approx(ex4, "Wald chi2\\(2\\)\\s*=", 61.78, tol = 0.5, label = "ex4 Wald")
  expect_manual_row_approx(ex4, "log likelihood\\s*=", -29.014988, tol = 0.05, label = "ex4 ll")

  ex5 <- manual_section(res, "EX5_BEGIN")
  expect_manual_row_approx(ex5, "Wald chi2\\(2\\)\\s*=", 46.70, tol = 0.5, label = "ex5 Wald")
  expect_manual_row_approx(ex5, "log likelihood\\s*=", 165.4201, tol = 0.2, label = "ex5 ll")
  expect_manual_row_approx(ex5, "var\\(U0\\)", c(0.727464, 0.1337152), tol = 1e-2, label = "ex5 var U0")
  expect_manual_row_approx(ex5, "var\\(U1\\)", c(0.1258914, 0.0309569), tol = 5e-3, label = "ex5 var U1")
  expect_manual_row_approx(ex5, "var\\(Residual\\)", c(0.0208202, 0.0011403), tol = 1e-3, label = "ex5 var res")
})

test_that("ME manual 018 menl: Examples 6-8 earthquake.dta match manual", {
  res <- run_manual_example(
    c(
      'use "earthquake.dta", clear',
      'display "EX6_BEGIN"',
      'menl laccel = {phi1:}-log10(sqrt(c.distance#c.distance+exp({phi2})))-{phi3:}*sqrt(c.distance#c.distance+exp({phi2})), define(phi1: richter U1[quake]) define(phi3: U3[quake], xb)',
      'estimates store E1',
      'display "EX7A_BEGIN"',
      'menl, stddeviations',
      'display "EX7B_BEGIN"',
      'menl laccel = {phi1:}-log10(sqrt(c.distance#c.distance+exp({phi2})))-{phi3:}*sqrt(c.distance#c.distance+exp({phi2})), define(phi1: richter, xb) define(phi3: U3[quake], xb) stddeviations',
      'estimates store E2',
      'display "LR_BEGIN"',
      'lrtest E1 E2, stats',
      'display "EX8_BEGIN"',
      'menl laccel = {phi1:}-log10(sqrt(c.distance#c.distance+exp({phi2})))-{phi3:}*sqrt(c.distance#c.distance+exp({phi2})), define(phi1: richter, xb) define(phi3: i.soil U3[quake]) stddeviations'
    ),
    data = "earthquake"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex6 <- manual_section(res, "EX6_BEGIN", "EX7A_BEGIN")
  expect_manual_row_approx(ex6, "log likelihood\\s*=", 2.4073411, tol = 0.05, label = "ex6 ll")
  expect_manual_row_approx(ex6, "/phi2\\s+", c(4.063075, 0.4023386), tol = 0.05, label = "ex6 phi2")
  expect_manual_row_approx(ex6, "var\\(Residual\\)", c(0.0461647, 0.0054421), tol = 2e-3, label = "ex6 var res")

  ex7b <- manual_section(res, "EX7B_BEGIN", "LR_BEGIN")
  expect_manual_row_approx(ex7b, "log likelihood\\s*=", 2.1260297, tol = 0.05, label = "ex7b ll")
  expect_manual_row_approx(ex7b, "sd\\(U3\\)", c(0.0042144, 0.0011309), tol = 1e-3, label = "ex7b sd U3")

  lr <- manual_section(res, "LR_BEGIN", "EX8_BEGIN")
  expect_manual_row_approx(lr, "LR chi2\\(1\\)\\s*=", 0.56, tol = 0.05, label = "lr chi2")

  ex8 <- manual_section(res, "EX8_BEGIN")
  expect_manual_row_approx(ex8, "log likelihood\\s*=", 3.5632298, tol = 0.05, label = "ex8 ll")
  expect_manual_row_approx(ex8, "sd\\(Residual\\)", c(0.2147101, 0.0121424), tol = 5e-3, label = "ex8 sd res")
})

test_that("ME manual 018 menl: Examples 9-13 soybean.dta match manual", {
  res <- run_manual_example(
    c(
      'use "soybean.dta", clear',
      'display "EX9_BEGIN"',
      'menl weight = {phi1:}/(1+exp(-(time-{phi2:})/{phi3:})), define(phi1: U1[plot], xb) define(phi2: U2[plot], xb) define(phi3: U3[plot], xb) covariance(U1 U2 U3, unstructured)',
      'estimates store S1',
      'predict fitweight, yhat',
      'predict res, residuals',
      'scatter res fitweight',
      'graph export "ex10_res.svg", replace',
      'display "EX11_BEGIN"',
      'menl weight = {phi1:}/(1+exp(-(time-{phi2:})/{phi3})), define(phi1: U1[plot], xb) define(phi2: U2[plot], xb) resvariance(power _yhat, noconstant)',
      'estimates store S2',
      'display "EX12_BEGIN"',
      'menl weight = {phi1:}/(1+exp(-(time-{phi2:})/{phi3:})), define(phi1: i.year##i.variety U1[plot]) define(phi2: i.year i.variety U2[plot]) define(phi3: i.year, xb) resvariance(power _yhat, noconstant)',
      'estimates store S3',
      'display "STATS_BEGIN"',
      'estimates stats S2 S3',
      'egen group = group(year variety plot)',
      'by group, sort: generate byte tolist=(_n==1)',
      'predict double (phi1 = {phi1:})',
      'quietly replace phi1 = . if tolist!=1',
      'sort phi1',
      'display "EX13_BEGIN"',
      'list plot year variety phi1 if (_n<=5 | _n>43) & phi1<., sep(5)'
    ),
    data = "soybean"
  )

  expect_identical(res$status, 0L, info = res$output)
  ex9 <- manual_section(res, "EX9_BEGIN", "EX11_BEGIN")
  expect_manual_row_approx(ex9, "log likelihood\\s*=", -739.83445, tol = 0.5, label = "ex9 ll")
  expect_manual_row_approx(ex9, "var\\(Residual\\)", c(1.262237, 0.1111685), tol = 0.05, label = "ex9 var res")

  ex11 <- manual_section(res, "EX11_BEGIN", "EX12_BEGIN")
  expect_manual_row_approx(ex11, "log likelihood\\s*=", -364.38918, tol = 0.5, label = "ex11 ll")
  expect_manual_row_approx(ex11, "sigma2\\s+", c(0.0509223, 0.004422), tol = 5e-3, label = "ex11 sigma2")
  expect_manual_row_approx(ex11, "delta\\s+", c(0.9339853, 0.0244477), tol = 1e-2, label = "ex11 delta")

  ex12 <- manual_section(res, "EX12_BEGIN", "STATS_BEGIN")
  expect_manual_row_approx(ex12, "log likelihood\\s*=", -290.9073, tol = 0.5, label = "ex12 ll")
  expect_manual_row_approx(ex12, "delta\\s+", c(0.9451193, 0.0227608), tol = 1e-2, label = "ex12 delta")

  ex13 <- manual_section(res, "EX13_BEGIN")
  expect_manual_row_approx(ex13, "1989F4\\s+1989\\s+F\\s+", 10.449521, tol = 0.1, label = "1989F4")
  expect_manual_row_approx(ex13, "1988P6\\s+1988\\s+P\\s+", 21.581873, tol = 0.1, label = "1988P6")
  expect_manual_plot_saved(res, "ex10_res.svg")
})

test_that("ME manual 018 menl: Examples 14, 15, 16, 17, 18, 19, 20-22, and 23 match manual", {
  res_ov <- run_manual_example(
    c(
      'use "ovary.dta", clear',
      'display "EX14_BEGIN"',
      'menl follicles = {phi1: U1[mare], xb} + {phi2}*sin(2*_pi*stime*{phi3}) + {phi4}*cos(2*_pi*stime*{phi3}), rescorrelation(ar 1, t(time))',
      'display "INIT_BEGIN"',
      'local xb phi1:_cons 12.2 /phi2 -3.0 /phi3 1 /phi4 -.88',
      'menl follicles = {phi1: U1[mare], xb} + {phi2}*sin(2*_pi*stime*{phi3}) + {phi4}*cos(2*_pi*stime*{phi3}), rescorrelation(ar 1, t(time)) init(`xb\')'
    ),
    data = "ovary"
  )
  expect_identical(res_ov$status, 0L, info = res_ov$output)
  ov_init <- manual_section(res_ov, "INIT_BEGIN")
  expect_manual_row_approx(ov_init, "log likelihood\\s*=", -775.62433, tol = 0.2, label = "ovary global ll")
  expect_manual_row_approx(ov_init, "rho\\s+", c(0.5823733, 0.05), tol = 0.02, label = "ovary rho")

  res_th <- run_manual_example(
    c(
      'use "theoph.dta", clear',
      'display "ML_BEGIN"',
      'menl conc = (dose*{ke:}*{ka:}/({cl:}*({ka:}-{ke:})))*(exp(-{ke:}*time)-exp(-{ka:}*time)), define(cl: exp({b0}+{U0[subject]})) define(ka: exp({b1}+{U1[subject]})) define(ke: exp({b2})) resvariance(power _yhat)',
      'display "REML_BEGIN"',
      'menl conc = (dose*{ke:}*{ka:}/({cl:}*({ka:}-{ke:})))*(exp(-{ke:}*time)-exp(-{ka:}*time)), define(cl: exp({b0}+{U0[subject]})) define(ka: exp({b1}+{U1[subject]})) define(ke: exp({b2})) resvariance(power _yhat) reml',
      'display "NLCOM_BEGIN"',
      'nlcom (Cl_P: exp(_b[/b0]+0.5*exp(2*_b[/subject:lnsd(U0)]))) (Cl: exp(_b[/b0]))',
      'display "ESTSD_BEGIN"',
      'estat sd, post variance coeflegend'
    ),
    data = "theoph"
  )
  expect_identical(res_th$status, 0L, info = res_th$output)
  tml <- manual_section(res_th, "ML_BEGIN", "REML_BEGIN")
  expect_manual_row_approx(tml, "log likelihood\\s*=", -167.67964, tol = 0.2, label = "theoph ml ll")
  expect_manual_row_approx(tml, "/b0\\s+", c(-3.227479, 0.0598389), tol = 1e-2, label = "theoph b0")
  trm <- manual_section(res_th, "REML_BEGIN", "NLCOM_BEGIN")
  expect_manual_row_approx(trm, "restricted-likelihood\\s*=", -172.44384, tol = 0.2, label = "theoph reml ll")
  tnl <- manual_section(res_th, "NLCOM_BEGIN", "ESTSD_BEGIN")
  expect_manual_row_approx(tnl, "Cl_P\\s+", c(0.0402972, 0.002512), tol = 2e-3, label = "Cl_P")
  expect_manual_row_approx(tnl, "Cl\\s+", c(0.0396646, 0.0024557), tol = 2e-3, label = "Cl")

  res_di <- run_manual_example(
    c(
      'use "dialyzer.dta", clear',
      'menl rate = {phi1:}*(1-exp(-exp({phi2:})*(pressure - {phi3}))), define(phi1: i.qb, xb) define(phi2: i.qb, xb) rescovariance(exchangeable, group(dialyzer)) stddev'
    ),
    data = "dialyzer"
  )
  expect_identical(res_di$status, 0L, info = res_di$output)
  expect_manual_row_approx(res_di, "log likelihood\\s*=", -365.32697, tol = 0.2, label = "dialyzer ll")
  expect_manual_row_approx(res_di, "/phi3\\s+", c(0.2249104, 0.0102113), tol = 5e-3, label = "dialyzer phi3")
  expect_manual_row_approx(res_di, "corr\\s+", c(0.3867847, 0.0993617), tol = 2e-2, label = "dialyzer corr")

  res_gl <- run_manual_example(
    c(
      'use "glucose.dta", clear',
      'display "EX20_BEGIN"',
      'menl glucose = {phi1:} + {phi2:}*c.time#c.time#c.time*exp(-{phi3}*time), define(phi1: U1[subject] UU1[subject>guar]) define(phi2: U2[subject] UU2[subject>guar]) stddeviations',
      'display "EX21_BEGIN"',
      'menl glucose = {phi1:} + {phi2:}*c.time#c.time#c.time*exp(-{phi3:}*time), define(phi1: i.guar U1[subject]) define(phi2: i.guar UU2[subject>guar]) define(phi3: i.guar, xb) rescorrelation(ctar1, t(time)) stddeviations',
      'display "EX22_BEGIN"',
      'menl glucose = {phi1:} + {phi2:}*c.time#c.time#c.time*exp(-{phi3:}*time), define(phi1: i.guar U1[subject]) define(phi2: i.guar U2[subject]) define(phi3: i.guar, xb) rescorrelation(ctar1, t(time) group(guar)) stddeviations'
    ),
    data = "glucose"
  )
  expect_identical(res_gl$status, 0L, info = res_gl$output)
  g20 <- manual_section(res_gl, "EX20_BEGIN", "EX21_BEGIN")
  expect_manual_row_approx(g20, "log likelihood\\s*=", -190.36389, tol = 0.2, label = "ex20 ll")
  g21 <- manual_section(res_gl, "EX21_BEGIN", "EX22_BEGIN")
  expect_manual_row_approx(g21, "log likelihood\\s*=", -181.18699, tol = 0.2, label = "ex21 ll")
  expect_manual_row_approx(g21, "rho\\s+", c(0.6547722, 0.0564848), tol = 2e-2, label = "ex21 rho")
  g22 <- manual_section(res_gl, "EX22_BEGIN")
  expect_manual_row_approx(g22, "log likelihood\\s*=", -183.90511, tol = 0.2, label = "ex22 ll")
  expect_manual_row_approx(g22, "rho\\s+", c(0.7018854, 0.0468263), tol = 2e-2, label = "ex22 rho")

  res_wf <- run_manual_example(
    c(
      'use "wafer.dta", clear',
      'menl current = {phi1:}+{phi2:}*cos({phi3:}*voltage + _pi/4), define(phi1: voltage c.voltage#c.voltage W0[wafer] S0[wafer>site] c.voltage#(W1[wafer] S1[wafer>site]) c.voltage#c.voltage#(W2[wafer] S2[wafer>site])) define(phi2: W3[wafer] S3[wafer>site]) define(phi3: W4[wafer], xb) covariance(S0 S1, unstructured) covariance(S2 S3, independent) covariance(W*, independent) stddeviations'
    ),
    data = "wafer"
  )
  expect_identical(res_wf$status, 0L, info = res_wf$output)
  expect_manual_row_approx(res_wf, "log likelihood\\s*=", 825.9171, tol = 1.0, label = "ex23 ll")
  expect_manual_row_approx(res_wf, "sd\\(Residual\\)", c(0.0008407, 0.0000711), tol = 5e-4, label = "ex23 sd res")

  res_ph <- run_manual_example(
    c(
      'use "phenobarb.dta", clear',
      'menl conc = dose/{V:} + L.{conc:}*exp(-{Cl:}/{V:}*D.time), define(Cl: {cl:weight}*weight*exp({U1[subject]})) define(V: {v:weight}*weight*(1+{v:apgar}*1.fapgar)*exp({U2[subject]})) tsinit({conc:} = dose/{V:}) tsmissing tsorder(time)'
    ),
    data = "phenobarb"
  )
  expect_identical(res_ph$status, 0L, info = res_ph$output)
  expect_manual_row_approx(res_ph, "log likelihood\\s*=", -436.36896, tol = 0.5, label = "ex17 ll")
  expect_manual_row_approx(res_ph, "weight\\s+", c(0.004705, 0.0002219), tol = 5e-4, occurrence = 1L, label = "ex17 cl")

  res_qn <- run_manual_example(
    c(
      'use "quinidine.dta", clear',
      'menl conc = cond(interval==0, L.{conc:}*{Qe:}+L.{Ca:}*({ka:}/({ka:}-{ke:}))*({Qe:}-{Qa:}), {Css:}), define(Ca: cond(interval==0, L.{Ca:}*{Qa:}+dose/{V:}, {Ca_ss:})) define(Qe: exp(-{ke:}*D.time)) define(Qa: exp(-{ka:}*D.time)) define(Css: cond(interval==0,0,{ka:}*dose/({V:}*({ka:}-{ke:}))*({Qe_ss:}-{Qa_ss:}))) define(Ca_ss: cond(interval==0,0,dose/{V:}*{Qa_ss:})) define(Qe_ss: 1/(1-exp(-{ke:}*interval))) define(Qa_ss: 1/(1-exp(-{ka:}*interval))) define(ke: {Cl:}/{V:}) define(ka: exp({lka})) define(Cl: exp({lCl:glyco ib1.creatinine weight U1[subject], xb})) define(V: exp({lV: weight, xb})) tsinit({conc:} = cond(interval==0, 0, {Css:})) tsinit({Ca:} = cond(interval==0, dose/{V:}, {Ca_ss:})) tsorder(time) tsmissing'
    ),
    data = "quinidine"
  )
  expect_identical(res_qn$status, 0L, info = res_qn$output)
  expect_manual_row_approx(res_qn, "log likelihood\\s*=", -425.81231, tol = 0.5, label = "ex18 ll")
  expect_manual_row_approx(res_qn, "var\\(U1\\)", c(0.0589024, 0.0108271), tol = 5e-3, label = "ex18 var U1")
})
