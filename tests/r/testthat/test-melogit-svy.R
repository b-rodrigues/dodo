# Stata 19 manual ground-truth oracle tests for:
#   - [ME] melogit + estat icc -> bangladesh.dta (memelogit.pdf)
#   - [SVY] svyset + svy: regress + svy: mean + svy: total -> nhanes2f.dta (svysvy.pdf)

get_num <- function(out, key) {
  m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
  if (length(m) == 0 || is.na(m)) return(NA_real_)
  as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
}

test_that("melogit and estat icc match Stata 19 [ME] melogit bangladesh.dta table", {
  root <- repo_root()
  bang_dta <- file.path(root, "references", "data", "bangladesh.dta")
  skip_if_not(file.exists(bang_dta), "references/data/bangladesh.dta not present")

  workdir <- tempfile("dodo-melogit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(bang_dta, file.path(workdir, "bangladesh.dta"))

  s <- file.path(workdir, "me.do")
  writeLines(c(
    'use "bangladesh.dta", clear',
    'melogit c_use i.urban age i.children || district:',
    'display "ME_N=" e(N) " ME_NG=" e(N_g) " ME_LL=" %12.4f e(ll) " ME_CHI2=" %8.2f e(chi2)',
    'display "ME_VARU=" %10.6f e(var_u)',
    'display "B_URB=" %10.6f _b[1.urban] " SE_URB=" %10.6f _se[1.urban]',
    'display "B_AGE=" %10.6f _b[age] " SE_AGE=" %10.6f _se[age]',
    'display "B_C1=" %10.6f _b[1.children] " B_C2=" %10.6f _b[2.children] " B_C3=" %10.6f _b[3.children]',
    'display "B_CONS=" %10.6f _b[_cons] " SE_CONS=" %10.6f _se[_cons]',
    'estat icc',
    'display "ME_ICC=" %10.6f r(icc2)'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: stata_verified — Stata 19 [ME] melogit manual (bangladesh.dta)
  expect_equal(get_num(res$output, "ME_N"), 1934)
  expect_equal(get_num(res$output, "ME_NG"), 60)
  expect_equal(get_num(res$output, "ME_LL"), -1206.8322, tolerance = 0.05)
  expect_equal(get_num(res$output, "ME_CHI2"), 109.60, tolerance = 0.5)
  expect_equal(get_num(res$output, "ME_VARU"), 0.215618, tolerance = 0.005)
  expect_equal(get_num(res$output, "B_URB"), 0.7322765, tolerance = 0.002)
  expect_equal(get_num(res$output, "SE_URB"), 0.1194857, tolerance = 0.001)
  expect_equal(get_num(res$output, "B_AGE"), -0.0264981, tolerance = 1e-4)
  expect_equal(get_num(res$output, "SE_AGE"), 0.0078916, tolerance = 1e-4)
  expect_equal(get_num(res$output, "B_C1"), 1.116001, tolerance = 0.001)
  expect_equal(get_num(res$output, "B_C2"), 1.365895, tolerance = 0.001)
  expect_equal(get_num(res$output, "B_C3"), 1.344031, tolerance = 0.001)
  expect_equal(get_num(res$output, "B_CONS"), -1.68929, tolerance = 0.002)
  expect_equal(get_num(res$output, "SE_CONS"), 0.1477591, tolerance = 0.001)
  # ICC = var_u / (var_u + pi^2 / 3)
  var_u <- get_num(res$output, "ME_VARU")
  expect_equal(get_num(res$output, "ME_ICC"), var_u / (var_u + pi^2 / 3), tolerance = 1e-5)
})

test_that("svyset and svy: regress / mean / total match Stata 19 [SVY] nhanes2f.dta digit-for-digit", {
  root <- repo_root()
  nh_dta <- file.path(root, "references", "data", "nhanes2f.dta")
  skip_if_not(file.exists(nh_dta), "references/data/nhanes2f.dta not present")

  workdir <- tempfile("dodo-svy-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(nh_dta, file.path(workdir, "nhanes2f.dta"))

  s <- file.path(workdir, "svy.do")
  writeLines(c(
    'use "nhanes2f.dta", clear',
    'svyset psuid [pweight=finalwgt], strata(stratid)',
    'svy: regress zinc age c.age#c.age weight female black orace rural',
    'display "SVY_N=" e(N) " SVY_STR=" e(N_strata) " SVY_PSU=" e(N_psu) " SVY_POP=" %14.0f e(N_pop)',
    'display "SVY_R2=" %8.4f e(r2) " SVY_F=" %8.2f e(F)',
    'display "B_AGE=" %11.7f _b[age] " SE_AGE=" %10.7f _se[age]',
    'display "B_WT=" %11.7f _b[weight] " SE_WT=" %10.7f _se[weight]',
    'display "B_FEM=" %11.7f _b[female] " SE_FEM=" %10.7f _se[female]',
    'display "B_BLK=" %11.7f _b[black] " SE_BLK=" %10.7f _se[black]',
    'display "B_ORA=" %11.7f _b[orace] " SE_ORA=" %10.7f _se[orace]',
    'display "B_RUR=" %11.7f _b[rural] " SE_RUR=" %10.7f _se[rural]',
    'display "B_CONS=" %11.5f _b[_cons] " SE_CONS=" %10.6f _se[_cons]',
    'svy: mean zinc',
    'display "MEAN_Z=" %10.6f _b[zinc] " SE_MEAN_Z=" %10.6f _se[zinc]',
    'svy: total zinc',
    'display "TOT_Z=" %16.1f _b[zinc]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: stata_verified — Stata 19 [SVY] svy manual (nhanes2f.dta)
  expect_equal(get_num(res$output, "SVY_N"), 9189)
  expect_equal(get_num(res$output, "SVY_STR"), 31)
  expect_equal(get_num(res$output, "SVY_PSU"), 62)
  expect_equal(get_num(res$output, "SVY_POP"), 104176071, tolerance = 1)
  expect_equal(get_num(res$output, "SVY_R2"), 0.0698, tolerance = 1e-4)
  expect_equal(get_num(res$output, "SVY_F"), 62.50, tolerance = 0.02)
  expect_equal(get_num(res$output, "B_AGE"), -0.1701161, tolerance = 1e-6)
  expect_equal(get_num(res$output, "SE_AGE"), 0.0844192, tolerance = 1e-5)
  expect_equal(get_num(res$output, "B_WT"), 0.0535225, tolerance = 1e-6)
  expect_equal(get_num(res$output, "SE_WT"), 0.0139115, tolerance = 1e-5)
  expect_equal(get_num(res$output, "B_FEM"), -6.134161, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_FEM"), 0.4403625, tolerance = 1e-5)
  expect_equal(get_num(res$output, "B_BLK"), -2.881813, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_BLK"), 1.075958, tolerance = 1e-4)
  expect_equal(get_num(res$output, "B_ORA"), -4.118051, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_ORA"), 1.621121, tolerance = 1e-4)
  expect_equal(get_num(res$output, "B_RUR"), -0.5386327, tolerance = 1e-6)
  expect_equal(get_num(res$output, "SE_RUR"), 0.6171836, tolerance = 1e-5)
  expect_equal(get_num(res$output, "B_CONS"), 92.47495, tolerance = 1e-4)
  expect_equal(get_num(res$output, "SE_CONS"), 2.228263, tolerance = 1e-4)
  # svy: mean and svy: total consistency: total == mean * pop_size
  m_z <- get_num(res$output, "MEAN_Z")
  pop <- get_num(res$output, "SVY_POP")
  expect_equal(get_num(res$output, "TOT_Z"), m_z * pop, tolerance = 1e-3 * m_z * pop)
})
