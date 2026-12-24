# Real-world open-licensed Mata corpus tests run unmodified by Dodo:
#   1. pip-mata-worldbank (CC-BY-4.0): tests/unit/test_pip_fun_mata.do (7 unit tests)
#   2. knearest-robertaue (GPL-3.0): recursive struct/pointer kd-tree (find_nn, 10k find_knn, duplicates, median)
#   3. moremata-benjann (MIT): core .mata library functions (mm_root, mm_cond, mm_quantile, mm_gini, ...)

test_that("corpus: worldbank/pip test_pip_fun_mata.do passes all 7 unit tests unmodified", {
  unit_dir <- file.path(repo_root(), "corpus", "projects", "pip-mata-worldbank", "files", "tests", "unit")
  skip_if_not(dir.exists(unit_dir), "pip-mata-worldbank corpus project not present")

  res <- run_dodo(file.path(unit_dir, "test_pip_fun_mata.do"), workdir = unit_dir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("PASS 1a: pip_retlist2locals", res$lines)))
  expect_true(any(grepl("PASS 1b: pip_retlist2locals", res$lines)))
  expect_true(any(grepl("PASS Test 2: pip_locals2call", res$lines)))
  expect_true(any(grepl("PASS Test 3a: version abbreviations", res$lines)))
  expect_true(any(grepl("PASS Test 4: pip_replace_in_pattern", res$lines)))
  expect_true(any(grepl("PASS Test 5: pip_check_folder", res$lines)))
  expect_true(any(grepl("PASS 6: pip_reverse_macro", res$lines)))
  expect_true(any(grepl("PASS Test 7: pip_mkdir_recursive", res$lines)))
  expect_true(any(grepl("All pip_fun\\.mata tests passed\\.", res$lines)))
})

test_that("corpus: knearest-robertaue kd-tree tests match brute-force search", {
  kdir <- file.path(repo_root(), "corpus", "projects", "knearest-robertaue", "files")
  skip_if_not(dir.exists(kdir), "knearest-robertaue corpus project not present")

  # test_median.do: assert exact printed medians (2, 2, 1, 2)
  r_med <- run_dodo(file.path(kdir, "test_median.do"), workdir = kdir, quiet = FALSE)
  expect_identical(r_med$status, 0L, info = r_med$output)
  med_vals <- as.numeric(trimws(grep("^\\s*\\d+\\s*$", r_med$lines, value = TRUE)))
  expect_equal(med_vals, c(2, 2, 1, 2))

  # test_find_nn.do: recursive struct/pointer kd-tree matches brute force
  r_nn <- run_dodo(file.path(kdir, "test_find_nn.do"), workdir = kdir, quiet = FALSE)
  expect_identical(r_nn$status, 0L, info = r_nn$output)
  got_line <- grep("^Closest point of find_nn at idx =", r_nn$lines, value = TRUE)[1]
  exp_line <- grep("^Actual closest point idx =", r_nn$lines, value = TRUE)[1]
  expect_false(is.na(got_line))
  expect_false(is.na(exp_line))
  expect_equal(
    sub("^Closest point of find_nn at ", "", got_line),
    sub("^Actual closest point ", "", exp_line)
  )

  # test_find_knn.do: 10,000 random k-NN queries asserted equal to brute force
  r_knn <- run_dodo(file.path(kdir, "test_find_knn.do"), workdir = kdir, quiet = FALSE)
  expect_identical(r_knn$status, 0L, info = r_knn$output)

  # test_duplicates.do: intentionally hits recursion limit and prints duplicate diagnostic
  r_dup <- run_dodo(file.path(kdir, "test_duplicates.do"), workdir = kdir, quiet = FALSE)
  expect_true(any(grepl("Maximum number of recursions has been reached", r_dup$lines)))
  expect_true(any(grepl("Check if there are data duplicates", r_dup$lines)))
})

test_that("corpus: moremata-benjann core functions produce exact expected values", {
  src_dir <- file.path(repo_root(), "corpus", "projects", "moremata-benjann", "files", "source")
  skip_if_not(dir.exists(src_dir), "moremata-benjann corpus project not present")

  needed <- c(
    "mm_callf.mata", "mm_root.mata", "mm_cond.mata", "mm_seq.mata",
    "mm_which.mata", "mm_posof.mata", "mm_diff.mata", "mm_clip.mata",
    "mm_invtokens.mata", "mm_median.mata", "mm_panels.mata", "mm_ranks.mata",
    "mm_gini.mata", "mm_nobs.mata", "mm_colvar.mata", "mm_variance0.mata",
    "mm_quantile.mata"
  )
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-moremata-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  script <- c(
    sprintf('run "%s"', file.path(src_dir, needed)),
    "mata:",
    "real scalar f_sqrt2(real scalar x) return(x^2 - 2)",
    "rc = mm_root(x=., &f_sqrt2(), 0, 2, 1e-12, 1000)",
    'printf("MM_ROOT_RC=%f\\n", rc)',
    'printf("MM_ROOT_X=%18.15f\\n", x)',
    'printf("MM_COND=%g\\n", sum(mm_cond((1\\0\\1), (10\\20\\30), (100\\200\\300))))',
    'printf("MM_SEQ=%s\\n", invtokens(strofreal(mm_seq(1, 5, 1)\')))',
    'printf("MM_WHICH=%s\\n", invtokens(strofreal(mm_which((0,1,0,1,1))\')))',
    'printf("MM_POSOF=%f\\n", mm_posof(("a","b","c"), "b"))',
    'printf("MM_DIFF=%s\\n", invtokens(strofreal(mm_diff((1\\3\\6\\10))\')))',
    'printf("MM_CLIP=%s\\n", invtokens(strofreal(mm_clip((-2\\0\\3\\10), 0, 5)\')))',
    'printf("MM_INVTOK=%s\\n", mm_invtokens(("foo","bar baz","qux")))',
    'printf("MM_PANELS=%s\\n", invtokens(strofreal(_mm_panels((1\\1\\2\\2\\2\\3))\')))',
    'printf("MM_MEDIAN=%g\\n", mm_median((10\\2\\8\\4\\6)))',
    'printf("MM_QUANT=%s\\n", invtokens(strofreal(mm_quantile((1\\2\\3\\4\\5\\6\\7\\8\\9), 1, (0,.25,.5,.75,1))\')))',
    'printf("MM_GINI=%.12f\\n", mm_gini((1\\2\\3\\4\\5)))',
    "end"
  )
  writeLines(script, tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  expect_equal(as.numeric(line_val("MM_ROOT_RC")), 0)
  expect_equal(as.numeric(line_val("MM_ROOT_X")), sqrt(2), tolerance = 1e-12)
  expect_equal(as.numeric(line_val("MM_COND")), 240)
  expect_equal(line_val("MM_SEQ"), "1 2 3 4 5")
  expect_equal(line_val("MM_WHICH"), "2 4 5")
  expect_equal(as.numeric(line_val("MM_POSOF")), 2)
  expect_equal(line_val("MM_DIFF"), "2 3 4")
  expect_equal(line_val("MM_CLIP"), "0 0 3 5")
  expect_equal(line_val("MM_INVTOK"), 'foo "bar baz" qux')
  expect_equal(line_val("MM_PANELS"), "2 3 1")
  expect_equal(as.numeric(line_val("MM_MEDIAN")), 6)
  expect_equal(line_val("MM_QUANT"), "1 3 5 7 9")
  expect_equal(as.numeric(line_val("MM_GINI")), 4 / 15, tolerance = 1e-10)
})

test_that("corpus: all 90/90 moremata .mata files load cleanly", {
  src_dir <- file.path(repo_root(), "corpus", "projects", "moremata-benjann", "files", "source")
  skip_if_not(dir.exists(src_dir), "moremata-benjann corpus project not present")

  files <- sort(list.files(src_dir, pattern = "\\.mata$", full.names = TRUE))
  expect_equal(length(files), 90L)

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mm-load-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)
  writeLines(sprintf('run "%s"', files), tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("mata: complex arithmetic, Euler's identity, and fft/invfft match R", {
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mata-cplx-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    "mata:",
    "e = exp(1i * pi())",
    'printf("EULER=%.15f %.15f\\n", Re(e), Im(e))',
    "z = C((1, 2), (3, -4))",
    'printf("ABS=%.12f %.12f\\n", abs(z)[1], abs(z)[2])',
    'printf("CONJ=%.1f %.1f\\n", Im(Conj(z))[1], Im(z\')[2])',
    "x8 = (1 \\ 2 \\ 3 \\ 4 \\ 5 \\ 6 \\ 7 \\ 8)",
    "f8 = fft(x8)",
    "r8 = invfft(f8)",
    'for (j=1;j<=rows(f8);j++) printf("FFT8_%f=%.12f %.12f\\n", j, Re(f8)[j], Im(f8)[j])',
    'printf("IFFT8_ERR=%g\\n", max(abs(Re(r8) - x8)))',
    "x5 = (1 \\ 0 \\ -1 \\ 2 \\ 3)",
    "f5 = fft(x5)",
    "r5 = invfft(f5)",
    'for (j=1;j<=rows(f5);j++) printf("FFT5_%f=%.12f %.12f\\n", j, Re(f5)[j], Im(f5)[j])',
    'printf("IFFT5_ERR=%g\\n", max(abs(Re(r5) - x5)))',
    'printf("ROUND_UNIT=%.4f %.4f\\n", round(1.23456, 0.01), round(-2.5, 1))',
    "end"
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  expect_equal(as.numeric(strsplit(line_val("EULER"), " ")[[1]]), c(-1, 0), tolerance = 1e-14)
  expect_equal(as.numeric(strsplit(line_val("ABS"), " ")[[1]]), c(sqrt(10), sqrt(20)), tolerance = 1e-11)
  expect_equal(as.numeric(strsplit(line_val("CONJ"), " ")[[1]]), c(-3, 4), tolerance = 1e-12)

  f8_r <- fft(1:8)
  for (j in seq_along(f8_r)) {
    pair <- as.numeric(strsplit(line_val(sprintf("FFT8_%d", j)), " ")[[1]])
    expect_equal(pair, c(Re(f8_r[j]), Im(f8_r[j])), tolerance = 1e-11)
  }
  expect_lt(as.numeric(line_val("IFFT8_ERR")), 1e-12)

  f5_r <- fft(c(1, 0, -1, 2, 3))
  for (j in seq_along(f5_r)) {
    pair <- as.numeric(strsplit(line_val(sprintf("FFT5_%d", j)), " ")[[1]])
    expect_equal(pair, c(Re(f5_r[j]), Im(f5_r[j])), tolerance = 1e-11)
  }
  expect_lt(as.numeric(line_val("IFFT5_ERR")), 1e-12)
  expect_equal(as.numeric(strsplit(line_val("ROUND_UNIT"), " ")[[1]]), c(1.23, -2))
})

test_that("mata: pointer matrices, asarray, implicit e'e, and linalg match R LAPACK", {
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mata-adv-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    "mata:",
    "// pointer matrices (bootfast.ado pattern)",
    "P = J(1, 3, NULL)",
    "a = (1, 2 \\ 3, 4)",
    "b = (5, 6 \\ 7, 8)",
    "P[1] = &a",
    "P[2] = &b",
    'printf("PMAT=%g %g %g\\n", (*P[1])[2,2], (*P[2])[1,1], P[3] == NULL)',
    "// implicit multiplication after transpose",
    "ev = (1 \\ 2 \\ 3)",
    'printf("ETE=%g\\n", ev\'ev)',
    "// asarray*",
    "A = asarray_create()",
    'asarray(A, "alpha", 10)',
    'asarray(A, "beta", (1, 2, 3))',
    "asarray_notfound(A, -1)",
    'printf("ASSOC=%g %g %g %g %g\\n", asarray_elements(A), asarray_contains(A, "alpha"), asarray(A, "alpha"), asarray(A, "missing"), sum(asarray(A, "beta")))',
    'asarray_remove(A, "alpha")',
    'printf("ASSOC_RM=%g %g %g\\n", asarray_elements(A), asarray_contains(A, "alpha"), rows(asarray_keys(A)))',
    "// cholesky (PD and non-PD), det, qrd, symeigensystem, svd",
    "S = (4, 2, 1 \\ 2, 5, 2 \\ 1, 2, 6)",
    "L = cholesky(S)",
    'printf("CHOL_ERR=%g\\n", max(abs(L * L\' - S)))',
    "Lbad = cholesky((1, 2 \\ 2, 1))",
    'printf("CHOL_BAD_MISS=%g\\n", missing(Lbad))',
    'printf("DET_S=%.12f\\n", det(S))',
    "M = (1, 2 \\ 3, 4 \\ 5, 6)",
    "qrd(M, Q=., R=.)",
    'printf("QRD_ERR=%g\\n", max(abs(Q * R - M)))',
    'printf("QTQ_ERR=%g\\n", max(abs(Q\' * Q - I(3))))',
    "symeigensystem(S, X=., lam=.)",
    'printf("EIG_ERR=%g\\n", max(abs(S * X - X * diag(lam))))',
    'printf("EIG_ORTH=%g\\n", max(abs(X\' * X - I(3))))',
    'printf("LAM=%.12f %.12f %.12f\\n", lam[1], lam[2], lam[3])',
    "svd(M, U=., sv=., Vt=.)",
    'printf("SVD_ERR=%g\\n", max(abs(U * diag(sv) * Vt - M)))',
    'printf("SVD_UTU=%g\\n", max(abs(U\' * U - I(2))))',
    'printf("SVD_VTV=%g\\n", max(abs(Vt * Vt\' - I(2))))',
    'printf("SV=%.12f %.12f\\n", sv[1], sv[2])',
    "svd(M\', Uw=., svw=., Vtw=.)",
    'printf("SVDW_ERR=%g\\n", max(abs(Uw * diag(svw) * Vtw - M\')))',
    'printf("SVW=%.12f %.12f\\n", svw[1], svw[2])',
    "end"
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  expect_equal(line_val("PMAT"), "4 5 1")
  expect_equal(as.numeric(line_val("ETE")), 14)
  expect_equal(line_val("ASSOC"), "2 1 10 -1 6")
  expect_equal(line_val("ASSOC_RM"), "1 0 1")
  expect_lt(as.numeric(line_val("CHOL_ERR")), 1e-13)
  expect_equal(as.numeric(line_val("CHOL_BAD_MISS")), 4)
  expect_lt(as.numeric(line_val("QRD_ERR")), 1e-13)
  expect_lt(as.numeric(line_val("QTQ_ERR")), 1e-13)
  expect_lt(as.numeric(line_val("EIG_ERR")), 1e-13)
  expect_lt(as.numeric(line_val("EIG_ORTH")), 1e-13)
  expect_lt(as.numeric(line_val("SVD_ERR")), 1e-13)
  expect_lt(as.numeric(line_val("SVD_UTU")), 1e-13)
  expect_lt(as.numeric(line_val("SVD_VTV")), 1e-13)
  expect_lt(as.numeric(line_val("SVDW_ERR")), 1e-13)

  # Cross-check det, eigenvalues, and singular values directly against R LAPACK
  S <- matrix(c(4, 2, 1, 2, 5, 2, 1, 2, 6), nrow = 3, byrow = TRUE)
  M <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 3, byrow = TRUE)
  expect_equal(as.numeric(line_val("DET_S")), det(S), tolerance = 1e-11)
  expect_equal(
    as.numeric(strsplit(line_val("LAM"), " ")[[1]]),
    eigen(S, symmetric = TRUE, only.values = TRUE)$values,
    tolerance = 1e-11
  )
  expect_equal(
    as.numeric(strsplit(line_val("SV"), " ")[[1]]),
    svd(M)$d,
    tolerance = 1e-11
  )
  expect_equal(
    as.numeric(strsplit(line_val("SVW"), " ")[[1]]),
    svd(t(M))$d,
    tolerance = 1e-11
  )
})

test_that("corpus: ftools-sergiocorreia factor() (hash0, hash1, string, multi-var, sort, panelsum)", {
  src_dir <- file.path(repo_root(), "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  skip_if_not(dir.exists(src_dir), "ftools-sergiocorreia corpus project not present")

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-ftools-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    sprintf('include "%s"', file.path(src_dir, "ftools_type_aliases.mata")),
    sprintf('include "%s"', file.path(src_dir, "ftools_common.mata")),
    sprintf('include "%s"', file.path(src_dir, "ftools_main.mata")),
    'loc is_vector 1',
    sprintf('include "%s"', file.path(src_dir, "ftools_hash1.mata")),
    'loc is_vector 0',
    sprintf('include "%s"', file.path(src_dir, "ftools_hash1.mata")),
    'clear',
    'set obs 8',
    'gen g = cond(_n <= 3, 2, cond(_n <= 6, 1, 3))',
    'gen g2 = mod(_n, 2)',
    'gen s = cond(_n <= 2, "b", cond(_n <= 5, "a", "c"))',
    'gen x = _n * 10',
    'mata:',
    'F0 = factor("g", ., 0, "hash0")',
    'printf("HASH0_L=%s\\n", invtokens(strofreal(F0.levels\')))',
    'printf("HASH0_C=%s\\n", invtokens(strofreal(F0.counts\')))',
    'printf("HASH0_K=%s\\n", invtokens(strofreal(F0.keys\')))',
    'F1 = factor("g", ., 0, "hash1")',
    'printf("HASH1_L=%s\\n", invtokens(strofreal(F1.levels\')))',
    'printf("HASH1_C=%s\\n", invtokens(strofreal(F1.counts\')))',
    'printf("HASH1_K=%s\\n", invtokens(strofreal(F1.keys\')))',
    'Fs = factor("s", ., 0, "hash1")',
    'printf("STR_L=%s\\n", invtokens(strofreal(Fs.levels\')))',
    'printf("STR_K=%s\\n", invtokens(Fs.keys\'))',
    'printf("STR_C=%s\\n", invtokens(strofreal(Fs.counts\')))',
    'Fm = factor("g g2", ., 0, "hash1")',
    'printf("MULTI=%g %g\\n", Fm.num_levels, sum(Fm.counts))',
    'x = st_data(., "x")',
    'xs = F0.sort(x)',
    'xback = F0.invsort(xs)',
    'F0.panelsetup()',
    'ps = panelsum(xs, F0.info)',
    'printf("RT_ERR=%g\\n", max(abs(xback - x)))',
    'printf("PS=%s\\n", invtokens(strofreal(ps\')))',
    'end'
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  expect_equal(line_val("HASH0_L"), "2 2 2 1 1 1 3 3")
  expect_equal(line_val("HASH0_C"), "3 3 2")
  expect_equal(line_val("HASH0_K"), "1 2 3")
  expect_equal(line_val("HASH1_L"), "2 2 2 1 1 1 3 3")
  expect_equal(line_val("HASH1_C"), "3 3 2")
  expect_equal(line_val("HASH1_K"), "1 2 3")
  expect_equal(line_val("STR_L"), "2 2 1 1 1 3 3 3")
  expect_equal(line_val("STR_K"), "a b c")
  expect_equal(line_val("STR_C"), "3 2 3")
  expect_equal(line_val("MULTI"), "6 8")
  expect_equal(as.numeric(line_val("RT_ERR")), 0)
  expect_equal(line_val("PS"), "150 60 150")
})

test_that("mata: matches printed Stata outputs from Schmidheiny 'Coding with Mata in Stata'", {
  # Ground truth: Kurt Schmidheiny (2008), https://www.schmidheiny.name/teaching/statamata.pdf
  # Sections 4.1.2, 4.1.4, 4.4.2, 4.4.3, 4.4.5, 4.4.6, 4.6.2, 4.7.3, 4.8.
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-schmidheiny-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    "mata:",
    "A = (1, 2 \\ 3, 4)",
    "B = (5, 6, 7 \\ 8, 9, 10)",
    "C = (3, 4 \\ 5, 6)",
    "D = (1, 2, 3 \\ 4, 5, 6)",
    "E = A, B \\ C, D",
    'printf("E=%g %g %g %g %g\\n", E[1,1], E[1,5], E[2,5], E[4,1], E[4,5])',
    'printf("COL=%s\\n", invtokens(strofreal((3::5)\')))',
    'printf("ROW=%s\\n", invtokens(strofreal((3..5))))',
    "sub1 = E[|2,2 \\ 3,4|]",
    'printf("SUB1=%g %g %g %g %g %g\\n", sub1[1,1], sub1[1,2], sub1[1,3], sub1[2,1], sub1[2,2], sub1[2,3])',
    "sub2 = E[(1\\4), (3,5,2)]",
    'printf("SUB2=%g %g %g %g %g %g\\n", sub2[1,1], sub2[1,2], sub2[1,3], sub2[2,1], sub2[2,2], sub2[2,3])',
    "Bm = (5, 6, 7 \\ 8, 9, 10)",
    "bv = vec(Bm)",
    'printf("VEC=%s\\n", invtokens(strofreal(bv\')))',
    "rs = rowshape(bv, 3)'",
    "cs = colshape(bv, 2)'",
    'printf("ROWSHAPE=%g %g %g | %g %g %g\\n", rs[1,1], rs[1,2], rs[1,3], rs[2,1], rs[2,2], rs[2,3])',
    'printf("COLSHAPE=%g %g %g | %g %g %g\\n", cs[1,1], cs[1,2], cs[1,3], cs[2,1], cs[2,2], cs[2,3])',
    "Am = (1,2,3 \\ 4,5,6 \\ 7,8,9)",
    'printf("LOW=%g %g %g\\n", lowertriangle(Am)[1,2], lowertriangle(Am)[2,1], lowertriangle(Am)[3,3])',
    'printf("UP=%g %g %g\\n", uppertriangle(Am)[2,1], uppertriangle(Am)[1,2], uppertriangle(Am)[3,3])',
    "Xm = (2,3,1 \\ 2,2,2 \\ 1,1,3)",
    "S1 = sort(Xm, 1)",
    "S12 = sort(Xm, (1,2))",
    'printf("SORT1=%g %g %g\\n", S1[1,1], S1[2,2], S1[3,2])',
    'printf("SORT12=%g %g %g\\n", S12[1,1], S12[2,2], S12[3,2])',
    "G = (1, 2 \\ 3, 4)",
    "H = (1, 5 \\ 6, 4)",
    'printf("REL=%g %g %g %g %g %g\\n", G == H, G == 1, G != 1, G < H, G <= H, (G <= H) & (5 > 0))',
    "Ceq = G :== (1\\4)",
    "Cand = H :>= 0 :& H :<= 4",
    'printf("CREL=%g %g %g %g\\n", Ceq[1,1], Ceq[1,2], Ceq[2,1], Ceq[2,2])',
    'printf("CAND=%g %g %g %g\\n", Cand[1,1], Cand[1,2], Cand[2,1], Cand[2,2])',
    'printf("EVEC=%s\\n", invtokens(strofreal(e(2, 5))))',
    "Mpd = (4, 2 \\ 2, 3)",
    "rhs = (1 \\ 2)",
    "bc = cholsolve(Mpd, rhs)",
    "bl = lusolve(Mpd, rhs)",
    'printf("CHOLSOLVE=%.10f %.10f\\n", bc[1], bc[2])',
    'printf("LUSOLVE=%.10f %.10f\\n", bl[1], bl[2])',
    "end"
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  expect_equal(line_val("E"), "1 7 10 5 6")
  expect_equal(line_val("COL"), "3 4 5")
  expect_equal(line_val("ROW"), "3 4 5")
  expect_equal(line_val("SUB1"), "4 8 9 4 1 2")
  expect_equal(line_val("SUB2"), "5 7 2 4 6 6")
  expect_equal(line_val("VEC"), "5 8 6 9 7 10")
  expect_equal(line_val("ROWSHAPE"), "5 6 7 | 8 9 10")
  expect_equal(line_val("COLSHAPE"), "5 6 7 | 8 9 10")
  expect_equal(line_val("LOW"), "0 4 9")
  expect_equal(line_val("UP"), "0 2 9")
  expect_equal(line_val("SORT1"), "1 3 2")
  expect_equal(line_val("SORT12"), "1 2 3")
  expect_equal(line_val("REL"), "0 0 1 0 1 1")
  expect_equal(line_val("CREL"), "1 0 0 1")
  expect_equal(line_val("CAND"), "1 0 0 1")
  expect_equal(line_val("EVEC"), "0 1 0 0 0")
  expect_equal(as.numeric(strsplit(line_val("CHOLSOLVE"), " ")[[1]]), c(-0.125, 0.75), tolerance = 1e-9)
  expect_equal(as.numeric(strsplit(line_val("LUSOLVE"), " ")[[1]]), c(-0.125, 0.75), tolerance = 1e-9)
})

test_that("corpus: ftools fcollapse_functions.mata aggregates & scalar-weight panelsum()", {
  src_dir <- file.path(repo_root(), "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  skip_if_not(dir.exists(src_dir), "ftools-sergiocorreia corpus project not present")

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-ftools-agg-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    sprintf('include "%s"', file.path(src_dir, "ftools_type_aliases.mata")),
    sprintf('include "%s"', file.path(src_dir, "ftools_common.mata")),
    sprintf('include "%s"', file.path(src_dir, "ftools_main.mata")),
    'loc is_vector 1',
    sprintf('include "%s"', file.path(src_dir, "ftools_hash1.mata")),
    'loc is_vector 0',
    sprintf('include "%s"', file.path(src_dir, "ftools_hash1.mata")),
    sprintf('include "%s"', file.path(src_dir, "fcollapse_functions.mata")),
    'clear',
    'set obs 8',
    'gen g = cond(_n <= 3, 1, cond(_n <= 6, 2, 3))',
    'gen x = _n * 10',
    'replace x = . if _n == 2',
    'mata:',
    'F = factor("g", ., 0, "hash1")',
    'F.panelsetup()',
    'x = F.sort(st_data(., "x"))',
    'printf("CNT=%s\\n", invtokens(strofreal(aggregate_count(F, x, J(0,1,.), "")\')))',
    'printf("SUM=%s\\n", invtokens(strofreal(aggregate_sum(F, x, J(0,1,.), "")\')))',
    'printf("MEAN=%s\\n", invtokens(strofreal(aggregate_mean(F, x, J(0,1,.), "")\')))',
    'printf("MIN=%s\\n", invtokens(strofreal(aggregate_min(F, x, J(0,1,.), "")\')))',
    'printf("MAX=%s\\n", invtokens(strofreal(aggregate_max(F, x, J(0,1,.), "")\')))',
    'printf("FIRST=%s\\n", invtokens(strofreal(aggregate_first(F, x, J(0,1,.), "")\')))',
    'printf("LAST=%s\\n", invtokens(strofreal(aggregate_last(F, x, J(0,1,.), "")\')))',
    'printf("FIRSTNM=%s\\n", invtokens(strofreal(aggregate_firstnm(F, x, J(0,1,.), "")\')))',
    'printf("LASTNM=%s\\n", invtokens(strofreal(aggregate_lastnm(F, x, J(0,1,.), "")\')))',
    'sd = aggregate_sd(F, x, J(0,1,.), "")',
    'printf("SD=%.8f %.8f %.8f\\n", sd[1], sd[2], sd[3])',
    '// regression test: panelsum() with scalar weight (previously panicked on w.d[i])',
    'ps_s = panelsum(x, 2, F.info)',
    'ps_w = panelsum(x, J(rows(x), 1, 2), F.info)',
    'printf("PS_SCALAR=%s\\n", invtokens(strofreal(ps_s\')))',
    'printf("PS_VEC=%s\\n", invtokens(strofreal(ps_w\')))',
    'end'
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  expect_equal(line_val("CNT"), "2 3 2")
  expect_equal(line_val("SUM"), "40 150 150")
  expect_equal(line_val("MEAN"), "20 50 75")
  expect_equal(line_val("MIN"), "10 40 70")
  expect_equal(line_val("MAX"), "30 60 80")
  expect_equal(line_val("FIRST"), "10 40 70")
  expect_equal(line_val("LAST"), "30 60 80")
  expect_equal(line_val("FIRSTNM"), "10 40 70")
  expect_equal(line_val("LASTNM"), "30 60 80")
  expect_equal(
    as.numeric(strsplit(line_val("SD"), " ")[[1]]),
    c(sd(c(10, 30)), sd(c(40, 50, 60)), sd(c(70, 80))),
    tolerance = 1e-7
  )
  expect_equal(line_val("PS_SCALAR"), "80 300 300")
  expect_equal(line_val("PS_VEC"), "80 300 300")
})

test_that("corpus: moremata extended numerical verification (stats, calculus, regression, FFT density)", {
  src_dir <- file.path(repo_root(), "corpus", "projects", "moremata-benjann", "files", "source")
  skip_if_not(dir.exists(src_dir), "moremata-benjann corpus project not present")

  needed <- c(
    "mm_freq.mata", "mm_collapse.mata", "mm_expand.mata", "mm_group.mata",
    "mm_nunique.mata", "mm_isconstant.mata", "mm_locate.mata", "mm_cut.mata",
    "mm_rowdrop.mata", "mm_strexpand.mata", "mm_realofstr.mata",
    "mm_colrunsum.mata", "_mm_colrunsum10.mata", "mm_colvar.mata",
    "mm_variance0.mata", "mm_mse.mata", "mm_nobs.mata", "mm_iqrange.mata",
    "mm_hdq.mata", "mm_hl.mata", "mm_ecdf.mata", "mm_relrank.mata",
    "mm_ranks.mata", "mm_ipolate.mata", "mm_integrate.mata", "mm_nrroot.mata",
    "mm_finvert.mata", "mm_cauchy.mata", "mm_quantile.mata", "mm_median.mata",
    "mm_panels.mata", "mm_which.mata", "mm_posof.mata", "mm_diff.mata",
    "mm_clip.mata", "mm_seq.mata", "mm_cond.mata", "mm_callf.mata",
    "mm_root.mata", "mm_unorder2.mata", "mm_jumble2.mata", "mm_kern.mata",
    "mm_linbin.mata", "mm_exactbin.mata", "mm_ddens.mata", "mm_ls.mata",
    "mm_qr.mata", "mm_areg.mata", "mm_aqreg.mata", "mm_sort.mata",
    "mm_polint.mata", "mm_benford.mata", "mm_sample.mata", "mm_srswr.mata",
    "mm_srswor.mata", "mm_prod.mata"
  )
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mm-ext-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  script <- c(
    sprintf('run "%s"', file.path(src_dir, needed)),
    "clear",
    "set obs 20",
    "gen x1 = _n",
    "gen x2 = mod(_n * 7, 11)",
    "gen g = ceil(_n / 5)",
    "gen y = 2 + 3 * x1 - 0.5 * x2 + 0.1 * mod(_n, 3)",
    "mata:",
    "// utility / panel / missing propagation",
    "x = (1 \\ 2 \\ 2 \\ 3 \\ 3 \\ 3)",
    'printf("MM_FREQ=%s\\n", invtokens(strofreal(mm_freq(x)\')))',
    'printf("MM_NUNIQUE=%g\\n", mm_nunique(x))',
    'printf("MM_ISCONST=%g %g\\n", mm_isconstant((5\\5\\5)), mm_isconstant((5\\6\\5)))',
    'printf("MM_COLRUNSUM=%s\\n", invtokens(strofreal(mm_colrunsum((1\\2\\3\\4))\')))',
    'printf("MM_QCOLRUNSUM=%s\\n", invtokens(strofreal(mm_colrunsum((1\\.\\3\\4), 0, 1)\')))',
    'printf("MM_COLRUNSUM_MIS=%s\\n", invtokens(strofreal(mm_colrunsum((1\\.\\3\\4), 1)\')))',
    'printf("MM_COLVAR=%.8f %.8f\\n", mm_colvar((1,10\\2,20\\3,30\\4,40))[1], mm_colvar((1,10\\2,20\\3,30\\4,40))[2])',
    'printf("MM_VAR0=%.10f\\n", mm_variance0((1\\2\\3\\4)))',
    'printf("MM_GROUP=%s\\n", invtokens(strofreal(mm_group((10\\10\\20\\10\\30\\20))\')))',
    'printf("MM_COLLAPSE=%s\\n", invtokens(strofreal(mm_collapse((10\\20\\30\\40\\50), 1, (1\\1\\2\\2\\2))\')))',
    'printf("MM_CUT=%s\\n", invtokens(strofreal(mm_cut((1\\5\\10\\15), (0\\6\\12\\20))\')))',
    'printf("MM_STREXP=%s\\n", mm_strexpand("ap", ("apple", "banana", "cherry")))',
    'printf("MM_REALOFSTR=%g\\n", mm_realofstr("3.14159"))',
    'printf("MM_MSE=%.10f\\n", mm_mse((1\\2\\3), (1\\2\\6), 1))',
    'printf("MM_IQR=%g\\n", mm_iqrange((1\\2\\3\\4\\5\\6\\7\\8\\9)))',
    'printf("MM_ECDF=%s\\n", invtokens(strofreal(mm_ecdf((1\\2\\2\\4))\')))',
    'printf("MM_RELRANK=%s\\n", invtokens(strofreal(mm_relrank((1\\2\\3\\4), 1, (1\\2\\3\\4))\')))',
    'printf("MM_RANKS=%s\\n", invtokens(strofreal(mm_ranks((10\\30\\20\\20))\')))',
    'printf("MM_IPOLATE=%s\\n", invtokens(strofreal(mm_ipolate((0\\2\\4), (0\\20\\40), (1\\3))\')))',
    'printf("MM_EXPAND=%s\\n", invtokens(strofreal(mm_expand((10\\20), (2\\3))\')))',
    "rd = mm_rowdrop((1,2\\3,4\\5,6), 2)",
    'printf("MM_ROWDROP=%g %g %g %g\\n", rd[1,1], rd[1,2], rd[2,1], rd[2,2])',
    "// distributions, integration, root-finding, interpolation, kernels",
    "real scalar f_sq(real scalar t) return(t:^2)",
    "real scalar f_sq_d(real scalar t) return(2*t)",
    "real scalar f_cb_fdf(real scalar t) return((t^2 - 2, 2*t))",
    'printf("MM_CAUCHY=%.10f %.10f %.10f\\n", mm_cauchy(1, 0, 1), mm_cauchyden(0, 0, 1), mm_invcauchy(0.75, 0, 1))',
    'printf("MM_INT_SR=%.10f\\n", mm_integrate_sr(&f_sq(), 0, 3, 100))',
    'printf("MM_INT_38=%.10f\\n", mm_integrate_38(&f_sq(), 0, 3, 99))',
    "xr = 1; rc_nr = mm_nrroot(xr, &f_cb_fdf(), 1e-12, 100)",
    'printf("MM_NRROOT=%g %.12f\\n", rc_nr, xr)',
    'printf("MM_FINVERT=%.12f %.12f\\n", mm_finvert(9, &f_sq(), 0, 10), mm_finvert(9, &f_sq(), &f_sq_d(), 1))',
    'printf("MM_HL=%.10f\\n", mm_hl((1\\2\\4\\8)))',
    "xa = (1\\1\\2\\4\\8\\16)",
    'printf("MM_HDQ=%.10f %.10f %.10f\\n", mm_hdq(xa, 1, 0.25), mm_hdq(xa, 1, 0.5), mm_hdq(xa, 1, 0.75))',
    'printf("MM_POLINT=%.10f %.10f\\n", mm_polint((0\\1\\2), (1\\3\\7), 1.5, 1), mm_polint((0\\1\\2), (1\\3\\9), 1.5, 2))',
    'printf("MM_KERN=%.10f %.10f\\n", mm_kern_gaussian(0), mm_kern_epanechnikov(0))',
    "bf = mm_benford(1::9, 1)",
    'printf("MM_BENFORD=%.10f %.10f\\n", sum(bf), bf[1])',
    "// sampling invariants (uniform())",
    "sr = mm_srswor(5, 10); swr = mm_srswr(20, 5); p = mm_unorder2(10)",
    'printf("MM_SAMP=%g %g %g %g %g %g %g\\n", rows(sr), mm_nunique(sr), (min(sr)>=1 & max(sr)<=10), rows(swr), (min(swr)>=1 & max(swr)<=5), rows(p), mm_nunique(p))',
    "// range truncation & postfix vs prefix ++/-- regression",
    'printf("SEQ64=%g %g\\n", rows(mm_seq(1, 64, 2)), max(mm_seq(1, 64, 2)))',
    "k = 5; a_post = k--; a_pre = --k",
    'printf("INCDEC=%g %g %g\\n", a_post, a_pre, k)',
    "// builtins added during verification",
    'printf("BUILTINS=%g %g %g %g %g %g %.10f %.10f\\n", stataversion(), hasmissing((1\\.)), hasmissing((1\\2)), iscomplex(1i), ispointer(&k), comb(10, 3), betaden(2, 5, 0.3), lnfactorial(5))',
    'printf("TRIG=%.10f %.10f %.10f\\n", sin(pi()/6), cos(pi()/3), atan(1))',
    'printf("TEMPNAME=%g\\n", strlen(st_tempname()) > 0)',
    "// regression: mm_ls, mm_areg, mm_qr",
    'yv = st_data(., "y"); Xv = st_data(., ("x1", "x2")); gv = st_data(., "g")',
    "Ls = mm_ls(yv, Xv)",
    'printf("MM_LS=%.10f %.10f %.10f\\n", mm_ls_b(Ls)[1], mm_ls_b(Ls)[2], mm_ls_b(Ls)[3])',
    "Ar = mm_areg(yv, gv, Xv)",
    'printf("MM_AREG=%.10f %.10f\\n", mm_areg_b(Ar)[1], mm_areg_b(Ar)[2])',
    "Q = mm_qr(); Q.data(yv, Xv); Q.p(0.5); qb = Q.b()",
    'printf("MM_QR=%.10f %.10f %.10f\\n", qb[1], qb[2], qb[3])',
    "// complex FFT diffusion density: mm_ddens",
    "D = mm_ddens(yv, 1, ., 64, ., 1)",
    'printf("MM_DDENS=%g %.8f\\n", rows(D), sum(D[,1]) * (D[64,2] - D[1,2]) / 64)',
    "end"
  )
  writeLines(script, tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  num_vec <- function(key) as.numeric(strsplit(line_val(key), " ")[[1]])

  expect_equal(line_val("MM_FREQ"), "1 2 3")
  expect_equal(as.numeric(line_val("MM_NUNIQUE")), 3)
  expect_equal(line_val("MM_ISCONST"), "1 0")
  expect_equal(line_val("MM_COLRUNSUM"), "1 3 6 10")
  expect_equal(line_val("MM_QCOLRUNSUM"), "1 1 4 8")
  expect_equal(line_val("MM_COLRUNSUM_MIS"), "1 . . .")
  expect_equal(num_vec("MM_COLVAR"), c(var(1:4), var(c(10, 20, 30, 40))), tolerance = 1e-6)
  expect_equal(as.numeric(line_val("MM_VAR0")), 1.25, tolerance = 1e-9)
  expect_equal(line_val("MM_GROUP"), "1 1 2 1 3 2")
  expect_equal(line_val("MM_COLLAPSE"), "1 2 15 40")
  expect_equal(line_val("MM_CUT"), "0 0 6 12")
  expect_equal(line_val("MM_STREXP"), "apple")
  expect_equal(as.numeric(line_val("MM_REALOFSTR")), 3.14159, tolerance = 1e-9)
  expect_equal(as.numeric(line_val("MM_MSE")), 26 / 9, tolerance = 1e-9)
  expect_equal(as.numeric(line_val("MM_IQR")), 4)
  expect_equal(line_val("MM_ECDF"), "0.25 0.75 0.75 1")
  expect_equal(line_val("MM_RELRANK"), "0.25 0.5 0.75 1")
  expect_equal(line_val("MM_RANKS"), "1 4 2 3")
  expect_equal(line_val("MM_IPOLATE"), "10 30")
  expect_equal(line_val("MM_EXPAND"), "10 20 10 20 20")
  expect_equal(line_val("MM_ROWDROP"), "1 2 5 6")

  expect_equal(num_vec("MM_CAUCHY"), c(pcauchy(1), dcauchy(0), qcauchy(0.75)), tolerance = 1e-9)
  expect_equal(as.numeric(line_val("MM_INT_SR")), 9, tolerance = 1e-9)
  expect_equal(as.numeric(line_val("MM_INT_38")), 9, tolerance = 1e-9)
  expect_equal(num_vec("MM_NRROOT"), c(0, sqrt(2)), tolerance = 1e-11)
  expect_equal(num_vec("MM_FINVERT"), c(3, 3), tolerance = 1e-10)
  expect_equal(as.numeric(line_val("MM_HL")), 3.75, tolerance = 1e-9)

  xa <- c(1, 1, 2, 4, 8, 16)
  hdq_r <- vapply(c(0.25, 0.5, 0.75), function(p) {
    n <- length(xa)
    sum(diff(pbeta((0:n) / n, (n + 1) * p, (n + 1) * (1 - p))) * xa)
  }, numeric(1))
  expect_equal(num_vec("MM_HDQ"), hdq_r, tolerance = 1e-9)

  # degree 1 linear through (1,3),(2,7) at 1.5 -> 5.0; degree 2 quadratic 1+2x^2 through (0,1),(1,3),(2,9) at 1.5 -> 5.5
  expect_equal(num_vec("MM_POLINT"), c(5.0, 5.5), tolerance = 1e-9)
  expect_equal(num_vec("MM_KERN"), c(1 / sqrt(2 * pi), 3 / (4 * sqrt(5))), tolerance = 1e-9)
  expect_equal(num_vec("MM_BENFORD"), c(1, log10(2)), tolerance = 1e-9)
  expect_equal(line_val("MM_SAMP"), "5 5 1 20 1 10 10")
  expect_equal(line_val("SEQ64"), "32 63")
  expect_equal(line_val("INCDEC"), "5 3 3")
  expect_equal(
    num_vec("BUILTINS"),
    c(1900, 1, 0, 1, 1, choose(10, 3), dbeta(0.3, 2, 5), lfactorial(5)),
    tolerance = 1e-9
  )
  expect_equal(num_vec("TRIG"), c(0.5, 0.5, pi / 4), tolerance = 1e-9)
  expect_equal(as.numeric(line_val("TEMPNAME")), 1)

  # Cross-check mm_ls and mm_areg against R lm()
  x1 <- 1:20
  x2 <- (x1 * 7) %% 11
  g <- ceiling(x1 / 5)
  y <- 2 + 3 * x1 - 0.5 * x2 + 0.1 * (x1 %% 3)
  lm_fit <- coef(lm(y ~ x1 + x2))
  areg_fit <- coef(lm(y ~ x1 + x2 + factor(g)))
  expect_equal(num_vec("MM_LS"), unname(c(lm_fit["x1"], lm_fit["x2"], lm_fit["(Intercept)"])), tolerance = 1e-6)
  expect_equal(num_vec("MM_AREG"), unname(c(areg_fit["x1"], areg_fit["x2"])), tolerance = 1e-6)

  # Verify mm_qr satisfies exact convex KKT subgradient optimality for L1 median regression
  qb <- num_vec("MM_QR")
  X <- cbind(x1, x2, 1)
  r <- y - as.vector(X %*% qb)
  nz <- abs(r) > 1e-4
  sg <- colSums(sign(r[nz]) * X[nz, , drop = FALSE])
  bd <- colSums(abs(X[!nz, , drop = FALSE]))
  expect_true(all(abs(sg) <= bd + 1e-9), info = paste("mm_qr KKT:", paste(sg, collapse = ",")))

  # Diffusion KDE integrates to 1 over the bin domain
  dd <- num_vec("MM_DDENS")
  expect_equal(dd[1], 64)
  expect_equal(dd[2], 1.0, tolerance = 1e-6)
})

test_that("mata & stata parity regressions from ftools/test and benjann/colrspace cscript", {
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mata-parity-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    "clear",
    "set obs 10",
    "gen x = _n",
    "gen y = x * 2",
    'display "CN_CK=" c(N) " " c(k)',
    # auto-restore preserve on program exit (ftools ValidateFactor)
    "program define mut_and_preserve",
    "    preserve",
    "    drop if x > 3",
    "    gen z = 99",
    '    display "IN_PROG=" c(N) " " c(k)',
    "end",
    "mut_and_preserve",
    'display "AFTER_PROG=" c(N) " " c(k)',
    # colon-less `mata <func_header> { ... }` inside foreach loop (colrspace)
    "foreach fn in add1 add2 {",
    "    mata real scalar `fn'(real scalar t)",
    "    {",
    "        if (`\"`fn'\"' == \"add1\") return(t + 1)",
    "        return(t + 2)",
    "    }",
    "}",
    "mata:",
    'printf("LOOP_FN=%g %g\\n", add1(10), add2(10))',
    # string == / != on mismatched dimensions never throws 3200 (ftools m1 m2)
    's0 = J(0, 0, ""); s2 = ("a", "b")',
    'printf("STR_EQ=%g %g %g\\n", s0 == s2, s0 != s2, s2 == ("a", "b"))',
    # pointer field defaults to NULL (colrspace)
    "class PtrBox {",
    "    pointer(real scalar) scalar p",
    "    class AssociativeArray scalar aa",
    "}",
    "B = PtrBox()",
    "B.aa.notfound(-1)",
    'B.aa.put("k", 42)',
    'printf("PTR_AA=%g %g %g %g %s\\n", B.p == NULL, B.aa.N(), B.aa.get("k"), B.aa.get("nope"), classname(B.aa))',
    # external globals: findexternal / crexternal / rmexternal
    'printf("EXT0=%g\\n", findexternal("dodo_ext_test") == NULL)',
    'ep = crexternal("dodo_ext_test"); *ep = 123',
    'printf("EXT1=%g\\n", *findexternal("dodo_ext_test"))',
    'rmexternal("dodo_ext_test")',
    'printf("EXT2=%g\\n", findexternal("dodo_ext_test") == NULL)',
    # Stata/Mata atan2(x, y) order (colrspace CAM02!)
    'printf("ATAN2=%.10f %.10f %.10f\\n", atan2(1, 0), atan2(0, 1), atan2(-1, 0))',
    # tokeninit("", pchars, "") explicit empty wchars (colrspace)
    'th = tokeninit("", ("%", "*"), "")',
    'tokenset(th, "HSL 356.04 0.46 0.38%50")',
    'printf("TOK=[%s]|[%s]|[%s]\\n", tokenget(th), tokenget(th), tokenrest(th))',
    # element-wise substr (with negative start) & strpos
    'sv = ("abcdef" \\ "xyz")',
    'printf("SUBSTR=%s %s %s\\n", substr(sv, 1, 2)[1], substr(sv, 1, 2)[2], substr("abcde", -2, 2))',
    'printf("STRPOS=%g %g\\n", strpos(sv, "cd")[1], strpos(sv, "cd")[2])',
    # inbase / frombase, mreldif / reldif, unorder
    'printf("BASE=%s %g\\n", inbase(16, 255), frombase(16, "ff"))',
    'printf("RELDIF=%.10f %.10f\\n", mreldif((1, 2), (1, 2.5)), reldif(1, 2))',
    "uo = unorder(10)",
    'printf("UNORDER=%g %g %g\\n", rows(uo), min(uo), max(uo))',
    "end"
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  line_val <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    sub(sprintf("^%s=", key), "", ln)
  }
  num_vec <- function(key) as.numeric(strsplit(line_val(key), " ")[[1]])

  expect_equal(line_val("CN_CK"), "10 2")
  expect_equal(line_val("IN_PROG"), "3 3")
  expect_equal(line_val("AFTER_PROG"), "10 2")
  expect_equal(line_val("LOOP_FN"), "11 12")
  expect_equal(line_val("STR_EQ"), "0 1 1")
  expect_equal(line_val("PTR_AA"), "1 1 42 -1 AssociativeArray")
  expect_equal(line_val("EXT0"), "1")
  expect_equal(line_val("EXT1"), "123")
  expect_equal(line_val("EXT2"), "1")
  expect_equal(num_vec("ATAN2"), c(0, pi / 2, pi), tolerance = 1e-9)
  expect_equal(line_val("TOK"), "[HSL 356.04 0.46 0.38]|[%]|[50]")
  expect_equal(line_val("SUBSTR"), "ab xy de")
  expect_equal(line_val("STRPOS"), "3 0")
  expect_equal(line_val("BASE"), "ff 255")
  expect_equal(num_vec("RELDIF"), c(0.5 / 3.5, 1 / 3), tolerance = 1e-9)
  expect_equal(line_val("UNORDER"), "10 1 10")
})

test_that("corpus: ftools upstream test_mata.do (12/12 ValidateFactor) & test_mata_nested_within.do", {
  fdir <- file.path(repo_root(), "corpus", "projects", "ftools-sergiocorreia", "files")
  auto_dta <- file.path(repo_root(), "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(file.path(fdir, "test")) && file.exists(auto_dta), "ftools/test or auto.dta not present")

  src <- file.path(fdir, "src")
  # 1. Run unmodified test_utils.do + all 12 ValidateFactor calls from test_mata.do
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-ftools-val-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    sprintf('include "%s"', file.path(src, "ftools_type_aliases.mata")),
    sprintf('include "%s"', file.path(src, "ftools_common.mata")),
    sprintf('include "%s"', file.path(src, "ftools_main.mata")),
    'loc is_vector 1',
    sprintf('include "%s"', file.path(src, "ftools_hash1.mata")),
    'loc is_vector 0',
    sprintf('include "%s"', file.path(src, "ftools_hash1.mata")),
    sprintf('include "%s"', file.path(fdir, "test", "test_utils.do")),
    sprintf('use "%s", clear', auto_dta),
    "replace trunk = 5 if trunk==17",
    "gen m1 = substr(make, 1, 1)",
    'gen m2 = "x" + string(foreign)',
    "ValidateFactor turn",
    "ValidateFactor turn, method(hash0)",
    "ValidateFactor turn, method(hash1)",
    "ValidateFactor turn trunk",
    "ValidateFactor turn trunk, method(hash0)",
    "ValidateFactor turn trunk, method(hash1)",
    "ValidateFactor m1",
    "ValidateFactor m1, method(hash0)",
    "ValidateFactor m1, method(hash1)",
    "ValidateFactor m1 m2",
    "ValidateFactor m1 m2, method(hash0)",
    "ValidateFactor m1 m2, method(hash1)",
    'display "FTOOLS_VALIDATE_DONE"'
  ), tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(sum(grepl("\\[OK\\]", res$lines)), 12L)
  expect_true(any(grepl("FTOOLS_VALIDATE_DONE", res$lines)))

  # 2. Run all 8 F.nested_within() assertions from test_mata_nested_within.do.
  # Only adjustment: rename TURN -> turn_copy because Dodo variable names are case-insensitive.
  nw <- readLines(file.path(fdir, "test", "test_mata_nested_within.do"), warn = FALSE)
  m_start <- grep("^mata:$", nw)[1]
  m_end <- grep("^end$", nw)[1]
  nw_block <- gsub("\\bTURN\\b", "turn_copy", nw[m_start:m_end])
  tf2 <- tempfile(fileext = ".do")
  on.exit(unlink(tf2), add = TRUE)
  writeLines(c(
    sprintf('include "%s"', file.path(src, "ftools_type_aliases.mata")),
    sprintf('include "%s"', file.path(src, "ftools_common.mata")),
    sprintf('include "%s"', file.path(src, "ftools_main.mata")),
    'loc is_vector 1',
    sprintf('include "%s"', file.path(src, "ftools_hash1.mata")),
    'loc is_vector 0',
    sprintf('include "%s"', file.path(src, "ftools_hash1.mata")),
    sprintf('use "%s", clear', auto_dta),
    "gen turn_copy = turn",
    "gen c = 1",
    nw_block,
    'display "FTOOLS_NESTED_DONE"'
  ), tf2)
  res2 <- run_dodo(tf2, workdir = wd, quiet = FALSE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_true(any(grepl("FTOOLS_NESTED_DONE", res2$lines)))
})

test_that("corpus: benjann/colrspace upstream colrspace_cscript.do (220 round-trip assertions)", {
  cdir <- file.path(repo_root(), "corpus", "projects", "colrspace-benjann", "files")
  skip_if_not(dir.exists(cdir), "colrspace-benjann corpus project not present")

  cs <- sub("\r$", "", readLines(file.path(cdir, "colrspace_cscript.do"), warn = FALSE))
  # Extract the 14x14 + 20 variant color-space round-trip certification block directly from upstream.
  start <- grep("^foreach from in CMYK1 HSL", cs)[1]
  stop_at <- grep('^mata: almostequal\\(S\\.get\\("Jab SCD"\\)', cs)[1]
  expect_true(!is.na(start) && !is.na(stop_at) && stop_at > start)

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-colrspace-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    sprintf('adopath + "%s"', cdir),
    sprintf('run "%s"', file.path(cdir, "colrspace_source.sthlp")),
    "mata:",
    "void virtuallyequal(real matrix A, real matrix B) almostequal(A, B, 1e-15)",
    "void almostequal(real matrix A, real matrix B, real scalar tol) {",
    "    assert(mreldif(A, B) <= tol)",
    "}",
    "S = ColrSpace()",
    # s2 palette RGB triples (avoids Stata's proprietary color-*.style files)
    "S.set((26,71,111 \\ 144,53,59 \\ 85,117,47 \\ 227,126,0 \\ 110,142,132 \\ 193,5,52 \\ 147,141,210 \\ 202,194,126 \\ 160,82,45 \\ 123,146,168 \\ 215,210,158 \\ 107,146,168 \\ 156,136,71 \\ 191,161,147 \\ 255,210,0))",
    "end",
    cs[start:stop_at],
    'display "COLRSPACE_220_DONE"'
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("COLRSPACE_220_DONE", res$lines)))
})
