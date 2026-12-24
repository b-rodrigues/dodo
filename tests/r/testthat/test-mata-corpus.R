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

  # test_median.do
  r_med <- run_dodo(file.path(kdir, "test_median.do"), workdir = kdir, quiet = FALSE)
  expect_identical(r_med$status, 0L, info = r_med$output)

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
    'printf("QTQ_ERR=%g\\n", max(abs(Q\' * Q - I(2))))',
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
