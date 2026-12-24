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
