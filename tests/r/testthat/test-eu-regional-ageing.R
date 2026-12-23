test_that("eu-regional-ageing-productivity-stata full master.do matches Stata 19 and MATLAB ground truth", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "eu-regional-ageing-productivity-stata", "files")
  skip_if_not(file.exists(file.path(src, "data", "REG_lf_reg.csv")), "eu-regional-ageing data not present")

  tmp <- tempfile("dodo-eu-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  file.copy(file.path(src, "data"), tmp, recursive = TRUE)
  file.copy(file.path(src, "do"), tmp, recursive = TRUE)
  file.copy(file.path(src, "benchmarks"), tmp, recursive = TRUE)

  # Run the entire upstream master.do (00 through 07, including assert `unresolved' == 0)
  res <- run_dodo(
    file.path(tmp, "do", "master.do"),
    workdir = tmp,
    quiet = FALSE,
    extra_args = c("--allow-gui-noop")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_true(grepl("Unresolved comparisons: 0", res$output, fixed = TRUE), info = res$output)
  expect_true(grepl("STATA_REPLICATION_COMPLETE", res$output, fixed = TRUE), info = res$output)

  # 1. Exact match on data_audit.csv against Stata 19 ground truth
  expect_equal(
    read.csv(file.path(tmp, "output", "data_audit.csv")),
    read.csv(file.path(src, "output", "data_audit.csv"))
  )

  # 2. Exact match on IV year coverage tables against Stata 19 ground truth
  expect_equal(
    read.csv(file.path(tmp, "output", "iv_year_coverage_emp.csv")),
    read.csv(file.path(src, "output", "iv_year_coverage_emp.csv"))
  )
  expect_equal(
    read.csv(file.path(tmp, "output", "iv_year_coverage_lf.csv")),
    read.csv(file.path(src, "output", "iv_year_coverage_lf.csv"))
  )

  # 3. Exact match on sample_comparison.csv (all 30 models, 102,572 region-year keys)
  expect_equal(
    read.csv(file.path(tmp, "output", "sample_comparison.csv")),
    read.csv(file.path(src, "output", "sample_comparison.csv"))
  )

  # 4. Exact match on comparison_summary.csv (20 exact/rounding, 2 SE correction, 8 estimator diff, 0 unresolved)
  expect_equal(
    read.csv(file.path(tmp, "output", "comparison_summary.csv")),
    read.csv(file.path(src, "output", "comparison_summary.csv"))
  )

  # 5. All 30 models in stata_results.csv match Stata 19 ground truth
  got <- read.csv(file.path(tmp, "output", "stata_results.csv"))
  ref <- read.csv(file.path(src, "output", "stata_results.csv"))
  expect_identical(nrow(got), nrow(ref))
  expect_identical(got$analysis, ref$analysis)
  expect_identical(got$ageing_definition, ref$ageing_definition)
  expect_identical(got$model, ref$model)
  expect_identical(got$variant, ref$variant)
  expect_equal(got$stata_beta, ref$stata_beta, tolerance = 1e-6)
  expect_equal(got$stata_se, ref$stata_se, tolerance = 1e-5)
  expect_equal(got$stata_t, ref$stata_t, tolerance = 1e-4)
  expect_equal(got$stata_p, ref$stata_p, tolerance = 1e-5)
  expect_equal(got$stata_n, ref$stata_n)
  expect_equal(got$stata_regions, ref$stata_regions)
  expect_equal(got$stata_years, ref$stata_years)
  expect_equal(got$model_rank, ref$model_rank)
  expect_equal(got$test_df, ref$test_df)
  expect_equal(got$r2_overall, ref$r2_overall, tolerance = 1e-6)
  expect_equal(got$adj_r2_overall, ref$adj_r2_overall, tolerance = 1e-6)
  expect_equal(got$rmse_residual, ref$rmse_residual, tolerance = 1e-6)
  expect_equal(got$first_stage_F, ref$first_stage_F, tolerance = 1e-4)
  expect_equal(got$cluster_multiplier, ref$cluster_multiplier, tolerance = 1e-6)

  # 6. All 30 models in stata_matlab_comparison.csv match Stata 19 ground truth
  cmp_got <- read.csv(file.path(tmp, "output", "stata_matlab_comparison.csv"))
  cmp_ref <- read.csv(file.path(src, "output", "stata_matlab_comparison.csv"))
  expect_identical(nrow(cmp_got), nrow(cmp_ref))
  expect_identical(cmp_got$classification, cmp_ref$classification)
  expect_identical(cmp_got$sample_match, cmp_ref$sample_match)
  expect_identical(cmp_got$beta_match, cmp_ref$beta_match)
  expect_identical(cmp_got$se_match, cmp_ref$se_match)
  expect_identical(cmp_got$p_match, cmp_ref$p_match)
  expect_identical(cmp_got$F_match, cmp_ref$F_match)
})

test_that("joinby performs pairwise Cartesian joins and supports unmatched() modes", {
  tmp <- tempfile("dodo-joinby-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  haven::write_dta(
    data.frame(id = c(1, 1, 3), uval = c("u1", "u2", "u3")),
    file.path(tmp, "using_data.dta")
  )
  haven::write_dta(
    data.frame(id = c(1, 1, 2), mval = c("m1", "m2", "m3")),
    file.path(tmp, "master_data.dta")
  )

  script <- file.path(tmp, "test_joinby.do")
  writeLines(c(
    "* Default: unmatched(none) -> inner pairwise Cartesian join",
    "use master_data.dta, clear",
    "joinby id using using_data.dta",
    "sort id mval uval",
    "save out_none.dta, replace",
    "",
    "* unmatched(both) -> keeps master-only (_merge==1) and using-only (_merge==2)",
    "use master_data.dta, clear",
    "joinby id using using_data.dta, unmatched(both)",
    "sort id mval uval",
    "save out_both.dta, replace"
  ), script)

  res <- run_dodo(script, workdir = tmp, quiet = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  none <- haven::read_dta(file.path(tmp, "out_none.dta"))
  expect_identical(nrow(none), 4L)
  expect_equal(as.numeric(none$id), c(1, 1, 1, 1))
  expect_equal(as.character(none$mval), c("m1", "m1", "m2", "m2"))
  expect_equal(as.character(none$uval), c("u1", "u2", "u1", "u2"))
  expect_false("_merge" %in% names(none))

  both <- haven::read_dta(file.path(tmp, "out_both.dta"))
  expect_identical(nrow(both), 6L)
  expect_equal(as.numeric(both$id), c(1, 1, 1, 1, 2, 3))
  expect_equal(as.numeric(both$`_merge`), c(3, 3, 3, 3, 1, 2))
})
