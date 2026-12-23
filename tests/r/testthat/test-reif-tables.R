# End-to-end test for unmodified SSC packages: regsave_tbl.ado, texsave.ado, appendfile.ado
# Ground truth: corpus/projects/reif-my-project/files/analysis/results/tables/{my_summary_stats,my_regressions}.tex

test_that("reif-my-project 4_make_tables_figures.do runs unmodified texsave/regsave_tbl/appendfile", {
  src_analysis <- file.path(repo_root(), "corpus", "projects", "reif-my-project", "files", "analysis")
  skip_if_not(dir.exists(src_analysis), "reif-my-project corpus not present")

  tmp_dir <- tempfile("reif_tables_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  file.copy(src_analysis, tmp_dir, recursive = TRUE)
  analysis_dir <- file.path(tmp_dir, "analysis")
  tables_dir <- file.path(analysis_dir, "results", "tables")
  unlink(list.files(tables_dir, pattern = "\\.tex$", full.names = TRUE))

  runner <- file.path(tmp_dir, "run_4.do")
  do_lines <- c(
    sprintf('global MyProject "%s"', analysis_dir),
    "global DisableR 1",
    sprintf('adopath ++ "%s"', file.path(analysis_dir, "scripts", "programs")),
    sprintf('adopath ++ "%s"', file.path(analysis_dir, "scripts", "libraries", "stata", "a")),
    sprintf('adopath ++ "%s"', file.path(analysis_dir, "scripts", "libraries", "stata", "r")),
    sprintf('adopath ++ "%s"', file.path(analysis_dir, "scripts", "libraries", "stata", "t")),
    sprintf('adopath ++ "%s"', file.path(analysis_dir, "scripts", "libraries", "stata", "i")),
    sprintf('do "%s"', file.path(analysis_dir, "scripts", "4_make_tables_figures.do"))
  )
  writeLines(do_lines, runner)

  res <- run_dodo(runner, analysis_dir, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L)

  sum_tex <- file.path(tables_dir, "my_summary_stats.tex")
  reg_tex <- file.path(tables_dir, "my_regressions.tex")
  expect_true(file.exists(sum_tex))
  expect_true(file.exists(reg_tex))

  sum_txt <- paste(readLines(sum_tex, warn = FALSE), collapse = "\n")
  expect_true(grepl("Price (1978 dollars)", sum_txt, fixed = TRUE))
  expect_true(grepl("6,165.257", sum_txt, fixed = TRUE))
  expect_true(grepl("3,019.459", sum_txt, fixed = TRUE))
  expect_true(grepl("21.297", sum_txt, fixed = TRUE))
  expect_true(grepl("\\end{document}", sum_txt, fixed = TRUE))

  reg_txt <- paste(readLines(reg_tex, warn = FALSE), collapse = "\n")
  expect_true(grepl("--329.255***", reg_txt, fixed = TRUE))
  expect_true(grepl("--250.367**", reg_txt, fixed = TRUE))
  expect_true(grepl("4.415***", reg_txt, fixed = TRUE))
  expect_true(grepl("5.156***", reg_txt, fixed = TRUE))
  expect_true(grepl("0.483", reg_txt, fixed = TRUE))
  expect_true(grepl("0.785", reg_txt, fixed = TRUE))
  expect_true(grepl("0.254", reg_txt, fixed = TRUE))
  expect_true(grepl("\\end{document}", reg_txt, fixed = TRUE))
})
