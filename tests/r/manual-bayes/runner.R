#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(testthat)
  library(rhea)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg) > 0) {
  normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)
} else {
  normalizePath(file.path(rhea::repo_root(), "tests", "r", "manual-bayes", "runner.R"), mustWork = TRUE)
}

test_dir_path <- dirname(script_path)
results <- testthat::test_dir(
  path = test_dir_path,
  reporter = testthat::SummaryReporter$new(),
  stop_on_failure = TRUE
)
