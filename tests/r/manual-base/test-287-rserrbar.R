# Stata 19 Base Reference Manual — serrbar
# https://www.stata.com/manuals/rserrbar.pdf
#
#   use "assembly.dta"
#   list, sep(0) divider
#   serrbar mean std date, scale(2) title("Observed weight variation") sub("San Francisco plant, 1/8 to 1/16") yline(195) yaxis(1 2) ylab(195, axis(2)) ytitle("", axis(2))

test_that("serrbar: manual example output", {
  res <- run_manual_example(
    c(
      'use "assembly.dta", clear',
      "list, sep(0) divider",
      "serrbar mean std date, scale(2) title(\"Observed weight variation\") sub(\"San Francisco plant, 1/8 to 1/16\") yline(195) yaxis(1 2) ylab(195, axis(2)) ytitle(\"\", axis(2))",
      "graph export serrbar.svg, replace"
    )
    , data = c("assembly")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+108\\s+192\\.22\\s+3\\.94")
  expect_manual_output_match(res, "7\\.\\s+116\\s+193\\.40\\s+2\\.62")
  expect_manual_plot_saved(res, "serrbar.svg")
})

