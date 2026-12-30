# Stata 19 Multivariate Statistics Reference Manual — mvprocrustes
# https://www.stata.com/manuals/mvprocrustes.pdf
# Commands extracted faithfully from the manual examples (9 commands).

test_that("MV manual mvprocrustes: examples", {
  res <- run_manual_example(
    c(
      "use \"speed_survey.dta\"",
      "list name lname speed_x speed_y survey_x survey_y, sep(0) noobs",
      "scatter speed_y speed_x, mlabel(name) ytitle(\"\") xtitle(\"\") yscale(off) xscale(off) ylabel(,nogrid) xlabel(,nogrid) title(Historic map of 20 towns and villages in Worcestershire) subtitle((Speed 1610)) graphregion(fcolor(gs14))",
      "scatter survey_y survey_x, mlabel(name) ytitle(\"\") xtitle(\"\") yscale(off) xscale(off) ylabel(,nogrid) xlabel(, nogrid) title(Modern map of 20 towns and villages in Worcestershire) subtitle((Landranger series of Ordnance Survey Maps)) graphregion(fcolor(gs14))",
      "procrustes (survey_x survey_y) (speed_x speed_y)",
      "procrustes (survey_x survey_y) (speed_x speed_y), norho",
      "procrustes (speed_x speed_y) (survey_x survey_y)",
      "procrustes (survey_x survey_y) (speed_x speed_y), trans(oblique)",
      "procrustes (survey_x survey_y) (speed_x speed_y), trans(unrestricted)"
    ),
    data = c("speed_survey")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

