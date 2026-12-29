# Stata 19 Item Response Theory Reference Manual — estat greport
# https://www.stata.com/manuals/irtestatgreport.pdf
#
# Example 1: Sorting binary items on masc2.dta after irt 2pl q1-q5, group(female).

test_that("IRT manual 023 estat greport: example 1 compact report, sort, byparm, options", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "irt 2pl q1-q5, group(female)",
      'display "G1_BEGIN"',
      "estat greport",
      'display "R_NAMES=" r(names)',
      'display "G2_BEGIN"',
      "estat greport, sort(b)",
      'display "G3_BEGIN"',
      "estat greport, sort(b) byparm",
      'display "G4_BEGIN"',
      'estat greport, se style(columns) b(%9.2f) title("Group comparison")'
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)

  g1 <- manual_section(res, "G1_BEGIN", "G2_BEGIN")
  expect_manual_output_match(g1, "Parameter\\s*\\|\\s*Male\\s+Female|Parameter\\s+Male\\s+Female")
  expect_manual_row_approx(g1, "^\\s*Discrim\\s+", c(1.1879233, 1.1879233), tol = 3e-3)
  expect_manual_row_approx(g1, "^\\s*Diff\\s+", c(-0.55077963, -0.55077963), tol = 3e-3)
  expect_manual_row_approx(g1, "^\\s*mean\\(Theta\\)\\s+", c(0, -0.13482217), tol = 3e-3)
  expect_manual_row_approx(g1, "^\\s*var\\(Theta\\)\\s+", c(1, 0.6239155), tol = 5e-3)
  expect_true(grepl("Male", manual_tag(g1, "R_NAMES")) && grepl("Female", manual_tag(g1, "R_NAMES")))

  g2 <- manual_section(res, "G2_BEGIN", "G3_BEGIN")
  order_items <- c("q3", "q1", "q2", "q4", "q5")
  pos <- vapply(order_items, function(nm) {
    hits <- grep(paste0("^\\s*", nm, "\\s*$"), g2$lines)
    if (length(hits) == 0L) NA_integer_ else hits[[1]]
  }, integer(1))
  expect_true(all(!is.na(pos)) && all(diff(pos) > 0),
              info = paste("estat greport, sort(b) order wrong:", paste(pos, collapse = " "), "\n", g2$output))

  g3 <- manual_section(res, "G3_BEGIN", "G4_BEGIN")
  expect_manual_output_match(g3, "^\\s*Discrim\\s*$")
  expect_manual_output_match(g3, "^\\s*Diff\\s*$")
  expect_manual_row_approx(g3, "^\\s*q3\\s+", c(0.88287037, 0.88287037), tol = 3e-3)
  expect_manual_row_approx(g3, "^\\s*q5\\s+", c(1.1977389, 1.1977389), tol = 3e-3)

  g4 <- manual_section(res, "G4_BEGIN")
  expect_manual_output_match(g4, "Group comparison")
})
