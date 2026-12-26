# Stata 19 Data Management Reference Manual — labelbook
# https://www.stata.com/manuals/dlabelbook.pdf
#
# Example 1:
#   use "labelbook1.dta"
#   labelbook agree5 divlabor noyes
#
# Example 2:
#   use "labelbook2.dta"
#   labelbook sports, alpha

test_that("dlabelbook: manual example 1 reports agree5, divlabor, and noyes", {
  res <- run_manual_example(
    c(
      "use \"labelbook1.dta\"",
      "labelbook agree5 divlabor noyes"
    ),
    data = c("labelbook1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Value label agree5")
  expect_manual_output_match(res, "Range: \\[1,5\\]\\s+String length:\\s+\\[8,11\\]")
  expect_manual_output_match(res, "N: 5\\s+Unique at full length:\\s+yes")
  expect_manual_output_match(res, "Gaps: no\\s+Unique at length 12:\\s+yes")
  expect_manual_output_match(res, "Missing \\.\\*: 0\\s+Null string:\\s+no")
  expect_manual_output_match(res, "1\\s+-- disagree")
  expect_manual_output_match(res, "2\\s+-\\s+disagree")
  expect_manual_output_match(res, "3\\s+indifferent")
  expect_manual_output_match(res, "4\\s+\\+\\s+agree")
  expect_manual_output_match(res, "5\\s+\\+\\+\\s+agree")
  expect_manual_output_match(res, "Variables:\\s+rs056 rs057 rs058 rs059 rs060 rs061 rs062 rs063 rs064 rs065")
  expect_manual_output_match(res, "rs080 rs081")

  expect_manual_output_match(res, "Value label divlabor")
  expect_manual_output_match(res, "Range: \\[1,7\\]\\s+String length:\\s+\\[7,16\\]")
  expect_manual_output_match(res, "N: 7\\s+Unique at full length:\\s+yes")
  expect_manual_output_match(res, "Leading/trailing blanks:\\s+yes")
  expect_manual_output_match(res, "1\\s+wife only")
  expect_manual_output_match(res, "2\\s+wife >> husband")
  expect_manual_output_match(res, "3\\s+wife > husband")
  expect_manual_output_match(res, "4\\s+equally")
  expect_manual_output_match(res, "5\\s+husband > wife")
  expect_manual_output_match(res, "6\\s+husband >> wife")
  expect_manual_output_match(res, "7\\s+husband only")
  expect_manual_output_match(res, "Variables:\\s+hm01_a hm01_b hm01_c hm01_d hm01_e hn19 hn21 hn25_a")

  expect_manual_output_match(res, "Value label noyes")
  expect_manual_output_match(res, "Range: \\[1,2\\]\\s+String length:\\s+\\[2,16\\]")
  expect_manual_output_match(res, "N: 4\\s+Unique at full length:\\s+yes")
  expect_manual_output_match(res, "Missing \\.\\*: 2")
  expect_manual_output_match(res, "1\\s+no")
  expect_manual_output_match(res, "2\\s+yes")
  expect_manual_output_match(res, "\\.a\\s+not applicable")
  expect_manual_output_match(res, "\\.b\\s+ambiguous answer")
  expect_manual_output_match(res, "Variables:\\s+hb12 hd01_a hd01_b hd03 hd04_a")
})

test_that("dlabelbook: manual example 2 sorts sports labels alphabetically", {
  res <- run_manual_example(
    c(
      "use \"labelbook2.dta\"",
      "labelbook sports, alpha"
    ),
    data = c("labelbook2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Value label sports")
  expect_manual_output_match(res, "Range: \\[1,5\\]\\s+String length:\\s+\\[16,23\\]")
  expect_manual_output_match(res, "N: 4\\s+Unique at full length:\\s+yes")
  expect_manual_output_match(res, "Gaps: yes\\s+Unique at length 12:\\s+no")
  expect_manual_output_match(res, "Missing \\.\\*: 0\\s+Null string:\\s+no")
  # Alphabetical by label text: college baseball, college basketball,
  # professional baseball, professional basketball.
  expect_manual_output_match(res, "5\\s+college baseball")
  expect_manual_output_match(res, "4\\s+college basketball")
  expect_manual_output_match(res, "2\\s+professional baseball")
  expect_manual_output_match(res, "1\\s+professional basketball")
  lines <- trimws(res$lines)
  i_cb <- which(grepl("^5\\s+college baseball$", lines))
  i_cbb <- which(grepl("^4\\s+college basketball$", lines))
  i_pb <- which(grepl("^2\\s+professional baseball$", lines))
  i_pbb <- which(grepl("^1\\s+professional basketball$", lines))
  expect_length(i_cb, 1L)
  expect_length(i_cbb, 1L)
  expect_length(i_pb, 1L)
  expect_length(i_pbb, 1L)
  expect_true(i_cb < i_cbb && i_cbb < i_pb && i_pb < i_pbb)
  expect_manual_output_match(res, "Variables:\\s+active passive")
})

test_that("dlabelbook: R oracle confirms the labelbook datasets", {
  d1 <- haven::read_dta(manual_data_path("labelbook1"))
  expect_true(all(c("hm01_a", "rs056", "hb12") %in% names(d1)))
  labels_div <- attr(d1$hm01_a, "labels")
  expect_equal(unname(labels_div), 1:7)
  expect_equal(names(labels_div), c(
    "wife only", "wife >> husband", "wife > husband", "equally",
    "husband > wife", "husband >> wife", "husband only"
  ))
  labels_agree <- attr(d1$rs056, "labels")
  expect_equal(unname(labels_agree), 1:5)
  expect_equal(gsub("\\s+", " ", names(labels_agree)),
               c("-- disagree", "- disagree", "indifferent",
                 "+ agree", "++ agree"))
  labels_noyes <- attr(d1$hb12, "labels")
  expect_equal(length(labels_noyes), 4L)
  expect_equal(unname(labels_noyes[1:2]), c(1, 2))
  expect_true(all(is.na(labels_noyes[3:4])))
  expect_equal(names(labels_noyes), c("no", "yes", "not applicable",
                                      "ambiguous answer"))

  d2 <- haven::read_dta(manual_data_path("labelbook2"))
  labels_sports <- attr(d2$active, "labels")
  expect_equal(unname(labels_sports), c(1, 2, 4, 5))
  expect_equal(names(labels_sports), c(
    "professional basketball", "professional baseball",
    "college basketball", "college baseball"
  ))
})
