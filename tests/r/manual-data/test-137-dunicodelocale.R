# Stata 19 Data Management Reference Manual — unicode locale
# https://www.stata.com/manuals/dunicodelocale.pdf
#
# Example:
#   display c(locale_icudflt)
#
# Remarks example:
#   ustrupper("istanbul")
#   set locale functions tr
#   ustrupper("istanbul")   returns İSTANBUL with a dot over the capital I

test_that("dunicodelocale: manual example displays the ICU default locale", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(c(
    "display \"LOCALE=\" c(locale_icudflt)",
    "display ustrupper(\"istanbul\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(nzchar(manual_tag(res, "LOCALE")))
  expect_manual_output_match(res, "ISTANBUL|İSTANBUL|İSTANBUL")
})

test_that("dunicodelocale: manual Turkish locale uppercases i with a dot", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(c(
    "set locale functions tr",
    "display \"TR=\" ustrupper(\"istanbul\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(grepl(paste0("I", intToUtf8(0x307), "STANBUL"),
                    manual_tag(res, "TR"), fixed = TRUE) ||
                grepl(paste0(intToUtf8(0x130), "STANBUL"),
                      manual_tag(res, "TR"), fixed = TRUE))
})

test_that("dunicodelocale: manual example rejects invalid locale language codes", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example("set locale functions klingon")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "klingon")
})
