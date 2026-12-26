# Stata 19 Base Reference Manual — truncreg
# https://www.stata.com/manuals/rtruncreg.pdf
#
#   use "laborsub.dta"
#   describe
#   summarize, sep(0)
#   truncreg whrs kl6 k618 wa we, ll(0)
#   tobit whrs kl6 k618 wa we, ll(0)

test_that("truncreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"laborsub.dta\"",
      "describe",
      "summarize, sep(0)",
      "truncreg whrs kl6 k618 wa we, ll(0)",
      "tobit whrs kl6 k618 wa we, ll(0)"
    )
    , data = c("laborsub")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "lfp\\s+250\\s+\\.6\\s+\\.4908807\\s+0\\s+1")
  expect_manual_output_match(res, "whrs\\s+250\\s+799\\.84\\s+915\\.6035\\s+0\\s+4950")
  expect_manual_output_match(res, "kl6\\s+250\\s+\\.236\\s+\\.5112234\\s+0\\s+3")
  expect_manual_output_match(res, "k618\\s+250\\s+1\\.364\\s+1\\.370774\\s+0\\s+8")
})

