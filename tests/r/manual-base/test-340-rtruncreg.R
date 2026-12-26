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
  expect_manual_output_match(res, "\\(100 obs truncated\\)")
  expect_manual_output_match(res, "Truncated regression")
  expect_manual_output_match(res, "Limit: Lower =\\s*0\\s+Number of obs\\s*=\\s*150")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-1200\\.9157\\s+Prob > chi2\\s*=\\s*0\\.0395")
  expect_manual_output_match(res, "kl6\\s+-803\\.0042\\s+321\\.3614\\s+-2\\.50\\s+0\\.012")
  expect_manual_output_match(res, "k618\\s+-172\\.875\\s+88\\.72898\\s+-1\\.95\\s+0\\.051")
  expect_manual_output_match(res, "wa\\s+-8\\.821123\\s+14\\.36848\\s+-0\\.61\\s+0\\.539")
  expect_manual_output_match(res, "we\\s+16\\.52873\\s+46\\.50375\\s+0\\.36\\s+0\\.722")
  expect_manual_output_match(res, "_cons\\s+1586\\.26\\s+912\\.355\\s+1\\.74\\s+0\\.082")
  expect_manual_output_match(res, "/sigma\\s+983\\.7262\\s+94\\.44303\\s+10\\.42\\s+0\\.000")
  expect_manual_output_match(res, "Tobit regression\\s+Number of obs\\s*=\\s*250")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-1367\\.0903\\s+Pseudo R2\\s*=\\s*0\\.0084")
  expect_manual_output_match(res, "kl6\\s+-827\\.7655\\s+214\\.7521\\s+-3\\.85\\s+0\\.000")
  expect_manual_output_match(res, "var\\(e\\.whrs\\)\\s+1715859\\s+216775\\.7")
})

