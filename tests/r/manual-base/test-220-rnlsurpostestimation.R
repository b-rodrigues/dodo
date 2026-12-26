# Stata 19 Base Reference Manual — nlsurpostestimation
# https://www.stata.com/manuals/rnlsurpostestimation.pdf
#
# Example 1:
#   use "mfgcost.dta"
#   nlsur (s_k = {bk} + {dkk}*ln(pk/pm) + {dkl}*ln(pl/pm) + {dke}*ln(pe/pm))
#         (s_l = {bl} + {dkl}*ln(pk/pm) + {dll}*ln(pl/pm) + {dle}*ln(pe/pm))
#         (s_e = {be} + {dke}*ln(pk/pm) + {dle}*ln(pl/pm) + {dee}*ln(pe/pm)),
#         ifgnls
#   summarize s_k
#   scalar kmean = r(mean)
#   nlcom (([dkk]_cons + kmean*(kmean-1)) / kmean)

test_that("nlsurpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "mfgcost.dta", clear',
      "nlsur (s_k = {bk} + {dkk}*ln(pk/pm) + {dkl}*ln(pl/pm) + {dke}*ln(pe/pm)) (s_l = {bl} + {dkl}*ln(pk/pm) + {dll}*ln(pl/pm) + {dle}*ln(pe/pm)) (s_e = {be} + {dke}*ln(pk/pm) + {dle}*ln(pl/pm) + {dee}*ln(pe/pm)), ifgnls",
      "summarize s_k",
      "scalar kmean = r(mean)",
      "nlcom (([dkk]_cons + kmean*(kmean-1)) / kmean)"
    ),
    data = c("mfgcost")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "s_k\\s+25\\s+\\.053488\\s+\\.0044795\\s+\\.04602\\s+\\.06185")
  expect_manual_output_match(res, "_nl_1\\s+-\\.3952986\\s+\\.1083535\\s+-3\\.65\\s+0\\.000\\s+-\\.6076676\\s+-\\.1829295")
})
