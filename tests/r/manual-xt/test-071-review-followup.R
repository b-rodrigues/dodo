# Review follow-up tests for [XT] xtstreg gamma families.

r71_run_kv <- function(stata_code, data = character(), env = parent.frame()) {
  res <- run_manual_example(stata_code, data = data, env = env)
  expect_identical(res$status, 0L, info = paste("Dodo exited non-zero:\n", res$output))
  kv_lines <- grep("^KV:[^=]+=", res$lines, value = TRUE)
  kv <- list()
  for (ln in kv_lines) {
    body <- sub("^KV:", "", ln)
    eq <- regexpr("=", body, fixed = TRUE)
    k <- substr(body, 1L, eq - 1L)
    v <- trimws(substr(body, eq + 1L, nchar(body)))
    kv[[k]] <- v
  }
  list(kv = kv, output = res$output, lines = res$lines)
}

test_that("xtstreg gamma (/logs) and ggamma (/lnsigma,/kappa) fit and predict", {
  res <- r71_run_kv(
    '
use "catheter.dta", clear
quietly xtset patient
quietly stset
xtstreg age female, distribution(gamma) intpoints(7) nolog
display "KV:g_logs_ok=" !missing(_b[/logs])
display "KV:g_logs=" _b[/logs]
predict double gmean, mean
predict double gmed, median
predict double gsurv, surv
quietly summarize gmean
display "KV:g_mean_min=" r(min)
quietly summarize gmed
display "KV:g_med_min=" r(min)
quietly summarize gsurv
display "KV:g_s_min=" r(min)
display "KV:g_s_max=" r(max)

xtstreg age female, distribution(ggamma) intpoints(7) nolog
display "KV:gg_lnsigma_ok=" !missing(_b[/lnsigma])
display "KV:gg_kappa_ok=" !missing(_b[/kappa])
predict double ggmean, mean
predict double ggmed, median
predict double ggsurv, surv
quietly summarize ggmed
display "KV:gg_med_min=" r(min)
quietly summarize ggsurv
display "KV:gg_s_min=" r(min)
display "KV:gg_s_max=" r(max)
',
    data = c("catheter")
  )
  expect_equal(as.integer(res$kv$g_logs_ok), 1L)
  expect_true(is.finite(as.numeric(res$kv$g_logs)))
  expect_gt(as.numeric(res$kv$g_mean_min), 0)
  expect_gt(as.numeric(res$kv$g_med_min), 0)
  expect_gte(as.numeric(res$kv$g_s_min), 0)
  expect_lte(as.numeric(res$kv$g_s_max), 1)
  expect_equal(as.integer(res$kv$gg_lnsigma_ok), 1L)
  expect_equal(as.integer(res$kv$gg_kappa_ok), 1L)
  expect_gt(as.numeric(res$kv$gg_med_min), 0)
  expect_gte(as.numeric(res$kv$gg_s_min), 0)
  expect_lte(as.numeric(res$kv$gg_s_max), 1)
})

test_that("xtologit predict pr with one plain var assumes outcome(#1) and rejects 2..K-1 vars", {
  res <- run_manual_example(
    '
clear
set obs 90
gen id = ceil(_n / 6)
bysort id: gen t = _n
xtset id t
gen x = cos(_n * 0.8) + 0.15 * t
gen y = 1 + (x + 0.3 * sin(id) > -0.2) + (x + 0.3 * sin(id) > 0.5)

xtologit y x, intpoints(7)
predict double p_first, pr
predict double p_explicit1, pr outcome(#1)
assert reldif(p_first, p_explicit1) < 1e-12

predict double pa1 pa2 pa3, pr
assert reldif(p_first, pa1) < 1e-12

capture predict bad1 bad2, pr
assert _rc == 102
capture predict bad1 bad2 bad3 bad4, pr
assert _rc == 103
'
  )
  expect_identical(res$status, 0L, info = res$output)
})

test_that("xtreg fe absorb with nosigmau/nouitest guards un-decomposed u/e predictions", {
  res <- run_manual_example(
    '
clear
set obs 100
gen id = ceil(_n / 10)
bysort id: gen t = _n
xtset id t
gen grp = mod(_n, 4) + 1
gen x = sin(_n * 1.3) + 0.1 * t
gen y = id + 2 * grp + 1.5 * x + cos(_n * 1.7)

xtreg y x, fe absorb(grp) nosigmau
assert !missing(e(F_f))
assert missing(e(sigma_u))
predict double xb_hat, xb
capture predict u_bad, u
assert _rc == 198

xtreg y x, fe absorb(grp) nouitest
assert missing(e(F_f))
assert !missing(e(sigma_u))
'
  )
  expect_identical(res$status, 0L, info = res$output)
})
