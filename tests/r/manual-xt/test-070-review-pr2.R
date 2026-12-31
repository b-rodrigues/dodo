# PR-2 regression tests for [XT] linear, IV, and frontier commands.

pr2_run_kv <- function(stata_code, env = parent.frame()) {
  res <- run_manual_example(stata_code, env = env)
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

test_that("pr2: xtreg absorb F_f, nosigmau replay, rhotype, and TS varlists", {
  res <- pr2_run_kv(
    '
clear
set obs 200
gen id = ceil(_n / 20)
bysort id: gen t = _n
xtset id t
gen x = sin(_n * 1.3) + 0.1 * t
gen y = id + 1.2 * x + cos(_n * 1.7)
gen grp = mod(id, 5) + 1

xtreg y L.x, fe
display "KV:ts_rc=" _rc
xtreg y x, fe absorb(grp)
display "KV:ff=" e(F_f)

xtreg y x, fe nosigmau
display "KV:sigmiss=" missing(e(sigma_u))
display "KV:rhomiss=" missing(e(rho))
xtreg
display "KV:replay=1"

capture noisily xtregar y x, fe rhotype(theil)
display "KV:theil_rc=" _rc
capture noisily xtregar y x, fe rhotype(nagar)
display "KV:nagar_rc=" _rc
capture noisily xtregar y x, fe rhotype(bogus)
display "KV:bogus_rc=" _rc
'
  )
  expect_equal(as.integer(res$kv$ts_rc), 0L)
  expect_true(is.finite(as.numeric(res$kv$ff)) && as.numeric(res$kv$ff) > 0)
  expect_equal(as.integer(res$kv$sigmiss), 1L)
  expect_equal(as.integer(res$kv$rhomiss), 1L)
  expect_false(grepl("^\\s*sigma_u\\s", res$output, perl = TRUE))
  expect_false(grepl("^\\s*rho\\s+[0-9]", res$output, perl = TRUE))
  expect_equal(as.integer(res$kv$theil_rc), 0L)
  expect_equal(as.integer(res$kv$nagar_rc), 0L)
  expect_equal(as.integer(res$kv$bogus_rc), 198L)
})

test_that("pr2: dkraay lag selection variants", {
  res <- pr2_run_kv(
    '
clear
set obs 200
gen id = ceil(_n / 20)
bysort id: gen t = _n
xtset id t
gen x = sin(_n * 1.3) + 0.1 * t
gen y = id + 1.2 * x + cos(_n * 1.7)

xtreg y L.x, fe vce(dkraay bartlett opt)
display "KV:lag_opt=" e(hac_lag)
xtreg y L.x, fe vce(dkraay bartlett)
display "KV:lag_full=" e(hac_lag)
xtreg y L.x, fe vce(dkraay bartlett 2)
display "KV:lag_two=" e(hac_lag)
xtreg y L.x, fe vce(dkraay opt)
display "KV:lag_optonly=" e(hac_lag)
'
  )
  expect_gt(as.numeric(res$kv$lag_opt), 0)
  expect_lt(as.numeric(res$kv$lag_opt), 17)
  expect_equal(as.integer(res$kv$lag_full), 17L)
  expect_equal(as.integer(res$kv$lag_two), 2L)
  expect_gt(as.numeric(res$kv$lag_optonly), 0)
})

test_that("pr2: xtivreg fd noconstant, xtfrontier cost te/replay/noconstant, tvd error", {
  res <- pr2_run_kv(
    '
clear
set obs 200
gen id = ceil(_n / 20)
bysort id: gen t = _n
xtset id t
gen x = sin(_n * 1.3) + 0.1 * t
gen z = cos(id) + 0.2 * x
gen w = 0.7 * x + 0.5 * sin(id) + 0.1 * t
gen y = id + 1.2 * x + 0.4 * w + cos(_n * 1.7)

xtivreg y (w = z), fd noconstant
display "KV:fd_dfm=" e(df_m)

xtfrontier y x, cost
predict te, te
quietly summarize te
display "KV:te_min=" r(min)
xtfrontier
display "KV:front_replay=1"
xtfrontier y x, noconstant
display "KV:front_nc_rc=" _rc

xtset id
capture noisily xtfrontier y x, tvd
display "KV:tvd_rc=" _rc
'
  )
  expect_equal(as.integer(res$kv$fd_dfm), 1L)
  expect_gt(as.numeric(res$kv$te_min), 1.0)
  expect_equal(as.integer(res$kv$front_replay), 1L)
  expect_equal(as.integer(res$kv$front_nc_rc), 0L)
  expect_equal(as.integer(res$kv$tvd_rc), 459L)
})
