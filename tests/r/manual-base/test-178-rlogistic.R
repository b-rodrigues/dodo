# Stata 19 Base Reference Manual — logistic
# https://www.stata.com/manuals/rlogistic.pdf
#
#   use "lbw.dta"
#   describe
#   logistic low age lwt i.race smoke ptl ht ui
#   generate age4 = age/4
#   logistic low age4 lwt i.race smoke ptl ht ui
#   logit
#   logistic, level(90)
#   logistic low age lwt i.race smoke ptl ht ui, vce(robust)
#   use "hospid1.dta", clear
#   logistic low age lwt i.race smoke ptl ht ui, vce(cluster hospid)
#   use "hospid2.dta"
#   logistic low age lwt i.race smoke ptl ht ui, vce(cluster hospid)

test_that("logistic: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lbw.dta\"",
      "describe",
      "logistic low age lwt i.race smoke ptl ht ui",
      "generate age4 = age/4",
      "logistic low age4 lwt i.race smoke ptl ht ui",
      "logit"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "age\\s+\\.9732636\\s+\\.0354759\\s+-0\\.74\\s+0\\.457\\s+\\.9061578\\s+1\\.045339")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0068217\\s+-2\\.19\\s+0\\.029\\s+\\.9716834\\s+\\.9984249")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+1\\.860737\\s+2\\.40\\s+0\\.016\\s+1\\.259736\\s+9\\.918406")
})

test_that("logistic: manual example 2 replay with level(90)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "generate age4 = age/4",
      "logistic low age4 lwt i.race smoke ptl ht ui",
      "logistic, level(90)"
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "LR\\s+chi2\\(8\\)\\s+=\\s+33\\.22")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0001")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-100\\.724\\s+Pseudo\\s+R2\\s+=\\s+0\\.1416")
  expect_manual_output_match(res, "\\[90%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "age4\\s+\\.8972675\\s+\\.1308231\\s+-0\\.74\\s+0\\.457\\s+\\.7059409\\s+1\\.140448")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0068217\\s+-2\\.19\\s+0\\.029\\s+\\.9738063\\s+\\.9962483")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+1\\.860737\\s+2\\.40\\s+0\\.016\\s+1\\.487028\\s+8\\.402379")
  expect_manual_output_match(res, "Other\\s+2\\.368079\\s+1\\.039949\\s+1\\.96\\s+0\\.050\\s+1\\.149971\\s+4\\.876471")
  expect_manual_output_match(res, "smoke\\s+2\\.517698\\s+1\\.00916\\s+2\\.30\\s+0\\.021\\s+1\\.302185\\s+4\\.867819")
  expect_manual_output_match(res, "ptl\\s+1\\.719161\\s+\\.5952579\\s+1\\.56\\s+0\\.118\\s+\\.9726876\\s+3\\.038505")
  expect_manual_output_match(res, "ht\\s+6\\.249602\\s+4\\.322408\\s+2\\.65\\s+0\\.008\\s+2\\.003487\\s+19\\.49478")
  expect_manual_output_match(res, "ui\\s+2\\.1351\\s+\\.9808153\\s+1\\.65\\s+0\\.099\\s+1\\.00291\\s+4\\.545424")
  expect_manual_output_match(res, "_cons\\s+1\\.586014\\s+1\\.910496\\s+0\\.38\\s+0\\.702\\s+\\.2186791\\s+11\\.50288")
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")
})

test_that("logistic: manual example with vce(robust)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui, vce(robust)"
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "Wald\\s+chi2\\(8\\)\\s+=\\s+29\\.02")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0003")
  expect_manual_output_match(res, "Log\\s+pseudolikelihood\\s+=\\s+-100\\.724\\s+Pseudo\\s+R2\\s+=\\s+0\\.1416")
  expect_manual_output_match(res, "age\\s+\\.9732636\\s+\\.0329376\\s+-0\\.80\\s+0\\.423\\s+\\.9108015\\s+1\\.040009")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0070209\\s+-2\\.13\\s+0\\.034\\s+\\.9712984\\s+\\.9988206")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+1\\.793616\\s+2\\.49\\s+0\\.013\\s+1\\.307504\\s+9\\.556051")
  expect_manual_output_match(res, "Other\\s+2\\.368079\\s+1\\.026563\\s+1\\.99\\s+0\\.047\\s+1\\.012512\\s+5\\.538501")
  expect_manual_output_match(res, "smoke\\s+2\\.517698\\s+\\.9736417\\s+2\\.39\\s+0\\.017\\s+1\\.179852\\s+5\\.372537")
  expect_manual_output_match(res, "ptl\\s+1\\.719161\\s+\\.7072902\\s+1\\.32\\s+0\\.188\\s+\\.7675715\\s+3\\.850476")
  expect_manual_output_match(res, "ht\\s+6\\.249602\\s+4\\.102026\\s+2\\.79\\s+0\\.005\\s+1\\.726445\\s+22\\.6231")
  expect_manual_output_match(res, "ui\\s+2\\.1351\\s+1\\.042775\\s+1\\.55\\s+0\\.120\\s+\\.8197749\\s+5\\.560858")
  expect_manual_output_match(res, "_cons\\s+1\\.586014\\s+1\\.939482\\s+0\\.38\\s+0\\.706\\s+\\.144345\\s+17\\.42658")
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")
})

test_that("logistic: manual example with vce(cluster hospid) on hospid1", {
  res <- run_manual_example(
    c(
      'use "hospid1.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui, vce(cluster hospid)"
    ),
    data = c("hospid1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "Wald\\s+chi2\\(8\\)\\s+=\\s+49\\.67")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+pseudolikelihood\\s+=\\s+-100\\.724\\s+Pseudo\\s+R2\\s+=\\s+0\\.1416")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 20 clusters in hospid\\)")
  expect_manual_output_match(res, "age\\s+\\.9732636\\s+\\.0397476\\s+-0\\.66\\s+0\\.507\\s+\\.898396\\s+1\\.05437")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0057101\\s+-2\\.61\\s+0\\.009\\s+\\.9738352\\s+\\.9962187")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+2\\.013285\\s+2\\.22\\s+0\\.027\\s+1\\.157563\\s+10\\.79386")
  expect_manual_output_match(res, "Other\\s+2\\.368079\\s+\\.8451325\\s+2\\.42\\s+0\\.016\\s+1\\.176562\\s+4\\.766257")
  expect_manual_output_match(res, "smoke\\s+2\\.517698\\s+\\.8284259\\s+2\\.81\\s+0\\.005\\s+1\\.321062\\s+4\\.79826")
  expect_manual_output_match(res, "ptl\\s+1\\.719161\\s+\\.6676221\\s+1\\.40\\s+0\\.163\\s+\\.8030814\\s+3\\.680219")
  expect_manual_output_match(res, "ht\\s+6\\.249602\\s+4\\.066275\\s+2\\.82\\s+0\\.005\\s+1\\.74591\\s+22\\.37086")
  expect_manual_output_match(res, "ui\\s+2\\.1351\\s+1\\.093144\\s+1\\.48\\s+0\\.138\\s+\\.7827337\\s+5\\.824014")
  expect_manual_output_match(res, "_cons\\s+1\\.586014\\s+1\\.661913\\s+0\\.44\\s+0\\.660\\s+\\.2034094\\s+12\\.36639")
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")
})

test_that("logistic: manual example with vce(cluster hospid) on hospid2", {
  res <- run_manual_example(
    c(
      'use "hospid2.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui, vce(cluster hospid)"
    ),
    data = c("hospid2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "Wald\\s+chi2\\(8\\)\\s+=\\s+7\\.19")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.5167")
  expect_manual_output_match(res, "Log\\s+pseudolikelihood\\s+=\\s+-100\\.724\\s+Pseudo\\s+R2\\s+=\\s+0\\.1416")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 20 clusters in hospid\\)")
  expect_manual_output_match(res, "age\\s+\\.9732636\\s+\\.0293064\\s+-0\\.90\\s+0\\.368\\s+\\.9174862\\s+1\\.032432")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0106123\\s+-1\\.41\\s+0\\.160\\s+\\.9643817\\s+1\\.005984")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+3\\.120338\\s+1\\.43\\s+0\\.153\\s+\\.6265521\\s+19\\.9418")
  expect_manual_output_match(res, "Other\\s+2\\.368079\\s+1\\.297738\\s+1\\.57\\s+0\\.116\\s+\\.8089594\\s+6\\.932114")
  expect_manual_output_match(res, "smoke\\s+2\\.517698\\s+1\\.570287\\s+1\\.48\\s+0\\.139\\s+\\.7414969\\s+8\\.548655")
  expect_manual_output_match(res, "ptl\\s+1\\.719161\\s+\\.6799153\\s+1\\.37\\s+0\\.171\\s+\\.7919045\\s+3\\.732161")
  expect_manual_output_match(res, "ht\\s+6\\.249602\\s+7\\.165454\\s+1\\.60\\s+0\\.110\\s+\\.660558\\s+59\\.12808")
  expect_manual_output_match(res, "ui\\s+2\\.1351\\s+1\\.411977\\s+1\\.15\\s+0\\.251\\s+\\.5841231\\s+7\\.804266")
  expect_manual_output_match(res, "_cons\\s+1\\.586014\\s+1\\.946253\\s+0\\.38\\s+0\\.707\\s+\\.1431423\\s+17\\.573")
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")
})

