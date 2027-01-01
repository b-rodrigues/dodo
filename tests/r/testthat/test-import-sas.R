test_that("import sas reads haven's real SAS-generated iris.sas7bdat", {
  iris_src <- system.file("examples/iris.sas7bdat", package = "haven")
  skip_if_not(nzchar(iris_src) && file.exists(iris_src))

  workdir <- tempfile("dodo_sas_iris_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(iris_src, file.path(workdir, "iris.sas7bdat"))

  expected <- as.data.frame(haven::read_sas(iris_src))

  script <- file.path(workdir, "run.do")
  writeLines(
    c(
      'import sas using "iris.sas7bdat", clear',
      "assert r(N) == 150",
      "assert r(k) == 5",
      'save "out.dta", replace'
    ),
    script
  )
  res <- run_dodo(script, workdir)
  expect_identical(res$status, 0L, info = res$output)

  actual <- as.data.frame(haven::read_dta(file.path(workdir, "out.dta")))
  expect_identical(names(actual), names(expected))
  expect_identical(nrow(actual), nrow(expected))
  for (col in names(expected)) {
    if (is.numeric(expected[[col]])) {
      expect_equal(as.numeric(actual[[col]]), as.numeric(expected[[col]]), tolerance = 1e-12)
    } else {
      expect_identical(as.character(actual[[col]]), as.character(expected[[col]]))
    }
  }
})

test_that("import sas handles missing tags, dates, datetimes, strings, labels, namelist, if/in, case(), and clear guard", {
  workdir <- tempfile("dodo_sas_test_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  sas_file <- file.path(workdir, "sample.sas7bdat")
  df <- data.frame(
    Id = c(1, 2, 3, 4),
    Val = c(1.5, NA_real_, haven::tagged_na("A"), haven::tagged_na("Z")),
    Dt = as.Date(c("1960-01-01", "2020-06-15", NA, "2025-11-19")),
    Dtm = as.POSIXct(c("1960-01-01 00:00:00", "2020-06-15 12:30:00", NA, "2025-11-19 08:00:00"), tz = "UTC"),
    Txt = c("hello", "world  ", "", "abc"),
    stringsAsFactors = FALSE
  )
  attr(df$Val, "label") <- "Numeric with missing"
  attr(df$Txt, "label") <- "Text column"
  suppressWarnings(haven::write_sas(df, sas_file))

  script <- file.path(workdir, "run.do")
  writeLines(
    c(
      'import sas using "sample.sas7bdat", clear',
      "assert r(N) == 4",
      "assert r(k) == 5",
      "assert Val[2] == .",
      "assert Val[3] == .a",
      "assert Val[4] == .z",
      'save "full.dta", replace',
      'capture import sas using "sample.sas7bdat"',
      "assert _rc == 4",
      'import sas id txt if id >= 2 in 1/3 using "sample.sas7bdat", clear case(lower)',
      "assert r(N) == 2",
      "assert r(k) == 2",
      'save "sub.dta", replace',
      'import sas using "sample.sas7bdat", clear case(upper)',
      'save "upper.dta", replace'
    ),
    script
  )
  res <- run_dodo(script, workdir)
  expect_identical(res$status, 0L, info = res$output)

  full <- haven::read_dta(file.path(workdir, "full.dta"))
  expect_identical(names(full), c("Id", "Val", "Dt", "Dtm", "Txt"))
  expect_identical(attr(full$Val, "label"), "Numeric with missing")
  expect_identical(attr(full$Txt, "label"), "Text column")
  expect_equal(as.numeric(full$Id), df$Id)
  expect_equal(as.numeric(full$Val[1]), 1.5)
  expect_true(is.na(full$Val[2]) && is.na(haven::na_tag(full$Val[2])))
  expect_identical(haven::na_tag(full$Val[3]), "a")
  expect_identical(haven::na_tag(full$Val[4]), "z")
  expect_identical(as.character(as.Date(full$Dt)), as.character(df$Dt))
  expect_equal(as.numeric(full$Dtm), as.numeric(df$Dtm), tolerance = 1e-6)
  expect_identical(as.character(full$Txt), c("hello", "world", "", "abc"))

  sub <- haven::read_dta(file.path(workdir, "sub.dta"))
  expect_identical(names(sub), c("id", "txt"))
  expect_equal(as.numeric(sub$id), c(2, 3))
  expect_identical(as.character(sub$txt), c("world", ""))

  upper <- haven::read_dta(file.path(workdir, "upper.dta"))
  expect_identical(names(upper), c("ID", "VAL", "DT", "DTM", "TXT"))
})
