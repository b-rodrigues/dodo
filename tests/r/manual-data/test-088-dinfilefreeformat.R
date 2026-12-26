# Stata 19 Data Management Reference Manual — infile (free format)
# https://www.stata.com/manuals/dinfilefreeformat.pdf
#
# Example 1: Reading free-format data (highway.raw)
#   infile acc_rate spdlimit acc_pts using highway
# Example 2: Reading comma-separated data (same command)
# Example 3: Specifying variable types
# Example 4: Reading string variables (myfile.raw)
# Technical notes: value labels (persons.raw) and automatic (geog.raw)
# Example 5: Skipping variables
# Example 6: Skipping observations with if and in

highway_raw <- c("4.58 55 4.6", "2.86 60 4.4", "1.61 . 2.2", "3.02 60", "4.7")
comma_raw <- c("4.58,55 4.6", "2.86, 60,4.4", "1.61,,2.2", "3.02,60", "4.7")
myfile_raw <- c("\"Sherri Holliday\" 25 1", "Branton 32 1", "\"Bill Ross\" 27,0")
persons_raw <- c("\"Arthur Doyle\" Male 22", "\"Mary Hope\" Female 37",
                 "\"Guy Fawkes\" Male 48", "\"Carrie House\" Female 25")
geog_raw <- c("\"NE\" 31.23 87.78", "'NCntrl' 29.52 98.92",
              "South 29.62 114.69", "West 28.28 218.92",
              "NE 17.50 44.33", "NCntrl 22.51 55.21")

test_that("dinfilefreeformat: manual example 1 reads spanning free-format rows", {
  res <- run_manual_example(
    c("infile acc_rate spdlimit acc_pts using highway", "list"),
    files = list("highway.raw" = highway_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+4\\.6")
  expect_manual_output_match(res, "2\\.\\s+2\\.86\\s+60\\s+4\\.4")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2")
  expect_manual_output_match(res, "4\\.\\s+3\\.02\\s+60\\s+4\\.7")
})

test_that("dinfilefreeformat: manual example 2 reads comma-separated data", {
  res <- run_manual_example(
    c("infile acc_rate spdlimit acc_pts using highway", "list"),
    files = list("highway.raw" = comma_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2")
  expect_manual_output_match(res, "4\\.\\s+3\\.02\\s+60\\s+4\\.7")
})

test_that("dinfilefreeformat: manual example 3 sets variable types", {
  res <- run_manual_example(
    c(
      "infile acc_rate int spdlimit acc_pts using highway, clear",
      "describe",
      "infile double(acc_rate spdlimit acc_pts) using highway, clear",
      "describe",
      "infile double(v1-v3) using highway, clear",
      "describe"
    ),
    files = list("highway.raw" = highway_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "acc_rate\\s+float")
  expect_manual_output_match(res, "spdlimit\\s+int")
  expect_manual_output_match(res, "acc_pts\\s+float")
  expect_manual_output_match(res, "v1\\s+double")
  expect_manual_output_match(res, "v2\\s+double")
  expect_manual_output_match(res, "v3\\s+double")
})

test_that("dinfilefreeformat: manual example 4 reads string variables", {
  res <- run_manual_example(
    c(
      "infile str20 name age sex using myfile, clear",
      "describe",
      "list"
    ),
    files = list("myfile.raw" = myfile_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(3 observations read\\)")
  expect_manual_output_match(res, "name\\s+str20")
  expect_manual_output_match(res, "age\\s+float")
  expect_manual_output_match(res, "sex\\s+float")
  expect_manual_output_match(res, "1\\.\\s+Sherri Holliday\\s+25\\s+1")
  expect_manual_output_match(res, "2\\.\\s+Branton\\s+32\\s+1")
  expect_manual_output_match(res, "3\\.\\s+Bill Ross\\s+27\\s+0")
})

test_that("dinfilefreeformat: technical note encodes value labels from text", {
  res <- run_manual_example(
    c(
      "label define sexfmt 0 \"Male\" 1 \"Female\"",
      "infile str16 name sex:sexfmt age using persons",
      "list",
      "list, nolabel"
    ),
    files = list("persons.raw" = persons_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+Arthur Doyle\\s+Male\\s+22")
  expect_manual_output_match(res, "2\\.\\s+Mary Hope\\s+Female\\s+37")
  expect_manual_output_match(res, "3\\.\\s+Guy Fawkes\\s+Male\\s+48")
  expect_manual_output_match(res, "4\\.\\s+Carrie House\\s+Female\\s+25")
  expect_manual_output_match(res, "1\\.\\s+Arthur Doyle\\s+0\\s+22")
  expect_manual_output_match(res, "4\\.\\s+Carrie House\\s+1\\s+25")
})

test_that("dinfilefreeformat: technical note automatic creates region labels", {
  res <- run_manual_example(
    c(
      "infile byte region:regfmt var1 var2 using geog, automatic clear",
      "list, sep(0)",
      "label list regfmt"
    ),
    files = list("geog.raw" = geog_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(6 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+NE\\s+31\\.23\\s+87\\.78")
  expect_manual_output_match(res, "2\\.\\s+NCntrl\\s+29\\.52\\s+98\\.92")
  expect_manual_output_match(res, "3\\.\\s+South\\s+29\\.62\\s+114\\.69")
  expect_manual_output_match(res, "4\\.\\s+West\\s+28\\.28\\s+218\\.92")
  expect_manual_output_match(res, "5\\.\\s+NE\\s+17\\.5\\s+44\\.33")
  expect_manual_output_match(res, "6\\.\\s+NCntrl\\s+22\\.51\\s+55\\.21")
  expect_manual_output_match(res, "regfmt:")
  expect_manual_output_match(res, "1\\s+NE")
  expect_manual_output_match(res, "2\\s+NCntrl")
  expect_manual_output_match(res, "3\\s+South")
  expect_manual_output_match(res, "4\\s+West")
})

test_that("dinfilefreeformat: manual example 5 skips variables", {
  res <- run_manual_example(
    c(
      "infile acc_rate spdlimit _skip using highway",
      "list",
      "infile acc_rate _skip acc_pts using highway, clear",
      "list",
      "infile acc_rate _skip(2) using highway, clear",
      "list"
    ),
    files = list("highway.raw" = highway_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "acc_rate\\s+spdlimit")
  expect_manual_output_match(res, "acc_rate\\s+acc_pts")
  expect_manual_output_match(res, "acc_rate\\s*$")
  expect_manual_output_match(res, "4\\.\\s+3\\.02")
})

test_that("dinfilefreeformat: manual example 6 subsets observations", {
  res <- run_manual_example(
    c(
      "infile acc_rate spdlimit acc_pts if acc_rate>3 using highway, clear",
      "list",
      "infile acc_rate spdlimit acc_pts in 2/4 using highway, clear",
      "list"
    ),
    files = list("highway.raw" = highway_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(2 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+4\\.6")
  expect_manual_output_match(res, "2\\.\\s+3\\.02\\s+60\\s+4\\.7")
  expect_manual_output_match(res, "\\(3 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+2\\.86\\s+60\\s+4\\.4")
  expect_manual_output_match(res, "3\\.\\s+3\\.02\\s+60\\s+4\\.7")
})

test_that("dinfilefreeformat: R oracle checks the highway and persons fixtures", {
  tokens <- scan(text = paste(highway_raw, collapse = " "), what = character(),
                 quiet = TRUE)
  nums <- as.numeric(ifelse(tokens == ".", NA_character_, tokens))
  hw <- as.data.frame(matrix(nums, ncol = 3, byrow = TRUE))
  names(hw) <- c("acc_rate", "spdlimit", "acc_pts")
  expect_equal(nrow(hw), 4L)
  expect_equal(hw$acc_rate, c(4.58, 2.86, 1.61, 3.02))
  expect_true(is.na(hw$spdlimit[3]))
  expect_equal(hw$acc_pts, c(4.6, 4.4, 2.2, 4.7))

  per <- read.table(text = persons_raw, header = FALSE, stringsAsFactors = FALSE,
                    col.names = c("name", "sex", "age"))
  expect_equal(per$name, c("Arthur Doyle", "Mary Hope", "Guy Fawkes", "Carrie House"))
  expect_equal(per$sex, c("Male", "Female", "Male", "Female"))
  expect_equal(per$age, c(22, 37, 48, 25))
})
