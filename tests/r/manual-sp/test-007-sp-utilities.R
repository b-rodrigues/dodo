# Manual entries: [SP] spshape2dta, spset, spgenerate, spbalance, spcompress, spmatrix
# URLs: https://www.stata.com/manuals/spspshape2dta.pdf
#       https://www.stata.com/manuals/spspgenerate.pdf
#       https://www.stata.com/manuals/spspbalance.pdf
#       https://www.stata.com/manuals/spspcompress.pdf
#       https://www.stata.com/manuals/spspmatrix.pdf

# Helper to write a minimal valid polygon ESRI shapefile (.shp + .dbf).
write_test_shapefile <- function(stem) {
  # Two adjacent unit squares ([0,1]x[0,1] and [1,2]x[0,1]) plus one null shape.
  polys <- list(
    list(x = c(0, 1, 1, 0, 0), y = c(0, 0, 1, 1, 0)),
    list(x = c(1, 2, 2, 1, 1), y = c(0, 0, 1, 1, 0)),
    NULL
  )
  recs <- raw(0)
  for (i in seq_along(polys)) {
    p <- polys[[i]]
    if (is.null(p)) {
      content <- writeBin(0L, raw(), size = 4, endian = "little")
    } else {
      npts <- length(p$x)
      content <- c(
        writeBin(5L, raw(), size = 4, endian = "little"),
        writeBin(c(min(p$x), min(p$y), max(p$x), max(p$y)), raw(), size = 8, endian = "little"),
        writeBin(c(1L, as.integer(npts)), raw(), size = 4, endian = "little"),
        writeBin(0L, raw(), size = 4, endian = "little")
      )
      coords <- numeric(2 * npts)
      coords[seq(1, 2 * npts, 2)] <- p$x
      coords[seq(2, 2 * npts, 2)] <- p$y
      content <- c(content, writeBin(coords, raw(), size = 8, endian = "little"))
    }
    words <- as.integer(length(content) / 2L)
    hdr <- c(
      writeBin(as.integer(i), raw(), size = 4, endian = "big"),
      writeBin(words, raw(), size = 4, endian = "big")
    )
    recs <- c(recs, hdr, content)
  }
  total_words <- as.integer((100L + length(recs)) / 2L)
  shp_hdr <- raw(100)
  shp_hdr[1:4] <- writeBin(9994L, raw(), size = 4, endian = "big")
  shp_hdr[25:28] <- writeBin(total_words, raw(), size = 4, endian = "big")
  shp_hdr[29:32] <- writeBin(1000L, raw(), size = 4, endian = "little")
  shp_hdr[33:36] <- writeBin(5L, raw(), size = 4, endian = "little")
  writeBin(c(shp_hdr, recs), paste0(stem, ".shp"))

  # Minimal DBF with one numeric field VAL (width 10, dec 2).
  nrec <- length(polys)
  hdr_len <- 32L + 32L + 1L
  rec_len <- 1L + 10L
  dbf_hdr <- raw(hdr_len)
  dbf_hdr[1] <- as.raw(3L)
  dbf_hdr[5:8] <- writeBin(as.integer(nrec), raw(), size = 4, endian = "little")
  dbf_hdr[9:10] <- writeBin(as.integer(hdr_len), raw(), size = 2, endian = "little")
  dbf_hdr[11:12] <- writeBin(as.integer(rec_len), raw(), size = 2, endian = "little")
  fname <- charToRaw("VAL")
  dbf_hdr[33:(32 + length(fname))] <- fname
  dbf_hdr[44] <- charToRaw("N")
  dbf_hdr[49] <- as.raw(10L)
  dbf_hdr[50] <- as.raw(2L)
  dbf_hdr[65] <- as.raw(0x0D)
  vals <- c("     12.50", "     *****", "      3.00")
  rec_bytes <- raw(0)
  for (v in vals) {
    rec_bytes <- c(rec_bytes, as.raw(0x20), charToRaw(v))
  }
  writeBin(c(dbf_hdr, rec_bytes, as.raw(0x1A)), paste0(stem, ".dbf"))
}

test_that("spshape2dta handles null shapes, bad DBF numerics, saving(dir/stem), and preserves data on error", {
  wd <- tempfile("sp-shp-")
  dir.create(file.path(wd, "sub"), recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_test_shapefile(file.path(wd, "polys"))

  code <- '
clear
set obs 2
gen keep = _n
capture spshape2dta missing_file, clear
display "RC_MISS=" _rc
display "KEEP_N=" _N
spshape2dta polys, clear replace saving(sub/out)
use sub/out.dta, clear
local idtype : type _ID
display "ID_TYPE=" "`idtype\'"
spset
display "SHP_CHAR=" r(sp_shp_dta)
display "CX1=" %8.4f _CX[1]
display "CY1=" %8.4f _CY[1]
display "CX3_MISS=" missing(_CX[3])
display "VAL2_MISS=" missing(VAL[2])
display "VAL1=" %8.4f VAL[1]
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_MISS"), "601")
  expect_equal(manual_tag(res, "KEEP_N"), "2")
  expect_equal(manual_tag(res, "ID_TYPE"), "long")
  expect_equal(manual_tag(res, "SHP_CHAR"), "out_shp.dta")
  expect_manual_num_approx(res, "CX1", 0.5, tol = 1e-9)
  expect_manual_num_approx(res, "CY1", 0.5, tol = 1e-9)
  expect_equal(manual_tag(res, "CX3_MISS"), "1")
  expect_equal(manual_tag(res, "VAL2_MISS"), "1")
  expect_manual_num_approx(res, "VAL1", 12.5, tol = 1e-9)
})

test_that("spshape2dta keeps polygon alignment when a DBF record is soft-deleted", {
  wd <- tempfile("sp-deldbf-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_test_shapefile(file.path(wd, "delp"))
  # Mark the first DBF record as deleted (0x2A = '*') right after the 65-byte header.
  dbf_path <- file.path(wd, "delp.dbf")
  b <- readBin(dbf_path, what = "raw", n = file.info(dbf_path)$size)
  b[66] <- as.raw(0x2A)
  writeBin(b, dbf_path)

  code <- '
spshape2dta delp, clear replace
use delp.dta, clear
display "DEL_N=" _N
display "DEL_CX1=" %8.4f _CX[1]
display "DEL_VAL1_MISS=" missing(VAL[1])
display "DEL_VAL2=" %8.4f VAL[2]
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "DEL_N"), "2")
  # Polygon 2 ([1,2]x[0,1]) has centroid x=1.5 and stays paired with row 2 (VAL=*****).
  expect_manual_num_approx(res, "DEL_CX1", 1.5, tol = 1e-9)
  expect_equal(manual_tag(res, "DEL_VAL1_MISS"), "1")
  expect_manual_num_approx(res, "DEL_VAL2", 3.0, tol = 1e-9)
})

test_that("spset coordinate defaults, ID validation, and modify shpfile area centroids", {
  wd <- tempfile("sp-spset-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_test_shapefile(file.path(wd, "p"))

  code <- '
clear
set obs 3
gen id = _n
gen x = _n
gen y = _n * 2
spset id, coord(x y)
display "CS_DEF=" r(sp_coord_sys)
spset, modify coordsys(latlong)
display "CS_LL=" r(sp_coord_sys)
display "DU_LL=" r(sp_coord_sys_dunit)
spset, modify coordsys(planar)
display "DU_PL=" r(sp_coord_sys_dunit)
capture spset, modify badopt
display "RC_BADOPT=" _rc
clear
set obs 2
gen badid = 1.5
replace badid = 2.5 in 2
capture spset badid
display "RC_BADID=" _rc
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CS_DEF"), "planar")
  expect_equal(manual_tag(res, "CS_LL"), "latlong")
  expect_equal(manual_tag(res, "DU_LL"), "miles")
  expect_equal(manual_tag(res, "DU_PL"), "")
  expect_equal(manual_tag(res, "RC_BADOPT"), "198")
  expect_equal(manual_tag(res, "RC_BADID"), "459")
})

test_that("spgenerate propagates missing neighbor values and aligns panel/if subsets", {
  wd <- tempfile("sp-gen-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  # 3 units: 1-2 connected (weight 1), 3 is an island (row 3 = all zeros).
  writeLines(c(
    "3",
    "1 0 1 0",
    "2 1 0 0",
    "3 0 0 0"
  ), file.path(wd, "w3.txt"))

  df <- data.frame(
    id = c(1, 2, 3, 1, 2, 3),
    year = c(1980, 1980, 1980, 1990, 1990, 1990),
    x = c(10, 20, 30, 100, NA, 300)
  )
  haven::write_dta(df, file.path(wd, "panel.dta"))

  code <- '
use panel.dta, clear
xtset id year
spset id
spmatrix import W using w3.txt
spgenerate wx_all = W*x
spgenerate wx_90 = W*x if year == 1990
sort year id
display "WX1_80=" wx_all[1]
display "WX2_80=" wx_all[2]
display "WX3_80=" wx_all[3]
display "WX1_90_MISS=" missing(wx_all[4])
display "WX2_90=" wx_all[5]
display "WX3_90=" wx_all[6]
display "WX90_1_80_MISS=" missing(wx_90[1])
display "WX90_1_90_MISS=" missing(wx_90[4])
display "WX90_2_90=" wx_90[5]
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "WX1_80", 20, tol = 1e-12)
  expect_manual_num_approx(res, "WX2_80", 10, tol = 1e-12)
  expect_manual_num_approx(res, "WX3_80", 0, tol = 1e-12)
  expect_equal(manual_tag(res, "WX1_90_MISS"), "1")
  expect_manual_num_approx(res, "WX2_90", 100, tol = 1e-12)
  expect_manual_num_approx(res, "WX3_90", 0, tol = 1e-12)
  expect_equal(manual_tag(res, "WX90_1_80_MISS"), "1")
  expect_equal(manual_tag(res, "WX90_1_90_MISS"), "1")
  expect_manual_num_approx(res, "WX90_2_90", 100, tol = 1e-12)
})

test_that("spbalance errors r(2000) with disjoint times and balances overlapping panels", {
  wd <- tempfile("sp-bal-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  haven::write_dta(data.frame(id = c(1, 2), t = c(1, 2)), file.path(wd, "disjoint.dta"))
  haven::write_dta(data.frame(id = c(1, 1, 2, 2, 2), t = c(1, 2, 1, 2, 3)), file.path(wd, "unbal.dta"))

  code <- '
use disjoint.dta, clear
xtset id t
capture spbalance, balance
display "RC_DISJ=" _rc
use unbal.dta, clear
xtset id t
spbalance, balance
display "N_BAL=" _N
display "NDROP=" r(Ndropped)
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_DISJ"), "2000")
  expect_equal(manual_tag(res, "N_BAL"), "4")
  expect_equal(manual_tag(res, "NDROP"), "1")
})

test_that("spcompress uses relative $S_FN and drops unused shapefile IDs", {
  wd <- tempfile("sp-cmp-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_test_shapefile(file.path(wd, "p"))

  code <- '
spshape2dta p, clear replace
use p.dta, clear
keep if _ID <= 2
save p_sub.dta, replace
capture spcompress, badopt
display "RC_BADOPT=" _rc
spcompress, force
display "NDROP=" r(num_drop_ids)
display "NIDS=" r(num_ids)
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_BADOPT"), "198")
  expect_equal(manual_tag(res, "NDROP"), "1")
  expect_equal(manual_tag(res, "NIDS"), "2")
  expect_true(file.exists(file.path(wd, "p_sub_shp.dta")))
})

test_that("spmatrix row-normalized contiguity, quiet, export/import quotes, save/use, fromdata, userdefined, and Mata bridge", {
  wd <- tempfile("sp-mat-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  code <- '
use homicide1990.dta, clear
spset
quietly spmatrix create contiguity Wr, normalize(row)
spmatrix summarize Wr
display "WR_TYPE=" r(type)
display "WR_NMIN=" r(n_min)
display "WR_NMAX=" r(n_max)
clear
set obs 3
gen id = _n
gen double w1 = cond(_n == 2, 1, 0)
gen double w2 = cond(_n != 2, 1, 0)
gen double w3 = cond(_n == 2, 1, 0)
spset id
spmatrix fromdata Wfd = w1 w2 w3, normalize(spectral)
spmatrix export Wfd using "my mat.txt", replace
spmatrix import Wimp using "my mat.txt", replace
spmatrix save Wfd using "my mat.stswm", replace
spmatrix use Wuse using "my mat.stswm", replace
spmatrix summarize Wfd
display "WFD_MAX=" %12.8f r(max)
spmatrix matafromsp M ids = Wfd
mata: assert(rows(M) == 3 & cols(M) == 3 & rows(ids) == 3)
capture spmatrix create contiguity Wbad extra
display "RC_CREATE_EXTRA=" _rc
capture spmatrix matafromsp M2 ids2 = Wfd extra
display "RC_MATAFROM_EXTRA=" _rc
capture spmatrix dir extra
display "RC_DIR_EXTRA=" _rc
capture spmatrix clear extra
display "RC_CLEAR_EXTRA=" _rc
capture spmatrix note Wfd extra
display "RC_NOTE_EXTRA=" _rc
capture spmatrix copy Wfd Wcopy, badopt
display "RC_COPY_BADOPT=" _rc
spmatrix copy Wfd Wcopy
capture spmatrix copy Wfd Wcopy, replace
display "RC_COPY_REPL=" _rc
spmatrix spfrommata Wmata = M ids, normalize(none) replace
spmatrix dir
display "MAT_NAMES=" r(names)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "WR_TYPE"), "contiguity")
  expect_equal(manual_tag(res, "WR_NMIN"), "1")
  expect_equal(manual_tag(res, "WR_NMAX"), "11")
  # Path graph P_3 has spectral radius sqrt(2), so 1/sqrt(2) = 0.70710678.
  expect_manual_num_approx(res, "WFD_MAX", 1 / sqrt(2), tol = 1e-7)
  expect_equal(manual_tag(res, "RC_CREATE_EXTRA"), "198")
  expect_equal(manual_tag(res, "RC_MATAFROM_EXTRA"), "198")
  expect_equal(manual_tag(res, "RC_DIR_EXTRA"), "198")
  expect_equal(manual_tag(res, "RC_CLEAR_EXTRA"), "198")
  expect_equal(manual_tag(res, "RC_NOTE_EXTRA"), "198")
  expect_equal(manual_tag(res, "RC_COPY_BADOPT"), "198")
  expect_equal(manual_tag(res, "RC_COPY_REPL"), "0")
  expect_true(grepl("Wimp", manual_tag(res, "MAT_NAMES")))
  expect_true(grepl("Wuse", manual_tag(res, "MAT_NAMES")))
  expect_true(grepl("Wmata", manual_tag(res, "MAT_NAMES")))
})

test_that("spmatrix userdefined, validation checks, spset storage types, and spgenerate missing time", {
  wd <- tempfile("sp-val-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  writeLines(c(
    "2",
    "1 0 1",
    "1 1 0"
  ), file.path(wd, "dupid.txt"))

  df <- data.frame(
    id = c(1, 2, 1, 2, 1),
    year = c(1980, 1980, 1990, 1990, NA),
    x = c(1, 4, 2, 5, 9),
    fips = c(48201, 48202, 48201, 48202, 48201)
  )
  haven::write_dta(df, file.path(wd, "val.dta"))

  code <- '
use val.dta, clear
xtset id year
spset id
capture spmatrix import Wdup using dupid.txt
display "RC_DUPID=" _rc
capture spset id, clear
display "RC_CLR1=" _rc
capture spset, clear badopt
display "RC_CLR2=" _rc
mata:
real scalar Sdist(real rowvector a, real rowvector b) {
    return(1 / abs(a[1] - b[1]))
}
end
capture spmatrix userdefined Wbad = )Sdist(
display "RC_REVU=" _rc
spmatrix userdefined Wu = Sdist(x) if year == 1990, normalize(none)
spmatrix summarize Wu
display "WU_MAX=" %12.8f r(max)
capture spmatrix normalize Wu row
display "RC_NORM=" _rc
capture spmatrix summarize Wu extra
display "RC_SUM=" _rc
spgenerate wx_t = Wu*x
quietly summarize wx_t if missing(year)
display "WXT_N=" r(N)
clear
set obs 2
gen long _ID = _n
gen long fips = 48200 + _n
spset _ID
spset fips, modify replace
save bigid.dta, replace
use bigid.dta, clear
display "BIGID2=" _ID[2]
'
  res <- rhea::run_dodo(script = {
    f <- file.path(wd, "input.do")
    writeLines(code, f)
    f
  }, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_DUPID"), "459")
  expect_equal(manual_tag(res, "RC_CLR1"), "198")
  expect_equal(manual_tag(res, "RC_CLR2"), "198")
  expect_equal(manual_tag(res, "RC_REVU"), "198")
  expect_manual_num_approx(res, "WU_MAX", 1 / 3, tol = 1e-8)
  expect_equal(manual_tag(res, "RC_NORM"), "198")
  expect_equal(manual_tag(res, "RC_SUM"), "198")
  expect_equal(manual_tag(res, "WXT_N"), "0")
  expect_equal(manual_tag(res, "BIGID2"), "48202")
})
