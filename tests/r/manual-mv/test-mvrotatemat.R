# Stata 19 Multivariate Statistics Reference Manual — mvrotatemat
# https://www.stata.com/manuals/mvrotatemat.pdf
# Commands extracted faithfully from the manual examples (17 commands).

test_that("MV manual mvrotatemat: examples", {
  res <- run_manual_example(
    c(
      "matrix input L = ( 601   019   388    221 \\ 372 -025    252    132 \\ 413 -117    388    144 \\ 487 -100    254    192 \\ 691 -304 -279      035 \\ 690 -409 -200     -076 \\ 677 -409 -292      084 \\ 674 -189 -099      122 \\ 697 -454 -212     -080 \\ 476   534 -486     092 \\ 558   332 -142    -090 \\ 472   508 -139     256 \\ 602   244   028    295 \\ 423   058   015   -415 \\ 394   089   097   -362 \\ 510   095   347   -249 \\ 466   197 -004    -381 \\ 515   312   152   -147 \\ 443   089   109   -150 \\ 614 -118    126   -038 \\ 589   227   057    123 \\ 608 -107    127   -038 \\ 687 -044    138    098 \\ 651   177 -212    -017 )",
      "matrix colnames L = F1 F2 F3 F4",
      "matrix rownames L = visual     cubes      board flags      general    paragraph sentence   wordclas   wordmean add        code       dots capitals   wordrec    numbrec figrec     obj-num    num-fig fig-word   deduct     numpuzz reason     series     arith",
      "matrix L = L/1000",
      "rotatemat L, format(%6.3f)",
      "rotatemat L, quartimax format(%6.3f) norotation blanks(0.3)",
      "rotatemat L, oblimin(0.5) format(%6.3f) norotation",
      "rotatemat L, varimax",
      "matlist L*L'",
      "matlist r(AT)*r(AT)'",
      "matlist r(T)*r(T)'",
      "matlist r(T)'*r(T)",
      "rotatemat L, oblimin oblique format(%6.3f) blanks(0.3)",
      "matlist r(AT) - L * inv(r(T)')",
      "matlist r(T)' * r(T)",
      "rotatemat L, promax blanks(0.3) format(%6.3f)",
      "matlist r(T)' * r(T)"
    ),
    data = character()
  )
  expect_identical(res$status, 0L, info = res$output)
})

