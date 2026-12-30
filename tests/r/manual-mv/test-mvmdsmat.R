# Stata 19 Multivariate Statistics Reference Manual — mvmdsmat
# https://www.stata.com/manuals/mvmdsmat.pdf
# Commands extracted faithfully from the manual examples (12 commands).

test_that("MV manual mvmdsmat: examples", {
  res <- run_manual_example(
    c(
      "matrix input D = ( 523 551 243 322          412    263    596    181    313    553    434    397    426 396 280 705         232    619    226    342    234     30    216    141    205 432 643        230    532    243    494    317    426    235    274    151 427       209    339    353     62     70    310    231    154    287 528    110    763    365    525    735    550    564    606 398    260    271     69    262     40     91    148 674    277    280    646    420    475    512 415    292    256    202    199     83 132    372    293    216    318 264    115     93    202 246    171    316 75    116 154 )",
      "global names Big_Bend      Corpus_Christi                     Dallas                      Del_Rio El_Paso       Enchanted_Rock                     Guadalupe_Mnt               Houston Langtry       Lost_Maples                        Padre_Island                Pedernales_Falls San_Antonio   StataCorp",
      "mdsmat D, names($names) shape(uupper)",
      "set obs 14",
      "generate pos = 3",
      "replace pos = 4 in 6",
      "replace pos = 2 in 10",
      "mdsconfig, autoaspect xnegate ynegate mlabvpos(pos) title(MDS for 14 Texas locations)",
      "mdsmat D, names($names) shape(uupper) meth(modern) init(random(512308)) nolog noplot",
      "mdsconfig, autoaspect xnegate ynegate mlabvpos(pos) title(Padre Island heads north?)",
      "mdsmat D, names($names) shape(uupper) meth(modern) init(random(512308)) nolog protect(10) noplot",
      "mdsconfig, autoaspect xnegate ynegate mlabvpos(pos) title(Padre Island is back where it belongs)"
    ),
    data = character()
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

