# Stata 19 Multivariate Statistics Reference Manual — mvmds
# https://www.stata.com/manuals/mvmds.pdf
# Commands extracted faithfully from the manual examples (42 commands).

test_that("MV manual mvmds: examples", {
  res <- run_manual_example(
    c(
      "use \"cerealnut.dta\"",
      "describe",
      "summarize calories-K, sep(4)",
      "replace brand = subinstr(brand,\" \",\"_\",.)",
      "mds calories-K, id(brand)",
      "generate place = 3",
      "replace place = 9 if inlist(brand,\"Rice_Krispies\",\"Nut_&_Honey_Crunch\", \"Special_K\",\"Raisin_Nut_Bran\",\"Lucky_Charms\")",
      "replace place = 12 if inlist(brand,\"Mueslix_Crispy_Blend\")",
      "mdsconfig, autoaspect mlabvpos(place)",
      "mds calories-K, id(brand) std noplot",
      "generate pos = 3",
      "replace pos = 5 if inlist(brand,\"Honey_Nut_Cheerios\",\"Raisin_Nut_Bran\", \"Nutri_Grain_Almond_Raisin\")",
      "replace pos = 8 if inlist(brand,\"Oatmeal_Raisin_Crisp\")",
      "replace pos = 9 if inlist(brand,\"Corn_Pops\",\"Trix\",\"Nut_&_Honey_Crunch\", \"Rice_Krispies\",\"Wheaties_Honey_Gold\")",
      "replace pos = 12 if inlist(brand,\"Life\")",
      "mdsconfig, autoaspect mlabvpos(pos)",
      "pca calories-K, comp(2)",
      "replace pos = 11 if inlist(brand,\"All-Bran\")",
      "scoreplot, mlabel(brand) mlabvpos(pos)",
      "use \"mvstatsbooks.dta\", clear",
      "describe",
      "list, noobs",
      "mds math-mano, id(author) measure(corr) noplot",
      "generate spot = 3",
      "replace spot = 5 if inlist(author,\"Seber84\",\"Kshirsagar78\",\"Kendall75\")",
      "replace spot = 2 if author==\"MardiaKentBibby79\"",
      "replace spot = 9 if inlist(author, \"Dagnelie75\",\"Rencher02\", \"GreenCaroll76\",\"EverittDunn01\",\"CooleyLohnes62\",\"Morrison67\")",
      "mdsconfig, mlabvpos(spot) title(This plot needs no title)",
      "use \"cerealnut.dta\", clear",
      "replace brand = subinstr(brand,\" \",\"_\",.)",
      "quietly mds calories-K, id(brand) noplot",
      "mat Yclass = e(Y)",
      "mds calories-K, id(brand) meth(modern) loss(strain) trans(ident) noplot",
      "mat Ymod = e(Y)",
      "assert mreldif(Yclass, Ymod) < 1e-6",
      "mds calories-K, id(brand) method(modern) loss(stress) nolog noplot",
      "di e(ic)",
      "mat Ystress = e(Y)",
      "set seed 123456789",
      "mds calories-K, id(brand) method(modern) loss(stress) nolog protect(50)",
      "mat YstressP = e(Y)",
      "assert mreldif(Ystress, YstressP) < 2e-3"
    ),
    data = c("cerealnut", "mvstatsbooks")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

