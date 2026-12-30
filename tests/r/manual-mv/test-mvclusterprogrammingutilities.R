# Stata 19 Multivariate Statistics Reference Manual — mvclusterprogrammingutilities
# https://www.stata.com/manuals/mvclusterprogrammingutilities.pdf
# Commands extracted faithfully from the manual examples (48 commands).

test_that("MV manual mvclusterprogrammingutilities: examples", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "cluster k gear turn trunk mpg displ, k(6) name(grpk6L2) measure(L2) gen(g6l2)",
      "cluster k gear turn trunk mpg displ, k(7) name(grpk7L2) measure(L2) gen(g7l2)",
      "cluster kmed gear turn trunk mpg displ, k(6) name(grpk6L1) measure(L1) gen(g6l1)",
      "cluster kmed gear turn trunk mpg displ, k(7) name(grpk7L1) measure(L1) gen(g7l1)",
      "cluster dir",
      "cluster query",
      "return list",
      "local clusnames 'r(names)'",
      "foreach cname of local clusnames {\ncluster query 'cname'\nif \"'r(method)'\" == \"kmeans\" {\nlocal kmeancls 'kmeancls' 'cname'\n}\n}",
      "di \"{tab}Cluster analyses using kmeans: 'kmeancls'\"",
      "cluster set myclus, addname type(madeup) method(fake) similarity(who knows)",
      "cluster query",
      "return list",
      "cluster query myclus",
      "return list",
      "cluster set myclus, var(group mygrpvar) other(xyz some important info)",
      "cluster query myclus",
      "return list",
      "cluster delete myclus, method var(group)",
      "cluster set myclus, note(a note) note(another note) note(a third note)",
      "cluster query myclus",
      "return list",
      "cluster delete myclus, allnotes similarity",
      "cluster query myclus",
      "return list",
      "cluster delete myclus, zap",
      "cluster query",
      "return list",
      "cluster parsedistance max",
      "sreturn list",
      "cluster parsedistance Eucl",
      "sreturn list",
      "cluster parsedistance correl",
      "sreturn list",
      "cluster parsedistance jacc",
      "sreturn list",
      "use \"auto.dta\", clear",
      "cluster measures turn trunk gear in 1/10, compare(3 11) gen(z3 z11) L1",
      "format z* %8.2f",
      "list turn trunk gear z3 z11 in 1/11",
      "use \"clprogxmpl1.dta\", clear",
      "cluster measures x1-x10, compare(6/8) gen(z6 z7 z8) matching",
      "format z* %4.2f",
      "list",
      "use \"clprogxmpl2.dta\", clear",
      "cluster measures a* in 1/10, compare(11 12) gen(c1 c2) matching propcompare",
      "list"
    ),
    data = c("auto", "clprogxmpl1", "clprogxmpl2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

