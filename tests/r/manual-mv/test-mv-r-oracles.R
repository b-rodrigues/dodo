# Live R oracle & SVG verification suite for Stata 19 [MV] commands.
# Cross-checks Dodo numerical results directly against base R + stats + MASS
# and verifies headless SVG output and r(301) guards.

test_that("MV R oracle: PCA, rotation identities, and testparm", {
  res <- run_manual_example(
    c(
      "use \"audiometric.dta\", clear",
      "pca lft* rght*, comp(2) vce(normal)",
      "matrix Ev = e(Ev)",
      "matrix L = e(L)",
      "di \"EV1=\" Ev[1,1] \" EV2=\" Ev[1,2] \" L11=\" L[1,1]",
      "predict double pc1 pc2, score",
      "summarize pc1 pc2",
      "di \"PC1_SD=\" r(sd)",
      "testparm lft* rght*, equal eq(Comp1)",
      "di \"TP_CHI2=\" r(chi2) \" TP_P=\" r(p)",
      "rotatemat L, varimax",
      "matrix D_orth = r(AT) - L * r(T)",
      "di \"ORTH_ERR=\" abs(D_orth[1,1]) + abs(D_orth[4,2]) + abs(D_orth[8,1])",
      "rotatemat L, oblimin oblique",
      "matrix D_obl = r(AT) - L * inv(r(T)')",
      "di \"OBL_ERR=\" abs(D_obl[1,1]) + abs(D_obl[4,2]) + abs(D_obl[8,1])",
      "screeplot, saving(\"scree.svg\", replace)",
      "loadingplot, saving(\"load.svg\", replace)",
      "scoreplot, saving(\"score.svg\", replace)"
    ),
    data = c("audiometric")
  )
  expect_identical(res$status, 0L, info = res$output)

  d <- haven::read_dta(manual_data_path("audiometric"))
  vars <- d[, c("lft500", "lft1000", "lft2000", "lft4000", "rght500", "rght1000", "rght2000", "rght4000")]
  pr <- stats::prcomp(vars, center = TRUE, scale. = TRUE)
  expect_manual_num_approx(res, "EV1", pr$sdev[1]^2, tol = 1e-4)
  expect_manual_num_approx(res, "EV2", pr$sdev[2]^2, tol = 1e-4)
  # Stata unit-norm PCA scores have variance lambda_k, not 1.
  expect_manual_num_approx(res, "TP_CHI2", 7.56, tol = 0.02)
  expect_manual_num_approx(res, "TP_P", 0.3729, tol = 0.002)
  expect_manual_num_approx(res, "ORTH_ERR", 0.0, tol = 1e-8)
  expect_manual_num_approx(res, "OBL_ERR", 0.0, tol = 1e-8)
  expect_manual_plot_saved(res, "scree.svg")
  expect_manual_plot_saved(res, "load.svg")
  expect_manual_plot_saved(res, "score.svg")
  expect_manual_plots_distinct(res, c("scree.svg", "load.svg", "score.svg"))
})

test_that("MV R oracle: factor (pf/ml), canon, MANOVA, and mvtest", {
  res <- run_manual_example(
    c(
      "use \"bg2.dta\", clear",
      "factor bg2cost1-bg2cost6",
      "matrix Fev = e(Ev)",
      "di \"PF_EV1=\" Fev[1,1] \" PF_EV2=\" Fev[1,2] \" PF_EV3=\" Fev[1,3]",
      "use \"auto.dta\", clear",
      "canon (price weight length) (mpg headroom)",
      "estat loadings",
      "matrix CL22 = r(canload22)",
      "di \"CC1=\" e(cancorr)[1,1] \" CL22_11=\" CL22[1,1]",
      "use \"rootstock.dta\", clear",
      "manova y1 y2 y3 y4 = rootstock",
      "mvreg",
      "manovatest rootstock",
      "di \"MAN_W=\" r(stat)[1,1] \" MAN_F=\" r(stat)[1,4]",
      "lincom [y1]2.rootstock - [y1]3.rootstock",
      "di \"LC_B=\" r(estimate) \" LC_SE=\" r(se)",
      "use \"iris.dta\", clear",
      "mvtest normality sep* pet* if iris==1, stats(all)",
      "di \"HZ=\" r(hz) \" HZ_P=\" r(p_hz) \" DH=\" r(chi2_dh) \" DH_P=\" r(p_dh)",
      "use \"genderpsych.dta\", clear",
      "mvtest correlations y1-y4, by(gender)",
      "di \"JEN=\" r(chi2) \" JEN_P=\" r(p_chi2)"
    ),
    data = c("bg2", "auto", "rootstock", "iris", "genderpsych")
  )
  expect_identical(res$status, 0L, info = res$output)

  # Stata 19 bg2 pf eigenvalues
  expect_manual_num_approx(res, "PF_EV1", 0.85389, tol = 1e-4)
  expect_manual_num_approx(res, "PF_EV2", 0.54107, tol = 1e-4)
  expect_manual_num_approx(res, "PF_EV3", 0.02321, tol = 1e-4)

  # R cancor oracle
  auto <- haven::read_dta(manual_data_path("auto"))
  cc <- stats::cancor(auto[, c("price", "weight", "length")], auto[, c("mpg", "headroom")])
  expect_manual_num_approx(res, "CC1", cc$cor[1], tol = 1e-4)
  expect_true(is.finite(manual_num(res, "CL22_11")) && abs(abs(manual_num(res, "CL22_11")) - 0.9766) < 1e-3)

  # R manova oracle on rootstock
  rs <- haven::read_dta(manual_data_path("rootstock"))
  m <- stats::manova(cbind(y1, y2, y3, y4) ~ factor(rootstock), data = rs)
  sw <- summary(m, test = "Wilks")$stats
  expect_manual_num_approx(res, "MAN_W", sw[1, "Wilks"], tol = 1e-3)
  expect_manual_num_approx(res, "MAN_F", sw[1, "approx F"], tol = 1e-2)
  expect_manual_num_approx(res, "LC_B", 0.05, tol = 1e-4)

  # Stata 19 mvtest normality & Jennrich
  expect_manual_num_approx(res, "HZ", 0.9488453, tol = 1e-4)
  expect_manual_num_approx(res, "HZ_P", 0.0999, tol = 1e-3)
  expect_manual_num_approx(res, "DH", 24.414, tol = 0.02)
  expect_manual_num_approx(res, "JEN", 5.01, tol = 0.02)
})

test_that("MV R oracle: MCA/JCA, MDS, cluster stop, discrim, and SVG guards", {
  res <- run_manual_example(
    c(
      "capture screeplot",
      "di \"EMPTY_SCREE_RC=\" _rc",
      "use \"issp93.dta\", clear",
      "mca A B",
      "di \"MCA_IN=\" e(inertia) \" MCA_EV1=\" e(Ev)[1,1] \" MCA_EV2=\" e(Ev)[1,2]",
      "mca A-D, method(joint) norm(principal)",
      "predict double rsc1 rsc2",
      "summarize rsc1",
      "di \"RSC1_SD=\" r(sd)",
      "use \"auto.dta\", clear",
      "mds price mpg weight length in 1/15, id(make) noplot",
      "matrix Yc = e(Y)",
      "di \"Y11=\" Yc[1,1]",
      "mds price mpg weight length in 1/15, id(make) method(modern) noplot",
      "di \"MOD_IC=\" e(ic) \" MOD_CRIT=\" e(critval)",
      "mdsconfig, saving(\"mds.svg\", replace)",
      "mdsshepard, saving(\"shep.svg\", replace)",
      "cluster wardslinkage price mpg weight in 1/15, name(cw)",
      "cluster stop cw, rule(calinski) groups(2/4)",
      "di \"CH2=\" r(calinski_2) \" CH3=\" r(calinski_3) \" CH4=\" r(calinski_4)",
      "cluster dendrogram cw, cutnumber(3) saving(\"dend.svg\", replace)",
      "use \"iris.dta\", clear",
      "discrim lda sep* pet*, group(iris) notable",
      "estat anova",
      "matrix AS = r(anova_stats)",
      "di \"F_SL=\" AS[1,2] \" F_SW=\" AS[2,2] \" F_PL=\" AS[3,2]",
      "candisc sep* pet*, group(iris)",
      "matrix CE = e(Ev)",
      "di \"CAN_EV1=\" CE[1,1] \" CAN_EV2=\" CE[1,2]"
    ),
    data = c("issp93", "auto", "iris")
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "EMPTY_SCREE_RC", 301, tol = 0)
  expect_manual_num_approx(res, "MCA_IN", 0.23775345, tol = 1e-5)
  expect_manual_num_approx(res, "MCA_EV1", 0.1686131, tol = 1e-5)
  expect_manual_num_approx(res, "MCA_EV2", 0.0586785, tol = 1e-5)
  expect_true(is.finite(manual_num(res, "RSC1_SD")) && manual_num(res, "RSC1_SD") > 0.1)

  # MDS e(Y) & modern SMACOF
  auto <- haven::read_dta(manual_data_path("auto"))[1:15, c("price", "mpg", "weight", "length")]
  cm <- stats::cmdscale(stats::dist(auto), k = 2)
  expect_true(is.finite(manual_num(res, "Y11")) && abs(abs(manual_num(res, "Y11")) - abs(cm[1, 1])) < 1e-2)
  expect_true(manual_num(res, "MOD_IC") >= 1)
  expect_manual_plot_saved(res, "mds.svg")
  expect_manual_plot_saved(res, "shep.svg")
  expect_manual_plot_saved(res, "dend.svg")
  expect_manual_plots_distinct(res, c("mds.svg", "shep.svg", "dend.svg"))

  # R hclust(ward.D2) Calinski-Harabasz oracle
  X <- as.matrix(auto[, c("price", "mpg", "weight")])
  hc <- stats::hclust(stats::dist(X), method = "ward.D2")
  for (k in 2:4) {
    g <- stats::cutree(hc, k)
    tss <- sum(scale(X, scale = FALSE)^2)
    wss <- sum(sapply(1:k, function(i) {
      s <- X[g == i, , drop = FALSE]
      if (nrow(s) <= 1) 0 else sum(scale(s, scale = FALSE)^2)
    }))
    ch <- ((tss - wss) / (k - 1)) / (wss / (nrow(X) - k))
    expect_manual_num_approx(res, paste0("CH", k), ch, tol = 1e-2)
  }

  # R aov oracle on Fisher iris
  ir <- haven::read_dta(manual_data_path("iris"))
  expect_manual_num_approx(res, "F_SL", summary(stats::aov(seplen ~ factor(iris), data = ir))[[1]][1, "F value"], tol = 1e-2)
  expect_manual_num_approx(res, "F_SW", summary(stats::aov(sepwid ~ factor(iris), data = ir))[[1]][1, "F value"], tol = 1e-2)
  expect_manual_num_approx(res, "F_PL", summary(stats::aov(petlen ~ factor(iris), data = ir))[[1]][1, "F value"], tol = 1e-2)
  expect_manual_num_approx(res, "CAN_EV1", 32.191929, tol = 1e-3)
  expect_manual_num_approx(res, "CAN_EV2", 0.285391, tol = 1e-3)
})
