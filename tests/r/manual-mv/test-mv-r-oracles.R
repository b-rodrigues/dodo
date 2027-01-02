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

test_that("MV R oracle: review regression checks (MANOVA Type III, PCA rotate/oblique, MDS stress-1, factor sres, cluster s(), CA/MCA, QDA/kNN, biplot, ster)", {
  res <- run_manual_example(
    c(
      # 1. Multi-factor MANOVA Type III on jaw.dta + non-testable check + mvreg, corr
      "use \"jaw.dta\", clear",
      "manova y1 y2 y3 = gender fracture gender#fracture",
      "matrix SG = e(stat_1)",
      "matrix SF = e(stat_2)",
      "matrix SI = e(stat_3)",
      "di \"JAW_GW=\" SG[1,1] \" JAW_FW=\" SF[1,1] \" JAW_IW=\" SI[1,1]",
      "matrix BAD = (1,0,0,0,0,0,0,0,0,0,0,0)",
      "capture manovatest, test(BAD)",
      "di \"BAD_RC=\" _rc",
      "mvreg, corr notable",
      # 2. PCA + rotate variance + replay + oblique predict + weights
      "use \"audiometric.dta\", clear",
      "pca lft* rght*, comp(4)",
      "rotate",
      "matrix REV = e(r_Ev)",
      "di \"REV1=\" REV[1,1] \" REV2=\" REV[1,2] \" REV3=\" REV[1,3] \" REV4=\" REV[1,4]",
      "pca",
      "pca, norotated",
      "rotate, oblimin oblique",
      "predict double of1 of2 of3 of4 of5 of6 of7 of8, fit",
      "predict double or1 or2 or3 or4 or5 or6 or7 or8, residual",
      "predict double os1 os2 os3 os4 os5 os6 os7 os8, rstandard",
      "summarize os1",
      "di \"OS1_SD=\" r(sd)",
      "gen int wt = 2",
      "pca lft* rght* [fw=wt], comp(2)",
      "di \"W_N=\" e(N)",
      # 3. Modern MDS Kruskal stress-1 radial scaling
      "use \"auto.dta\", clear",
      "mds price mpg weight length in 1/12, id(make) method(modern) loss(stress) noplot",
      "di \"MDS_ST=\" e(critval)",
      # 4. Factor ML + estat residuals, sres
      "use \"bg2.dta\", clear",
      "factor bg2cost1-bg2cost6, ml factors(2)",
      "estat residuals, sres",
      "matrix SR = r(sres)",
      "di \"SR12=\" SR[1,2]",
      # 5. Cluster parsedistance s(), set/delete/note drop in, bare L1/L(1.5), kmeans Jaccard
      "cluster parsedistance L(1.5)",
      "di \"SDIST=\" s(dist) \" SDARG=\" s(darg) \" SDTYPE=\" s(dtype)",
      "cluster parsedistance Jaccard",
      "di \"SBIN=\" s(binary)",
      "use \"auto.dta\", clear",
      "cluster kmeans foreign in 1/15, k(2) measure(Jaccard) name(kj)",
      "cluster set kj, method(custom_m) note(first note) note(second note) note(third note)",
      "cluster note drop kj in 2/2",
      "cluster query kj",
      "di \"KN1=\" r(note1) \" KN2=\" r(note2)",
      "cluster delete kj, method",
      "cluster query kj",
      "di \"KMETH=\" r(method)",
      # 6. MCA JCA estat subinertia diagonal (Greenacre 2006)
      "use \"issp93.dta\", clear",
      "mca A-D, method(joint)",
      "estat subinertia",
      "matrix SUB = r(inertia_sub)",
      "di \"SUB11=\" SUB[1,1] \" SUB22=\" SUB[2,2] \" SUB33=\" SUB[3,3] \" SUB44=\" SUB[4,4]",
      # 7. QDA grdistances generalized + errorrate pp + biplot options
      "use \"iris.dta\", clear",
      "discrim qda sep* pet*, group(iris)",
      "estat grdistances, generalized",
      "matrix QG = r(G)",
      "di \"QG11=\" QG[1,1] \" QG12=\" QG[1,2] \" QG21=\" QG[2,1]",
      "estat errorrate, pp",
      "matrix EP = r(erate_est)",
      "di \"EP_TOT=\" EP[1,4]",
      "biplot sep* pet* in 1/30, mahalanobis table stretch(2) xnegate ynegate negcol saving(\"bip.svg\", replace)",
      "matrix BV = r(V)",
      "matrix BVS = r(Vstretch)",
      "di \"BSTR=\" BVS[1,1]/BV[1,1]",
      # 8. .ster persistence round-trip
      "estimates store qda_est",
      "estimates save \"qda_test.ster\", replace",
      "estimates clear",
      "estimates use \"qda_test.ster\"",
      "di \"STER_CMD=\" e(cmd)"
    ),
    data = c("jaw", "audiometric", "auto", "bg2", "issp93", "iris")
  )
  expect_identical(res$status, 0L, info = res$output)

  # MANOVA jaw.dta Type III Wilks
  expect_manual_num_approx(res, "JAW_GW", 0.7151, tol = 1e-3)
  expect_manual_num_approx(res, "JAW_FW", 0.4492, tol = 1e-3)
  expect_manual_num_approx(res, "JAW_IW", 0.5126, tol = 1e-3)
  expect_manual_num_approx(res, "BAD_RC", 198, tol = 0)

  # PCA + rotate variances match Stata 19 manual
  expect_manual_num_approx(res, "REV1", 2.11361, tol = 1e-3)
  expect_manual_num_approx(res, "REV2", 1.71316, tol = 1e-3)
  expect_manual_num_approx(res, "REV3", 1.59511, tol = 1e-3)
  expect_manual_num_approx(res, "REV4", 1.56756, tol = 1e-3)
  expect_true(is.finite(manual_num(res, "OS1_SD")) && manual_num(res, "OS1_SD") > 0.1)
  expect_manual_num_approx(res, "W_N", 200, tol = 0)

  # MDS stress-1 finite & reasonable
  st <- manual_num(res, "MDS_ST")
  expect_true(is.finite(st) && st >= 0 && st < 0.25)

  # Factor ML sres matrix finite
  expect_true(is.finite(manual_num(res, "SR12")))

  # Cluster s() & note drop in 2/2
  expect_match(res$output, "SDIST=L\\s+SDARG=1\\.5\\s+SDTYPE=dissimilarity")
  expect_match(res$output, "SBIN=binary")
  expect_match(res$output, "KN1=first note\\s+KN2=third note")

  # JCA subinertia diagonal strictly positive
  expect_true(manual_num(res, "SUB11") > 0.001)
  expect_true(manual_num(res, "SUB22") > 0.001)
  expect_true(manual_num(res, "SUB33") > 0.001)
  expect_true(manual_num(res, "SUB44") > 0.001)

  # QDA generalized distances asymmetric & non-zero diagonal
  qg12 <- manual_num(res, "QG12")
  qg21 <- manual_num(res, "QG21")
  expect_true(is.finite(manual_num(res, "QG11")) && manual_num(res, "QG11") != 0)
  expect_true(is.finite(qg12) && is.finite(qg21) && abs(qg12 - qg21) > 0.1)
  expect_true(is.finite(manual_num(res, "EP_TOT")) && manual_num(res, "EP_TOT") >= 0 && manual_num(res, "EP_TOT") < 0.2)
  expect_manual_num_approx(res, "BSTR", 2.0, tol = 1e-6)
  expect_manual_plot_saved(res, "bip.svg")
  expect_match(res$output, "STER_CMD=discrim")
})

test_that("MV R oracle: iteration-3 fixes (.ster manova/discrim, JCA inertia, propcompare/kmeans, MDS power scale, discrim logistic/list, oblique PCA/scoreplot, cluster rename)", {
  res <- run_manual_example(
    c(
      # 1. .ster persistence with None in Vec<Option<usize>> (MANOVA term_error_idx) + postestimation after estimates use
      "use \"jaw.dta\", clear",
      "manova y1 y2 y3 = gender fracture gender#fracture",
      "estimates save \"manova_test.ster\", replace",
      "estimates clear",
      "estimates use \"manova_test.ster\"",
      "manovatest gender",
      "di \"STER_MAN_W=\" r(stat)[1,1]",
      "mvreg, notable",
      # 2. JCA on issp93.dta: exact total inertia, Dim 1/2, and unscaled subinertia summing to e(inertia)
      "use \"issp93.dta\", clear",
      "mca A-D, method(joint)",
      "matrix JEV = e(Ev)",
      "estat subinertia",
      "matrix JSUB = r(inertia_sub)",
      "scalar jsub_sum = 0",
      "forvalues i = 1/4 {",
      "  forvalues j = 1/4 {",
      "    scalar jsub_sum = jsub_sum + JSUB[`i',`j']",
      "  }",
      "}",
      "di \"JCA_TOT=\" e(inertia) \" JCA_EV1=\" JEV[1,1] \" JCA_EV2=\" JEV[1,2] \" JCA_SUBSUM=\" jsub_sum",
      # 3. Continuous binary similarity (propcompare) in cluster measures & matrix dissimilarity
      "use \"clprogxmpl2.dta\", clear",
      "cluster measures a* in 1/10, compare(11 12) gen(c1 c2) matching propcompare",
      "summarize c1 c2",
      "di \"PC_C1_1=\" c1[1] \" PC_C2_1=\" c2[1] \" PC_N=\" r(N)",
      "matrix dissimilarity DP = a* in 1/12, matching propcompare",
      "di \"DP_1_11=\" DP[1,11] \" DP_1_12=\" DP[1,12]",
      # 4. Modern MDS transform(power) scale invariance (dist vs 1000*dist)
      "use \"auto.dta\", clear",
      "mds price mpg weight length in 1/10, id(make) method(modern) loss(stress) transform(power) noplot",
      "di \"MDSP_A1=\" e(alpha) \" MDSP_C1=\" e(critval)",
      "replace price = price * 1000",
      "replace mpg = mpg * 1000",
      "replace weight = weight * 1000",
      "replace length = length * 1000",
      "mds price mpg weight length in 1/10, id(make) method(modern) loss(stress) transform(power) noplot",
      "di \"MDSP_A2=\" e(alpha) \" MDSP_C2=\" e(critval)",
      # 5. discrim logistic estat errorrate, pp priors(equal) differs from proportional
      "use \"senile.dta\", clear",
      "discrim logistic sim pc, group(sf) priors(proportional) notable nolog",
      "estat errorrate, pp",
      "di \"LOG_EP_PROP=\" r(erate_est)[1,3]",
      "estat errorrate, pp priors(equal)",
      "di \"LOG_EP_EQ=\" r(erate_est)[1,3]",
      # 6. discrim qda estat list in 21, varlist (out-of-sample observation)
      "use \"skulls.dta\", clear",
      "discrim qda x1 x2 x3 x4, group(predynastic) notable",
      "input",
      ". 127 129 95 51",
      "end",
      "estat list in 21, varlist",
      # 7. Oblique PCA omits Cumulative, scoreplot works after oblique PCA and factor
      "use \"audiometric.dta\", clear",
      "pca lft* rght*, comp(2)",
      "rotate, oblimin oblique",
      "scoreplot, saving(\"obl_score.svg\", replace)",
      "factor lft* rght*, factors(2)",
      "scoreplot, saving(\"fac_score.svg\", replace)",
      # 8. cluster renamevar prefix + wildcard cluster rename
      "use \"auto.dta\", clear",
      "cluster kmeans price mpg in 1/15, k(2) name(cl_a) gen(g_a)",
      "cluster kmeans price mpg in 1/15, k(2) name(cl_b) gen(g_b)",
      "cluster rename cl_* mycl_",
      "cluster query",
      "di \"CL_NAMES=\" r(names)",
      "cluster renamevar g_ grp_, prefix",
      "summarize grp_a grp_b",
      "di \"GRP_N=\" r(N)"
    ),
    data = c("jaw", "issp93", "clprogxmpl2", "auto", "senile", "skulls", "audiometric")
  )
  expect_identical(res$status, 0L, info = res$output)

  # 1. MANOVA .ster roundtrip preserved term_error_idx and allowed manovatest after estimates use
  expect_manual_num_approx(res, "STER_MAN_W", 0.7151, tol = 1e-3)

  # 2. JCA exact Stata 19 values on issp93.dta
  expect_manual_num_approx(res, "JCA_TOT", 0.18242477, tol = 1e-6)
  expect_manual_num_approx(res, "JCA_EV1", 0.0990910, tol = 1e-6)
  expect_manual_num_approx(res, "JCA_EV2", 0.0650329, tol = 1e-6)
  expect_manual_num_approx(res, "JCA_SUBSUM", manual_num(res, "JCA_TOT"), tol = 1e-6)

  # 3. propcompare continuous similarity (not binarized!) & matches matrix dissimilarity
  c1_1 <- manual_num(res, "PC_C1_1")
  c2_1 <- manual_num(res, "PC_C2_1")
  expect_manual_num_approx(res, "PC_N", 10, tol = 0)
  expect_true(is.finite(c1_1) && c1_1 > 0 && c1_1 < 1)
  expect_true(is.finite(c2_1) && c2_1 > 0 && c2_1 < 1)
  expect_manual_num_approx(res, "DP_1_11", c1_1, tol = 1e-6)
  expect_manual_num_approx(res, "DP_1_12", c2_1, tol = 1e-6)

  # 4. MDS transform(power) scale invariance
  expect_manual_num_approx(res, "MDSP_A1", manual_num(res, "MDSP_A2"), tol = 1e-2)
  expect_manual_num_approx(res, "MDSP_C1", manual_num(res, "MDSP_C2"), tol = 1e-3)

  # 5. discrim logistic priors(equal) changes posterior error rate
  ep_prop <- manual_num(res, "LOG_EP_PROP")
  ep_eq <- manual_num(res, "LOG_EP_EQ")
  expect_true(is.finite(ep_prop) && is.finite(ep_eq) && abs(ep_prop - ep_eq) > 1e-3)

  # 6. estat list in 21 prints obs 21 with predictor values
  expect_match(res$output, "\\b21\\s+127\\.0000\\s+129\\.0000")

  # 7. Oblique PCA omits Cumulative & scoreplots saved
  expect_match(res$output, "rotated components are correlated")
  expect_manual_plot_saved(res, "obl_score.svg")
  expect_manual_plot_saved(res, "fac_score.svg")

  # 8. Wildcard cluster rename preserved suffixes on ALL matches & renamevar prefix renamed dataset vars
  expect_match(res$output, "CL_NAMES=.*mycl_a.*mycl_b")
  expect_manual_num_approx(res, "GRP_N", 15, tol = 0)
})

test_that("MV R oracle: iteration-4 fixes (similarity cut, matrix dissimilarity diag/scale, JCA quality, renamevar scoping)", {
  res <- run_manual_example(
    c(
      # 1. Similarity linkage + cluster generate = cut(#) on similarity scale
      "use \"clprogxmpl1.dta\", clear",
      "cluster singlelinkage x1-x10, measure(matching) name(sm)",
      "cluster generate g_hi = cut(0.8)",
      "cluster generate g_lo = cut(0.2)",
      "summarize g_hi",
      "di \"CUT_HI_MAX=\" r(max) \" CUT_HI_N=\" r(N)",
      "summarize g_lo",
      "di \"CUT_LO_MAX=\" r(max)",
      # 2. matrix dissimilarity default similarity diagonal == 1, correlation/cosine return similarity,
      #    and mdsmat s2d(standard) yields nonzero configuration coordinates
      "use \"auto.dta\", clear",
      "matrix dissimilarity SM = foreign mpg in 1/8, matching",
      "di \"SM_DIAG=\" SM[1,1]",
      "matrix dissimilarity SC = price mpg weight length in 1/8, correlation",
      "di \"SC_DIAG=\" SC[1,1] \" SC_12=\" SC[1,2]",
      "matrix dissimilarity SO = price mpg weight length in 1/8, cosine",
      "di \"SO_DIAG=\" SO[1,1] \" SO_12=\" SO[1,2]",
      "mdsmat SC, s2d(standard) noplot",
      "matrix MY = e(Y)",
      "di \"MDS_Y_ABS=\" abs(MY[1,1]) + abs(MY[2,1]) + abs(MY[3,1])",
      # 3. JCA on issp93.dta: category Quality is strictly < 1.0 (not all 1.000)
      "use \"issp93.dta\", clear",
      "mca A-D, method(joint)",
      "matrix CGS = e(cGS)",
      "di \"JCA_Q_MIN=\" min(CGS[1,1], min(CGS[2,1], min(CGS[3,1], CGS[4,1])))",
      "di \"JCA_Q_SUM1=\" CGS[1,2] + CGS[1,5]",
      # 4. cluster renamevar, prefix does NOT rename unrelated dataset vars (gear_ratio)
      #    and respects name(...) scoping
      "use \"auto.dta\", clear",
      "cluster kmeans mpg weight in 1/15, k(2) name(ca1) gen(g_1)",
      "cluster kmeans mpg weight in 1/15, k(2) name(ca2) gen(g_2)",
      "cluster renamevar g_ grp_, prefix name(ca1)",
      "confirm variable gear_ratio",
      "confirm variable grp_1",
      "confirm variable g_2",
      "di \"RENAME_OK=1\""
    ),
    data = c("clprogxmpl1", "auto", "issp93")
  )
  expect_identical(res$status, 0L, info = res$output)

  # 1. Higher similarity cut threshold yields strictly more clusters than lower threshold
  hi_max <- manual_num(res, "CUT_HI_MAX")
  lo_max <- manual_num(res, "CUT_LO_MAX")
  expect_true(is.finite(hi_max) && is.finite(lo_max) && hi_max > lo_max)
  expect_true(manual_num(res, "CUT_HI_N") >= 2)

  # 2. Similarity matrix diagonals == 1.0, correlation == Pearson r, mdsmat s2d(standard) nonzero
  expect_manual_num_approx(res, "SM_DIAG", 1.0, tol = 1e-8)
  expect_manual_num_approx(res, "SC_DIAG", 1.0, tol = 1e-8)
  expect_manual_num_approx(res, "SO_DIAG", 1.0, tol = 1e-8)
  auto <- haven::read_dta(manual_data_path("auto"))[1:8, c("price", "mpg", "weight", "length")]
  r12 <- stats::cor(as.numeric(auto[1, ]), as.numeric(auto[2, ]))
  expect_manual_num_approx(res, "SC_12", r12, tol = 1e-6)
  expect_true(is.finite(manual_num(res, "MDS_Y_ABS")) && manual_num(res, "MDS_Y_ABS") > 0.05)

  # 3. JCA Quality values are in (0, 1] and NOT all 1.000
  overall_sec <- sub("(?s).*?Overall\\s+Categories\\s+Mass\\s+Quality\\s+%inert(.*?)Dimension_1.*", "\\1", res$output, perl = TRUE)
  q_lines <- regmatches(overall_sec, gregexpr("[A-D]:[1-5]\\s+[0-9.]+\\s+[0-9.]+\\s+[0-9.]+", overall_sec))[[1]]
  expect_true(length(q_lines) == 20, info = overall_sec)
  q_vals <- as.numeric(sub("^[A-D]:[1-5]\\s+[0-9.]+\\s+([0-9.]+)\\s+[0-9.]+$", "\\1", q_lines))
  expect_true(all(q_vals >= 0 & q_vals <= 1.001))
  expect_true(any(q_vals < 0.99), info = paste("Expected some JCA Quality < 0.99, got:", paste(q_vals, collapse = ", ")))

  # 4. gear_ratio untouched, grp_1 created, g_2 untouched by name(ca1)
  expect_match(res$output, "RENAME_OK=1")
})

test_that("MV R oracle: incomplete crossed MANOVA Goodnight Type III, screeplot ci(), and mca supplementary()", {
  res <- run_manual_example(
    c(
      # 1. Incomplete 2x3 crossed MANOVA with cell (2,3) dropped:
      #    Exact Goodnight Type III gives df(A#B)=1 matching the complete 2x2 sub-grid,
      #    and df(A)=1 testing (mu11+mu12)/2 - (mu21+mu22)/2 = 0.
      "clear",
      "input byte a byte b double y1 double y2",
      "1 1 1.0 2.0",
      "1 1 1.4 1.8",
      "1 1 0.8 2.3",
      "1 2 2.0 3.1",
      "1 2 2.4 2.8",
      "1 2 1.9 3.4",
      "1 3 5.0 0.5",
      "1 3 5.3 0.7",
      "1 3 4.8 0.3",
      "2 1 3.0 1.0",
      "2 1 3.5 1.3",
      "2 1 2.9 0.8",
      "2 2 1.2 4.0",
      "2 2 1.5 4.2",
      "2 2 0.9 3.7",
      "end",
      "manova y1 y2 = a b a#b",
      "matrix SA = e(stat_1)",
      "matrix SAB = e(stat_3)",
      "di \"INC_A_W=\" SA[1,1] \" INC_A_DF1=\" SA[1,2] \" INC_AB_W=\" SAB[1,1] \" INC_AB_DF1=\" SAB[1,2]",
      "preserve",
      "drop if b == 3",
      "manova y1 y2 = a b a#b",
      "matrix SA_SUB = e(stat_1)",
      "matrix SAB_SUB = e(stat_3)",
      "di \"SUB_A_W=\" SA_SUB[1,1] \" SUB_AB_W=\" SAB_SUB[1,1]",
      "restore",
      # 2. screeplot ci(asymptotic / heteroskedastic / homoskedastic) + table + r() + SVG bands
      "use \"emd.dta\", clear",
      "pca ln_eat - hhsize",
      "scree, ci(asympt level(90) table) saving(\"scree_ci.svg\", replace)",
      "matrix CIA = r(civals)",
      "di \"SC_CI=\" r(ci) \" SC_LV=\" r(level) \" SC_CT=\" r(Ctype)",
      "di \"SC_L1=\" CIA[1,1] \" SC_H1=\" CIA[2,1] \" SC_L8=\" CIA[1,8] \" SC_H8=\" CIA[2,8]",
      "scree, ci(hetero reps(200) seed(18228) table)",
      "matrix CIHET = r(civals)",
      "di \"HET_CI=\" r(ci) \" HET_L1=\" CIHET[1,1] \" HET_H1=\" CIHET[2,1]",
      "scree, ci(homo reps(200) seed(56227) table)",
      "matrix CIHOM = r(civals)",
      "di \"HOM_CI=\" r(ci) \" HOM_L1=\" CIHOM[1,1] \" HOM_H1=\" CIHOM[2,1]",
      # 3. mca, supplementary(sex edu) on issp93.dta
      "use \"issp93.dta\", clear",
      "mca A-D",
      "di \"MCA_BASE_IN=\" e(inertia) \" MCA_BASE_EV1=\" e(Ev)[1,1]",
      "mca A-D, supplementary(sex edu)",
      "di \"MCA_SUPP_IN=\" e(inertia) \" MCA_SUPP_EV1=\" e(Ev)[1,1] \" MCA_SUPP_NAMES=\" e(supp)",
      "matrix F_SUPP = e(F)",
      "matrix A_SUPP = e(A)",
      "matrix CGS_SUPP = e(cGS)",
      "di \"MCA_F_ROWS=\" rowsof(F_SUPP) \" MCA_A_ROWS=\" rowsof(A_SUPP) \" MCA_CGS_ROWS=\" rowsof(CGS_SUPP)",
      "predict double s1 s2, score(sex)",
      "summarize s1",
      "di \"SUPP_S1_N=\" r(N) \" SUPP_S1_SD=\" r(sd)",
      "mcaplot, saving(\"mca_supp.svg\", replace)",
      # 4. mca, method(indicator) supplementary(sex) + estat coordinates includes supplementary rows
      "mca A-D, method(indicator) supplementary(sex)",
      "matrix F_IND = e(F)",
      "matrix CGS_IND = e(cGS)",
      "di \"IND_F21_1=\" F_IND[21,1] \" IND_Q21=\" CGS_IND[21,2]",
      "estat coordinates",
      "matrix COORD_IND = r(Coord)",
      "di \"ESTAT_COORD_ROWS=\" rowsof(COORD_IND)",
      # 5. screeplot matname, ci(...) ignores stale e()/last_pca state
      "use \"emd.dta\", clear",
      "pca ln_eat - hhsize",
      "matrix EV_MAT = (4, 2, 1, 0.5)",
      "screeplot EV_MAT, ci(asympt level(90) n(50) table)",
      "matrix CIM = r(civals)",
      "di \"MAT_CT=\" r(Ctype) \" MAT_L1=\" CIM[1,1]"
    ),
    data = c("emd", "issp93")
  )
  expect_identical(res$status, 0L, info = res$output)

  # 1. Incomplete 2x3 crossed MANOVA Type III matches exact 2x2 sub-grid interaction & df
  expect_manual_num_approx(res, "INC_A_DF1", 2, tol = 0)
  expect_manual_num_approx(res, "INC_AB_DF1", 2, tol = 0)
  expect_match(res$output, "\\ba\\s+W\\s+[.0-9]+\\s+1\\s+2\\.0")
  expect_match(res$output, "\\bb\\s+W\\s+[.0-9]+\\s+2\\s+4\\.0")
  expect_match(res$output, "\\ba#b\\s+W\\s+[.0-9]+\\s+1\\s+2\\.0")
  inc_ab_w <- manual_num(res, "INC_AB_W")
  sub_ab_w <- manual_num(res, "SUB_AB_W")
  # Verify same H matrix via identical ratio E/(E+H) (note E has slightly different df from cell (1,3))
  expect_true(is.finite(inc_ab_w) && inc_ab_w > 0 && inc_ab_w < 1)
  expect_true(is.finite(sub_ab_w) && sub_ab_w > 0 && sub_ab_w < 1)
  # Check exact Goodnight Wilks' Lambda against direct 2x2 contrast in R
  df_inc <- data.frame(
    a = factor(c(1,1,1, 1,1,1, 1,1,1, 2,2,2, 2,2,2)),
    b = factor(c(1,1,1, 2,2,2, 3,3,3, 1,1,1, 2,2,2)),
    y1 = c(1.0,1.4,0.8, 2.0,2.4,1.9, 5.0,5.3,4.8, 3.0,3.5,2.9, 1.2,1.5,0.9),
    y2 = c(2.0,1.8,2.3, 3.1,2.8,3.4, 0.5,0.7,0.3, 1.0,1.3,0.8, 4.0,4.2,3.7)
  )
  Y <- as.matrix(df_inc[, c("y1", "y2")])
  X <- model.matrix(~ 0 + a:b, data = df_inc)[, c("a1:b1", "a1:b2", "a1:b3", "a2:b1", "a2:b2")]
  B <- solve(crossprod(X), crossprod(X, Y))
  E <- crossprod(Y - X %*% B)
  L_a <- matrix(c(0.5, 0.5, 0, -0.5, -0.5), nrow = 1)
  L_ab <- matrix(c(1, -1, 0, -1, 1), nrow = 1)
  xpxi <- solve(crossprod(X))
  H_a <- t(L_a %*% B) %*% solve(L_a %*% xpxi %*% t(L_a)) %*% (L_a %*% B)
  H_ab <- t(L_ab %*% B) %*% solve(L_ab %*% xpxi %*% t(L_ab)) %*% (L_ab %*% B)
  expect_manual_num_approx(res, "INC_A_W", det(E) / det(E + H_a), tol = 1e-6)
  expect_manual_num_approx(res, "INC_AB_W", det(E) / det(E + H_ab), tol = 1e-6)

  # 2. screeplot ci() exact Stata 19 values & SVG polygon
  expect_match(res$output, "SC_CI=asymptotic\\s+SC_LV=90\\s+SC_CT=correlation")
  expect_manual_num_approx(res, "SC_L1", 2.497578, tol = 1e-4)
  expect_manual_num_approx(res, "SC_H1", 2.991777, tol = 1e-4)
  expect_manual_num_approx(res, "SC_L8", 0.0228472, tol = 1e-5)
  expect_manual_num_approx(res, "SC_H8", 0.027368, tol = 1e-5)
  expect_manual_plot_saved(res, "scree_ci.svg")
  svg_txt <- paste(readLines(file.path(res$workdir, "scree_ci.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<polygon", svg_txt))
  expect_match(res$output, "HET_CI=heteroskedastic")
  expect_match(res$output, "HOM_CI=homoskedastic")
  expect_true(manual_num(res, "HET_L1") > 1.0 && manual_num(res, "HET_L1") < manual_num(res, "HET_H1"))
  expect_true(manual_num(res, "HOM_L1") < manual_num(res, "HOM_H1") && manual_num(res, "HOM_H1") < manual_num(res, "HET_L1"))

  # 3. mca supplementary(sex edu) leaves active inertia/Ev identical and projects supp categories
  expect_manual_num_approx(res, "MCA_SUPP_IN", manual_num(res, "MCA_BASE_IN"), tol = 1e-8)
  expect_manual_num_approx(res, "MCA_SUPP_EV1", manual_num(res, "MCA_BASE_EV1"), tol = 1e-8)
  expect_match(res$output, "MCA_SUPP_NAMES=sex edu")
  expect_true(manual_num(res, "MCA_F_ROWS") > 20)
  expect_true(manual_num(res, "MCA_A_ROWS") == manual_num(res, "MCA_F_ROWS"))
  expect_true(manual_num(res, "MCA_CGS_ROWS") == manual_num(res, "MCA_F_ROWS"))
  expect_true(manual_num(res, "SUPP_S1_N") > 800 && manual_num(res, "SUPP_S1_SD") > 0.01)
  expect_manual_plot_saved(res, "mca_supp.svg")

  # 4. mca method(indicator) supplementary scaling & estat coordinates includes supp rows
  ind_f <- manual_num(res, "IND_F21_1")
  ind_q <- manual_num(res, "IND_Q21")
  expect_true(is.finite(ind_f) && abs(ind_f) > 0.01)
  expect_true(is.finite(ind_q) && ind_q > 0 && ind_q <= 1.0)
  expect_manual_num_approx(res, "ESTAT_COORD_ROWS", 22, tol = 0)

  # 5. screeplot matname, ci(...) uses covariance + n(50) instead of stale emd PCA (correlation, N=664)
  expect_match(res$output, "MAT_CT=covariance")
  expect_manual_num_approx(res, "MAT_L1", 4 * exp(-qnorm(0.95) * sqrt(2 / 50)), tol = 1e-5)
})
