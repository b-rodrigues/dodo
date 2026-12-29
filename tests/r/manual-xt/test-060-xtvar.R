# Manual reference: Stata 19 [XT] xtvar
# Official PDF: https://www.stata.com/manuals/xtxtvar.pdf
#
# Panel-data vector autoregressive (VAR) models estimated via GMM (default:
# two-step, FOD transform, vce(wcrobust) Windmeijer correction, winitial(xt)).
# Key options: lags(#) (default 1), fodeviation | fd, minldep(#) (default 1),
# maxldep(#) (default all; predetermined vars use # + 1 lags), collapse,
# exogenous(), endogenous(), predetermined(), vce(wcrobust|robust|bootstrap|
# jackknife), winitial(xt|identity), onestep.
# Moment conditions count (balanced, no extra covariates):
#   uncollapsed: (K^2 / 2) * (T - p - 1) * (T + p - 2)
#   maxldep(l):  K^2 * l * (T - p - 1)
#   collapsed:   K^2 * (T - p)
# Postestimation covered in Examples 4, 6-10: xtvarsoc, varwle, vargranger,
# varstable, irf create, irf graph, irf cgraph.

test_that("[XT] xtvar Example 1: xtdescribe and baseline 1-lag panel VAR", {
  code <- '
use "swedishgov.dta", clear
display "===XTDESC==="
xtdescribe
display "===EX1==="
xtvar expenditure revenues grants
display "E_CMD=" e(cmd)
display "E_N=" e(N)
display "E_NG=" e(N_g)
display "E_NCLUST=" e(N_clust)
display "E_GMIN=" e(g_min)
display "E_GAVG=" e(g_avg)
display "E_GMAX=" e(g_max)
display "E_K=" e(k)
display "E_KEQ=" e(k_eq)
display "E_LAGS=" e(lags)
display "E_NZC=" e(n_zc)
display "E_J=" e(J)
display "E_DFJ=" e(df_J)
display "E_PJ=" e(p_J)
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))

  xd <- manual_section(res, "===XTDESC===", "===EX1===")
  expect_manual_output_match(xd, "idcode:\\s*114,\\s*115,\\s*\\.\\.\\.,\\s*2584\\s+n\\s*=\\s*265\\b")
  expect_manual_output_match(xd, "year:\\s*1979,\\s*1980,\\s*\\.\\.\\.,\\s*1987\\s+T\\s*=\\s*9\\b")
  expect_manual_output_match(xd, "Delta\\(year\\)\\s*=\\s*1 year")
  expect_manual_output_match(xd, "Span\\(year\\)\\s*=\\s*9 periods")
  expect_manual_output_match(xd, "\\b265\\s+100\\.00\\s+100\\.00\\s+111111111\\b")

  ex1 <- manual_section(res, "===EX1===", "===END===")
  expect_manual_output_match(ex1, "Panel-data vector autoregression")
  expect_manual_output_match(ex1, "Number of obs\\s*=\\s*1,855\\b")
  expect_manual_output_match(ex1, "Group variable:\\s*idcode\\b")
  expect_manual_output_match(ex1, "Number of groups\\s*=\\s*265\\b")
  expect_manual_output_match(ex1, "Time variable:\\s*year\\b")
  expect_manual_output_match(ex1, "min\\s*=\\s*7\\b")
  expect_manual_output_match(ex1, "avg\\s*=\\s*7\\.0\\b")
  expect_manual_output_match(ex1, "max\\s*=\\s*7\\b")
  expect_manual_output_match(ex1, "Number of moment conditions\\s*=\\s*252\\b")
  expect_manual_output_match(ex1, "Fixed-effects transform:\\s*FOD\\b")
  expect_manual_output_match(ex1, "Two-step results")
  expect_manual_output_match(ex1, "WC robust")

  l1_pat <- "^\\s*L1\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  ex1_rows <- list(
    c(0.2839341, 0.06484, 4.38, 0.000, 0.1568501, 0.4110182),
    c(-0.0451041, 0.0622281, -0.72, 0.469, -0.167069, 0.0768607),
    c(-1.68128, 0.2770326, -6.07, 0.000, -2.224254, -1.138307),
    c(0.2568554, 0.0781264, 3.29, 0.001, 0.1037304, 0.4099804),
    c(0.0598285, 0.0709236, 0.84, 0.399, -0.0791791, 0.1988361),
    c(-2.24419, 0.2805223, -8.00, 0.000, -2.794003, -1.694376),
    c(0.0164546, 0.0165141, 1.00, 0.319, -0.0159124, 0.0488215),
    c(-0.0404274, 0.0143271, -2.82, 0.005, -0.068508, -0.0123468),
    c(0.3179538, 0.0506388, 6.28, 0.000, 0.2187037, 0.4172039)
  )
  for (i in seq_along(ex1_rows)) {
    expect_manual_row_approx(ex1, l1_pat, ex1_rows[[i]], tol = 1e-3, occurrence = i, label = paste0("ex1 L1 #", i))
  }
  expect_manual_output_match(ex1, "Hansen's test of overid\\. restrictions:\\s*chi2\\(243\\)\\s*=\\s*264\\.16\\s+Prob > chi2\\s*=\\s*0\\.168")
  expect_manual_output_match(ex1, "GMM-type instruments:\\s*L\\(2/\\.\\)\\.\\(expenditures revenues grants\\)")

  expect_equal(manual_tag(ex1, "E_CMD"), "xtvar")
  expect_manual_num_approx(ex1, "E_N", 1855, tol = 0)
  expect_manual_num_approx(ex1, "E_NG", 265, tol = 0)
  expect_manual_num_approx(ex1, "E_NCLUST", 265, tol = 0)
  expect_manual_num_approx(ex1, "E_GMIN", 7, tol = 0)
  expect_manual_num_approx(ex1, "E_GAVG", 7, tol = 1e-6)
  expect_manual_num_approx(ex1, "E_GMAX", 7, tol = 0)
  expect_manual_num_approx(ex1, "E_K", 9, tol = 0)
  expect_manual_num_approx(ex1, "E_KEQ", 3, tol = 0)
  expect_manual_num_approx(ex1, "E_LAGS", 1, tol = 0)
  expect_manual_num_approx(ex1, "E_NZC", 84, tol = 0)
  expect_manual_num_approx(ex1, "E_J", 264.16, tol = 1e-2)
  expect_manual_num_approx(ex1, "E_DFJ", 243, tol = 0)
  expect_manual_num_approx(ex1, "E_PJ", 0.168, tol = 1e-3)
})

test_that("[XT] xtvar Example 2: lags(2) maxldep(2) and lags(4) maxldep(2)", {
  code <- '
use "swedishgov.dta", clear
display "===EX2A==="
xtvar expenditures revenues grants, lags(2) maxldep(2)
display "E_N=" e(N)
display "E_K=" e(k)
display "E_KEQ=" e(k_eq)
display "E_LAGS=" e(lags)
display "E_MAXLDEP=" e(maxldep)
display "E_NZC=" e(n_zc)
display "E_J=" e(J)
display "E_DFJ=" e(df_J)
display "E_PJ=" e(p_J)
display "===EX2B==="
xtvar expenditures revenues grants, lags(4) maxldep(2)
display "E_N=" e(N)
display "E_K=" e(k)
display "E_KEQ=" e(k_eq)
display "E_LAGS=" e(lags)
display "E_MAXLDEP=" e(maxldep)
display "E_NZC=" e(n_zc)
display "E_J=" e(J)
display "E_DFJ=" e(df_J)
display "E_PJ=" e(p_J)
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))

  l1_pat <- "^\\s*L1\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  l2_pat <- "^\\s*L2\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  l3_pat <- "^\\s*L3\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  l4_pat <- "^\\s*L4\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"

  ex2a <- manual_section(res, "===EX2A===", "===EX2B===")
  expect_manual_output_match(ex2a, "Number of obs\\s*=\\s*1,590\\b")
  expect_manual_output_match(ex2a, "Number of groups\\s*=\\s*265\\b")
  expect_manual_output_match(ex2a, "min\\s*=\\s*6\\b")
  expect_manual_output_match(ex2a, "avg\\s*=\\s*6\\.0\\b")
  expect_manual_output_match(ex2a, "max\\s*=\\s*6\\b")
  expect_manual_output_match(ex2a, "Number of moment conditions\\s*=\\s*108\\b")
  ex2a_l1 <- list(
    c(0.1956019, 0.1147648, 1.70, 0.088, -0.0293329, 0.4205367),
    c(-0.163357, 0.1162282, -1.41, 0.160, -0.39116, 0.0644459),
    c(-4.08135, 0.6900914, -5.91, 0.000, -5.433904, -2.728796),
    c(0.1709229, 0.1220747, 1.40, 0.161, -0.0683391, 0.4101848),
    c(-0.092228, 0.1237745, -0.75, 0.456, -0.3348216, 0.1503656),
    c(-4.7028, 0.6957627, -6.76, 0.000, -6.06647, -3.33913),
    c(0.0162825, 0.018789, 0.87, 0.386, -0.0205433, 0.0531083),
    c(-0.0281669, 0.0177173, -1.59, 0.112, -0.0628921, 0.0065583),
    c(0.2331196, 0.0762458, 3.06, 0.002, 0.0836807, 0.3825586)
  )
  ex2a_l2 <- list(
    c(0.0017664, 0.100328, 0.02, 0.986, -0.1948728, 0.1984056),
    c(-0.3363544, 0.1003698, -3.35, 0.001, -0.5330756, -0.1396332),
    c(-1.883438, 0.2732505, -6.89, 0.000, -2.418999, -1.347877),
    c(0.0525276, 0.1051278, 0.50, 0.617, -0.1535191, 0.2585742),
    c(-0.32843, 0.0984127, -3.34, 0.001, -0.5213154, -0.1355446),
    c(-2.054873, 0.2618687, -7.85, 0.000, -2.568126, -1.54162),
    c(0.0180168, 0.0164781, 1.09, 0.274, -0.0142796, 0.0503132),
    c(-0.0162105, 0.0161942, -1.00, 0.317, -0.0479506, 0.0155296),
    c(0.1016583, 0.0487391, 2.09, 0.037, 0.0061315, 0.1971852)
  )
  for (i in seq_along(ex2a_l1)) {
    expect_manual_row_approx(ex2a, l1_pat, ex2a_l1[[i]], tol = 1e-3, occurrence = i, label = paste0("ex2a L1 #", i))
    expect_manual_row_approx(ex2a, l2_pat, ex2a_l2[[i]], tol = 1e-3, occurrence = i, label = paste0("ex2a L2 #", i))
  }
  expect_manual_output_match(ex2a, "Hansen's test of overid\\. restrictions:\\s*chi2\\(90\\)\\s*=\\s*228\\.48\\s+Prob > chi2\\s*=\\s*0\\.000")
  expect_manual_output_match(ex2a, "GMM-type instruments:\\s*L\\(2/3\\)\\.\\(expenditures revenues grants\\)")
  expect_manual_num_approx(ex2a, "E_N", 1590, tol = 0)
  expect_manual_num_approx(ex2a, "E_K", 18, tol = 0)
  expect_manual_num_approx(ex2a, "E_KEQ", 3, tol = 0)
  expect_manual_num_approx(ex2a, "E_LAGS", 2, tol = 0)
  expect_manual_num_approx(ex2a, "E_MAXLDEP", 2, tol = 0)
  expect_manual_num_approx(ex2a, "E_NZC", 36, tol = 0)
  expect_manual_num_approx(ex2a, "E_J", 228.48, tol = 1e-2)
  expect_manual_num_approx(ex2a, "E_DFJ", 90, tol = 0)
  expect_manual_num_approx(ex2a, "E_PJ", 0.000, tol = 1e-3)

  ex2b <- manual_section(res, "===EX2B===", "===END===")
  expect_manual_output_match(ex2b, "Number of obs\\s*=\\s*1,060\\b")
  expect_manual_output_match(ex2b, "Number of groups\\s*=\\s*265\\b")
  expect_manual_output_match(ex2b, "min\\s*=\\s*4\\b")
  expect_manual_output_match(ex2b, "avg\\s*=\\s*4\\.0\\b")
  expect_manual_output_match(ex2b, "max\\s*=\\s*4\\b")
  expect_manual_output_match(ex2b, "Number of moment conditions\\s*=\\s*72\\b")
  ex2b_l1 <- list(
    c(0.3043156, 0.2596238, 1.17, 0.241, -0.2045376, 0.8131689),
    c(-0.2788411, 0.2972961, -0.94, 0.348, -0.8615308, 0.3038486),
    c(1.012279, 0.9715139, 1.04, 0.297, -0.891853, 2.916412),
    c(0.5287675, 0.2030516, 2.60, 0.009, 0.1307937, 0.9267412),
    c(-0.4533828, 0.2293747, -1.98, 0.048, -0.902949, -0.0038167),
    c(0.0457337, 0.7650976, 0.06, 0.952, -1.45383, 1.545298),
    c(-0.0747673, 0.0932016, -0.80, 0.422, -0.2574391, 0.1079044),
    c(0.0551585, 0.1044118, 0.53, 0.597, -0.1494848, 0.2598018),
    c(-0.2410357, 0.2761211, -0.87, 0.383, -0.7822232, 0.3001517)
  )
  ex2b_l2 <- list(
    c(0.176059, 0.2198797, 0.80, 0.423, -0.2548973, 0.6070153),
    c(-0.2349415, 0.2596951, -0.90, 0.366, -0.7439345, 0.2740515),
    c(0.3069275, 0.4503541, 0.68, 0.496, -0.5757503, 1.189605),
    c(0.3753373, 0.1738501, 2.16, 0.031, 0.0345973, 0.7160773),
    c(-0.4150536, 0.207767, -2.00, 0.046, -0.8222694, -0.0078378),
    c(-0.1807682, 0.3181763, -0.57, 0.570, -0.8043823, 0.442846),
    c(-0.039655, 0.0806699, -0.49, 0.623, -0.1977651, 0.118455),
    c(0.0471306, 0.0934546, 0.50, 0.614, -0.1360369, 0.2302982),
    c(-0.0788769, 0.141957, -0.56, 0.578, -0.3571075, 0.1993537)
  )
  ex2b_l3 <- list(
    c(0.0807466, 0.2439179, 0.33, 0.741, -0.3973237, 0.558817),
    c(-0.2040393, 0.2356327, -0.87, 0.387, -0.6658708, 0.2577923),
    c(1.000217, 0.5569212, 1.80, 0.072, -0.0913287, 2.091762),
    c(0.2828897, 0.1838684, 1.54, 0.124, -0.0774858, 0.6432651),
    c(-0.4150709, 0.1865944, -2.22, 0.026, -0.7807891, -0.0493527),
    c(0.5877744, 0.5370399, 1.09, 0.274, -0.4648045, 1.640353),
    c(-0.1083643, 0.0865062, -1.25, 0.210, -0.2779134, 0.0611848),
    c(0.1051582, 0.0851519, 1.23, 0.217, -0.0617365, 0.2720529),
    c(0.2370528, 0.2222193, 1.07, 0.286, -0.1984889, 0.6725946)
  )
  ex2b_l4 <- list(
    c(0.362827, 0.4003709, 0.91, 0.365, -0.4218855, 1.147539),
    c(-0.5232187, 0.3816921, -1.37, 0.170, -1.271321, 0.224884),
    c(0.077072, 1.548516, 0.05, 0.960, -2.957963, 3.112107),
    c(0.693354, 0.3521214, 1.97, 0.049, 0.0032087, 1.383499),
    c(-0.7522478, 0.3355086, -2.24, 0.025, -1.409833, -0.0946629),
    c(-0.5295232, 1.330482, -0.40, 0.691, -3.137221, 2.078174),
    c(-0.0165543, 0.1265477, -0.13, 0.896, -0.2645833, 0.2314747),
    c(-0.0509242, 0.1199238, -0.42, 0.671, -0.2859705, 0.184122),
    c(0.2673538, 0.4635082, 0.58, 0.564, -0.6411055, 1.175813)
  )
  for (i in seq_along(ex2b_l1)) {
    expect_manual_row_approx(ex2b, l1_pat, ex2b_l1[[i]], tol = 1e-3, occurrence = i, label = paste0("ex2b L1 #", i))
    expect_manual_row_approx(ex2b, l2_pat, ex2b_l2[[i]], tol = 1e-3, occurrence = i, label = paste0("ex2b L2 #", i))
    expect_manual_row_approx(ex2b, l3_pat, ex2b_l3[[i]], tol = 1e-3, occurrence = i, label = paste0("ex2b L3 #", i))
    expect_manual_row_approx(ex2b, l4_pat, ex2b_l4[[i]], tol = 1e-3, occurrence = i, label = paste0("ex2b L4 #", i))
  }
  expect_manual_output_match(ex2b, "Hansen's test of overid\\. restrictions:\\s*chi2\\(36\\)\\s*=\\s*38\\.80\\s+Prob > chi2\\s*=\\s*0\\.345")
  expect_manual_output_match(ex2b, "GMM-type instruments:\\s*L\\(2/3\\)\\.\\(expenditures revenues grants\\)")
  expect_manual_num_approx(ex2b, "E_N", 1060, tol = 0)
  expect_manual_num_approx(ex2b, "E_K", 36, tol = 0)
  expect_manual_num_approx(ex2b, "E_KEQ", 3, tol = 0)
  expect_manual_num_approx(ex2b, "E_LAGS", 4, tol = 0)
  expect_manual_num_approx(ex2b, "E_MAXLDEP", 2, tol = 0)
  expect_manual_num_approx(ex2b, "E_NZC", 24, tol = 0)
  expect_manual_num_approx(ex2b, "E_J", 38.80, tol = 1e-2)
  expect_manual_num_approx(ex2b, "E_DFJ", 36, tol = 0)
  expect_manual_num_approx(ex2b, "E_PJ", 0.345, tol = 1e-3)
})

test_that("[XT] xtvar Example 3: collapsing the instrument matrix", {
  code <- '
use "swedishgov.dta", clear
display "===EX3==="
xtvar expenditures revenues grants, lags(2) collapse
display "E_COLLAPSE=" e(collapse)
display "E_N=" e(N)
display "E_K=" e(k)
display "E_LAGS=" e(lags)
display "E_NZC=" e(n_zc)
display "E_J=" e(J)
display "E_DFJ=" e(df_J)
display "E_PJ=" e(p_J)
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))
  ex3 <- manual_section(res, "===EX3===", "===END===")

  expect_manual_output_match(ex3, "Number of obs\\s*=\\s*1,590\\b")
  expect_manual_output_match(ex3, "Number of groups\\s*=\\s*265\\b")
  expect_manual_output_match(ex3, "Number of moment conditions\\s*=\\s*63 \\(collapsed\\)")

  l1_pat <- "^\\s*L1\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  l2_pat <- "^\\s*L2\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  ex3_l1 <- list(
    c(0.1900148, 0.1513004, 1.26, 0.209, -0.1065285, 0.4865581),
    c(-0.2920254, 0.1556137, -1.88, 0.061, -0.5970226, 0.0129719),
    c(-5.062357, 0.9626468, -5.26, 0.000, -6.94911, -3.175604),
    c(0.1919241, 0.1543727, 1.24, 0.214, -0.1106408, 0.494489),
    c(-0.2275803, 0.1544383, -1.47, 0.141, -0.5302737, 0.0751132),
    c(-5.526232, 0.9128089, -6.05, 0.000, -7.315304, -3.737159),
    c(0.0107939, 0.0220194, 0.49, 0.624, -0.0323634, 0.0539512),
    c(-0.0191644, 0.0198971, -0.96, 0.335, -0.058162, 0.0198332),
    c(0.3128186, 0.0756299, 4.14, 0.000, 0.1645867, 0.4610504)
  )
  ex3_l2 <- list(
    c(0.0327313, 0.147236, 0.22, 0.824, -0.2558458, 0.3213085),
    c(-0.4337591, 0.1341645, -3.23, 0.001, -0.6967167, -0.1708014),
    c(-2.221608, 0.4108095, -5.41, 0.000, -3.02678, -1.416436),
    c(0.095686, 0.1481062, 0.65, 0.518, -0.1945967, 0.3859688),
    c(-0.4275827, 0.1291448, -3.31, 0.001, -0.6807018, -0.1744635),
    c(-2.382141, 0.3992335, -5.97, 0.000, -3.164624, -1.599658),
    c(0.0176607, 0.0170148, 1.04, 0.299, -0.0156878, 0.0510092),
    c(-0.0103149, 0.016148, -0.64, 0.523, -0.0419645, 0.0213346),
    c(0.1347204, 0.0584898, 2.30, 0.021, 0.0200826, 0.2493582)
  )
  for (i in seq_along(ex3_l1)) {
    expect_manual_row_approx(ex3, l1_pat, ex3_l1[[i]], tol = 1e-3, occurrence = i, label = paste0("ex3 L1 #", i))
    expect_manual_row_approx(ex3, l2_pat, ex3_l2[[i]], tol = 1e-3, occurrence = i, label = paste0("ex3 L2 #", i))
  }
  expect_manual_output_match(ex3, "Hansen's test of overid\\. restrictions:\\s*chi2\\(45\\)\\s*=\\s*211\\.25\\s+Prob > chi2\\s*=\\s*0\\.000")
  expect_manual_output_match(ex3, "GMM-type instruments:\\s*L\\(2/\\.\\)\\.\\(expenditures revenues grants\\)")
  expect_equal(manual_tag(ex3, "E_COLLAPSE"), "collapse")
  expect_manual_num_approx(ex3, "E_N", 1590, tol = 0)
  expect_manual_num_approx(ex3, "E_K", 18, tol = 0)
  expect_manual_num_approx(ex3, "E_LAGS", 2, tol = 0)
  expect_manual_num_approx(ex3, "E_NZC", 21, tol = 0)
  expect_manual_num_approx(ex3, "E_J", 211.25, tol = 1e-2)
  expect_manual_num_approx(ex3, "E_DFJ", 45, tol = 0)
  expect_manual_num_approx(ex3, "E_PJ", 0.000, tol = 1e-3)
})

test_that("[XT] xtvar Example 4: lag-order selection via xtvarsoc", {
  code <- '
use "swedishgov.dta", clear
quietly xtvar expenditures revenues grants, lags(2) maxldep(2)
display "===EX4==="
xtvarsoc, maxlag(4)
matrix RES = r(results)
display "R_ROWS=" rowsof(RES)
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))
  ex4 <- manual_section(res, "===EX4===", "===END===")

  expect_manual_output_match(ex4, "Model- and moment-selection criteria")
  expect_manual_row_approx(
    ex4, "^\\s*1\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 72, 206.44, 63, 0.000, 80.443, -232.42, -38.129), tol = 1e-2, label = "lag 1"
  )
  expect_manual_row_approx(
    ex4, "^\\s*2\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 72, 182.98, 54, 0.000, 74.977, -193.19, -26.656), tol = 1e-2, label = "lag 2"
  )
  expect_manual_row_approx(
    ex4, "^\\s*3\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 72, 103.72, 45, 0.000, 13.72, -209.75, -70.974), tol = 1e-2, label = "lag 3"
  )
  expect_manual_row_approx(
    ex4, "^\\s*4\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 72, 38.80, 36, 0.345, -33.199, -211.98, -100.95), tol = 1e-2, label = "lag 4"
  )
  expect_manual_output_match(ex4, "-232\\.42\\*")
  expect_manual_output_match(ex4, "-33\\.199\\*")
  expect_manual_output_match(ex4, "-100\\.95\\*")
  expect_manual_output_match(ex4, "\\* indicates minimum value within column\\.")
  expect_manual_output_match(ex4, "Note: Maximum lag order specified exceeds lags used at estimation; using")
  expect_manual_output_match(ex4, "reduced sample\\.")
  expect_manual_output_match(ex4, "GMM-type instruments:\\s*L\\(2/3\\)\\.\\(expenditures revenues grants\\)")
  expect_manual_num_approx(ex4, "R_ROWS", 4, tol = 0)
})

test_that("[XT] xtvar Example 5: additional endogenous covariate", {
  code <- '
use "swedishgov.dta", clear
display "===EX5==="
xtvar expenditures grants, lags(2) maxldep(2) endogenous(revenues)
display "E_ENDOG=" e(endogenous)
display "E_N=" e(N)
display "E_K=" e(k)
display "E_KEQ=" e(k_eq)
display "E_LAGS=" e(lags)
display "E_NZC=" e(n_zc)
display "E_J=" e(J)
display "E_DFJ=" e(df_J)
display "E_PJ=" e(p_J)
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))
  ex5 <- manual_section(res, "===EX5===", "===END===")

  expect_manual_output_match(ex5, "Number of obs\\s*=\\s*1,590\\b")
  expect_manual_output_match(ex5, "Number of groups\\s*=\\s*265\\b")
  expect_manual_output_match(ex5, "Number of moment conditions\\s*=\\s*72\\b")

  l1_pat <- "^\\s*L1\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  l2_pat <- "^\\s*L2\\.\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  rev_pat <- "^\\s*revenues\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))"
  ex5_l1 <- list(
    c(-0.036028, 0.0217366, -1.66, 0.097, -0.0786309, 0.0065749),
    c(0.6735404, 0.2300296, 2.93, 0.003, 0.2226906, 1.12439),
    c(-0.0068636, 0.0076561, -0.90, 0.370, -0.0218693, 0.008142),
    c(0.3318416, 0.0841429, 3.94, 0.000, 0.1669245, 0.4967586)
  )
  ex5_l2 <- list(
    c(-0.0580125, 0.0204245, -2.84, 0.005, -0.0980438, -0.0179813),
    c(0.2240255, 0.1219378, 1.84, 0.066, -0.0149682, 0.4630192),
    c(0.003658, 0.0068504, 0.53, 0.593, -0.0097685, 0.0170846),
    c(0.16419, 0.045025, 3.65, 0.000, 0.0759426, 0.2524374)
  )
  for (i in seq_along(ex5_l1)) {
    expect_manual_row_approx(ex5, l1_pat, ex5_l1[[i]], tol = 1e-3, occurrence = i, label = paste0("ex5 L1 #", i))
    expect_manual_row_approx(ex5, l2_pat, ex5_l2[[i]], tol = 1e-3, occurrence = i, label = paste0("ex5 L2 #", i))
  }
  expect_manual_row_approx(
    ex5, rev_pat,
    c(0.9932527, 0.0296293, 33.52, 0.000, 0.9351804, 1.051325),
    tol = 1e-3, occurrence = 1, label = "ex5 revenues eq1"
  )
  expect_manual_row_approx(
    ex5, rev_pat,
    c(0.0083887, 0.0098906, 0.85, 0.396, -0.0109966, 0.027774),
    tol = 1e-3, occurrence = 2, label = "ex5 revenues eq2"
  )
  expect_manual_output_match(ex5, "Hansen's test of overid\\. restrictions:\\s*chi2\\(62\\)\\s*=\\s*142\\.48\\s+Prob > chi2\\s*=\\s*0\\.000")
  expect_manual_output_match(ex5, "Added endogenous:\\s*revenues\\b")
  expect_manual_output_match(ex5, "GMM-type instruments:\\s*L\\(2/3\\)\\.\\(expenditures grants revenues\\)")
  expect_equal(manual_tag(ex5, "E_ENDOG"), "revenues")
  expect_manual_num_approx(ex5, "E_N", 1590, tol = 0)
  expect_manual_num_approx(ex5, "E_K", 10, tol = 0)
  expect_manual_num_approx(ex5, "E_KEQ", 2, tol = 0)
  expect_manual_num_approx(ex5, "E_LAGS", 2, tol = 0)
  expect_manual_num_approx(ex5, "E_NZC", 36, tol = 0)
  expect_manual_num_approx(ex5, "E_J", 142.48, tol = 1e-2)
  expect_manual_num_approx(ex5, "E_DFJ", 62, tol = 0)
  expect_manual_num_approx(ex5, "E_PJ", 0.000, tol = 1e-3)
})

test_that("[XT] xtvar Examples 6 and 7: varwle lag exclusion and vargranger causality", {
  code <- '
use "swedishgov.dta", clear
quietly xtvar expenditures revenues grants, lags(4) maxldep(2)
display "===EX6==="
varwle
display "===EX6_TEST==="
test [expenditures]_b[L1.expenditures] [expenditures]_b[L1.revenues] [expenditures]_b[L1.grants]
display "T_CHI2=" r(chi2)
display "T_DF=" r(df)
display "T_P=" r(p)
display "===EX7==="
vargranger
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))

  ex6 <- manual_section(res, "===EX6===", "===EX6_TEST===")
  expect_manual_output_match(ex6, "Equation:\\s*expenditures\\b")
  expect_manual_output_match(ex6, "Equation:\\s*revenues\\b")
  expect_manual_output_match(ex6, "Equation:\\s*grants\\b")
  expect_manual_output_match(ex6, "Equation:\\s*All\\b")

  wle_blocks <- list(
    list(c(6.100499, 3, 0.107), c(4.914952, 3, 0.178), c(10.01386, 3, 0.018), c(33.88895, 3, 0.000)),
    list(c(10.6371, 3, 0.014), c(5.669409, 3, 0.129), c(14.89268, 3, 0.002), c(21.80127, 3, 0.000)),
    list(c(4.001778, 3, 0.261), c(3.773334, 3, 0.287), c(2.394958, 3, 0.495), c(46.76529, 3, 0.000)),
    list(c(22.40912, 9, 0.008), c(14.22638, 9, 0.114), c(21.47419, 9, 0.011), c(89.77261, 9, 0.000))
  )
  for (occ in seq_along(wle_blocks)) {
    for (lag in 1:4) {
      expect_manual_row_approx(
        ex6, paste0("^\\s*", lag, "\\s*(?:[|│]\\s*)?(?=\\d)"),
        wle_blocks[[occ]][[lag]], tol = 1e-3, occurrence = occ,
        label = paste0("varwle block ", occ, " lag ", lag)
      )
    }
  }

  ex6t <- manual_section(res, "===EX6_TEST===", "===EX7===")
  expect_manual_num_approx(ex6t, "T_CHI2", 6.100499, tol = 1e-3)
  expect_manual_num_approx(ex6t, "T_DF", 3, tol = 0)
  expect_manual_num_approx(ex6t, "T_P", 0.107, tol = 1e-3)

  ex7 <- manual_section(res, "===EX7===", "===END===")
  expect_manual_output_match(ex7, "Granger causality Wald tests")
  expect_manual_row_approx(ex7, "^\\s*expenditures\\s*(?:[|│]\\s*)?revenues\\s+", c(5.0979, 4, 0.277), tol = 1e-3, label = "exp <- rev")
  expect_manual_row_approx(ex7, "^\\s*expenditures\\s*(?:[|│]\\s*)?grants\\s+", c(5.0767, 4, 0.280), tol = 1e-3, label = "exp <- gra")
  expect_manual_row_approx(ex7, "^\\s*expenditures\\s*(?:[|│]\\s*)?ALL\\s+", c(34.47, 8, 0.000), tol = 1e-2, label = "exp <- ALL")
  expect_manual_row_approx(ex7, "^\\s*revenues\\s*(?:[|│]\\s*)?expenditures\\s+", c(9.3224, 4, 0.054), tol = 1e-3, label = "rev <- exp")
  expect_manual_row_approx(ex7, "^\\s*revenues\\s*(?:[|│]\\s*)?grants\\s+", c(3.4496, 4, 0.486), tol = 1e-3, label = "rev <- gra")
  expect_manual_row_approx(ex7, "^\\s*revenues\\s*(?:[|│]\\s*)?ALL\\s+", c(20.979, 8, 0.007), tol = 1e-3, label = "rev <- ALL")
  expect_manual_row_approx(ex7, "^\\s*grants\\s*(?:[|│]\\s*)?expenditures\\s+", c(5.5802, 4, 0.233), tol = 1e-3, label = "gra <- exp")
  expect_manual_row_approx(ex7, "^\\s*grants\\s*(?:[|│]\\s*)?revenues\\s+", c(7.5613, 4, 0.109), tol = 1e-3, label = "gra <- rev")
  expect_manual_row_approx(ex7, "^\\s*grants\\s*(?:[|│]\\s*)?ALL\\s+", c(59.35, 8, 0.000), tol = 1e-2, label = "gra <- ALL")
})

test_that("[XT] xtvar Examples 8, 9, and 10: varstable, simple IRFs, and orthogonalized IRFs", {
  code <- '
use "swedishgov.dta", clear
quietly xtvar expenditures revenues grants, lags(4) maxldep(2)
display "===EX8==="
varstable, graph
graph export "xtvar_varstable.svg", replace
display "===EX9==="
irf create four_lags, set(example1) step(9)
irf graph irf, irf(four_lags)
graph export "xtvar_irf.svg", replace
display "===EX10==="
irf cgraph (four_lags grants revenues oirf) (four_lags grants expenditures oirf)
graph export "xtvar_oirf_cgraph.svg", replace
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))

  expect_manual_plot_saved(res, "xtvar_varstable.svg")

  ex9 <- manual_section(res, "===EX9===", "===EX10===")
  expect_manual_output_match(ex9, "\\(file example1\\.irf created\\)")
  expect_manual_output_match(ex9, "\\(file example1\\.irf now active\\)")
  expect_manual_output_match(ex9, "\\(file example1\\.irf updated\\)")
  expect_manual_plot_saved(res, "xtvar_irf.svg")

  expect_manual_plot_saved(res, "xtvar_oirf_cgraph.svg")
  expect_manual_plots_distinct(res, c("xtvar_irf.svg", "xtvar_oirf_cgraph.svg"))
})
