# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtmlogit
# https://www.stata.com/manuals/xtxtmlogit.pdf
#
# Worked examples on estatus.dta:
#   - Example 1: MNL model with random effects (list, tabulate, xtset id,
#     xtmlogit default RE covariance(independent), replay with rrr,
#     margins hhchild, margins r.hhchild)
#   - Example 2: Covariance structure of the random effects
#     (covariance(unstructured), estat sd, estimates store, baseoutcome(3),
#     lrtest unstr indep)
#   - Example 3: MNL model with conditional fixed effects (fe rrr)
#   - Example 4: Fixed effects estimation with random permutation sampling
#     (xtset id year, fe rrr rsample(10, rseed(123)))
#   - Example 5: Choosing between fixed- and random-effects models
#     (estimates store FE/RE, hausman FE RE, alleqs)
#   - Documented RE covariance() and integration options check
#     (shared, identity, exchangeable, intmethod(ghermite) intpoints(7))

test_that("xtmlogit: Example 1 data inspection, RE estimation, rrr replay, and margins", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      'display "LIST_START"',
      "list id year estatus hhchild age in 22/41, sepby(id) noobs",
      'display "LIST_END"',
      'display "TAB_START"',
      "tabulate estatus",
      'display "TAB_END"',
      'display "XTSET_START"',
      "xtset id",
      'display "XTSET_END"',
      'display "RE_START"',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner",
      'display "RE_END"',
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_IVAR=" e(ivar)',
      'display "E_MODEL=" e(model)',
      'display "E_COVAR=" e(covariance)',
      'display "E_DISTRIB=" e(distrib)',
      'display "E_INTMETHOD=" e(intmethod)',
      'display "E_NQUAD=" e(n_quad)',
      'display "E_BASELAB=" e(baselab)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_VCE=" e(vce)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_GMIN=" e(g_min)',
      'display "E_GAVG=" %10.4f e(g_avg)',
      'display "E_GMAX=" e(g_max)',
      'display "E_KOUT=" e(k_out)',
      'display "E_KEQBASE=" e(k_eq_base)',
      'display "E_BASEOUT=" e(baseout)',
      'display "E_IBASEOUT=" e(ibaseout)',
      'display "E_DFM=" e(df_m)',
      'display "E_LL=" %14.6f e(ll)',
      'display "E_CHI2=" %10.4f e(chi2)',
      'display "E_P=" %10.6f e(p)',
      'display "E_CHI2C=" %10.4f e(chi2_c)',
      'display "E_DFC=" e(df_c)',
      'display "E_PC=" %10.6f e(p_c)',
      'display "E_CONV=" e(converged)',
      'display "RRR_START"',
      "xtmlogit, rrr",
      'display "RRR_END"',
      'display "MARG_START"',
      "margins hhchild",
      'display "MARG_END"',
      'display "MARGR_START"',
      "margins r.hhchild",
      'display "MARGR_END"'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  # list id year estatus hhchild age in 22/41, sepby(id) noobs
  ls_sec <- manual_section(res, "LIST_START", "LIST_END")
  expect_manual_output_match(ls_sec, "\\b5\\s+2002\\s+Employed\\s+Yes\\s+38\\b")
  expect_manual_output_match(ls_sec, "\\b5\\s+2010\\s+Out of labor force\\s+No\\s+46\\b")
  expect_manual_output_match(ls_sec, "\\b5\\s+2014\\s+Unemployed\\s+No\\s+50\\b")
  expect_manual_output_match(ls_sec, "\\b6\\s+2002\\s+Unemployed\\s+Yes\\s+31\\b")
  expect_manual_output_match(ls_sec, "\\b6\\s+2012\\s+Unemployed\\s+No\\s+41\\b")
  expect_manual_output_match(ls_sec, "\\b7\\s+2002\\s+Out of labor force\\s+Yes\\s+33\\b")
  expect_manual_output_match(ls_sec, "\\b7\\s+2014\\s+Employed\\s+No\\s+45\\b")

  # tabulate estatus
  tab_sec <- manual_section(res, "TAB_START", "TAB_END")
  expect_manual_row_approx(tab_sec, "^\\s*Out of labor force\\s+", c(1682, 35.33, 35.33), tol = 1e-2, label = "tab OLF")
  expect_manual_row_approx(tab_sec, "^\\s*Unemployed\\s+", c(703, 14.77, 50.09), tol = 1e-2, label = "tab Unemployed")
  expect_manual_row_approx(tab_sec, "^\\s*Employed\\s+", c(2376, 49.91, 100.00), tol = 1e-2, label = "tab Employed")
  expect_manual_row_approx(tab_sec, "^\\s*Total\\s+", c(4761, 100.00), tol = 1e-2, label = "tab Total")

  # xtset id
  xt_sec <- manual_section(res, "XTSET_START", "XTSET_END")
  expect_manual_output_match(xt_sec, "Panel\\s+variable:\\s+id\\s+\\(unbalanced\\)")

  # RE estimation output
  re_sec <- manual_section(res, "RE_START", "RE_END")
  expect_manual_output_match(re_sec, "Random-effects\\s+multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_manual_output_match(re_sec, "Group\\s+variable:\\s+id\\s+Number\\s+of\\s+groups\\s+=\\s+800")
  expect_manual_output_match(re_sec, "Random\\s+effects\\s+u_i\\s+~\\s+Gaussian")
  expect_manual_output_match(re_sec, "min\\s+=\\s+5")
  expect_manual_output_match(re_sec, "avg\\s+=\\s+6\\.0")
  expect_manual_output_match(re_sec, "max\\s+=\\s+7")
  expect_manual_output_match(re_sec, "Integration\\s+method:\\s+mvaghermite\\s+Integration\\s+pts\\.\\s+=\\s+7")
  expect_manual_output_match(re_sec, "Wald\\s+chi2\\(10\\)\\s+=\\s+239\\.26")
  expect_manual_output_match(re_sec, "Log\\s+likelihood\\s+=\\s+-4468\\.8413\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(re_sec, "Out_of_lab~e|Out_of_labor_force")
  expect_manual_output_match(re_sec, "Employed\\s+\\(base outcome\\)")

  # Out_of_labor_force equation (occurrence 1)
  expect_manual_row_approx(re_sec, "^\\s*Yes\\s+", c(0.4628125, 0.0962758, 4.81, 0.000, 0.2741154, 0.6515096), tol = 1e-3, occurrence = 1, label = "RE OLF hhchild Yes")
  expect_manual_row_approx(re_sec, "^\\s*age\\s+", c(-0.004825, 0.0066428, -0.73, 0.468, -0.0178446, 0.0081946), tol = 1e-3, occurrence = 1, label = "RE OLF age")
  expect_manual_row_approx(re_sec, "^\\s*hhincome\\s+", c(-0.0046922, 0.001839, -2.55, 0.011, -0.0082965, -0.0010879), tol = 1e-3, occurrence = 1, label = "RE OLF hhincome")
  expect_manual_row_approx(re_sec, "^\\s*Yes\\s+", c(0.4967056, 0.0946442, 5.25, 0.000, 0.3112063, 0.6822049), tol = 1e-3, occurrence = 2, label = "RE OLF hhsigno Yes")
  expect_manual_row_approx(re_sec, "^\\s*Yes\\s+", c(-0.4740919, 0.0727992, -6.51, 0.000, -0.6167756, -0.3314082), tol = 1e-3, occurrence = 3, label = "RE OLF bwinner Yes")
  expect_manual_row_approx(re_sec, "^\\s*_cons\\s+", c(-0.4787579, 0.2845139, -1.68, 0.092, -1.036395, 0.0788792), tol = 1e-3, occurrence = 1, label = "RE OLF _cons")

  # Unemployed equation (occurrence 2)
  expect_manual_row_approx(re_sec, "^\\s*Yes\\s+", c(-0.0401989, 0.119596, -0.34, 0.737, -0.2746027, 0.1942049), tol = 1e-3, occurrence = 4, label = "RE Unemp hhchild Yes")
  expect_manual_row_approx(re_sec, "^\\s*age\\s+", c(0.0042644, 0.0081818, 0.52, 0.602, -0.0117716, 0.0203004), tol = 1e-3, occurrence = 2, label = "RE Unemp age")
  expect_manual_row_approx(re_sec, "^\\s*hhincome\\s+", c(-0.0308468, 0.0026529, -11.63, 0.000, -0.0360463, -0.0256473), tol = 1e-3, occurrence = 2, label = "RE Unemp hhincome")
  expect_manual_row_approx(re_sec, "^\\s*Yes\\s+", c(0.0968, 0.1192659, 0.81, 0.417, -0.1369568, 0.3305568), tol = 1e-3, occurrence = 5, label = "RE Unemp hhsigno Yes")
  expect_manual_row_approx(re_sec, "^\\s*Yes\\s+", c(-0.2252587, 0.0951984, -2.37, 0.018, -0.4118441, -0.0386733), tol = 1e-3, occurrence = 6, label = "RE Unemp bwinner Yes")
  expect_manual_row_approx(re_sec, "^\\s*_cons\\s+", c(-0.0953821, 0.3508736, -0.27, 0.786, -0.7830817, 0.5923175), tol = 1e-3, occurrence = 2, label = "RE Unemp _cons")

  # Random-effects variance components and LR test
  expect_manual_row_approx(re_sec, "^\\s*var\\(u1\\)\\s+", c(0.8587807, 0.1090216, 0.6696113, 1.101392), tol = 1e-3, label = "RE var(u1)")
  expect_manual_row_approx(re_sec, "^\\s*var\\(u2\\)\\s+", c(0.7370366, 0.1388917, 0.5094287, 1.066338), tol = 1e-3, label = "RE var(u2)")
  expect_manual_output_match(re_sec, "LR\\s+test\\s+vs\\.\\s+multinomial\\s+logit:\\s+chi2\\(2\\)\\s+=\\s+225\\.31\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")

  # Stored e() results (Stata 19 manual pp. 25-26: e(cmd)=gsem, e(cmd2)=xtmlogit)
  expect_identical(manual_tag(res, "E_CMD"), "gsem")
  expect_identical(manual_tag(res, "E_CMD2"), "xtmlogit")
  expect_identical(manual_tag(res, "E_DEPVAR"), "estatus")
  expect_identical(manual_tag(res, "E_IVAR"), "id")
  expect_identical(manual_tag(res, "E_MODEL"), "re")
  expect_identical(manual_tag(res, "E_COVAR"), "independent")
  expect_identical(manual_tag(res, "E_DISTRIB"), "Gaussian")
  expect_identical(manual_tag(res, "E_INTMETHOD"), "mvaghermite")
  expect_identical(manual_tag(res, "E_BASELAB"), "Employed")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_manual_num_approx(res, "E_NQUAD", 7, tol = 0)
  expect_manual_num_approx(res, "E_N", 4761, tol = 0)
  expect_manual_num_approx(res, "E_NG", 800, tol = 0)
  expect_manual_num_approx(res, "E_GMIN", 5, tol = 0)
  expect_manual_num_approx(res, "E_GAVG", 5.95125, tol = 0.05)
  expect_manual_num_approx(res, "E_GMAX", 7, tol = 0)
  expect_manual_num_approx(res, "E_KOUT", 3, tol = 0)
  expect_manual_num_approx(res, "E_KEQBASE", 3, tol = 0)
  expect_manual_num_approx(res, "E_BASEOUT", 3, tol = 0)
  expect_manual_num_approx(res, "E_IBASEOUT", 3, tol = 0)
  expect_manual_num_approx(res, "E_DFM", 10, tol = 0)
  expect_manual_num_approx(res, "E_LL", -4468.8413, tol = 1e-3)
  expect_manual_num_approx(res, "E_CHI2", 239.26, tol = 1e-2)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_CHI2C", 225.31, tol = 1e-2)
  expect_manual_num_approx(res, "E_DFC", 2, tol = 0)
  expect_manual_num_approx(res, "E_PC", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_CONV", 1, tol = 0)

  # Replay with rrr
  rrr_sec <- manual_section(res, "RRR_START", "RRR_END")
  expect_manual_output_match(rrr_sec, "\\bRRR\\s+Std\\.\\s+err\\.")
  expect_manual_row_approx(rrr_sec, "^\\s*Yes\\s+", c(1.588535, 0.1529375, 4.81, 0.000, 1.315367, 1.918435), tol = 1e-3, occurrence = 1, label = "RRR OLF hhchild Yes")
  expect_manual_row_approx(rrr_sec, "^\\s*age\\s+", c(0.9951866, 0.0066108, -0.73, 0.468, 0.9823137, 1.008228), tol = 1e-3, occurrence = 1, label = "RRR OLF age")
  expect_manual_row_approx(rrr_sec, "^\\s*hhincome\\s+", c(0.9953188, 0.0018303, -2.55, 0.011, 0.9917379, 0.9989127), tol = 1e-3, occurrence = 1, label = "RRR OLF hhincome")
  expect_manual_row_approx(rrr_sec, "^\\s*Yes\\s+", c(1.643299, 0.1555288, 5.25, 0.000, 1.365071, 1.978235), tol = 1e-3, occurrence = 2, label = "RRR OLF hhsigno Yes")
  expect_manual_row_approx(rrr_sec, "^\\s*Yes\\s+", c(0.6224501, 0.0453138, -6.51, 0.000, 0.5396818, 0.7179121), tol = 1e-3, occurrence = 3, label = "RRR OLF bwinner Yes")
  expect_manual_row_approx(rrr_sec, "^\\s*_cons\\s+", c(0.6195525, 0.1762713, -1.68, 0.092, 0.3547312, 1.082074), tol = 1e-3, occurrence = 1, label = "RRR OLF _cons")
  expect_manual_row_approx(rrr_sec, "^\\s*Yes\\s+", c(0.9605983, 0.1148837, -0.34, 0.737, 0.7598739, 1.214345), tol = 1e-3, occurrence = 4, label = "RRR Unemp hhchild Yes")
  expect_manual_row_approx(rrr_sec, "^\\s*age\\s+", c(1.004274, 0.0082168, 0.52, 0.602, 0.9882974, 1.020508), tol = 1e-3, occurrence = 2, label = "RRR Unemp age")
  expect_manual_row_approx(rrr_sec, "^\\s*hhincome\\s+", c(0.9696241, 0.0025723, -11.63, 0.000, 0.9645956, 0.9746788), tol = 1e-3, occurrence = 2, label = "RRR Unemp hhincome")
  expect_manual_row_approx(rrr_sec, "^\\s*Yes\\s+", c(1.10164, 0.1313881, 0.81, 0.417, 0.8720079, 1.391743), tol = 1e-3, occurrence = 5, label = "RRR Unemp hhsigno Yes")
  expect_manual_row_approx(rrr_sec, "^\\s*Yes\\s+", c(0.7983097, 0.0759978, -2.37, 0.018, 0.6624275, 0.9620649), tol = 1e-3, occurrence = 6, label = "RRR Unemp bwinner Yes")
  expect_manual_row_approx(rrr_sec, "^\\s*_cons\\s+", c(0.9090255, 0.3189531, -0.27, 0.786, 0.4569955, 1.808174), tol = 1e-3, occurrence = 2, label = "RRR Unemp _cons")
  expect_manual_row_approx(rrr_sec, "^\\s*var\\(u1\\)\\s+", c(0.8587807, 0.1090216, 0.6696113, 1.101392), tol = 1e-3, label = "RRR var(u1)")
  expect_manual_row_approx(rrr_sec, "^\\s*var\\(u2\\)\\s+", c(0.7370366, 0.1388917, 0.5094287, 1.066338), tol = 1e-3, label = "RRR var(u2)")
  expect_manual_output_match(rrr_sec, "LR\\s+test\\s+vs\\.\\s+multinomial\\s+logit:\\s+chi2\\(2\\)\\s+=\\s+225\\.31\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")

  # margins hhchild
  m_sec <- manual_section(res, "MARG_START", "MARG_END")
  expect_manual_output_match(m_sec, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_manual_row_approx(m_sec, "^\\s*1#No\\s+", c(0.3021986, 0.0131047, 23.06, 0.000, 0.2765138, 0.3278834), tol = 1e-3, label = "margins 1#No")
  expect_manual_row_approx(m_sec, "^\\s*1#Yes\\s+", c(0.3912783, 0.0119865, 32.64, 0.000, 0.3677852, 0.4147714), tol = 1e-3, label = "margins 1#Yes")
  expect_manual_row_approx(m_sec, "^\\s*2#No\\s+", c(0.1630791, 0.0101239, 16.11, 0.000, 0.1432367, 0.1829216), tol = 1e-3, label = "margins 2#No")
  expect_manual_row_approx(m_sec, "^\\s*2#Yes\\s+", c(0.139782, 0.0079417, 17.60, 0.000, 0.1242167, 0.1553474), tol = 1e-3, label = "margins 2#Yes")
  expect_manual_row_approx(m_sec, "^\\s*3#No\\s+", c(0.5347223, 0.0136504, 39.17, 0.000, 0.507968, 0.5614766), tol = 1e-3, label = "margins 3#No")
  expect_manual_row_approx(m_sec, "^\\s*3#Yes\\s+", c(0.4689397, 0.0116018, 40.42, 0.000, 0.4462006, 0.4916787), tol = 1e-3, label = "margins 3#Yes")

  # margins r.hhchild
  mr_sec <- manual_section(res, "MARGR_START", "MARGR_END")
  expect_manual_output_match(mr_sec, "Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_manual_row_approx(mr_sec, "^\\s*\\(Yes vs No\\)\\s+1\\s+", c(1, 26.36, 0.0000), tol = 1e-2, occurrence = 1, label = "contrast chi2 1")
  expect_manual_row_approx(mr_sec, "^\\s*\\(Yes vs No\\)\\s+2\\s+", c(1, 3.28, 0.0700), tol = 1e-2, occurrence = 1, label = "contrast chi2 2")
  expect_manual_row_approx(mr_sec, "^\\s*\\(Yes vs No\\)\\s+3\\s+", c(1, 13.33, 0.0003), tol = 1e-2, occurrence = 1, label = "contrast chi2 3")
  expect_manual_row_approx(mr_sec, "^\\s*Joint\\s+", c(2, 26.40, 0.0000), tol = 1e-2, label = "contrast Joint")
  expect_manual_row_approx(mr_sec, "^\\s*\\(Yes vs No\\)\\s+1\\s+", c(0.0890797, 0.0173496, 0.0550752, 0.1230843), tol = 1e-3, occurrence = 2, label = "contrast est 1")
  expect_manual_row_approx(mr_sec, "^\\s*\\(Yes vs No\\)\\s+2\\s+", c(-0.0232971, 0.0128562, -0.0484948, 0.0019005), tol = 1e-3, occurrence = 2, label = "contrast est 2")
  expect_manual_row_approx(mr_sec, "^\\s*\\(Yes vs No\\)\\s+3\\s+", c(-0.0657826, 0.0180195, -0.1011001, -0.0304651), tol = 1e-3, occurrence = 2, label = "contrast est 3")
})

test_that("xtmlogit: Example 2 covariance(unstructured), estat sd, and lrtest", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      'display "UNSTR_START"',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, covariance(unstructured)",
      'display "UNSTR_END"',
      'display "E_COVAR=" e(covariance)',
      'display "E_LL=" %14.6f e(ll)',
      'display "E_CHI2=" %10.4f e(chi2)',
      'display "E_CHI2C=" %10.4f e(chi2_c)',
      'display "E_DFC=" e(df_c)',
      'display "SD_START"',
      "estat sd",
      'display "SD_END"',
      "estimates store unstr",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, baseoutcome(3)",
      "estimates store indep",
      'display "LR_START"',
      "lrtest unstr indep",
      'display "LR_END"',
      'display "R_CHI2=" %10.4f r(chi2)',
      'display "R_DF=" r(df)',
      'display "R_P=" %10.6f r(p)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  u_sec <- manual_section(res, "UNSTR_START", "UNSTR_END")
  expect_manual_output_match(u_sec, "Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_manual_output_match(u_sec, "Number\\s+of\\s+groups\\s+=\\s+800")
  expect_manual_output_match(u_sec, "Integration\\s+method:\\s+mvaghermite\\s+Integration\\s+pts\\.\\s+=\\s+7")
  expect_manual_output_match(u_sec, "Wald\\s+chi2\\(10\\)\\s+=\\s+242\\.93")
  expect_manual_output_match(u_sec, "Log\\s+likelihood\\s+=\\s+-4438\\.2887\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_row_approx(u_sec, "^\\s*Yes\\s+", c(0.4924799, 0.1002988, 4.91, 0.000, 0.295898, 0.6890619), tol = 1e-3, occurrence = 1, label = "unstr OLF hhchild Yes")
  expect_manual_row_approx(u_sec, "^\\s*age\\s+", c(-0.004219, 0.0070064, -0.60, 0.547, -0.0179513, 0.0095133), tol = 1e-3, occurrence = 1, label = "unstr OLF age")
  expect_manual_row_approx(u_sec, "^\\s*hhincome\\s+", c(-0.006046, 0.001992, -3.04, 0.002, -0.0099503, -0.0021417), tol = 1e-3, occurrence = 1, label = "unstr OLF hhincome")
  expect_manual_row_approx(u_sec, "^\\s*Yes\\s+", c(0.5036976, 0.0966982, 5.21, 0.000, 0.3141726, 0.6932225), tol = 1e-3, occurrence = 2, label = "unstr OLF hhsigno Yes")
  expect_manual_row_approx(u_sec, "^\\s*Yes\\s+", c(-0.489057, 0.0745454, -6.56, 0.000, -0.6351632, -0.3429507), tol = 1e-3, occurrence = 3, label = "unstr OLF bwinner Yes")
  expect_manual_row_approx(u_sec, "^\\s*_cons\\s+", c(-0.3930378, 0.298386, -1.32, 0.188, -0.9778636, 0.191788), tol = 1e-3, occurrence = 1, label = "unstr OLF _cons")
  expect_manual_row_approx(u_sec, "^\\s*Yes\\s+", c(0.0399687, 0.1238417, 0.32, 0.747, -0.2027565, 0.2826939), tol = 1e-3, occurrence = 4, label = "unstr Unemp hhchild Yes")
  expect_manual_row_approx(u_sec, "^\\s*age\\s+", c(0.0045538, 0.0085081, 0.54, 0.592, -0.0121219, 0.0212294), tol = 1e-3, occurrence = 2, label = "unstr Unemp age")
  expect_manual_row_approx(u_sec, "^\\s*hhincome\\s+", c(-0.0315377, 0.0027426, -11.50, 0.000, -0.0369131, -0.0261624), tol = 1e-3, occurrence = 2, label = "unstr Unemp hhincome")
  expect_manual_row_approx(u_sec, "^\\s*Yes\\s+", c(0.1495817, 0.1214242, 1.23, 0.218, -0.0884053, 0.3875687), tol = 1e-3, occurrence = 5, label = "unstr Unemp hhsigno Yes")
  expect_manual_row_approx(u_sec, "^\\s*Yes\\s+", c(-0.2552257, 0.0968165, -2.64, 0.008, -0.4449826, -0.0654689), tol = 1e-3, occurrence = 6, label = "unstr Unemp bwinner Yes")
  expect_manual_row_approx(u_sec, "^\\s*_cons\\s+", c(-0.0417024, 0.3633406, -0.11, 0.909, -0.7538368, 0.670432), tol = 1e-3, occurrence = 2, label = "unstr Unemp _cons")
  expect_manual_row_approx(u_sec, "^\\s*var\\(u1\\)\\s+", c(1.132081, 0.1331468, 0.899012, 1.425572), tol = 1e-3, label = "unstr var(u1)")
  expect_manual_row_approx(u_sec, "^\\s*var\\(u2\\)\\s+", c(1.102612, 0.1698422, 0.8152803, 1.49121), tol = 1e-3, label = "unstr var(u2)")
  expect_manual_row_approx(u_sec, "^\\s*cov\\(u1,u2\\)\\s+", c(0.7871916, 0.1222148, 6.44, 0.000, 0.547655, 1.026728), tol = 1e-3, label = "unstr cov(u1,u2)")
  expect_manual_output_match(u_sec, "LR\\s+test\\s+vs\\.\\s+multinomial\\s+logit:\\s+chi2\\(3\\)\\s+=\\s+286\\.41\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")

  expect_identical(manual_tag(res, "E_COVAR"), "unstructured")
  expect_manual_num_approx(res, "E_LL", -4438.2887, tol = 1e-3)
  expect_manual_num_approx(res, "E_CHI2", 242.93, tol = 1e-2)
  expect_manual_num_approx(res, "E_CHI2C", 286.41, tol = 1e-2)
  expect_manual_num_approx(res, "E_DFC", 3, tol = 0)

  # estat sd
  sd_sec <- manual_section(res, "SD_START", "SD_END")
  expect_manual_row_approx(sd_sec, "^\\s*sd\\(u1\\)\\s+", c(1.063993, 0.0625694, 0.9481624, 1.193973), tol = 1e-3, label = "estat sd sd(u1)")
  expect_manual_row_approx(sd_sec, "^\\s*sd\\(u2\\)\\s+", c(1.050053, 0.0808731, 0.9029287, 1.221151), tol = 1e-3, label = "estat sd sd(u2)")
  expect_manual_row_approx(sd_sec, "^\\s*corr\\(u1,u2\\)\\s+", c(0.7045801, 0.0632646, 11.14, 0.000, 0.5581225, 0.8084624), tol = 1e-3, label = "estat sd corr(u1,u2)")

  # lrtest unstr indep
  lr_sec <- manual_section(res, "LR_START", "LR_END")
  expect_manual_output_match(lr_sec, "Assumption:\\s+indep\\s+nested\\s+within\\s+unstr")
  expect_manual_output_match(lr_sec, "LR\\s+chi2\\(1\\)\\s+=\\s+61\\.11")
  expect_manual_output_match(lr_sec, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_num_approx(res, "R_CHI2", 61.11, tol = 1e-2)
  expect_manual_num_approx(res, "R_DF", 1, tol = 0)
  expect_manual_num_approx(res, "R_P", 0.0000, tol = 1e-4)
})

test_that("xtmlogit: Example 3 conditional fixed-effects MNL model with rrr", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      'display "FE_START"',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, fe rrr",
      'display "FE_END"',
      'display "E_CMD=" e(cmd)',
      'display "E_MODEL=" e(model)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_IVAR=" e(ivar)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_BASELAB=" e(baselab)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_NDROP=" e(N_drop)',
      'display "E_NGDROP=" e(N_group_drop)',
      'display "E_NPERM=" e(nperm)',
      'display "E_RSAMPLE=" e(rsample)',
      'display "E_GMIN=" e(g_min)',
      'display "E_GAVG=" %10.4f e(g_avg)',
      'display "E_GMAX=" e(g_max)',
      'display "E_KOUT=" e(k_out)',
      'display "E_BASEOUT=" e(baseout)',
      'display "E_IBASEOUT=" e(ibaseout)',
      'display "E_DFM=" e(df_m)',
      'display "E_LL=" %14.6f e(ll)',
      'display "E_CHI2=" %10.4f e(chi2)',
      'display "E_P=" %10.6f e(p)',
      'display "E_CONV=" e(converged)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  fe_sec <- manual_section(res, "FE_START", "FE_END")
  expect_manual_output_match(fe_sec, "80\\s+groups\\s+\\(451\\s+obs\\)\\s+omitted")
  expect_manual_output_match(fe_sec, "Setting\\s+up\\s+26,168\\s+permutations:")
  expect_manual_output_match(fe_sec, "Fixed-effects\\s+multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+4,310")
  expect_manual_output_match(fe_sec, "Group\\s+variable:\\s+id\\s+Number\\s+of\\s+groups\\s+=\\s+720")
  expect_manual_output_match(fe_sec, "min\\s+=\\s+5")
  expect_manual_output_match(fe_sec, "avg\\s+=\\s+6\\.0")
  expect_manual_output_match(fe_sec, "max\\s+=\\s+7")
  expect_manual_output_match(fe_sec, "LR\\s+chi2\\(10\\)\\s+=\\s+103\\.29")
  expect_manual_output_match(fe_sec, "Log\\s+likelihood\\s+=\\s+-2136\\.2728\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(fe_sec, "Employed\\s+\\(base outcome\\)")

  # Out_of_labor_force RRR
  expect_manual_row_approx(fe_sec, "^\\s*Yes\\s+", c(1.800717, 0.2266555, 4.67, 0.000, 1.407036, 2.304549), tol = 1e-3, occurrence = 1, label = "FE OLF hhchild Yes")
  expect_manual_row_approx(fe_sec, "^\\s*age\\s+", c(0.9996159, 0.0147684, -0.03, 0.979, 0.9710854, 1.028985), tol = 1e-3, occurrence = 1, label = "FE OLF age")
  expect_manual_row_approx(fe_sec, "^\\s*hhincome\\s+", c(0.9878698, 0.0087391, -1.38, 0.168, 0.9708891, 1.005148), tol = 1e-3, occurrence = 1, label = "FE OLF hhincome")
  expect_manual_row_approx(fe_sec, "^\\s*Yes\\s+", c(1.663632, 0.166548, 5.08, 0.000, 1.367233, 2.024287), tol = 1e-3, occurrence = 2, label = "FE OLF hhsigno Yes")
  expect_manual_row_approx(fe_sec, "^\\s*Yes\\s+", c(0.6277743, 0.0491447, -5.95, 0.000, 0.5384781, 0.7318786), tol = 1e-3, occurrence = 3, label = "FE OLF bwinner Yes")

  # Unemployed RRR
  expect_manual_row_approx(fe_sec, "^\\s*Yes\\s+", c(1.177757, 0.1930267, 1.00, 0.318, 0.8541801, 1.623911), tol = 1e-3, occurrence = 4, label = "FE Unemp hhchild Yes")
  expect_manual_row_approx(fe_sec, "^\\s*age\\s+", c(1.006356, 0.0195273, 0.33, 0.744, 0.9688014, 1.045366), tol = 1e-3, occurrence = 2, label = "FE Unemp age")
  expect_manual_row_approx(fe_sec, "^\\s*hhincome\\s+", c(0.9706959, 0.0116513, -2.48, 0.013, 0.9481262, 0.9938029), tol = 1e-3, occurrence = 2, label = "FE Unemp hhincome")
  expect_manual_row_approx(fe_sec, "^\\s*Yes\\s+", c(1.124478, 0.1463356, 0.90, 0.367, 0.8713222, 1.451187), tol = 1e-3, occurrence = 5, label = "FE Unemp hhsigno Yes")
  expect_manual_row_approx(fe_sec, "^\\s*Yes\\s+", c(0.7795833, 0.0802992, -2.42, 0.016, 0.637069, 0.9539784), tol = 1e-3, occurrence = 6, label = "FE Unemp bwinner Yes")

  # Stored e() results (Stata 19 manual pp. 26-27)
  expect_identical(manual_tag(res, "E_CMD"), "xtmlogit")
  expect_identical(manual_tag(res, "E_MODEL"), "fe")
  expect_identical(manual_tag(res, "E_DEPVAR"), "estatus")
  expect_identical(manual_tag(res, "E_IVAR"), "id")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "LR")
  expect_identical(manual_tag(res, "E_BASELAB"), "Employed")
  expect_manual_num_approx(res, "E_N", 4310, tol = 0)
  expect_manual_num_approx(res, "E_NG", 720, tol = 0)
  expect_manual_num_approx(res, "E_NDROP", 451, tol = 0)
  expect_manual_num_approx(res, "E_NGDROP", 80, tol = 0)
  expect_manual_num_approx(res, "E_NPERM", 26168, tol = 0)
  expect_manual_num_approx(res, "E_RSAMPLE", 0, tol = 0)
  expect_manual_num_approx(res, "E_GMIN", 5, tol = 0)
  expect_manual_num_approx(res, "E_GAVG", 5.9861, tol = 0.05)
  expect_manual_num_approx(res, "E_GMAX", 7, tol = 0)
  expect_manual_num_approx(res, "E_KOUT", 3, tol = 0)
  expect_manual_num_approx(res, "E_BASEOUT", 3, tol = 0)
  expect_manual_num_approx(res, "E_IBASEOUT", 3, tol = 0)
  expect_manual_num_approx(res, "E_DFM", 10, tol = 0)
  expect_manual_num_approx(res, "E_LL", -2136.2728, tol = 1e-3)
  expect_manual_num_approx(res, "E_CHI2", 103.29, tol = 1e-2)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_CONV", 1, tol = 0)
})

test_that("xtmlogit: Example 4 FE estimation with random permutation sampling", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      'display "XTSET_START"',
      "xtset id year",
      'display "XTSET_END"',
      'display "RS_START"',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, fe rrr rsample(10, rseed(123))",
      'display "RS_END"',
      'display "E_RSAMPLE=" e(rsample)',
      'display "E_RSSIZE=" e(rssize)',
      'display "E_NPERM=" e(nperm)',
      'display "E_NPERM_S=" e(nperm_sampled)',
      'display "E_VCETYPE=" e(vcetype)',
      'display "E_CLUSTVAR=" e(clustvar)',
      'display "E_NCLUST=" e(N_clust)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_LL=" %14.6f e(ll)',
      'display "E_CHI2=" %10.4f e(chi2)',
      'display "E_P=" %10.6f e(p)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  xt_sec <- manual_section(res, "XTSET_START", "XTSET_END")
  expect_manual_output_match(xt_sec, "Panel\\s+variable:\\s+id\\s+\\(unbalanced\\)")
  expect_manual_output_match(xt_sec, "Time\\s+variable:\\s+year,\\s+2002\\s+to\\s+2014,\\s+but\\s+with\\s+gaps")
  expect_manual_output_match(xt_sec, "Delta:\\s+1\\s+unit")

  rs_sec <- manual_section(res, "RS_START", "RS_END")
  expect_manual_output_match(rs_sec, "option\\s+vce\\(\\)\\s+set\\s+to\\s+vce\\(robust\\)")
  expect_manual_output_match(rs_sec, "80\\s+groups\\s+\\(451\\s+obs\\)\\s+omitted")
  expect_manual_output_match(rs_sec, "Setting\\s+up\\s+3,495\\s+permutations:")
  expect_manual_output_match(rs_sec, "Fixed-effects\\s+multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+4,310")
  expect_manual_output_match(rs_sec, "Group\\s+variable:\\s+id\\s+Number\\s+of\\s+groups\\s+=\\s+720")
  # Single random permutation draw (`rsample(10, rseed(123))`): Stata's proprietary
  # permutation ordering/RNG draw sequence differs from Dodo's Mt64(123) partial
  # Fisher-Yates draw. All deterministic counts/metadata are exact; draw-dependent
  # pseudolikelihood, Wald chi2, and RRR estimates are checked against Monte Carlo
  # bounds matching R oracle draws around Stata's rseed(123) sample (-906.46, 72.91).
  expect_manual_row_approx(rs_sec, "Wald\\s+chi2\\(10\\)\\s*=\\s*", 72.91, tol = 12, label = "rsample Wald chi2")
  expect_manual_row_approx(rs_sec, "Log\\s+pseudolikelihood\\s*=\\s*", -906.45801, tol = 10, label = "rsample ll")
  expect_manual_output_match(rs_sec, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(rs_sec, "adjusted\\s+for\\s+720\\s+clusters\\s+in\\s+id")
  expect_manual_output_match(rs_sec, "\\bRobust\\b")

  # Out_of_labor_force Robust RRR (draw-dependent bounds around exact FE / R MC spread)
  expect_manual_row_approx(rs_sec, "^\\s*Yes\\s+", c(1.790876, 0.2663706, 3.92, 0.000, 1.338011, 2.397017), tol = c(0.25, 0.06, 1.0, 0.01, 0.20, 0.35), occurrence = 1, label = "rsample OLF hhchild Yes")
  expect_manual_row_approx(rs_sec, "^\\s*age\\s+", c(0.994506, 0.0167663, -0.33, 0.744, 0.9621816, 1.027916), tol = c(0.03, 0.005, 1.0, 0.4, 0.03, 0.03), occurrence = 1, label = "rsample OLF age")
  expect_manual_row_approx(rs_sec, "^\\s*hhincome\\s+", c(0.9858517, 0.0099036, -1.42, 0.156, 0.9666309, 1.005455), tol = c(0.02, 0.004, 1.0, 0.2, 0.02, 0.02), occurrence = 1, label = "rsample OLF hhincome")
  expect_manual_row_approx(rs_sec, "^\\s*Yes\\s+", c(1.559166, 0.1891864, 3.66, 0.000, 1.229162, 1.977769), tol = c(0.25, 0.06, 1.2, 0.02, 0.20, 0.35), occurrence = 2, label = "rsample OLF hhsigno Yes")
  expect_manual_row_approx(rs_sec, "^\\s*Yes\\s+", c(0.6304536, 0.0616622, -4.72, 0.000, 0.5204757, 0.7636702), tol = c(0.10, 0.02, 1.0, 0.01, 0.10, 0.12), occurrence = 3, label = "rsample OLF bwinner Yes")

  # Unemployed Robust RRR
  expect_manual_row_approx(rs_sec, "^\\s*Yes\\s+", c(1.186982, 0.2173595, 0.94, 0.349, 0.8290349, 1.699479), tol = c(0.25, 0.06, 1.0, 0.3, 0.20, 0.35), occurrence = 4, label = "rsample Unemp hhchild Yes")
  expect_manual_row_approx(rs_sec, "^\\s*age\\s+", c(0.9953453, 0.0215995, -0.21, 0.830, 0.9538986, 1.038593), tol = c(0.04, 0.006, 1.2, 0.5, 0.04, 0.04), occurrence = 2, label = "rsample Unemp age")
  expect_manual_row_approx(rs_sec, "^\\s*hhincome\\s+", c(0.9661192, 0.0127244, -2.62, 0.009, 0.9414989, 0.9913833), tol = c(0.02, 0.004, 1.0, 0.05, 0.02, 0.02), occurrence = 2, label = "rsample Unemp hhincome")
  expect_manual_row_approx(rs_sec, "^\\s*Yes\\s+", c(0.9267669, 0.1294269, -0.54, 0.586, 0.7048498, 1.218553), tol = c(0.25, 0.08, 1.5, 0.4, 0.20, 0.35), occurrence = 5, label = "rsample Unemp hhsigno Yes")
  expect_manual_row_approx(rs_sec, "^\\s*Yes\\s+", c(0.7490293, 0.088281, -2.45, 0.014, 0.5945326, 0.9436738), tol = c(0.15, 0.03, 1.0, 0.05, 0.15, 0.20), occurrence = 6, label = "rsample Unemp bwinner Yes")

  expect_manual_num_approx(res, "E_RSAMPLE", 1, tol = 0)
  expect_manual_num_approx(res, "E_RSSIZE", 10, tol = 0)
  expect_manual_num_approx(res, "E_NPERM", 26168, tol = 0)
  expect_manual_num_approx(res, "E_NPERM_S", 3495, tol = 0)
  expect_identical(manual_tag(res, "E_VCETYPE"), "Robust")
  expect_identical(manual_tag(res, "E_CLUSTVAR"), "id")
  expect_manual_num_approx(res, "E_NCLUST", 720, tol = 0)
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_manual_num_approx(res, "E_LL", -906.45801, tol = 10)
  expect_manual_num_approx(res, "E_CHI2", 72.91, tol = 12)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
})

test_that("xtmlogit: Example 5 Hausman test comparing FE and RE models", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, fe",
      "estimates store FE",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner",
      "estimates store RE",
      'display "H_START"',
      "hausman FE RE, alleqs",
      'display "H_END"',
      'display "R_CHI2=" %10.4f r(chi2)',
      'display "R_DF=" r(df)',
      'display "R_P=" %10.6f r(p)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  h_sec <- manual_section(res, "H_START", "H_END")
  expect_manual_row_approx(h_sec, "^\\s*1\\.hhchild\\s+", c(0.5881852, 0.4628125, 0.1253727, 0.0810809), tol = 1e-3, occurrence = 1, label = "hausman OLF 1.hhchild")
  expect_manual_row_approx(h_sec, "^\\s*age\\s+", c(-0.0003842, -0.004825, 0.0044408, 0.0131965), tol = 1e-3, occurrence = 1, label = "hausman OLF age")
  expect_manual_row_approx(h_sec, "^\\s*hhincome\\s+", c(-0.0122043, -0.0046922, -0.0075122, 0.0086532), tol = 1e-3, occurrence = 1, label = "hausman OLF hhincome")
  expect_manual_row_approx(h_sec, "^\\s*1\\.hhsigno\\s+", c(0.5090034, 0.4967056, 0.0122977, 0.0326296), tol = 1e-3, occurrence = 1, label = "hausman OLF 1.hhsigno")
  expect_manual_row_approx(h_sec, "^\\s*1\\.bwinner\\s+", c(-0.4655745, -0.4740919, 0.0085173, 0.0287868), tol = 1e-3, occurrence = 1, label = "hausman OLF 1.bwinner")

  expect_manual_row_approx(h_sec, "^\\s*1\\.hhchild\\s+", c(0.163612, -0.0401989, 0.203811, 0.1120618), tol = 1e-3, occurrence = 2, label = "hausman Unemp 1.hhchild")
  expect_manual_row_approx(h_sec, "^\\s*age\\s+", c(0.0063355, 0.0042644, 0.0020711, 0.0175947), tol = 1e-3, occurrence = 2, label = "hausman Unemp age")
  expect_manual_row_approx(h_sec, "^\\s*hhincome\\s+", c(-0.029742, -0.0308468, 0.0011048, 0.0117062), tol = 1e-3, occurrence = 2, label = "hausman Unemp hhincome")
  expect_manual_row_approx(h_sec, "^\\s*1\\.hhsigno\\s+", c(0.1173192, 0.0968, 0.0205192, 0.0520686), tol = 1e-3, occurrence = 2, label = "hausman Unemp 1.hhsigno")
  expect_manual_row_approx(h_sec, "^\\s*1\\.bwinner\\s+", c(-0.2489958, -0.2252587, -0.0237371, 0.0393297), tol = 1e-3, occurrence = 2, label = "hausman Unemp 1.bwinner")

  expect_manual_output_match(h_sec, "chi2\\(10\\)\\s+=\\s+\\(b-B\\)'\\[\\(V_b-V_B\\)\\^\\(-1\\)\\]\\(b-B\\)")
  expect_manual_output_match(h_sec, "=\\s+8\\.05")
  expect_manual_output_match(h_sec, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.6238")
  expect_manual_num_approx(res, "R_CHI2", 8.05, tol = 1e-2)
  expect_manual_num_approx(res, "R_DF", 10, tol = 0)
  expect_manual_num_approx(res, "R_P", 0.6238, tol = 1e-3)
})

test_that("xtmlogit: documented RE covariance structures and ghermite integration options", {
  # No printed estimation tables in the manual for these options; assert
  # documented e() metadata and successful estimation on estatus.dta.
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, covariance(shared)",
      'display "SH_COVAR=" e(covariance)',
      'display "SH_N=" e(N)',
      'display "SH_CONV=" e(converged)',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, covariance(identity)",
      'display "ID_COVAR=" e(covariance)',
      'display "ID_N=" e(N)',
      'display "ID_CONV=" e(converged)',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, covariance(exchangeable)",
      'display "EX_COVAR=" e(covariance)',
      'display "EX_N=" e(N)',
      'display "EX_CONV=" e(converged)',
      "xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, intmethod(ghermite) intpoints(7)",
      'display "GH_INTM=" e(intmethod)',
      'display "GH_NQUAD=" e(n_quad)',
      'display "GH_N=" e(N)',
      'display "GH_CONV=" e(converged)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "SH_COVAR"), "shared")
  expect_manual_num_approx(res, "SH_N", 4761, tol = 0)
  expect_manual_num_approx(res, "SH_CONV", 1, tol = 0)
  expect_identical(manual_tag(res, "ID_COVAR"), "identity")
  expect_manual_num_approx(res, "ID_N", 4761, tol = 0)
  expect_manual_num_approx(res, "ID_CONV", 1, tol = 0)
  expect_identical(manual_tag(res, "EX_COVAR"), "exchangeable")
  expect_manual_num_approx(res, "EX_N", 4761, tol = 0)
  expect_manual_num_approx(res, "EX_CONV", 1, tol = 0)
  expect_identical(manual_tag(res, "GH_INTM"), "ghermite")
  expect_manual_num_approx(res, "GH_NQUAD", 7, tol = 0)
  expect_manual_num_approx(res, "GH_N", 4761, tol = 0)
  expect_manual_num_approx(res, "GH_CONV", 1, tol = 0)
})
