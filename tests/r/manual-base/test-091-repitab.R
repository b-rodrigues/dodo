# Stata 19 Base Reference Manual — Epitab
# https://www.stata.com/manuals/repitab.pdf
#
# Covers:
#   - Example 1: iri (default mid-p, exact, reversed prevented fraction) + r()
#   - Example 2: ir on irxmpl, irxmpl2, irxmpl3 + r()
#   - Example 3: stratified ir on rm.dta + r()
#   - Examples 4-5: dollhill3.dta (by level(90), istandard pool, istandard ird,
#     estandard, standard(conswgt)) + r()
#   - Example 6: csi (exact, or exact, infant mortality table) + r()
#   - Example 7: cs on csxmpl.dta
#   - Examples 8-9: ugdp.dta (by, by or, istandard, standard(wgt), standard(wgt) rd) + r()
#   - Example 10: cci (exact, woolf, cornfield, level(90)) + r()
#   - Example 11: cc on ccxmpl.dta
#   - Examples 12, 16: downs.dta (woolf, tarone, istandard pool, estandard, standard(wgt)) + r()
#   - Examples 13-14: tabodds on bdesop.dta (alcohol, agegrp, tobacco, or, adjust) + r()
#   - Examples 15, 18: mhodds on bdesop.dta, bdendo11.dta (describe/reshape/tabulate), bdendo.dta + r()
#   - Example 17: mcci 8 8 3 8 + r()
#   - Independent R oracle verification of tables, stats, and homogeneity tests

test_that("Epitab: manual immediate-form examples 1, 6, and 10 with stored results", {
  res <- run_manual_example(
    c(
      "iri 41 15 28010 19017",
      'display "IRI1_IRD=" r(ird)',
      'display "IRI1_LB_IRD=" r(lb_ird)',
      'display "IRI1_UB_IRD=" r(ub_ird)',
      'display "IRI1_IRR=" r(irr)',
      'display "IRI1_LB_IRR=" r(lb_irr)',
      'display "IRI1_UB_IRR=" r(ub_irr)',
      'display "IRI1_AFE=" r(afe)',
      'display "IRI1_LB_AFE=" r(lb_afe)',
      'display "IRI1_UB_AFE=" r(ub_afe)',
      'display "IRI1_AFP=" r(afp)',
      'display "IRI1_P_LM=" r(p_lower_midp)',
      'display "IRI1_P_UM=" r(p_upper_midp)',
      'display "IRI1_P_2M=" r(p_twosided_midp)',
      'display "IRI1_P_LE=" r(p_lower_exact)',
      'display "IRI1_P_UE=" r(p_upper_exact)',
      'display "IRI1_P_2E=" r(p_twosided_exact)',
      "iri 41 15 28010 19017, exact",
      "iri 15 41 19017 28010",
      "csi 7 12 9 2, exact",
      'display "CSI6_RD=" r(rd)',
      'display "CSI6_LB_RD=" r(lb_rd)',
      'display "CSI6_UB_RD=" r(ub_rd)',
      'display "CSI6_RR=" r(rr)',
      'display "CSI6_LB_RR=" r(lb_rr)',
      'display "CSI6_UB_RR=" r(ub_rr)',
      'display "CSI6_AFE=" r(afe)',
      'display "CSI6_AFP=" r(afp)',
      'display "CSI6_P=" r(p)',
      'display "CSI6_CHI2=" r(chi2)',
      'display "CSI6_P1_EX=" r(p1_exact)',
      'display "CSI6_P_EX=" r(p_exact)',
      "csi 7 12 9 2, or exact",
      'display "CSI6_OR=" r(or)',
      'display "CSI6_LB_OR=" r(lb_or)',
      'display "CSI6_UB_OR=" r(ub_or)',
      "csi 618 422 4597 67093",
      "cci 4 386 4 1250, level(90)",
      'display "CCI10_OR=" r(or)',
      'display "CCI10_LB_OR=" r(lb_or)',
      'display "CCI10_UB_OR=" r(ub_or)',
      'display "CCI10_AFE=" r(afe)',
      'display "CCI10_LB_AFE=" r(lb_afe)',
      'display "CCI10_UB_AFE=" r(ub_afe)',
      'display "CCI10_AFP=" r(afp)',
      'display "CCI10_CHI2=" r(chi2)',
      'display "CCI10_P=" r(p)',
      'display "CCI10_P1_EX=" r(p1_exact)',
      'display "CCI10_P_EX=" r(p_exact)',
      "cci 4 386 4 1250, exact level(90)",
      "cci 4 386 4 1250, woolf level(90)",
      "cci 4 386 4 1250, cornfield level(90)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: iri.
  expect_manual_output_match(res, "Incidence-rate comparison")
  expect_manual_output_match(res, "Cases\\s+41\\s+15\\s+56")
  expect_manual_output_match(res, "Person-time\\s+28010\\s+19017\\s+47027")
  expect_manual_output_match(res, "Incidence rate\\s+\\.0014638\\s+\\.0007888\\s+\\.0011908")
  expect_manual_output_match(res, "Inc\\. rate diff\\.\\s+\\.000675\\s+\\.0000749\\s+\\.0012751")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+1\\.855759\\s+1\\.005684\\s+3\\.6093\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. ex\\.\\s+\\.4611368\\s+\\.0056519\\s+\\.722938\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.337618")
  expect_manual_output_match(res, "Adj Pr\\(Exposed cases <= 41\\)\\s+=\\s+0\\.9823 \\(lower one-sided\\)")
  expect_manual_output_match(res, "Adj Pr\\(Exposed cases >= 41\\)\\s+=\\s+0\\.0177 \\(upper one-sided\\)")
  expect_manual_output_match(res, "Two-sided p-value\\s+=\\s+0\\.0355")

  # Example 1 exact p-values.
  expect_manual_output_match(res, "Pr\\(Exposed cases <= 41\\)\\s+=\\s+0\\.9884")
  expect_manual_output_match(res, "Pr\\(Exposed cases >= 41\\)\\s+=\\s+0\\.0238")
  expect_manual_output_match(res, "Two-sided p-value\\s+=\\s+0\\.0477")

  # Example 1 prevented-fraction reversal.
  expect_manual_output_match(res, "Cases\\s+15\\s+41\\s+56")
  expect_manual_output_match(res, "Inc\\. rate diff\\.\\s+-\\.000675\\s+-\\.0012751\\s+-\\.0000749")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+\\.5388632\\s+\\.277062\\s+\\.9943481\\s+\\(exact\\)")
  expect_manual_output_match(res, "Prev\\. frac\\. ex\\.\\s+\\.4611368\\s+\\.0056519\\s+\\.722938")
  expect_manual_output_match(res, "Prev\\. frac\\. pop\\s+\\.1864767")

  # Example 1 stored results (Stata 19 repitab Stored results)
  expect_equal(manual_num(res, "IRI1_IRD"), 0.000675, tolerance = 1e-6)
  expect_equal(manual_num(res, "IRI1_LB_IRD"), 0.0000749, tolerance = 1e-6)
  expect_equal(manual_num(res, "IRI1_UB_IRD"), 0.0012751, tolerance = 1e-6)
  expect_equal(manual_num(res, "IRI1_IRR"), 1.855759, tolerance = 1e-5)
  expect_equal(manual_num(res, "IRI1_LB_IRR"), 1.005684, tolerance = 1e-5)
  expect_equal(manual_num(res, "IRI1_UB_IRR"), 3.6093, tolerance = 1e-4)
  expect_equal(manual_num(res, "IRI1_AFE"), 0.4611368, tolerance = 1e-5)
  expect_equal(manual_num(res, "IRI1_LB_AFE"), 0.0056519, tolerance = 1e-5)
  expect_equal(manual_num(res, "IRI1_UB_AFE"), 0.722938, tolerance = 1e-5)
  expect_equal(manual_num(res, "IRI1_AFP"), 0.337618, tolerance = 1e-5)
  expect_equal(manual_num(res, "IRI1_P_LM"), 0.9823, tolerance = 1e-4)
  expect_equal(manual_num(res, "IRI1_P_UM"), 0.0177, tolerance = 1e-4)
  expect_equal(manual_num(res, "IRI1_P_2M"), 0.0355, tolerance = 1e-4)
  expect_equal(manual_num(res, "IRI1_P_LE"), 0.9884, tolerance = 1e-4)
  expect_equal(manual_num(res, "IRI1_P_UE"), 0.0238, tolerance = 1e-4)
  expect_equal(manual_num(res, "IRI1_P_2E"), 0.0477, tolerance = 1e-4)

  # Example 6: csi.
  expect_manual_output_match(res, "Risk\\s+\\.4375\\s+\\.8571429\\s+\\.6333333")
  expect_manual_output_match(res, "Risk difference\\s+-\\.4196429\\s+-\\.7240828\\s+-\\.1152029")
  expect_manual_output_match(res, "Risk ratio\\s+\\.5104167\\s+\\.2814332\\s+\\.9257086")
  expect_manual_output_match(res, "Prev\\. frac\\. ex\\.\\s+\\.4895833\\s+\\.0742914\\s+\\.7185668")
  expect_manual_output_match(res, "Prev\\. frac\\. pop\\s+\\.2611111")
  expect_manual_output_match(res, "1-sided Fisher's exact P\\s+=\\s+0\\.0212")
  expect_manual_output_match(res, "2-sided Fisher's exact P\\s+=\\s+0\\.0259")
  expect_manual_output_match(res, "Odds ratio\\s+\\.1296296\\s+\\.0246\\d+\\s+\\.7180\\d+\\s+\\(Cornfield\\)")

  # Example 6 technical note: infant mortality (Fleiss, Levin, and Paik 2003)
  expect_manual_output_match(res, "Cases\\s+618\\s+422\\s+1040")
  expect_manual_output_match(res, "Risk\\s+\\.1185043\\s+\\.0062505\\s+\\.0142995")
  expect_manual_output_match(res, "Risk difference\\s+\\.1122539\\s+\\.1034617\\s+\\.121046")
  expect_manual_output_match(res, "Risk ratio\\s+18\\.95929\\s+16\\.80661\\s+21\\.38769")
  expect_manual_output_match(res, "Attr\\. frac\\. ex\\.\\s+\\.9472554\\s+\\.9404996\\s+\\.9532441")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.5628883")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*4327\\.92\\s+Pr>chi2\\s*=\\s*0\\.0000")

  # Example 6 stored results
  expect_equal(manual_num(res, "CSI6_RD"), -0.4196429, tolerance = 1e-6)
  expect_equal(manual_num(res, "CSI6_LB_RD"), -0.7240828, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_UB_RD"), -0.1152029, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_RR"), 0.5104167, tolerance = 1e-6)
  expect_equal(manual_num(res, "CSI6_LB_RR"), 0.2814332, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_UB_RR"), 0.9257086, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_AFE"), 0.4895833, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_AFP"), 0.2611111, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_P"), 0.0173347, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_CHI2"), 5.662167, tolerance = 1e-4)
  expect_equal(manual_num(res, "CSI6_P1_EX"), 0.0212, tolerance = 1e-4)
  expect_equal(manual_num(res, "CSI6_P_EX"), 0.0258871, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_OR"), 0.1296296, tolerance = 1e-5)
  expect_equal(manual_num(res, "CSI6_LB_OR"), 0.0246233, tolerance = 1e-4)
  expect_equal(manual_num(res, "CSI6_UB_OR"), 0.7180882, tolerance = 1e-4)

  # Example 10: cci (exact, woolf, cornfield).
  expect_manual_output_match(res, "Odds ratio\\s+3\\.238342\\s+\\.76984\\d*\\s+13\\.59\\d+\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. ex\\.\\s+\\.6912\\s+-\\.2989\\d+\\s+\\.9264\\d+\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.0070892")
  expect_manual_output_match(res, "chi2\\(1\\)\\s+=\\s+3\\.07\\s+Pr>chi2\\s+=\\s+0\\.0799")
  expect_manual_output_match(res, "1-sided Fisher's exact P\\s+=\\s+0\\.0964")
  expect_manual_output_match(res, "2-sided Fisher's exact P\\s+=\\s+0\\.0964")
  # Technical note p. 30: Woolf (1.01, 10.40) and Cornfield (1.07, 9.83);
  # fixed-point Cornfield iteration (|da| < 1e-3, Methods & Formulas p. 54) gives (1.0672, 9.826574).
  expect_manual_output_match(res, "Odds ratio\\s+3\\.238342\\s+1\\.00807\\s+10\\.40291\\s+\\(Woolf\\)")
  expect_manual_output_match(res, "Odds ratio\\s+3\\.238342\\s+1\\.0672\\s+9\\.826574\\s+\\(Cornfield\\)")

  # Example 10 stored results
  expect_equal(manual_num(res, "CCI10_OR"), 3.238342, tolerance = 1e-5)
  expect_equal(manual_num(res, "CCI10_LB_OR"), 0.7698467, tolerance = 1e-4)
  expect_equal(manual_num(res, "CCI10_UB_OR"), 13.59664, tolerance = 5e-3)
  expect_equal(manual_num(res, "CCI10_AFE"), 0.6912, tolerance = 1e-4)
  expect_equal(manual_num(res, "CCI10_LB_AFE"), -0.2989599, tolerance = 1e-4)
  expect_equal(manual_num(res, "CCI10_UB_AFE"), 0.9264524, tolerance = 1e-4)
  expect_equal(manual_num(res, "CCI10_AFP"), 0.0070892, tolerance = 1e-5)
  expect_equal(manual_num(res, "CCI10_CHI2"), 3.067707, tolerance = 1e-4)
  expect_equal(manual_num(res, "CCI10_P"), 0.0798621, tolerance = 1e-5)
  expect_equal(manual_num(res, "CCI10_P1_EX"), 0.0964, tolerance = 1e-4)
  expect_equal(manual_num(res, "CCI10_P_EX"), 0.0963734, tolerance = 1e-5)
})

test_that("Epitab: manual data-driven examples 2, 3, 7, 8, 11, and 12 with stored results", {
  res <- run_manual_example(
    c(
      'use "irxmpl.dta", clear',
      "list",
      "ir cases exposed time",
      'use "irxmpl2.dta", clear',
      "list",
      "ir cases exposed time",
      'use "irxmpl3.dta", clear',
      "list in 1/5",
      "ir cases exposed time",
      'use "rm.dta", clear',
      "list",
      "ir deaths male pyears, by(age)",
      'display "IR3_IRR=" r(irr)',
      'display "IR3_LB=" r(lb_irr)',
      'display "IR3_UB=" r(ub_irr)',
      'display "IR3_CRUDE=" r(crude)',
      'display "IR3_LB_CRUDE=" r(lb_crude)',
      'display "IR3_UB_CRUDE=" r(ub_crude)',
      'display "IR3_DF=" r(df)',
      'display "IR3_CHI2_MH=" r(chi2_mh)',
      'use "csxmpl.dta", clear',
      "list",
      "cs case exp [fweight=pop]",
      'use "ugdp.dta", clear',
      "list",
      "cs case exposed [fweight=pop], by(age)",
      'display "CS8_RR=" r(rr)',
      'display "CS8_LB_RR=" r(lb_rr)',
      'display "CS8_UB_RR=" r(ub_rr)',
      'display "CS8_CRUDE=" r(crude)',
      'display "CS8_CHI2_MH=" r(chi2_mh)',
      'display "CS8_DF=" r(df)',
      "cs case exposed [fweight=pop], by(age) or",
      'display "CS8OR_OR=" r(or)',
      'use "ccxmpl.dta", clear',
      "list",
      "cc case exposed [fweight=pop]",
      'use "downs.dta", clear',
      "list",
      "cc case exposed [fweight=pop], by(age) woolf",
      'display "CC12_OR=" r(or)',
      'display "CC12_LB_OR=" r(lb_or)',
      'display "CC12_UB_OR=" r(ub_or)',
      'display "CC12_CRUDE=" r(crude)',
      'display "CC12_CHI2=" r(chi2)',
      'display "CC12_P=" r(p)',
      "cc case exposed [fweight=pop], by(age) tarone",
      'display "CC12T_CHI2_T=" r(chi2_t)',
      'display "CC12T_DF_T=" r(df_t)'
    ),
    data = c("irxmpl", "irxmpl2", "irxmpl3", "rm", "csxmpl", "ugdp", "ccxmpl", "downs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 2: irxmpl, irxmpl2, and 5-row individual-level irxmpl3.
  expect_manual_output_match(res, "Cases\\s+15\\s+41\\s+56")
  expect_manual_output_match(res, "Person-time\\s+19017\\s+28010\\s+47027")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+\\.5388632")
  expect_manual_output_match(res, "Cases\\s+1\\s+1\\s+2")
  expect_manual_output_match(res, "Person-time\\s+19\\s+11\\s+30")
  expect_manual_output_match(res, "Inc\\. rate ratio\\s+\\.5789474")
  expect_gte(sum(grepl("Incidence-rate comparison", res$lines)), 3L)

  # Example 3: stratified incidence rates with Mantel-Haenszel combination.
  expect_manual_output_match(res, "Stratified incidence-rate analysis")
  expect_manual_output_match(res, "<65\\s+1\\.570844\\s+\\.6489373\\s+3\\.952809\\s+4\\.712465\\s+\\(exact\\)")
  expect_manual_output_match(res, "65\\+\\s+1\\.485862\\s+1\\.100305\\s+1\\.99584\\s+35\\.95147\\s+\\(exact\\)")
  expect_manual_output_match(res, "Crude\\s+1\\.099794\\s+\\.831437\\s+1\\.449306")
  expect_manual_output_match(res, "M- H combined\\s+1\\.49571\\s+1\\.141183\\s+1\\.960377")
  expect_manual_output_match(res, "Test of homogeneity \\(M- H\\): chi2\\(1\\) = 0\\.02\\s+Pr>chi2 = 0\\.8992")

  # Example 3 stored results
  expect_equal(manual_num(res, "IR3_IRR"), 1.49571, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR3_LB"), 1.141183, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR3_UB"), 1.960377, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR3_CRUDE"), 1.099794, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR3_LB_CRUDE"), 0.831437, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR3_UB_CRUDE"), 1.449306, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR3_DF"), 1)
  expect_equal(manual_num(res, "IR3_CHI2_MH"), 0.016053, tolerance = 5e-3)

  # Example 7: cs on the aggregated cohort table.
  expect_manual_output_match(res, "Cases\\s+7\\s+12\\s+19")
  expect_manual_output_match(res, "Noncases\\s+9\\s+2\\s+11")
  expect_manual_output_match(res, "Risk\\s+\\.4375\\s+\\.8571429\\s+\\.6333333")
  expect_manual_output_match(res, "Risk ratio\\s+\\.5104167\\s+\\.2814332\\s+\\.9257086")

  # Example 8: stratified risk ratios and odds ratios (manual p. 26-27).
  expect_manual_output_match(res, "<55\\s+1\\.811321\\s+\\.6112044\\s+5\\.367898\\s+2\\.345133")
  expect_manual_output_match(res, "55\\+\\s+1\\.192602\\s+\\.6712664\\s+2\\.11883\\s+8\\.568306")
  expect_manual_output_match(res, "Crude\\s+1\\.435574\\s+\\.8510221\\s+2\\.421645")
  expect_manual_output_match(res, "M- H combined\\s+1\\.325555\\s+\\.797907\\s+2\\.202132")
  expect_manual_output_match(res, "Test of homogeneity \\(M- H\\)\\s+chi2\\(1\\)\\s*=\\s*0\\.447\\s+Pr>chi2\\s*=\\s*0\\.5037")
  # Example 8 technical note: cs, by(age) or
  expect_manual_output_match(res, "<55\\s+1\\.877551\\s+\\.6238165\\s+5\\.637046\\s+2\\.168142\\s+\\(Cornfield\\)")
  expect_manual_output_match(res, "55\\+\\s+1\\.248355\\s+\\.6112772\\s+2\\.547411\\s+6\\.644809\\s+\\(Cornfield\\)")
  expect_manual_output_match(res, "Crude\\s+1\\.510673\\s+\\.8381198\\s+2\\.722012")
  expect_manual_output_match(res, "M- H combined\\s+1\\.403149\\s+\\.7625152\\s+2\\.582015")
  expect_manual_output_match(res, "Test of homogeneity \\(M- H\\)\\s+chi2\\(1\\)\\s*=\\s*0\\.347\\s+Pr>chi2\\s*=\\s*0\\.5556")
  expect_manual_output_match(res, "Mantel- Haenszel chi2\\(1\\)\\s*=\\s*1\\.19")

  # Example 8 stored results
  expect_equal(manual_num(res, "CS8_RR"), 1.325555, tolerance = 1e-5)
  expect_equal(manual_num(res, "CS8_LB_RR"), 0.797907, tolerance = 1e-5)
  expect_equal(manual_num(res, "CS8_UB_RR"), 2.202132, tolerance = 1e-5)
  expect_equal(manual_num(res, "CS8_CRUDE"), 1.435574, tolerance = 1e-5)
  expect_equal(manual_num(res, "CS8_CHI2_MH"), 0.447, tolerance = 1e-3)
  expect_equal(manual_num(res, "CS8_DF"), 1)
  expect_equal(manual_num(res, "CS8OR_OR"), 1.403149, tolerance = 1e-5)

  # Example 11: cc equivalent to cci.
  expect_manual_output_match(res, "Odds ratio\\s+3\\.238342\\s+\\.5996\\d+\\s+17\\.45\\d+\\s+\\(exact\\)")
  expect_manual_output_match(res, "Attr\\. frac\\. pop\\s+\\.0070892")

  # Example 12: stratified cc with Woolf intervals and Tarone test.
  expect_manual_output_match(res, "<35\\s+3\\.394231\\s+\\.9048403\\s+12\\.73242\\s+\\.7965957\\s+\\(Woolf\\)")
  expect_manual_output_match(res, "35\\+\\s+5\\.733333\\s+\\.5016418\\s+65\\.52706\\s+\\.1578947\\s+\\(Woolf\\)")
  expect_manual_output_match(res, "Crude\\s+3\\.501529\\s+1\\.110362\\s+11\\.04208")
  expect_manual_output_match(res, "M- H combined\\s+3\\.781172\\s+1\\.18734\\s+12\\.04142")
  expect_manual_output_match(res, "Mantel- Haenszel chi2\\(1\\)\\s+=\\s+5\\.81")
  expect_manual_output_match(res, "Test of homogeneity \\(M- H\\)\\s+chi2\\(1\\)\\s*=\\s*0\\.14\\s+Pr>chi2\\s*=\\s*0\\.7105")
  expect_manual_output_match(res, "Test of homogeneity \\(Tarone\\)\\s+chi2\\(1\\)\\s*=\\s*0\\.14\\s+Pr>chi2\\s*=\\s*0\\.7092")

  # Example 12 stored results
  expect_equal(manual_num(res, "CC12_OR"), 3.781172, tolerance = 1e-5)
  expect_equal(manual_num(res, "CC12_LB_OR"), 1.18734, tolerance = 1e-4)
  expect_equal(manual_num(res, "CC12_UB_OR"), 12.04142, tolerance = 1e-4)
  expect_equal(manual_num(res, "CC12_CRUDE"), 3.501529, tolerance = 1e-5)
  expect_equal(manual_num(res, "CC12_CHI2"), 5.81, tolerance = 0.01)
  expect_equal(manual_num(res, "CC12_P"), 0.0159, tolerance = 1e-4)
  expect_equal(manual_num(res, "CC12T_CHI2_T"), 0.14, tolerance = 0.01)
  expect_equal(manual_num(res, "CC12T_DF_T"), 1)
})

test_that("Epitab: manual standardized examples 4, 5, 9, and 16", {
  res <- run_manual_example(
    c(
      'use "dollhill3.dta", clear',
      "list",
      "ir deaths smokes pyears, by(age) level(90)",
      'display "IR4_IRR=" r(irr)',
      'display "IR4_CHI2_MH=" r(chi2_mh)',
      "ir deaths smokes pyears, by(age) level(90) istandard pool",
      'display "IR4_POOLED=" r(pooled)',
      'display "IR4_CHI2_P=" r(chi2_p)',
      "ir deaths smokes pyears, by(age) level(90) istandard ird",
      'display "IR4_IRD=" r(ird)',
      "generate conswgt = 1",
      "ir deaths smokes pyears, by(age) standard(conswgt)",
      "sort age smokes",
      "by age: generate wgt=pyears[_N]",
      "list in 1/4",
      "ir deaths smokes pyears, by(age) level(90) standard(wgt) ird",
      'display "IR5_WGT_IRD=" r(ird)',
      'use "ugdp.dta", clear',
      "cs case exposed [fweight=pop], by(age) istandard",
      "generate wgt = 1",
      "cs case exposed [fweight=pop], by(age) standard(wgt)",
      "cs case exposed [fweight=pop], by(age) standard(wgt) rd",
      'use "downs.dta", clear',
      "cc case exposed [fweight=pop], by(age) istandard pool",
      "cc case exposed [fweight=pop], by(age) estandard",
      "generate wgt = 1",
      "cc case exposed [fweight=pop], by(age) standard(wgt)"
    ),
    data = c("dollhill3", "ugdp", "downs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 4: dollhill3.dta M-H IRR & homogeneity (manual p. 20)
  expect_manual_output_match(res, "35[-–]44\\s+5\\.736638\\s+1\\.704271\\s+33\\.61646\\s+1\\.472169\\s+\\(exact\\)")
  expect_manual_output_match(res, "75[-–]84\\s+\\.9047304\\s+\\.6375194\\s+1\\.305412\\s+24\\.31435\\s+\\(exact\\)")
  expect_manual_output_match(res, "Crude\\s+1\\.719823\\s+1\\.437544\\s+2\\.0688")
  expect_manual_output_match(res, "M- H combined\\s+1\\.424682\\s+1\\.194375\\s+1\\.699399")
  expect_manual_output_match(res, "Test of homogeneity \\(M- H\\): chi2\\(4\\) = 10\\.41\\s+Pr>chi2 = 0\\.0340")
  expect_equal(manual_num(res, "IR4_IRR"), 1.424682, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR4_CHI2_MH"), 10.41166, tolerance = 1e-2)

  # Example 4: istandard pool (manual p. 21)
  expect_manual_output_match(res, "Pooled \\(direct\\)\\s+1\\.355343\\s+1\\.134356\\s+1\\.619382")
  expect_manual_output_match(res, "I\\. standardized\\s+1\\.417609\\s+1\\.186541\\s+1\\.693676")
  expect_manual_output_match(res, "Test of homogeneity \\(direct\\): chi2\\(4\\) = 10\\.20\\s+Pr>chi2 = 0\\.0372")
  expect_equal(manual_num(res, "IR4_POOLED"), 1.355343, tolerance = 1e-5)
  expect_equal(manual_num(res, "IR4_CHI2_P"), 10.19906, tolerance = 1e-2)

  # Example 4: istandard ird (manual p. 21)
  expect_manual_output_match(res, "I\\. standardized\\s+\\.0013047\\s+\\.000712\\s+\\.0018974")
  expect_equal(manual_num(res, "IR4_IRD"), 0.0013047, tolerance = 1e-6)

  # Example 5: standard(conswgt) and standard(wgt) ird (manual p. 22)
  expect_manual_output_match(res, "Standardized\\s+1\\.155026\\s+\\.9006199\\s+1\\.481295")
  expect_manual_output_match(res, "Standardized\\s+\\.0013047\\s+\\.000712\\s+\\.0018974")
  expect_equal(manual_num(res, "IR5_WGT_IRD"), 0.0013047, tolerance = 1e-6)

  # Example 9: cs standardized RR and RD on ugdp.dta (manual p. 28)
  expect_manual_output_match(res, "I\\. Standardized\\s+1\\.312122\\s+\\.7889772\\s+2\\.182147")
  expect_manual_output_match(res, "Standardized\\s+1\\.304737\\s+\\.7844994\\s+2\\.169967")
  expect_manual_output_match(res, "<55\\s+\\.033805\\s+-\\.0278954\\s+\\.0955055\\s+1")
  expect_manual_output_match(res, "55\\+\\s+\\.0362545\\s+-\\.0809204\\s+\\.1534294\\s+1")
  expect_manual_output_match(res, "Crude\\s+\\.0446198\\s+-\\.0192936\\s+\\.1085332")
  expect_manual_output_match(res, "Standardized\\s+\\.0350298\\s+-\\.0311837\\s+\\.1012432")

  # Example 16: cc standardized OR on downs.dta (manual p. 42-43)
  expect_manual_output_match(res, "Pooled \\(direct\\)\\s+3\\.824166\\s+1\\.196437\\s+12\\.22316")
  expect_manual_output_match(res, "I\\. Standardized\\s+3\\.779749\\s+1\\.180566\\s+12\\.10141")
  expect_manual_output_match(res, "Test of homogeneity \\(direct\\)\\s+chi2\\(1\\)\\s*=\\s*0\\.14\\s+Pr>chi2\\s*=\\s*0\\.7109")
  expect_manual_output_match(res, "E\\. Standardized\\s+3\\.979006\\s+1\\.176096\\s+13\\.46191")
  expect_manual_output_match(res, "Standardized\\s+5\\.275104\\s+\\.6233794\\s+44\\.6385")
})

test_that("Epitab: regression technical notes (poisson on rm, logistic on ugdp/downs) and Ex 18 data prep", {
  res <- run_manual_example(
    c(
      'use "rm.dta", clear',
      "poisson deaths male age, exposure(pyears) irr",
      "poisson deaths male age male#c.age, exposure(pyears) irr",
      'use "ugdp.dta", clear',
      "logistic case exposed age [fweight=pop]",
      'use "downs.dta", clear',
      "logistic case exposed age [fweight=pop]",
      "logistic case exposed age c.age#exposed [fweight=pop]",
      'use "bdendo11.dta", clear',
      "describe",
      "keep fail est set",
      "reshape wide est, i(set) j(fail)",
      "rename est1 case",
      "rename est0 control",
      "label variable case case",
      "label variable control control",
      "tabulate case control"
    ),
    data = c("rm", "ugdp", "downs", "bdendo11")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 3 technical note: poisson on rm.dta (manual p. 17-18)
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*164\\.01")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-10\\.733944")
  expect_manual_row_approx(res, "^\\s*male\\s+", c(1.495096, 0.2060997, 2.92, 0.004, 1.141118, 1.95888), tol = 1e-4, label = "rm poisson male")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(8.888775, 1.934943, 10.04, 0.000, 5.801616, 13.61867), tol = 1e-4, label = "rm poisson age")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0006805, 0.0002908), tol = 1e-6, label = "rm poisson _cons")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s*=\\s*164\\.03")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-10\\.725904")
  expect_manual_row_approx(res, "^\\s*Male#c\\.age\\s+", c(0.9459, 0.41539, -0.13, 0.899, 0.3999832, 2.236911), tol = 1e-4, label = "rm poisson inter")

  # Example 8 technical note: logistic on ugdp.dta (manual p. 27)
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*22\\.47")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-142\\.6212")
  expect_manual_row_approx(res, "^\\s*exposed\\s+", c(1.404674, 0.4374454, 1.09, 0.275, 0.7629451, 2.586175), tol = 1e-4, label = "ugdp logistic exposed")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(4.216299, 1.431519, 4.24, 0.000, 2.167361, 8.202223), tol = 1e-4, label = "ugdp logistic age")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0513818, 0.0170762), tol = 1e-5, label = "ugdp logistic _cons")

  # Example 12 technical note: logistic on downs.dta (manual p. 34-35)
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*8\\.74")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-81\\.517532")
  expect_manual_row_approx(res, "^\\s*exposed\\s+", c(3.787779, 2.241922, 2.25, 0.024, 1.187334, 12.0836), tol = 1e-4, label = "downs logistic exposed")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(4.582857, 2.717352, 2.57, 0.010, 1.433594, 14.65029), tol = 1e-4, label = "downs logistic age")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s*=\\s*8\\.87")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-81\\.451332")
  expect_manual_row_approx(res, "^\\s*exposed\\s+", c(3.394231, 2.289544, 1.81, 0.070, 0.9048403, 12.73242), tol = 1e-4, label = "downs logistic int exposed")
  expect_manual_row_approx(res, "^\\s*1\\.exposed#c\\.age\\s+", c(1.689141, 2.388785, 0.37, 0.711, 0.1056563, 27.0045), tol = 1e-4, label = "downs logistic int term")

  # Example 18 data preparation: describe, reshape wide, tabulate (manual p. 45-46)
  expect_manual_output_match(res, "Observations:\\s+126")
  expect_manual_output_match(res, "Variables:\\s+13")
  expect_manual_row_approx(res, "^\\s*0\\s+", c(4, 3, 7), tol = 0, label = "ex18 tab row 0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(29, 27, 56), tol = 0, label = "ex18 tab row 1")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(33, 30, 63), tol = 0, label = "ex18 tab total")
})

test_that("Epitab: manual examples 13-14 (tabodds)", {
  res <- run_manual_example(
    c(
      'use "bdesop.dta", clear',
      "tabodds case alcohol [fweight=freq]",
      'display "TO_CHI2_HOM=" r(chi2_hom)',
      'display "TO_P_HOM=" r(p_hom)',
      'display "TO_DF_HOM=" r(df_hom)',
      'display "TO_CHI2_TR=" r(chi2_tr)',
      'display "TO_P_TR=" r(p_trend)',
      "tabodds case agegrp [fweight=freq]",
      "tabodds case tobacco [fweight=freq]",
      "tabodds case alcohol [fweight=freq], or",
      "tabodds case alcohol [fweight=freq], adjust(age)",
      "tabodds case alcohol [fweight=freq], adjust(tobacco)"
    ),
    data = c("bdesop")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 13: alcohol odds (manual p. 37)
  expect_manual_output_match(res, "0[-–]\\s*39\\s+29\\s+386\\s+0\\.07513\\s+0\\.05151\\s+0\\.10957")
  expect_manual_output_match(res, "120\\+\\s+45\\s+22\\s+2\\.04545\\s+1\\.22843\\s+3\\.40587")
  expect_manual_output_match(res, "chi2\\(3\\)\\s*=\\s*158\\.79")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*152\\.97")
  expect_equal(manual_num(res, "TO_CHI2_HOM"), 158.79, tolerance = 0.01)
  expect_equal(manual_num(res, "TO_DF_HOM"), 3)
  expect_equal(manual_num(res, "TO_P_HOM"), 0, tolerance = 1e-4)
  expect_equal(manual_num(res, "TO_CHI2_TR"), 152.97, tolerance = 0.01)
  expect_equal(manual_num(res, "TO_P_TR"), 0, tolerance = 1e-4)

  # Example 13: agegrp and tobacco (manual p. 38)
  expect_manual_output_match(res, "chi2\\(5\\)\\s*=\\s*96\\.94")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*83\\.37")
  expect_manual_output_match(res, "chi2\\(3\\)\\s*=\\s*29\\.33")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*26\\.93")

  # Example 14: unadjusted OR, adjust(agegrp), adjust(tobacco) (manual p. 39-40)
  expect_manual_output_match(res, "120\\+\\s+27\\.225705\\s+160\\.41\\s+0\\.0000\\s+12\\.507808\\s+59\\.262107")
  expect_manual_output_match(res, "120\\+\\s+28\\.570426\\s+139\\.70\\s+0\\.0000\\s+12\\.146409\\s+67\\.202514")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*135\\.09")
  expect_manual_output_match(res, "120\\+\\s+19\\.919526\\s+123\\.93\\s+0\\.0000\\s+9\\.443830\\s+42\\.015528")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*135\\.04")
})

test_that("Epitab: manual examples 15 and 18 (mhodds)", {
  res <- run_manual_example(
    c(
      'use "bdesop.dta", clear',
      "mhodds case alcohol agegrp [fweight=freq]",
      'display "MH15_OR=" r(or)',
      'display "MH15_CHI2=" r(chi2)',
      'display "MH15_P=" r(p)',
      "mhodds case alcohol agegrp [fweight=freq], by(tobacco)",
      "mhodds case tobacco agegrp [fweight=freq], by(alcohol)",
      "egen alctob = group(alcohol tobacco)",
      "mhodds case alctob [fweight=freq], compare(16,1)",
      'use "bdendo11.dta", clear',
      "mhodds fail est set",
      "generate age3 = agegrp",
      "recode age3 1/2=1 3/4=2 5/6=3",
      "mhodds fail est set, by(age3)",
      'use "bdendo.dta", clear',
      "mhodds fail est set",
      "generate age3 = agegrp",
      "recode age3 1/2=1 3/4=2 5/6=3",
      "mhodds fail est set, by(age3)"
    ),
    data = c("bdesop", "bdendo11", "bdendo")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 15 (manual p. 40-42)
  expect_manual_output_match(res, "2\\.845895\\s+135\\.09\\s+0\\.0000\\s+2\\.385749\\s+3\\.394792")
  expect_equal(manual_num(res, "MH15_OR"), 2.845895, tolerance = 1e-5)
  expect_equal(manual_num(res, "MH15_CHI2"), 135.09, tolerance = 0.01)
  expect_equal(manual_num(res, "MH15_P"), 0, tolerance = 1e-4)
  expect_manual_output_match(res, "2\\.751236\\s+118\\.37\\s+0\\.0000\\s+2\\.292705\\s+3\\.301471")
  expect_manual_output_match(res, "chi2\\(3\\)\\s*=\\s*5\\.46")
  expect_manual_output_match(res, "1\\.553437\\s+20\\.07\\s+0\\.0000\\s+1\\.281160\\s+1\\.883580")
  expect_manual_output_match(res, "chi2\\(3\\)\\s*=\\s*5\\.26")
  expect_manual_output_match(res, "93\\.333333\\s+103\\.21\\s+0\\.0000\\s+14\\.766136\\s+589\\.938431")

  # Example 18 (manual p. 45-47)
  expect_manual_output_match(res, "9\\.666667\\s+21\\.12\\s+0\\.0000\\s+2\\.944702\\s+31\\.733072")
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*0\\.41")
  expect_manual_output_match(res, "8\\.461538\\s+31\\.16\\s+0\\.0000\\s+3\\.437773\\s+20\\.826746")
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*1\\.41")
  expect_manual_output_match(res, "Pr>chi2\\s*=\\s*0\\.4943")
})

test_that("Epitab: manual example 17 (mcci) with stored results", {
  res <- run_manual_example(
    c(
      "mcci 8 8 3 8",
      'display "MCC_CHI2=" r(chi2)',
      'display "MCC_P_EX=" r(p_exact)',
      'display "MCC_OR=" r(or)',
      'display "MCC_LB_OR=" r(lb_or)',
      'display "MCC_UB_OR=" r(ub_or)',
      'display "MCC_DF=" r(D_f)',
      'display "MCC_RF=" r(R_f)',
      'display "MCC_RDF=" r(RD_f)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "McNemar's chi2\\(1\\)\\s*=\\s*2\\.27\\s+Prob > chi2\\s*=\\s*0\\.1317")
  expect_manual_output_match(res, "Exact McNemar significance probability\\s*=\\s*0\\.2266")
  expect_manual_output_match(res, "Cases\\s+\\.5925926")
  expect_manual_output_match(res, "Controls\\s+\\.4074074")
  expect_manual_output_match(res, "difference\\s+\\.1851852\\s+-\\.0822542\\s+\\.4526246")
  expect_manual_output_match(res, "ratio\\s+1\\.454545\\s+\\.891101\\s+2\\.374257")
  expect_manual_output_match(res, "rel\\. diff\\.\\s+\\.3125\\s+-\\.0243688\\s+\\.6493688")
  expect_manual_output_match(res, "odds ratio\\s+2\\.666667\\s+\\.6400364\\s+15\\.6064\\s+\\(exact\\)")

  expect_equal(manual_num(res, "MCC_CHI2"), 2.272727, tolerance = 1e-3)
  expect_equal(manual_num(res, "MCC_P_EX"), 0.2266, tolerance = 1e-4)
  expect_equal(manual_num(res, "MCC_OR"), 2.666667, tolerance = 1e-5)
  expect_equal(manual_num(res, "MCC_LB_OR"), 0.6400364, tolerance = 1e-4)
  expect_equal(manual_num(res, "MCC_UB_OR"), 15.6064, tolerance = 1e-3)
  expect_equal(manual_num(res, "MCC_DF"), 0.1851852, tolerance = 1e-5)
  expect_equal(manual_num(res, "MCC_RF"), 1.454545, tolerance = 1e-5)
  expect_equal(manual_num(res, "MCC_RDF"), 0.3125, tolerance = 1e-5)
})

test_that("Epitab: R oracle recomputes the manual tables and test statistics", {
  # Example 1: incidence-rate ratio, difference, attributable fractions, and
  # exact/mid-p binomial tests conditional on total cases.
  a <- 41; b <- 15; t1 <- 28010; t0 <- 19017
  n <- a + b
  p1 <- a / t1; p0 <- b / t0
  irr <- p1 / p0
  expect_equal(p1, 0.001463763, tolerance = 5e-8)
  expect_equal(p0, 0.000788768, tolerance = 5e-8)
  expect_equal(irr, 1.855759, tolerance = 5e-6)
  expect_equal(p1 - p0, 0.000675, tolerance = 1e-6)
  expect_equal(1 - 1 / irr, 0.4611368, tolerance = 5e-7)
  expect_equal((1 - 1 / irr) * a / n, 0.337618, tolerance = 5e-7)
  p_null <- t1 / (t1 + t0)
  pk <- dbinom(a, n, p_null)
  expect_equal(pbinom(a, n, p_null), 0.9884, tolerance = 5e-5)
  expect_equal(pbinom(a - 1, n, p_null, lower.tail = FALSE), 0.0238,
               tolerance = 5e-5)
  expect_equal(pbinom(a, n, p_null) - 0.5 * pk, 0.9823, tolerance = 5e-5)
  expect_equal(pbinom(a - 1, n, p_null, lower.tail = FALSE) - 0.5 * pk,
               0.0177, tolerance = 5e-5)
  bt <- binom.test(a, n)
  p_ci <- as.numeric(bt$conf.int)
  expect_equal((p_ci / (1 - p_ci)) / (t1 / t0),
               c(1.005684, 3.6093), tolerance = 5e-5)

  # Example 4: dollhill3.dta Mantel-Haenszel IRR and Wald/direct homogeneity tests.
  dh <- as.data.frame(haven::read_dta(manual_data_path("dollhill3")))
  a_d <- dh$deaths[dh$smokes == 1]; b_d <- dh$deaths[dh$smokes == 0]
  t1_d <- dh$pyears[dh$smokes == 1]; t0_d <- dh$pyears[dh$smokes == 0]
  mh_d <- sum(a_d * t0_d / (t1_d + t0_d)) / sum(b_d * t1_d / (t1_d + t0_d))
  irr_d <- (a_d / t1_d) / (b_d / t0_d)
  vl_d <- 1 / a_d + 1 / b_d
  wl_d <- 1 / vl_d
  expect_equal(mh_d, 1.424682, tolerance = 1e-6)
  expect_equal(sum((log(irr_d) - log(mh_d))^2 / vl_d), 10.41166, tolerance = 1e-4)
  expect_equal(pchisq(sum((log(irr_d) - log(mh_d))^2 / vl_d), 4, lower.tail = FALSE),
               0.0340, tolerance = 1e-4)
  lmh_d <- sum(wl_d * log(irr_d)) / sum(wl_d)
  expect_equal(exp(lmh_d), 1.355343, tolerance = 1e-6)
  expect_equal(sum(wl_d * (log(irr_d) - lmh_d)^2), 10.19906, tolerance = 1e-4)

  # Example 6: cohort risk comparison and Fisher exact p-values.
  cs <- matrix(c(7, 9, 12, 2), nrow = 2, byrow = TRUE)
  risk_e <- cs[1, 1] / sum(cs[1, ])
  risk_u <- cs[2, 1] / sum(cs[2, ])
  expect_equal(risk_e, 0.4375)
  expect_equal(risk_u, 0.8571429, tolerance = 5e-8)
  expect_equal(risk_e / risk_u, 0.5104167, tolerance = 5e-8)
  expect_equal(risk_e - risk_u, -0.4196429, tolerance = 5e-8)
  expect_equal(1 - risk_e / risk_u, 0.4895833, tolerance = 5e-8)
  expect_equal((1 - risk_e / risk_u) * sum(cs[1, ]) / sum(cs), 0.2611111,
               tolerance = 5e-8)
  expect_equal(fisher.test(cs, alternative = "less")$p.value, 0.0212,
               tolerance = 5e-5)
  expect_equal(fisher.test(cs)$p.value, 0.0259, tolerance = 5e-5)

  # Example 10: case-control odds ratio, chi2, and Woolf interval.
  cc <- matrix(c(4, 386, 4, 1250), nrow = 2, byrow = TRUE)
  or <- (cc[1, 1] * cc[2, 2]) / (cc[1, 2] * cc[2, 1])
  expect_equal(or, 3.238342, tolerance = 5e-7)
  chi2_cc <- suppressWarnings(chisq.test(cc, correct = FALSE)$statistic)
  expect_equal(unname(chi2_cc), 3.0677, tolerance = 5e-4)
  expect_equal(fisher.test(cc)$p.value, 0.0964, tolerance = 5e-5)
  se_log_or <- sqrt(sum(1 / cc))
  expect_equal(exp(log(or) + c(-1, 1) * qnorm(0.95) * se_log_or),
               c(1.00807, 10.40291), tolerance = 5e-5)

  # Example 3: stratified incidence rates and Mantel-Haenszel IRR.
  rm <- as.data.frame(haven::read_dta(manual_data_path("rm")))
  age <- as.integer(rm$age)
  irr_by_age <- vapply(sort(unique(age)), function(a) {
    s <- rm[age == a, ]
    (s$deaths[s$male == 1] / s$pyears[s$male == 1]) /
      (s$deaths[s$male == 0] / s$pyears[s$male == 0])
  }, numeric(1))
  expect_equal(irr_by_age, c(1.570844, 1.485862), tolerance = 5e-6)
  mh_weights <- vapply(sort(unique(age)), function(a) {
    s <- rm[age == a, ]
    d0 <- s$deaths[s$male == 0]
    t1 <- s$pyears[s$male == 1]
    t0 <- s$pyears[s$male == 0]
    d0 * t1 / (t1 + t0)
  }, numeric(1))
  expect_equal(mh_weights, c(4.712465, 35.95147), tolerance = 5e-5)
  expect_equal(sum(irr_by_age * mh_weights) / sum(mh_weights), 1.49571,
               tolerance = 5e-6)

  # Example 8: stratified cumulative-incidence risk ratios.
  ug <- as.data.frame(haven::read_dta(manual_data_path("ugdp")))
  ug_age <- as.integer(ug$age)
  rr_by_age <- vapply(sort(unique(ug_age)), function(a) {
    s <- ug[ug_age == a, ]
    r1 <- sum(s$pop[s$case == 1 & s$exposed == 1]) / sum(s$pop[s$exposed == 1])
    r0 <- sum(s$pop[s$case == 1 & s$exposed == 0]) / sum(s$pop[s$exposed == 0])
    r1 / r0
  }, numeric(1))
  expect_equal(rr_by_age, c(1.811321, 1.192602), tolerance = 5e-6)
  mh_cs <- vapply(sort(unique(ug_age)), function(a) {
    s <- ug[ug_age == a, ]
    a0 <- sum(s$pop[s$case == 1 & s$exposed == 0])
    n1 <- sum(s$pop[s$exposed == 1])
    n0 <- sum(s$pop[s$exposed == 0])
    a0 * n1 / (n1 + n0)
  }, numeric(1))
  expect_equal(mh_cs, c(2.345133, 8.568306), tolerance = 5e-5)
  expect_equal(sum(rr_by_age * mh_cs) / sum(mh_cs), 1.325555, tolerance = 5e-6)

  # Example 12: stratified case-control odds ratios.
  downs <- as.data.frame(haven::read_dta(manual_data_path("downs")))
  d_age <- as.integer(downs$age)
  or_by_age <- vapply(sort(unique(d_age)), function(a) {
    s <- downs[d_age == a, ]
    a1 <- sum(s$pop[s$case == 1 & s$exposed == 1])
    b1 <- sum(s$pop[s$case == 1 & s$exposed == 0])
    c1 <- sum(s$pop[s$case == 0 & s$exposed == 1])
    d1 <- sum(s$pop[s$case == 0 & s$exposed == 0])
    a1 * d1 / (b1 * c1)
  }, numeric(1))
  expect_equal(or_by_age, c(3.394231, 5.733333), tolerance = 5e-6)

  # Example 17: McNemar's test and matched odds ratio.
  expect_equal((8 - 3)^2 / (8 + 3), 2.272727, tolerance = 1e-5)
  expect_equal(pchisq((8 - 3)^2 / (8 + 3), 1, lower.tail = FALSE), 0.1317, tolerance = 1e-4)
  expect_equal(binom.test(8, 11)$p.value, 0.2266, tolerance = 1e-4)
  expect_equal(8 / 3, 2.666667, tolerance = 1e-5)
  expect_equal(16 / 27 - 11 / 27, 0.1851852, tolerance = 1e-6)
  expect_equal((16 / 27) / (11 / 27), 1.454545, tolerance = 1e-6)
  expect_equal((8 - 3) / (8 + 8), 0.3125, tolerance = 1e-6)
})
