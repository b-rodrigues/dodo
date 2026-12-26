# Stata 19 Base Reference Manual — reg3
# https://www.stata.com/manuals/rreg3.pdf
#
# Examples covered:
#   Example 1: Simple Klein 2-equation system (klein.dta)
#   Example 2: Supply and demand (supDem.dta) — regress, ivregress 2sls, reg3 with globals,
#              duplicate depvar auto-naming (2quantity), explicit equation names
#   Example 3: Full Klein model with lags, endog()/exog(), inst(), and global macros (klein2.dta)
#   Example 3b: Iterated 3SLS (ireg3) with full variable names (kleinfull.dta)
#   Example 4: Within-equation and cross-equation constraints with ireg3 (kleinfull.dta)

test_that("reg3 Ex 1: simple Klein two-equation system", {
  res <- run_manual_example(
    c(
      'use "klein.dta", clear',
      "reg3 (consump wagepriv wagegovt) (wagepriv consump govt capital1)"
    ),
    data = c("klein")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Three-stage least-squares regression")
  expect_manual_output_match(res, "consump\\s+22\\s+2\\s+1\\.776297\\s+0\\.9388\\s+208\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "wagepriv\\s+22\\s+3\\s+2\\.372443\\s+0\\.8542\\s+80\\.04\\s+0\\.0000")
  # consump
  expect_manual_output_match(res, "wagepriv\\s+\\.8012754\\s+\\.1279329\\s+6\\.26\\s+0\\.000\\s+\\.5505314\\s+1\\.052019")
  expect_manual_output_match(res, "wagegovt\\s+1\\.029531\\s+\\.3048424\\s+3\\.38\\s+0\\.001\\s+\\.432051\\s+1\\.627011")
  expect_manual_output_match(res, "_cons\\s+19\\.3559\\s+3\\.583772\\s+5\\.40\\s+0\\.000\\s+12\\.33184\\s+26\\.37996")
  # wagepriv
  expect_manual_output_match(res, "consump\\s+\\.4026076\\s+\\.2567312\\s+1\\.57\\s+0\\.117\\s+-\\.1005764\\s+\\.9057916")
  expect_manual_output_match(res, "govt\\s+1\\.177792\\s+\\.5421253\\s+2\\.17\\s+0\\.030\\s+\\.1152461\\s+2\\.240338")
  expect_manual_output_match(res, "capital1\\s+-\\.0281145\\s+\\.0572111\\s+-0\\.49\\s+0\\.623\\s+-\\.1402462\\s+\\.0840173")
  expect_manual_output_match(res, "_cons\\s+14\\.63026\\s+10\\.26693\\s+1\\.42\\s+0\\.154\\s+-5\\.492552\\s+34\\.75306")
  expect_manual_output_match(res, "Endogenous:\\s+consump wagepriv")
  expect_manual_output_match(res, "Exogenous:\\s+wagegovt govt capital1")
})

test_that("reg3 Ex 2: supply and demand — OLS, 2SLS, 3SLS with globals and naming", {
  res <- run_manual_example(
    c(
      'use "supDem.dta", clear',
      "regress quantity price pcompete income",
      "regress quantity price praw",
      "ivregress 2sls quantity (price = praw) pcompete income",
      "ivregress 2sls quantity (price = pcompete income) praw",
      'global demand "(qDemand: quantity price pcompete income)"',
      'global supply "(qSupply: quantity price praw)"',
      "reg3 $demand $supply, endog(price)",
      "reg3 (quantity price pcompete income) (quantity price praw), endog(price)",
      "reg3 (qDemand: quantity price pcompete income) (qSupply: quantity price praw), endog(price)"
    ),
    data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # OLS demand
  expect_manual_output_match(res, "F\\(3,\\s*45\\)\\s*=\\s*1\\.00")
  expect_manual_output_match(res, "Prob > F\\s+=\\s+0\\.4004")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.0627")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+2\\.7747")
  expect_manual_output_match(res, "price\\s+\\.1186265\\s+\\.1716014\\s+0\\.69\\s+0\\.493\\s+-\\.2269965\\s+\\.4642496")
  expect_manual_output_match(res, "pcompete\\s+\\.0946416\\s+\\.1200815\\s+0\\.79\\s+0\\.435\\s+-\\.1472149\\s+\\.3364981")
  expect_manual_output_match(res, "income\\s+\\.0785339\\s+\\.1159867\\s+0\\.68\\s+0\\.502\\s+-\\.1550754\\s+\\.3121432")
  expect_manual_output_match(res, "_cons\\s+7\\.563261\\s+5\\.019479\\s+1\\.51\\s+0\\.139\\s+-2\\.54649\\s+17\\.67301")
  # OLS supply
  expect_manual_output_match(res, "F\\(2,\\s*46\\)\\s*=\\s*35\\.71")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6082")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+1\\.7742")
  expect_manual_output_match(res, "price\\s+\\.724675\\s+\\.1095657\\s+6\\.61\\s+0\\.000\\s+\\.5041307\\s+\\.9452192")
  expect_manual_output_match(res, "praw\\s+-\\.8674796\\s+\\.1066114\\s+-8\\.14\\s+0\\.000\\s+-1\\.082077\\s+-\\.652882")
  expect_manual_output_match(res, "_cons\\s+-6\\.97291\\s+3\\.323105\\s+-2\\.10\\s+0\\.041\\s+-13\\.66197\\s+-\\.283847")
  # ivregress 2sls demand
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s+=\\s+8\\.77")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0326")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+3\\.7333")
  expect_manual_output_match(res, "price\\s+-1\\.015817\\s+\\.374209\\s+-2\\.71\\s+0\\.007\\s+-1\\.749253\\s+-\\.282381")
  expect_manual_output_match(res, "pcompete\\s+\\.3319504\\s+\\.172912\\s+1\\.92\\s+0\\.055\\s+-\\.0069508\\s+\\.6708517")
  expect_manual_output_match(res, "income\\s+\\.5090607\\s+\\.1919482\\s+2\\.65\\s+0\\.008\\s+\\.1328491\\s+\\.8852723")
  expect_manual_output_match(res, "_cons\\s+39\\.89988\\s+10\\.77378\\s+3\\.70\\s+0\\.000\\s+18\\.78366\\s+61\\.01611")
  # ivregress 2sls supply
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+39\\.25")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.5928")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+1\\.7525")
  expect_manual_output_match(res, "price\\s+\\.5773133\\s+\\.1749974\\s+3\\.30\\s+0\\.001\\s+\\.2343247\\s+\\.9203019")
  expect_manual_output_match(res, "praw\\s+-\\.7835496\\s+\\.1312414\\s+-5\\.97\\s+0\\.000\\s+-1\\.040778\\s+-\\.5263213")
  expect_manual_output_match(res, "_cons\\s+-2\\.550694\\s+5\\.273067\\s+-0\\.48\\s+0\\.629\\s+-12\\.88571\\s+7\\.784327")
  # reg3 $demand $supply, endog(price)
  expect_manual_output_match(res, "qDemand\\s+49\\s+3\\s+3\\.739686\\s+-0\\.8540\\s+8\\.68\\s+0\\.0338")
  expect_manual_output_match(res, "qSupply\\s+49\\s+2\\s+1\\.752501\\s+0\\.5928\\s+39\\.25\\s+0\\.0000")
  expect_manual_output_match(res, "price\\s+-1\\.014345\\s+\\.3742036\\s+-2\\.71\\s+0\\.007\\s+-1\\.74777\\s+-\\.2809194")
  expect_manual_output_match(res, "pcompete\\s+\\.2647206\\s+\\.1464194\\s+1\\.81\\s+0\\.071\\s+-\\.0222561\\s+\\.5516973")
  expect_manual_output_match(res, "income\\s+\\.5299146\\s+\\.1898161\\s+2\\.79\\s+0\\.005\\s+\\.1578819\\s+\\.9019472")
  expect_manual_output_match(res, "_cons\\s+40\\.08749\\s+10\\.77072\\s+3\\.72\\s+0\\.000\\s+18\\.97726\\s+61\\.19772")
  expect_manual_output_match(res, "Endogenous:\\s+quantity price")
  expect_manual_output_match(res, "Exogenous:\\s+pcompete income praw")
  # duplicate depvar auto-naming
  expect_manual_output_match(res, "quantity\\s+49\\s+3\\s+3\\.739686\\s+-0\\.8540\\s+8\\.68\\s+0\\.0338")
  expect_manual_output_match(res, "2quantity\\s+49\\s+2\\s+1\\.752501\\s+0\\.5928\\s+39\\.25\\s+0\\.0000")
})

test_that("reg3 Ex 3: full Klein model (klein2.dta) with lags, endog/exog, inst, globals", {
  res <- run_manual_example(
    c(
      'use "klein2.dta", clear',
      "reg3 (c p L.p w) (i p L.p L.k) (wp y L.y yr), endog(w p y) exog(t wg g)",
      "reg3 (c p L.p w) (i p L.p L.k) (wp y L.y yr), inst(g t wg yr L.p L.k L.y)",
      'global conseqn "(c p L.p w)"',
      'global inveqn "(i p L.p L.k)"',
      'global wageqn "(wp y L.y yr)"',
      'global inlist "g t wg yr L.p L.k L.y"',
      "reg3 $conseqn $inveqn $wageqn, inst($inlist)",
      "reg3 $conseqn (i p L.p L.k) $wageqn, endog(w p y) exog(t wg g)",
      "reg3 (c p L.p w) $inveqn (wp y L.y yr), endog(w p y) exog(t wg g)",
      'global consump "c p L.p w"',
      'global invest "i p L.p L.k"',
      'global wagepriv "wp y L.y yr"',
      "reg3 ($consump) ($invest) ($wagepriv), endog(w p y) exog(t wg g)"
    ),
    data = c("klein2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bc\\s+21\\s+3\\s+\\.9443305\\s+0\\.9801\\s+864\\.59\\s+0\\.0000")
  expect_manual_output_match(res, "\\bi\\s+21\\s+3\\s+1\\.446736\\s+0\\.8258\\s+162\\.98\\s+0\\.0000")
  expect_manual_output_match(res, "\\bwp\\s+21\\s+3\\s+\\.7211282\\s+0\\.9863\\s+1594\\.75\\s+0\\.0000")
  # c
  expect_manual_output_match(res, "--\\.\\s+\\.1248904\\s+\\.1081291\\s+1\\.16\\s+0\\.248\\s+-\\.0870387\\s+\\.3368194")
  expect_manual_output_match(res, "L1\\.\\s+\\.1631439\\s+\\.1004382\\s+1\\.62\\s+0\\.104\\s+-\\.0337113\\s+\\.3599992")
  expect_manual_output_match(res, "\\bw\\s+\\.790081\\s+\\.0379379\\s+20\\.83\\s+0\\.000\\s+\\.715724\\s+\\.8644379")
  expect_manual_output_match(res, "_cons\\s+16\\.44079\\s+1\\.304549\\s+12\\.60\\s+0\\.000\\s+13\\.88392\\s+18\\.99766")
  # i
  expect_manual_output_match(res, "--\\.\\s+-\\.0130791\\s+\\.1618962\\s+-0\\.08\\s+0\\.936\\s+-\\.3303898\\s+\\.3042316")
  expect_manual_output_match(res, "L1\\.\\s+\\.7557238\\s+\\.1529331\\s+4\\.94\\s+0\\.000\\s+\\.4559805\\s+1\\.055467")
  expect_manual_output_match(res, "L1\\.\\s+-\\.1948482\\s+\\.0325307\\s+-5\\.99\\s+0\\.000\\s+-\\.2586072\\s+-\\.1310893")
  expect_manual_output_match(res, "_cons\\s+28\\.17785\\s+6\\.793768\\s+4\\.15\\s+0\\.000\\s+14\\.86231\\s+41\\.49339")
  # wp
  expect_manual_output_match(res, "--\\.\\s+\\.4004919\\s+\\.0318134\\s+12\\.59\\s+0\\.000\\s+\\.3381388\\s+\\.462845")
  expect_manual_output_match(res, "L1\\.\\s+\\.181291\\s+\\.0341588\\s+5\\.31\\s+0\\.000\\s+\\.1143411\\s+\\.2482409")
  expect_manual_output_match(res, "\\byr\\s+\\.149674\\s+\\.0279352\\s+5\\.36\\s+0\\.000\\s+\\.094922\\s+\\.2044261")
  expect_manual_output_match(res, "_cons\\s+1\\.797216\\s+1\\.115854\\s+1\\.61\\s+0\\.107\\s+-\\.3898181\\s+3\\.984251")
  expect_manual_output_match(res, "Endogenous:\\s+c i wp w p y")
  expect_manual_output_match(res, "Exogenous:\\s+L\\.p L\\.k L\\.y yr t wg g")
})

test_that("reg3 Ex 3b & 4: ireg3 and constraints (kleinfull.dta)", {
  res <- run_manual_example(
    c(
      'use "kleinfull.dta", clear',
      'global conseqn "(consump profits L.profits wagetot)"',
      'global inveqn "(invest profits L.profits L.capital)"',
      'global wageqn "(wagepriv totinc L.totinc year)"',
      'global enlist "wagetot profits totinc"',
      'global exlist "taxnetx wagegovt govt"',
      # Example 3b: iterated 3SLS
      "reg3 $conseqn $inveqn $wageqn, endog($enlist) exog($exlist) ireg3",
      # Example 4a: within-equation constraint
      'global conseqn "(consump profits L.profits wagepriv wagegovt)"',
      "constraint define 1 [consump]wagepriv = [consump]wagegovt",
      "reg3 $conseqn $inveqn $wageqn, endog($enlist) exog($exlist) constr(1) ireg3",
      # Example 4b: cross-equation constraint
      "constraint define 2 [consump]profits = [invest]profits",
      "reg3 $conseqn $inveqn $wageqn, endog($enlist) exog($exlist) constr(1 2) ireg3"
    ),
    data = c("kleinfull")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Three-stage least-squares regression, iterated")
  # Example 3b
  expect_manual_output_match(res, "consump\\s+21\\s+3\\s+\\.9565088\\s+0\\.9796\\s+970\\.31\\s+0\\.0000")
  expect_manual_output_match(res, "invest\\s+21\\s+3\\s+2\\.134327\\s+0\\.6209\\s+56\\.78\\s+0\\.0000")
  expect_manual_output_match(res, "wagepriv\\s+21\\s+3\\s+\\.7782334\\s+0\\.9840\\s+1312\\.19\\s+0\\.0000")
  expect_manual_output_match(res, "--\\.\\s+\\.1645096\\s+\\.0961979\\s+1\\.71\\s+0\\.087\\s+-\\.0240348\\s+\\.3530539")
  expect_manual_output_match(res, "L1\\.\\s+\\.1765639\\s+\\.0901001\\s+1\\.96\\s+0\\.050\\s+-\\.0000291\\s+\\.3531569")
  expect_manual_output_match(res, "wagetot\\s+\\.7658011\\s+\\.0347599\\s+22\\.03\\s+0\\.000\\s+\\.6976729\\s+\\.8339294")
  expect_manual_output_match(res, "_cons\\s+16\\.55899\\s+1\\.224401\\s+13\\.52\\s+0\\.000\\s+14\\.1592\\s+18\\.95877")
  expect_manual_output_match(res, "--\\.\\s+-\\.3565316\\s+\\.2601568\\s+-1\\.37\\s+0\\.171\\s+-\\.8664296\\s+\\.1533664")
  expect_manual_output_match(res, "L1\\.\\s+1\\.011299\\s+\\.2487745\\s+4\\.07\\s+0\\.000\\s+\\.5237098\\s+1\\.498888")
  expect_manual_output_match(res, "L1\\.\\s+-\\.2602\\s+\\.0508694\\s+-5\\.12\\s+0\\.000\\s+-\\.3599022\\s+-\\.1604978")
  expect_manual_output_match(res, "_cons\\s+42\\.89629\\s+10\\.59386\\s+4\\.05\\s+0\\.000\\s+22\\.13271\\s+63\\.65987")
  expect_manual_output_match(res, "--\\.\\s+\\.3747792\\s+\\.0311027\\s+12\\.05\\s+0\\.000\\s+\\.3138191\\s+\\.4357394")
  expect_manual_output_match(res, "L1\\.\\s+\\.1936506\\s+\\.0324018\\s+5\\.98\\s+0\\.000\\s+\\.1301443\\s+\\.257157")
  expect_manual_output_match(res, "year\\s+\\.1679262\\s+\\.0289291\\s+5\\.80\\s+0\\.000\\s+\\.1112263\\s+\\.2246261")
  expect_manual_output_match(res, "_cons\\s+2\\.624766\\s+1\\.195559\\s+2\\.20\\s+0\\.028\\s+\\.2815124\\s+4\\.968019")
  # Example 4a: constraint (1)
  expect_manual_output_match(res, "\\( 1\\)\\s+\\[consump\\]wagepriv - \\[consump\\]wagegovt = 0")
  expect_manual_output_match(res, "wagepriv\\s+\\.7658012\\s+\\.0347599\\s+22\\.03\\s+0\\.000\\s+\\.6976729\\s+\\.8339294")
  expect_manual_output_match(res, "wagegovt\\s+\\.7658012\\s+\\.0347599\\s+22\\.03\\s+0\\.000\\s+\\.6976729\\s+\\.8339294")
  # Example 4b: constraints (1) and (2)
  expect_manual_output_match(res, "\\( 2\\)\\s+\\[consump\\]profits - \\[invest\\]profits = 0")
  expect_manual_output_match(res, "consump\\s+21\\s+3\\s+\\.9504669\\s+0\\.9798\\s+1019\\.54\\s+0\\.0000")
  expect_manual_output_match(res, "invest\\s+21\\s+3\\s+1\\.247066\\s+0\\.8706\\s+144\\.57\\s+0\\.0000")
  expect_manual_output_match(res, "wagepriv\\s+21\\s+3\\s+\\.7225276\\s+0\\.9862\\s+1537\\.45\\s+0\\.0000")
  expect_manual_output_match(res, "--\\.\\s+\\.1075413\\s+\\.0957767\\s+1\\.12\\s+0\\.262\\s+-\\.0801777\\s+\\.2952602")
  expect_manual_output_match(res, "L1\\.\\s+\\.1712756\\s+\\.0912613\\s+1\\.88\\s+0\\.061\\s+-\\.0075932\\s+\\.3501444")
  expect_manual_output_match(res, "wagepriv\\s+\\.798484\\s+\\.0340876\\s+23\\.42\\s+0\\.000\\s+\\.7316734\\s+\\.8652946")
  expect_manual_output_match(res, "wagegovt\\s+\\.798484\\s+\\.0340876\\s+23\\.42\\s+0\\.000\\s+\\.7316734\\s+\\.8652946")
  expect_manual_output_match(res, "_cons\\s+16\\.2521\\s+1\\.212157\\s+13\\.41\\s+0\\.000\\s+13\\.87631\\s+18\\.62788")
  expect_manual_output_match(res, "L1\\.\\s+\\.6443378\\s+\\.1058682\\s+6\\.09\\s+0\\.000\\s+\\.43684\\s+\\.8518356")
  expect_manual_output_match(res, "L1\\.\\s+-\\.1766669\\s+\\.0261889\\s+-6\\.75\\s+0\\.000\\s+-\\.2279962\\s+-\\.1253375")
  expect_manual_output_match(res, "_cons\\s+24\\.31931\\s+5\\.284325\\s+4\\.60\\s+0\\.000\\s+13\\.96222\\s+34\\.6764")
  expect_manual_output_match(res, "--\\.\\s+\\.4014106\\s+\\.0300552\\s+13\\.36\\s+0\\.000\\s+\\.3425035\\s+\\.4603177")
  expect_manual_output_match(res, "L1\\.\\s+\\.1775359\\s+\\.0321583\\s+5\\.52\\s+0\\.000\\s+\\.1145068\\s+\\.240565")
  expect_manual_output_match(res, "year\\s+\\.1549211\\s+\\.0282291\\s+5\\.49\\s+0\\.000\\s+\\.099593\\s+\\.2102492")
  expect_manual_output_match(res, "_cons\\s+1\\.959788\\s+1\\.14467\\s+1\\.71\\s+0\\.087\\s+-\\.2837242\\s+4\\.203299")
})
