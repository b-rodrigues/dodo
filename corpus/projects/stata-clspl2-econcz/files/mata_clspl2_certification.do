version 16.0

// CERTIFICATION FILE for CLSPL2() 2.1.0 (lclspl2.mlib)
discard
clear
clear mata
mata: clspl2_version()
mata: CLSP = CLSPL2()

// AP problem with zero diagonal
mata: C = J(0,0,.)
mata: S = J(0,0,.)
mata: M = J(0,0,.)
mata: b = 10 \ 20 \ 15 \ 15
mata: m = 2
mata: p = 2
mata: i = 1
mata: j = 1
mata: zerodiagonal = 1
mata: r = 1
mata: CLSP.solve("ap", C, S, M, b, m, p, i, j, zerodiagonal, r)
/* estimation results */
mata: CLSP.A
mata: CLSP.C_idx
mata: CLSP.b
mata: CLSP.zhat
mata: CLSP.z
mata: CLSP.x
mata: CLSP.y
mata: CLSP.kappaC
mata: CLSP.kappaB
mata: CLSP.kappaA
mata: CLSP.r2_partial
mata: CLSP.nrmse
mata: CLSP.nrmse_partial
/* structural correlogram */
mata: R = CLSP.corr()
mata: R.get("constraint")
mata: R.get("rmsa_i")
/* t-tests on the NRMSE */
mata: T = CLSP.ttest()
mata: T.get("p_two_sided")
mata: T.get("nrmse")
/* status of the last solve */
mata: CLSP.step1, CLSP.final_status, CLSP.solver, CLSP.polish

// 2.1.0: blocks with no unknown in common are solved apart (x = (1, 1e15))
mata: CLSP = CLSPL2()
mata: CLSP.solve("", I(2), J(0,0,.), J(0,0,.), (1 \ 1e15), ., ., ., ., ., ///
                 1, J(0,0,.), ., ., ., ., ., (0 \ .), (2 \ .))
mata: CLSP.x
mata: CLSP.zhat
mata: CLSP.step1, CLSP.final_status, CLSP.solver, CLSP.polish
// 2.1.0: every row in its own terms (x = (0, 0, 1, 1e8), polish True)
mata: C = (1, 1, 0, 0 \ 0, 1, 1, 0 \ 0, 0, 0, 1)
mata: CLSP = CLSPL2()
mata: CLSP.solve("", C, J(0,0,.), J(0,0,.), (0 \ 1 \ 1e8), ., ., ., ., ., ///
                 1, J(0,0,.), ., ., ., ., ., 0)
mata: CLSP.x
mata: CLSP.step1, CLSP.final_status, CLSP.solver, CLSP.polish
