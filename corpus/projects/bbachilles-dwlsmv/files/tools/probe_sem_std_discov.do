*! dwlsmv -- probe: how -sem, standardized- scales a disturbance covariance
*!
*! Evidence for {#sec-mi} Open point 10 (stop/go B, owner, 2026-12-02).
*! Diagnostic, not a pass/fail test. Simulated continuous data, one seed.
*! Prints the standardized cov(e.F2,e.F3) from sem next to its two candidates:
*!   DISTURBANCE  psi_23 / sqrt(psi_22 psi_33)
*!   TOTAL        psi_23 / sqrt(Phi_22 Phi_33)
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set seed 20261202
set obs 2000
gen F1=rnormal()
gen z=rnormal()
gen F2=.6*F1+.8*(.5*z+sqrt(.75)*rnormal())
gen F3=.5*F1+.8*(.5*z+sqrt(.75)*rnormal())
forvalues f=1/3 {
 forvalues j=1/3 {
  gen y`f'`j'=.8*F`f'+.6*rnormal()
 }
}
drop F1 F2 F3 z
sem (F1->y11 y12 y13) (F2->y21 y22 y23) (F3->y31 y32 y33) (F2<-F1) (F3<-F1), cov(e.F2*e.F3) nolog
scalar c=_b[/cov(e.F2,e.F3)]
scalar p2=_b[/var(e.F2)]
scalar p3=_b[/var(e.F3)]
scalar v1=_b[/var(F1)]
scalar t2=p2+_b[F2:F1]^2*v1
scalar t3=p3+_b[F3:F1]^2*v1
di "DISTURBANCE form " c/sqrt(p2*p3)
di "TOTAL form       " c/sqrt(t2*t3)
sem, standardized
matrix list e(b_std)
