*! Drafted by a read-only agent (release C, Gate C E3, 2026-12-11); executed under StataMP 18 by the main
*! session 2026-12-11. The first run passed unchanged: 248 checks, largest e(Lambda) mreldif 1.9e-8 (ii, marker),
*! scalars at most 4.3e-10, thresholds exactly equal, controls 4.9e-4 to 2.0e-2.
*!
*! Release C, Gate C E3 (E-122, E3 "Timing"): in 0.9.0 every ESEM block is
*! exogenous. Declaring the relation between the block and an outside factor as a PATH (G <- F1 F2) or as a
*! COVARIANCE (G exogenous, covarying with the block factors: sem's default for exogenous latent variables, so
*! the covariance declaration carries no cov() option, as case iii does) describes the same model, the same
*! sigma; the rotation criterion reads Lambda_e, a function of sigma alone, so the rotated loadings agree.
*! This file runs that inference. A pass unlocks the help sentence of E3 (src/ado/dwlsmv.sthlp, the ESEM
*! section): "In this version the block is exogenous, so declaring a relation with an outside factor as a path
*! or as a covariance gives the same rotated loadings".
*!
*! Checks, for the C4 cases i, iv (binary), sh (shared item y4) and ii (two outside factors), each at
*! metric(unitvariance) and at the default metric(marker):
*!   1  both declarations fit (rc 0, e(converged) 1)
*!   2  structure: the path fit posts the outside disturbance variances /var(e.G...) and no /var(G...);
*!      the covariance fit posts /var(G...) and no /var(e.G...). Under marker the path fit fixes G's marker
*!      loading and frees var(e.G); the covariance fit frees var(G): still the same model
*!   3  e(Lambda), e(Phi): identical row and column names; no missing entry; mreldif < 1e-6
*!   4  e(T3) e(p_T3) e(df_T3) e(rmsea_s) e(cfi_s) e(tli_s) e(srmr) e(T3_b) e(df_T3_b) e(N): neither missing,
*!      reldif < 1e-6 (src/ado/dwlsmv.ado, the ereturn scalar block after the efa() branch)
*!   5  thresholds (the /y:cutj columns of e(b), matched by stripe name, never by position): the same set in
*!      both fits, none missing, max absolute difference < 1e-6. Single group, no invariance: tau-hat = s_tau
*!      in both fits, so exact equality is expected and reported, not required
*!   6  NEGATIVE CONTROL (counted): the covariance declaration plus a residual covariance between two block
*!      items, cov(e.y2*e.y5), on the same data. Its e(Lambda) must differ from the path fit's by MORE than
*!      1e-6 (mreldif), showing that check 3 can fail. Why not cov(F1*G@0 F2*G@0): a fixed covariance between a
*!      block factor and an outside factor is refused with rc 198 (tests/unit/test_esem_canon.do 3b
*!      cov(F2*G@0) and 3g cov(F1*G@.3)), as is a path from a subset of the block (3a). The residual
*!      covariance is the admitted spelling of case rc (test_esem_post.do, tp_case rc) and keeps the same
*!      indicators, so e(Lambda) has the same rows and columns.
*!   Diagnostic, not counted: e(rot_Q) of the two fits and the differences behind every check are displayed.
*!
*! Tolerances, chosen before measuring, main session 2026-12-11:
*!   e(Lambda), e(Phi)                          mreldif 1e-6
*!   T3, df, p, fit indices, N                  reldif 1e-6
*!   thresholds                                 1e-6 absolute
*!   negative control                           mreldif > 1e-6
*! Two separate optimizations of the same model in different parameterizations agree only to optimizer
*! accuracy (the efa() marker-against-unitvariance trap), so exact equality is not required.
*! The observed differences are always printed.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

scalar pc_nf = 0

* ---- 0. skips ---------------------------------------------------------------------------------------
capture mata: mata which dwlsmv_m11_efa_rotate()
if _rc {
    display as text "test_esem_pathcov: dwlsmv_m11_efa_rotate() is absent; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}
* an ado that still refuses a block inside a larger model exits 198 here: a skip, not a failure
quietly import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) metric(unitvariance)
if _rc == 198 {
    display as text "test_esem_pathcov: dwlsmv still refuses a block inside a larger model (rc 198); skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

* ---- helpers ------------------------------------------------------------------------------------------
capture program drop pc_ck
program pc_ck
    args lbl ok
    if "`ok'" == "1" {
        display as text "  `lbl': ok"
    }
    else {
        display as error "  `lbl': FAILED"
        scalar pc_nf = scalar(pc_nf) + 1
    }
end

* ---- one case at one metric -----------------------------------------------------------------------------
* args: case (fixtures/data/esem_<case>.csv), block factors, path declaration, covariance declaration, metric,
*       the path fit's outside variances (e(b) names), the covariance fit's, the negative control's extra option
capture program drop pc_case
program pc_case
    args c blk ppath cpath mt pvars cvars ctl
    local tag "`c' `mt'"
    quietly import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    local scl T3 p_T3 df_T3 rmsea_s cfi_s tli_s srmr T3_b df_T3_b N
    local ns : word count `scl'
    tempname La Lb Pa Pb ba bb sa sb Lc qa qb d tm

    * ---- the path declaration
    capture noisily quietly dwlsmv `ppath', efa(`blk') metric(`mt')
    local rc = _rc
    pc_ck "`tag': the path declaration fits (rc `rc')" `=(`rc' == 0)'
    if `rc' exit
    pc_ck "`tag': the path fit converged" `=(e(converged) == 1)'
    matrix `La' = e(Lambda)
    matrix `Pa' = e(Phi)
    matrix `ba' = e(b)
    matrix `sa' = J(1, `ns', .)
    forvalues k = 1/`ns' {
        local s : word `k' of `scl'
        matrix `sa'[1, `k'] = e(`s')
    }
    scalar `qa' = e(rot_Q)
    local bna : colfullnames `ba'
    foreach v of local pvars {
        pc_ck "`tag': the path fit posts `v'" `=(`: list posof "`v'" in bna' > 0)'
    }
    foreach v of local cvars {
        pc_ck "`tag': the path fit does not post `v'" `=(`: list posof "`v'" in bna' == 0)'
    }

    * ---- the covariance declaration
    capture noisily quietly dwlsmv `cpath', efa(`blk') metric(`mt')
    local rc = _rc
    pc_ck "`tag': the covariance declaration fits (rc `rc')" `=(`rc' == 0)'
    if `rc' exit
    pc_ck "`tag': the covariance fit converged" `=(e(converged) == 1)'
    matrix `Lb' = e(Lambda)
    matrix `Pb' = e(Phi)
    matrix `bb' = e(b)
    matrix `sb' = J(1, `ns', .)
    forvalues k = 1/`ns' {
        local s : word `k' of `scl'
        matrix `sb'[1, `k'] = e(`s')
    }
    scalar `qb' = e(rot_Q)
    local bnb : colfullnames `bb'
    foreach v of local cvars {
        pc_ck "`tag': the covariance fit posts `v'" `=(`: list posof "`v'" in bnb' > 0)'
    }
    foreach v of local pvars {
        pc_ck "`tag': the covariance fit does not post `v'" `=(`: list posof "`v'" in bnb' == 0)'
    }
    display as text "  `tag' DIAGNOSTIC (not counted): e(rot_Q) path " %18.12g scalar(`qa') ", covariance " %18.12g scalar(`qb')

    * ---- e(Lambda), e(Phi): names exactly, values to 1e-6
    foreach m in Lambda Phi {
        if "`m'" == "Lambda" {
            local A `La'
            local B `Lb'
        }
        else {
            local A `Pa'
            local B `Pb'
        }
        local rna : rownames `A'
        local rnb : rownames `B'
        local cna : colnames `A'
        local cnb : colnames `B'
        pc_ck "`tag': e(`m') row and column names agree" `=("`rna'" == "`rnb'" & "`cna'" == "`cnb'")'
        local conf = (rowsof(`A') == rowsof(`B') & colsof(`A') == colsof(`B'))
        pc_ck "`tag': e(`m') shapes agree" `conf'
        if !`conf' continue
        local nomiss = (matmissing(`A') == 0 & matmissing(`B') == 0)
        pc_ck "`tag': e(`m') has no missing entry in either fit" `nomiss'
        scalar `d' = mreldif(`A', `B')
        pc_ck "`tag': e(`m') path = covariance, mreldif `=strofreal(scalar(`d'), "%9.2e")' < 1e-6 (exact `=(scalar(`d') == 0)')" ///
            `=(`nomiss' & !missing(scalar(`d')) & scalar(`d') < 1e-6)'
    }

    * ---- T3, df, p, the fit indices, N
    forvalues k = 1/`ns' {
        local s : word `k' of `scl'
        scalar `d' = reldif(`sa'[1, `k'], `sb'[1, `k'])
        local ok = (!missing(`sa'[1, `k']) & !missing(`sb'[1, `k']) & !missing(scalar(`d')) & scalar(`d') < 1e-6)
        pc_ck "`tag': e(`s') `=strofreal(`sa'[1, `k'], "%15.8g")' against `=strofreal(`sb'[1, `k'], "%15.8g")', reldif `=strofreal(scalar(`d'), "%9.2e")' < 1e-6" `ok'
    }

    * ---- thresholds, matched by stripe name
    local nta 0
    local ntb 0
    local tbad 0
    scalar `tm' = 0
    local k 0
    foreach w of local bna {
        local ++k
        if strpos("`w'", ":cut") == 0 {
            continue
        }
        local ++nta
        local j : list posof "`w'" in bnb
        if `j' == 0 {
            local ++tbad
            continue
        }
        if missing(`ba'[1, `k']) | missing(`bb'[1, `j']) {
            local ++tbad
            continue
        }
        scalar `d' = abs(`ba'[1, `k'] - `bb'[1, `j'])
        if scalar(`d') > scalar(`tm') {
            scalar `tm' = scalar(`d')
        }
    }
    foreach w of local bnb {
        if strpos("`w'", ":cut") > 0 {
            local ++ntb
        }
    }
    pc_ck "`tag': `nta' thresholds, the same names in both fits, none missing, max abs difference `=strofreal(scalar(`tm'), "%9.2e")' < 1e-6 (exact `=(scalar(`tm') == 0)')" ///
        `=(`nta' > 0 & `nta' == `ntb' & `tbad' == 0 & scalar(`tm') < 1e-6)'

    * ---- negative control: a different model on the same data and the same indicators
    capture noisily quietly dwlsmv `cpath', `ctl' efa(`blk') metric(`mt')
    local rc = _rc
    pc_ck "`tag': CONTROL the covariance declaration with `ctl' fits (rc `rc')" `=(`rc' == 0)'
    if `rc' exit
    matrix `Lc' = e(Lambda)
    local conf = (rowsof(`Lc') == rowsof(`La') & colsof(`Lc') == colsof(`La') & matmissing(`Lc') == 0 & matmissing(`La') == 0)
    pc_ck "`tag': CONTROL e(Lambda) has the path fit's shape and no missing entry" `conf'
    if !`conf' exit
    scalar `d' = mreldif(`Lc', `La')
    pc_ck "`tag': CONTROL e(Lambda) differs from the path fit's, mreldif `=strofreal(scalar(`d'), "%9.2e")' > 1e-6" ///
        `=(!missing(scalar(`d')) & scalar(`d') > 1e-6)'
end

* ---- 1. the cases, each at unit variance and at the default marker metric ----------------------------------
foreach mt in unitvariance marker {
    display as text _n "metric(`mt')"
    pc_case i  "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "(F1 F2 -> y1-y6) (G -> y7-y9)" ///
        `mt' "/var(e.G)" "/var(G)" "cov(e.y2*e.y5)"
    * iv: binary items
    pc_case iv "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "(F1 F2 -> y1-y6) (G -> y7-y9)" ///
        `mt' "/var(e.G)" "/var(G)" "cov(e.y2*e.y5)"
    * sh: y4 is a shared item, a row of e(Lambda) and a loading on G
    pc_case sh "F1 F2" "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4)" ///
        `mt' "/var(e.G)" "/var(G)" "cov(e.y2*e.y5)"
    * ii: two outside factors. Path: a saturated recursive chain. Covariance: F1-F3, G1, G2 all exogenous;
    * sem frees every covariance among exogenous latent variables by default (test_esem_canon.do section 4's
    * note), so G1 and G2 covary with each other and with the block without a cov() option
    pc_case ii "F1 F2 F3" "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)" ///
        "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15)" ///
        `mt' "/var(e.G1) /var(e.G2)" "/var(G1) /var(G2)" "cov(e.y2*e.y5)"
}

* ---- end -------------------------------------------------------------------------------------------------------
adopath - "`here'/src/ado"
adopath - "`here'/build"

if scalar(pc_nf) > 0 {
    display as error _n "test_esem_pathcov: " scalar(pc_nf) " failure(s)"
    exit 9
}
display as result "test_esem_pathcov: a path and a covariance between the exogenous block and the outside factors give the same rotated loadings, factor correlations, T3, fit indices and thresholds; the control shows the comparison can fail"
exit 0
