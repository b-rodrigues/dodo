* table3.do -- Hansen (1999) panel threshold model with manual bootstrap
* (xthreg's internal bootstrap crashes sporadically in bgrid(); we replicate
*  Hansen's residual bootstrap by individual with capture around each draw)

capture program drop hthresh
program define hthresh
    * syntax: hthresh depvar controls, rx() qx() [reps() grid() trim() name()]
    syntax varlist(min=2) [if], rx(varname) qx(varname) [reps(integer 500) grid(integer 400) trim(real 0.01) name(string)]
    gettoken y X : varlist
    marksample touse
    tempvar xbu0 e1 xbu1 e2 ystar
    tempname S0 S1 S2 T1 T2a T2b F1 F2 F1b F2b Tb
    preserve
    qui keep if `touse'
    qui xtset
    local ivar = r(panelvar)
    * keep a balanced panel: drop individuals with incomplete time series
    tempvar cnt maxT
    bysort `ivar': gen `cnt' = _N
    egen `maxT' = max(`cnt')
    qui count if `cnt' < `maxT'
    if r(N)>0 di as txt "note: dropping " r(N) " obs from individuals with incomplete series"
    qui keep if `cnt' == `maxT'
    sort `ivar' year
    qui count
    local N = r(N)
    qui tab `ivar'
    local n = r(r)
    local T = `N'/`n'
    local df = `n'*(`T'-1)

    *--- actual sample ---
    qui xtreg `y' `rx' `X', fe
    scalar `S0' = e(rss)
    qui predict double `xbu0', xbu
    xthreg `y' `X', rx(`rx') qx(`qx') thnum(2) grid(`grid') trim(`trim' `trim') bs(0 0)
    matrix Thrss = e(Thrss)
    scalar `S1'  = Thrss[1,2]
    scalar `S2'  = Thrss[2,2]
    scalar `T1'  = Thrss[1,1]
    scalar `T2a' = Thrss[2,1]
    scalar `T2b' = Thrss[3,1]
    local ci1 "[`=string(Thrss[1,4],"%6.4f")', `=string(Thrss[1,5],"%6.4f")']"
    qui predict double `e2', e                   // residuals, double-threshold model
    qui xthreg `y' `X', rx(`rx') qx(`qx') thnum(1) grid(`grid') trim(`trim') bs(0)
    qui predict double `e1', e                   // residuals, single-threshold model
    qui predict double `xbu1', xbu               // fitted, single-threshold model
    scalar `F1' = (`S0'-`S1')/(`S1'/`df')
    scalar `F2' = (`S1'-`S2')/(`S2'/`df')

    *--- bootstrap ---
    matrix `F1b' = J(`reps',1,.)
    matrix `F2b' = J(`reps',1,.)
    qui gen double `ystar' = .
    forvalues b = 1/`reps' {
        * H0: linear.  y* = linear fitted + resampled (by individual) residuals of threshold model
        mata: hb_draw("`e1'", "`xbu0'", "`ystar'", `n', `T')
        capture {
            qui xtreg `ystar' `rx' `X', fe
            local s0 = e(rss)
            qui xthreg `ystar' `X', rx(`rx') qx(`qx') thnum(1) grid(`grid') trim(`trim') bs(0)
            matrix `Tb' = e(Thrss)
            matrix `F1b'[`b',1] = (`s0'-`Tb'[1,2])/(`Tb'[1,2]/`df')
        }
        * H0: single threshold. y* = single-threshold fitted + resampled residuals of double model
        mata: hb_draw("`e2'", "`xbu1'", "`ystar'", `n', `T')
        capture {
            qui xthreg `ystar' `X', rx(`rx') qx(`qx') thnum(2) grid(`grid') trim(`trim' `trim') bs(0 0)
            matrix `Tb' = e(Thrss)
            matrix `F2b'[`b',1] = (`Tb'[1,2]-`Tb'[2,2])/(`Tb'[2,2]/`df')
        }
        if mod(`b',50)==0 di as txt "  bootstrap rep `b'/`reps' done"
    }
    mata: hb_summ("`F1b'", `=`F1'', "F1")
    mata: hb_summ("`F2b'", `=`F2'', "F2")

    di _n as res "===== `name' : Hansen (1999) panel threshold results ====="
    di as txt "N = `N', n = `n', T = `T'"
    di as txt "Single threshold estimate c = " as res %7.4f `T1' as txt "   95% CI `ci1'"
    di as txt "Double threshold estimates : " as res %7.4f `T2a' "  " %7.4f `T2b'
    di as txt "RSS: linear " %8.4f `S0' "  single " %8.4f `S1' "  double " %8.4f `S2'
    di as txt "H0 linearity      : F1 = " as res %7.2f `F1' as txt "  bootstrap p = " as res %6.4f F1_p ///
        as txt "  crit10/5/1 = " %6.2f F1_c10 " " %6.2f F1_c5 " " %6.2f F1_c1 "  (valid reps " F1_nb ")"
    di as txt "H0 one threshold  : F2 = " as res %7.2f `F2' as txt "  bootstrap p = " as res %6.4f F2_p ///
        as txt "  crit10/5/1 = " %6.2f F2_c10 " " %6.2f F2_c5 " " %6.2f F2_c1 "  (valid reps " F2_nb ")"
    di _n as txt "--- Single-threshold FE regression (coefficient table) ---"
    xthreg `y' `X', rx(`rx') qx(`qx') thnum(1) grid(`grid') trim(`trim') bs(0)
    restore
end

mata:
void hb_draw(string scalar ev, string scalar fv, string scalar yv, real scalar n, real scalar T)
{
    real colvector e, f, idx; real matrix E
    e = st_data(., ev); f = st_data(., fv)
    E = colshape(e, T)'            // T x n, column i = residual vector of individual i
    idx = ceil(runiform(n,1)*n)
    st_store(., yv, f + vec(E[., idx]))
}
void hb_summ(string scalar Fb, real scalar F, string scalar nm)
{
    real colvector v
    v = st_matrix(Fb); v = select(v, v:!=.)
    v = sort(v,1)
    st_numscalar(nm+"_p", mean(v:>F))
    st_numscalar(nm+"_nb", rows(v))
    st_numscalar(nm+"_c10", v[ceil(0.90*rows(v))])
    st_numscalar(nm+"_c5",  v[ceil(0.95*rows(v))])
    st_numscalar(nm+"_c1",  v[ceil(0.99*rows(v))])
}
end

use "data/panel71.dta", clear
xtset id year
local X  lnPerGDP lnPerGDP2 Ratio_trade Ratio_urban Ratio_ind Ratio_renew
local Xa lnPerGDP lnPerGDP2 Ratio_trade Ratio_urban Ratio_ind_alt Ratio_renew

set seed 20190612
hthresh lnPerCO2 `X', rx(lnPatent) qx(Ratio_gap) reps(500) name("Model V")
set seed 20190612
hthresh lnPerCO2 `X' if year>=1997, rx(L_lnPatent) qx(Ratio_gap) reps(500) name("Model VI")
set seed 20190612
hthresh lnPerCO2 `Xa', rx(lnPatent) qx(Ratio_gap) reps(200) name("Model V alt (Ratio_ind = total industry share)")
