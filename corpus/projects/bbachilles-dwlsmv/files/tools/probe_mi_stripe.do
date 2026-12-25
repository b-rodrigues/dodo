* Probe for e(MI)'s layout (spec Module 12, Modification indices). A diagnostic, not a test.
* Questions: (1) does an e() matrix accept e(b)-style row names (y:F, To:From, /cov(F1,F2),
* /cov(e.y1,e.y2)), also for 32-character variable names; (2) do extended missing values survive
* ereturn matrix, estimates store and restore; (3) c(max_matdim) here.
clear all
set more off
version 16
display "c(stata_version) = " c(stata_version) "  c(max_matdim) = " c(max_matdim)

* (1a) row stripes set with st_matrixrowstripe, short names
mata: st_matrix("M", (1, .a \ 2, .b \ 3, .c \ 4, 5))
mata: st_matrixrowstripe("M", ("y1","F2" \ "F2","F1" \ "/","cov(F1,F2)" \ "/","cov(e.y1,e.y2)"))
matrix colnames M = class mi
matrix list M

* (1b) 32-character variable names
local a = "a" + 31*"x"
local b = "b" + 31*"x"
mata: st_matrix("L", (1, 2))
capture noisily mata: st_matrixrowstripe("L", ("/", "cov(e.`a',e.`b')"))
display "long rescov stripe by st_matrixrowstripe: rc = " _rc
capture noisily matrix list L
local a24 = "a" + 23*"x"
local b24 = "b" + 23*"x"
capture noisily mata: st_matrixrowstripe("L", ("/", "cov(e.`a24',e.`b24')"))
display "24-character names: rc = " _rc
capture noisily matrix list L
capture noisily mata: st_matrixrowstripe("L", ("`a'", "`b'"))
display "A:B with 32-character names: rc = " _rc

* (2) extended missings through e()
program define _pmi, eclass
    tempname b V M
    matrix `b' = (1)
    matrix `V' = (1)
    matrix colnames `b' = x
    matrix colnames `V' = x
    matrix rownames `V' = x
    ereturn post `b' `V'
    matrix `M' = M
    ereturn matrix MI = `M'
    ereturn local cmd "_pmi"
end
_pmi
matrix E = e(MI)
assert E[1,2] == .a & E[2,2] == .b & E[3,2] == .c
estimates store m1
ereturn clear
estimates restore m1
matrix E = e(MI)
assert E[1,2] == .a & E[2,2] == .b & E[3,2] == .c
local rn : rowfullnames E
display `"rowfullnames after restore: `rn'"'
display "PROBE DONE"
