{smcl}
{* *! version 2.1.0  05dec2026}{...}
{viewerjumpto "Syntax" "lppinvl2##syntax"}{...}
{viewerjumpto "Description" "lppinvl2##description"}{...}
{viewerjumpto "Methods" "lppinvl2##methods"}{...}
{viewerjumpto "Postestimation" "lppinvl2##postestimation"}{...}
{viewerjumpto "Remarks" "lppinvl2##remarks"}{...}
{viewerjumpto "Examples" "lppinvl2##examples"}{...}
{viewerjumpto "Stored results" "lppinvl2##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "lppinvl2##warnings"}{...}
{viewerjumpto "Limitations" "lppinvl2##limitations"}{...}
{viewerjumpto "What's new" "lppinvl2##whatsnew"}{...}

{title:Title}
{phang}
{cmd:lppinvl2} {hline 2} Linear Programming via Regularized Least Squares
(LPPinv), a two-step estimator for underdetermined, ill-posed or infeasible
systems of linear inequality, equality and bound constraints, based on the L2
norm (i.e. the special case {it:α} = 1, in Mata)

{title:Requirements}

{phang}
{helpb clspl2}: Convex Least Squares Programming (CLSP) is a modular two-step
estimator for solving underdetermined, ill-posed or structurally constrained
least-squares problems, based on the L2 norm (i.e. implementing the
{bf:alpha = 1} special case), version {bf:2.1.0} or later.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:lppinvl2}
{help strings:{it:string}}
{ifin}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Problem definition}
{synopt :{it:string}}{bf:nonneg} or {bf:free}, matched case-insensitively by
        the beginning ({bf:non}…, {bf:free}…): {bf:nonneg} sets a lower bound
        of {bf:0} on every variable without a lower bound (the standard
        setting of linear and quadratic programs); {bf:free} adds no default
        bounds.{p_end}

{syntab:Right-hand side}
{synopt :{opth bub:(strings:string)}}Right-hand side vector of the inequality
        rows, {help varname:{it:varname}} or {it:name of an existing matrix}.
        A missing value ({bf:+∞}) imposes no restriction, and its row is
        dropped. At least one of {bf:bub({help strings:{it:string}})} and
        {bf:beq({help strings:{it:string}})} must be provided, each with its
        matrix {bf:aub({help strings:{it:string}})} or
        {bf:aeq({help strings:{it:string}})}.{p_end}
{synopt :{opth beq:(strings:string)}}Right-hand side vector of the equality
        rows, {help varname:{it:varname}} or {it:name of an existing matrix},
        without missing values; see {bf:bub()}.{p_end}

{syntab:Left-hand side}
{synopt :{opth aub:(strings:string)}}Matrix of the inequality rows
        {bf:aub({help strings:{it:string}})}⋅{bf:x} ≤
        {bf:bub({help strings:{it:string}})}, {help varlist:{it:varlist}} or
        {it:name of an existing matrix}; see {bf:bub()}.{p_end}
{synopt :{opth aeq:(strings:string)}}Matrix of the equality rows
        {bf:aeq({help strings:{it:string}})}⋅{bf:x} =
        {bf:beq({help strings:{it:string}})}, {help varlist:{it:varlist}} or
        {it:name of an existing matrix}, with as many columns as
        {bf:aub()}; see {bf:bub()}.{p_end}

{syntab:Prior information}
{synopt :{opth lower:bound(numlist)}}Lower bounds on the variables: one value
        for all variables or one value per variable. A missing value ({bf:.}
        or {bf:.a}{hline 1}{bf:.z}) denotes an unbounded side ({bf:−∞}, or
        {bf:0} under
        {bf:nonneg}). The bounds are enforced exactly in both steps. Under
        {bf:nonneg}, negative values in
        {bf:lowerbound({help numlist:{it:numlist}})} produce an error. A
        number too large for a double (e.g. {bf:1e400}) is read by Stata as
        a missing value, i.e. an unbounded side.{p_end}
{synopt :{opth upper:bound(numlist)}}Upper bounds on the variables, specified
        as in {bf:lowerbound()} (a missing value denotes {bf:+∞}). Under
        {bf:nonneg}, negative values in
        {bf:upperbound({help numlist:{it:numlist}})} produce an
        error.{p_end}
{synopt :{opth replace:value(numlist)}}Replacement value (a real number or a
        missing value {bf:.} or {bf:.a}{hline 1}{bf:.z}) for every element of
        {cmd:e(x)} that violates its bounds by more than {bf:tolerance({help
        real:{it:real}})}, a safeguard, since the bounds are enforced exactly;
        {cmd:e(z)} is not changed (default {bf:.}). Mutually exclusive with
        {bf:keepestimates}.{p_end}
{synopt :{opt keep:estimates}}Do not replace any element of
        {cmd:e(x)}.{p_end}
{synopt :{opt noslacks:ign}}Do not require the slacks of the inequality rows to
        be non-negative. By default, they are, so that
        {bf:aub()}⋅{bf:x} ≤ {bf:bub()} is free on its feasible side and a
        least-squares row on its infeasible side; with {bf:noslacksign}, the
        inequality rows become equality rows with a free slack and impose no
        restriction.{p_end}
{synopt :{opt scale}}Equilibrate the columns of {bf:A}{bf:Z} to unit L2 norm
        and solve both steps in the scaled variables.{p_end}

{syntab:Estimation (first step)}
{synopt :{opth r:(#)}}Number of refinement iterations of Step 1 (default
        {bf:1}); without model rows, as in LPPinv, it has no
        effect.{p_end}
{synopt :{opth z:(name)}}Diagonal (0/1) projector {bf:Z} on [{bf:x}; {bf:s}]
        for the Bott-Duffin pseudoinverse. By default, the identity matrix is
        used, and the Bott-Duffin inverse reduces to the Moore-Penrose
        inverse.{p_end}
{synopt :{opth rcond:(real)}}Relative cutoff on the singular values of
        {bf:A}{bf:Z}: the singular values {it:σ} ≤
        {cmd:rcond()}·{it:σ}ₘₐₓ are set to zero in {bf:A}ₖ, which is used
        in both steps. If {bf:0}, the default cutoff
        √(max(rows, columns)·{it:ε}) is applied; if {bf:-1}, the cutoff
        equals {bf:tolerance({help real:{it:real}})}; a number in (0, 1) is
        the cutoff itself (default {bf:0}).{p_end}
{synopt :{opth tol:erance(real)}}Tolerance of the estimator: the bounded least
        squares of Step 1 and the verification of Step 2 (both in the terms
        of each row and the size of each variable) and the bound check of
        {bf:replacevalue()}. If {bf:-1}, the
        {it:square root of machine epsilon} is applied; otherwise, a number
        in (0, 1) (default {bf:-1}).{p_end}
{synopt :{opth iter:ationlimit(#)}}Maximum number of active-set passes of the
        bounded Step 1 (beyond which the active set is continued; see
        {help clspl2##warnings:clspl2}). If {bf:0}, the default of {bf:50} is
        applied (default {bf:0}).{p_end}

{syntab:Estimation (second step)}
{synopt :{opt nofinal}}Skip Step 2, which selects, among the solutions with
        the fit of Step 1, the point ({bf:x}, {bf:s}) closest to the
        unbounded estimate {bf:ẑ}₀ in the L2 norm; {bf:z} = {bf:ẑ} is then
        returned.{p_end}

{syntab:Other}
{synopt :{opth condtol:erance(real)}}Relative singular-value cutoff of the
        condition numbers (default {bf:1e-14}); a missing value also gives
        {bf:1e-14}.{p_end}

{synoptline}
{p2colreset}{...}
{p 4 6 2}
{help varname} and {help varlist} in {bf:bub({help strings:{it:string}})},
{bf:beq({help strings:{it:string}})},
{bf:aub({help strings:{it:string}})} and
{bf:aeq({help strings:{it:string}})} may not contain time-series operators
or factor variables and are filtered by {ifin} with missing values being
excluded by default; see {help tsvarlist} and {help fvvarlist}.{p_end}
{p 4 6 2}
{opt by}, {opt collect}, {opt fp}, {opt rolling}, {opt statsby} and {cmd:xi}
are allowed; see {help prefix}.{p_end}
{marker weight}{...}
{p 4 6 2}
{cmd:weight}s are not allowed; see {help weight}.
{p_end}
{p 4 6 2}
See {ul:{bf:Postestimation}} for features available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:lppinvl2} implements
{bf:Linear Programming via Regularized Least Squares (LPPinv)}, an
application of the Convex Least Squares Programming (CLSP) estimator
(Bolotov 2025) to systems of linear inequality, equality and bound
constraints, in Mata and without a convex-programming solver. It is the
special case {it:α} = 1 of {helpb lppinv} and uses the Mata engine of
{helpb clspl2}.

{pstd}
LPPinv is intended for underdetermined, ill-posed and infeasible systems. It
has {bf:no objective function}:

{phang2}
{c -} if the constraints are feasible (within the numerical rank), it returns
the feasible point ({bf:x}, {bf:s}) of minimum norm, not an optimal vertex of
a linear program: an LP solver optimizes the objective {bf:c}ᵀ{bf:x} over the
feasible set, while LPPinv ignores {bf:c};{p_end}

{phang2}
{c -} if they are infeasible, it returns the least-squares compromise between
the rows, of minimum norm among all such compromises.{p_end}

{pstd}
All rows, the equality rows included, are least-squares rows; only the bounds
on {bf:x} and the signs of the slacks are enforced exactly (see
{help lppinvl2##methods:Methods}).

{marker methods}{...}
{title:Methods}

{pstd}
{bf:Canonical form of LPPinv.} The constraints are written as

{p 8 8 2}
[{bf:A}ᵤ, {bf:I} \ {bf:A}ₑ, {bf:0}]·({bf:x}ᵀ, {bf:s}ᵀ)ᵀ = ({bf:b}ᵤᵀ,
{bf:b}ₑᵀ)ᵀ,{space 3}{bf:s} ≥ 0,{space 3}{bf:l} ≤ {bf:x} ≤ {bf:u},{p_end}

{pstd}
where {bf:A}ᵤ{bf:x} ≤ {bf:b}ᵤ are the inequality rows ({cmd:aub()},
{cmd:bub()}), without the rows with {it:b}ᵤ = {bf:.}; {bf:A}ₑ{bf:x} =
{bf:b}ₑ are the equality rows ({cmd:aeq()}, {cmd:beq()}); {bf:s} are the
slacks of the inequality rows (non-negative unless {cmd:noslacksign} is
specified); and {bf:l}, {bf:u} are the bounds ({cmd:lowerbound()},
{cmd:upperbound()}; {bf:l} = 0 by default under {bf:nonneg}). These are
the constraint rows {bf:C} = [{bf:A}ᵤ \ {bf:A}ₑ] and {bf:S} = [{bf:I} \ {bf:0}]
of CLSP; there are no model rows. {cmd:e(x)} returns {bf:x}, and
{cmd:e(y)} the slacks {bf:s}.

{pstd}
{bf:The estimator.} {helpb clspl2} solves this system in two steps; see
{help clspl2##methods:Methods in clspl2} for the details.

{phang2}
1. {bf:Step 1} computes the minimum-norm estimate {bf:ẑ}₀ = {bf:A}ₖ⁺{bf:b},
where {bf:A}ₖ is {bf:A}{bf:Z} with the singular values
{it:σ} ≤ {cmd:rcond()}·{it:σ}ₘₐₓ set to zero, and, with bounds or signed
slacks (under {bf:nonneg} always, and with inequality rows unless
{cmd:noslacksign} is specified), a bounded least-squares solution {bf:ẑ} by
bounded-variable least squares (BVLS), whose iterates satisfy the bounds
exactly.{p_end}

{phang2}
2. {bf:Step 2} keeps the fit {bf:w}* = {bf:A}ₖ{bf:ẑ} and selects the solution
closest to {bf:ẑ}₀ in the L2 norm:
{bf:z}* = argmin ‖{bf:z} − {bf:ẑ}₀‖₂² subject to {bf:A}ₖ{bf:z} = {bf:w}*,
{bf:l} ≤ {bf:x} ≤ {bf:u}, {bf:s} ≥ 0. For {bf:Z} = {bf:I}, this is the
minimum-norm point ({bf:x}, {bf:s}) among the (bounded) least-squares solutions.
The solution is computed in Mata: the clipped anchor if it is feasible, else a
dual semismooth Newton method in the correction from {bf:ẑ}, whose solution is
polished on its active set and, with a diagonal {bf:Z}, to the exact minimizer
({cmd:e(polish)}). It is verified, every row in its own terms and every variable
in its own size; if the verification fails, {bf:z} = {bf:ẑ}, which meets every
row, is returned with a note.{p_end}

{pstd}
{bf:Componentwise tolerances.} As in {bf:pylppinv} 5.1.0, every row and
variable is judged in its own terms, so that small variables next to large
ones are not set to their bounds and small rows are met in their own terms.
Blocks of rows with no variable in common are solved apart when their scales
differ by more than 10⁶, and a note reports a connected block whose rows
differ in scale by more than 10¹², the supported range (see
{help clspl2##methods:Methods in clspl2}).{p_end}

{pstd}
{bf:Fit and diagnostics.} {it:ρ} = ‖{bf:b} − {bf:w}*‖₂ ({cmd:e(rho)}) is the
residual of the {it:retained} system {bf:A}ₖ under the bounds, and
{cmd:e(residual)} = ‖{bf:b} − {bf:A}{bf:z}‖₂ that of the returned estimate on
the {it:original} {bf:A}; they agree up to rounding unless singular values
were discarded (both norms are computed without overflow or underflow).
{it:ρ} = 0 means feasibility
within the numerical rank, not exactness, and {it:ρ} > 0 means that the
constraints are infeasible (within this rank) and that {bf:z} is a
least-squares compromise. The condition numbers ({cmd:e(kappaC)},
{cmd:e(kappaB)}, {cmd:e(kappaA)}) use the cutoff {cmd:condtolerance()}, not
{cmd:rcond()}; {cmd:e(n_fixed)} is the size of the BVLS working set, not the
number of binding bounds. The RMSA, the correlogram of {cmd:estat corr}, the
t-tests of {cmd:estat ttest} and the sensitivity bands are heuristic
diagnostics; see {help clspl2##methods:clspl2}.

{marker postestimation}{...}
{title:Postestimation}

{pstd}
For the total RMSA and the sensitivity of [{bf:C}, {bf:S}] to dropping one
row:
{break}
{cmdab:. lppinvl2 estat corr}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt reset:}}Force recomputation of all diagnostic values instead of
        replaying previously stored results.{p_end}
{synopt :{opth thresh:old(real)}}If positive, limits the output to constraints
        with {bf:e(rmsa_i)} ≥ {bf:threshold({help real:{it:real}})}.{p_end}
{synopt :{opt bar}}Display a vertical bar chart for {bf:e(rmsa_i)} or for the
        stored result named in {bf:matrix({help strings:{it:string}})}. If the
        stored result is a matrix, a panel of bar charts is produced, with the
        number of columns controlled by {bf:ncols({help #:{it:#}})}. Mutually
        exclusive with {bf:hbar}.{p_end}
{synopt :{opt hbar}}Display a horizontal bar chart for {bf:e(rmsa_i)} or for
        the stored result named in {bf:matrix({help strings:{it:string}})}. If
        the stored result is a matrix, a panel of horizontal bar charts is
        produced, with the number of columns controlled by
        {bf:ncols({help #:{it:#}})}. Mutually exclusive with {bf:bar}.{p_end}
{synopt :{opth mat:rix(string)}}Stored result in e() to graph
        (default {bf:rmsa_i}). Requires {bf:bar} or {bf:hbar}.{p_end}
{synopt :{opth ncol:s(#)}}Number of columns in the graph panel when plotting
        a matrix (default {bf:1}). Requires {bf:bar} or {bf:hbar}.{p_end}

{synoptline}
{p2colreset}{...}

{pstd}
For the bootstrap or Monte Carlo t-test for the mean of the NRMSE:
{break}
{cmdab:. lppinvl2 estat ttest}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt reset:}}Force a new generation of the t-test sample instead of
        replaying previously stored results.{p_end}
{synopt :{opth sample:size(#)}}Size of the sample of NRMSE values under
        H₀ (default {bf:50}).{p_end}
{synopt :{opth seed:(#)}}Random seed of the sample (default: the seed stored
        in {cmd:e(seed)}, initially {bf:123456789}; see
        {help lppinvl2##remarks:Remarks}).{p_end}
{synopt :{opth dist:ribution(string)}}Distribution of the simulated
        right-hand sides: {bf:normal}, {bf:uniform} or {bf:laplace} (default
        {bf:normal}). Used with {bf:simulate}.{p_end}
{synopt :{opt part:ial}}Run the t-test on the partial NRMSE of the model
        rows; LPPinv has none, so that the NRMSE of all rows is used (with a
        note).{p_end}
{synopt :{opt sim:ulate}}Perform a parametric Monte Carlo simulation, which
        re-estimates the model with simulated right-hand sides. Otherwise, a
        nonparametric bootstrap of the residuals without re-estimation is
        performed.{p_end}
{synopt:{opth l:evel(#)}}Set confidence level (default {bf:95}){p_end}

{synoptline}
{p2colreset}{...}

{marker remarks}{...}
{title:Remarks}

{pstd}
For a Python-based Stata alternative, which solves Step 2 for any
{it:α} ∈ [0, 1], consult {helpb lppinv}. For {it:α} = 1, both commands give
the same estimates (up to the solver accuracy of {helpb lppinv}); the
samples of {cmd:estat ttest} differ, since Stata's random numbers differ
from those of NumPy.

{pstd}
The same estimator is available in Python
({browse "https://pypi.org/project/pylppinv/":pylppinv}), R
({browse "https://cran.r-project.org/package=rlppinv":rlppinv}), Julia
({browse "https://github.com/econcz/LPPinv.jl":LPPinv.jl}, a port of rlppinv)
and MATLAB ({browse "https://github.com/econcz/mlppinvl2":mlppinvl2}, without
toolboxes, also in GNU Octave 11). The MATLAB package is also on
{browse "https://www.mathworks.com/matlabcentral/fileexchange/185409-mlppinvl2":MATLAB Central File Exchange}
and, as {cmd:matlab-mlppinvl2}, in the conda channel {cmd:ilyabolotov}. Like
this command, the Julia and MATLAB ports follow the CLSP 5.1 methodology; their
READMEs contain similar examples with their output (examples with random data
differ by the random-number generator). The Python and R packages solve Step 2
for any {it:α} ∈ [0, 1].

{pstd}
For reproducibility across platforms, all CLSP implementations compute the
condition numbers from the singular values above the relative cutoff
{cmd:condtolerance()}·{it:σ}ₘₐₓ.

{pstd}
Stata reads a number too large for a double (e.g. {bf:1e400}) in
{cmd:lowerbound()} or {cmd:upperbound()} as a missing value, so that such a
bound is an unbounded side; {bf:pylppinv} 5.1.0 rejects a Python integer
without a float value ({cmd:10**400}) with an error ("bounds must be numbers
within the float range."), which has no counterpart in {cmd:lppinvl2}.

{marker examples}{...}
{title:Examples}

        * LPRLS/QPRLS, based on an underdetermined problem with x >= 0
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset)
        {cmd:. mata: A_ub = rnormal(50, 500, 0, 1)}
        {cmd:. mata: st_matrix("A_ub", A_ub)}
        {cmd:. mata: A_eq = rnormal(25, 500, 0, 1)}
        {cmd:. mata: st_matrix("A_eq", A_eq)}
        {cmd:. mata: b_ub = rnormal(50,   1, 0, 1)}
        {cmd:. mata: st_matrix("b_ub", b_ub)}
        {cmd:. mata: b_eq = rnormal(25,   1, 0, 1)}
        {cmd:. mata: st_matrix("b_eq", b_eq)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) aeq(A_eq) bub(b_ub) }{...}
{cmd:beq(b_eq) r(1)}

        * results
        {cmd:. display "x hat:"}
        {cmd:. matlist e(x), format(%9.4f)}
        {cmd:. estat ttest, samplesize(30) seed(`seed')}

        * LPPinv vs. an LP solver: maximize x1 + 2 x2 subject to x1 + x2 <= 4,
        * x1 - x2 <= 1, x1 + 3 x2 <= 9, x >= 0 (the LP optimum is the vertex
        * x = (1.5, 2.5) with c'x = -6.5)
        {cmd:. clear}
        {cmd:. matrix A_ub = (1, 1 \ 1, -1 \ 1, 3)}
        {cmd:. matrix b_ub = (4 \ 1 \ 9)}
        {cmd:. matrix c    = (-1, -2)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub)}
        {cmd:. matlist e(x)', format(%9.4f)}
        {cmd:. matrix cx   = c * e(x)}
        {cmd:. display "c'x = " %6.4f el(cx, 1, 1)}
        {cmd:. matlist e(y)', format(%9.4f)}
        {cmd:. display "rho = " %8.1e e(rho) ", final: " e(final_status)}

        * Infeasible constraints: x1 + x2 <= 1 and x1 + x2 = 3, x >= 0
        {cmd:. matrix A_ub = (1, 1)}
        {cmd:. matrix b_ub = (1)}
        {cmd:. matrix A_eq = (1, 1)}
        {cmd:. matrix b_eq = (3)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) beq(b_eq)}
        {cmd:. matlist e(x)', format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho) ", residual = " %6.4f }{...}
{cmd:e(residual) ", kappaA = " %6.1f e(kappaA)}
        {cmd:. matrix A_eq = 1000 * (1, 1)}
        {cmd:. matrix b_eq = (3000)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) beq(b_eq)}
        {cmd:. matlist e(x)', format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho) ", residual = " %6.4f }{...}
{cmd:e(residual) ", kappaA = " %6.1f e(kappaA)}

        * Bounds and slack signs: x1 + x2 + x3 <= 2, x1 - x3 = 0.5, x2 = 2.5
        {cmd:. matrix A_ub = (1, 1, 1)}
        {cmd:. matrix b_ub = (2)}
        {cmd:. matrix A_eq = (1, 0, -1 \ 0, 1, 0)}
        {cmd:. matrix b_eq = (0.5 \ 2.5)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) beq(b_eq)}
        {cmd:. matlist (e(x)', e(y)'), format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) }{...}
{cmd:beq(b_eq) lower(0 0 0.25) upper(. 2 0.25)}
        {cmd:. matlist (e(x)', e(y)'), format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) }{...}
{cmd:beq(b_eq) noslacksign}
        {cmd:. matlist (e(x)', e(y)'), format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho)}
        {cmd:. quiet lppinvl2 free, aub(A_ub) bub(b_ub) aeq(A_eq) beq(b_eq)}
        {cmd:. matlist (e(x)', e(y)'), format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho)}

        * Step 2 at alpha = 1: x = vec(X') (row by row), X 3 x 3 with row sums
        * (1, 10, 10) and column sums (1, 10, 11) (21 vs. 22) and
        * trace(X) <= 5
        {cmd:. mata: st_matrix("A_eq", (I(3) # J(1, 3, 1)) \ (J(1, 3, 1) }{...}
{cmd:# I(3)))}
        {cmd:. matrix b_eq = (1 \ 10 \ 10 \ 1 \ 10 \ 11)}
        {cmd:. matrix A_ub = (1, 0, 0, 0, 1, 0, 0, 0, 1)}
        {cmd:. matrix b_ub = (5)}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) beq(b_eq)}
        {cmd:. display "rho = " %6.4f e(rho) ", solver = " e(solver) }{...}
{cmd:", final = " e(final_status)}
        {cmd:. mata: rowshape(st_matrix("e(x)")', 3)}

        * Reading the results: status, Step 1 vs. Step 2 and a bootstrap
        * t-test
        {cmd:. clear}
        {cmd:. set seed 123456789}
        {cmd:. mata: A_ub = abs(rnormal(10, 40, 0, 1)); st_matrix("A_ub", A_ub)}
        {cmd:. mata: b_ub = runiform(10, 1) :+ 1; b_ub[1] = -1; }{...}
{cmd:st_matrix("b_ub", b_ub)}
        {cmd:. mata: A_eq = rnormal(5, 40, 0, 1); st_matrix("A_eq", A_eq)}
        {cmd:. mata: st_matrix("b_eq", A_eq * runiform(40, 1))}
        {cmd:. quiet lppinvl2 nonneg, aub(A_ub) bub(b_ub) aeq(A_eq) beq(b_eq)}
        {cmd:. display "step1: " e(step1) ", final: " e(final_status) }{...}
{cmd:", solver: " e(solver) ", polish: " e(polish)}
        {cmd:. display "rho = " %9.6f e(rho) ", residual = " %9.6f e(residual)}
        {cmd:. mata: printf("||zhat|| = %9.6f, ||z|| = %9.6f\n", }{...}
{cmd:norm(st_matrix("e(zhat)")), norm(st_matrix("e(z)")))}
        {cmd:. mata: printf("violation of the first row: %9.6f\n", }{...}
{cmd:st_matrix("A_ub")[1, .] * st_matrix("e(x)") - st_matrix("b_ub")[1])}
        {cmd:. lppinvl2}
        {cmd:. estat ttest, samplesize(30) seed(123456789)}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:lppinvl2} stores the following in {cmd:e()}:
{break}(developers may be interested in {cmd:. ereturn list, all})

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations (with matrix inputs only, the
       observations in memory selected by {ifin}){p_end}
{synopt:{cmd:e(r)}}number of refinement iterations performed in the first step
       {p_end}
{synopt:{cmd:e(rcond)}}relative cutoff on the singular values ({bf:0} {hline 1}
       the default cutoff, {bf:-1} {hline 1} the tolerance){p_end}
{synopt:{cmd:e(tolerance)}}tolerance of the estimator{p_end}
{synopt:{cmd:e(cond_tolerance)}}cutoff of the condition numbers
       ({cmd:condtolerance()}){p_end}
{synopt:{cmd:e(alpha)}}weight {it:α} of the Step 2 objective; for
       {cmd:lppinvl2} always {bf:1} (stored for compatibility with
       {helpb lppinv}){p_end}
{synopt:{cmd:e(rank)}}effective rank of {bf:A}{bf:Z} (the rank of
       {bf:A}ₖ; of a model split into blocks, the sum over the
       blocks){p_end}
{synopt:{cmd:e(rho)}}smallest residual norm ‖{bf:b} − {bf:w}*‖₂ of the
       retained system {bf:A}ₖ under the bounds (missing with
       {bf:nofinal}){p_end}
{synopt:{cmd:e(residual)}}residual norm ‖{bf:b} − {bf:A}{bf:z}‖₂ on the
       original {bf:A} (close to zero if the constraints are feasible and no
       singular value is discarded){p_end}
{synopt:{cmd:e(kappaC)}}spectral condition number of [{bf:C}, {bf:S},
{bf:0}]{p_end}
{synopt:{cmd:e(kappaB)}}spectral condition number of {bf:B} = {bf:A}[{bf:C},
       {bf:S}, {bf:0}]⁺{p_end}
{synopt:{cmd:e(kappaA)}}spectral condition number of {bf:A}{p_end}
{synopt:{cmd:e(rmsa)}}total RMSA of [{bf:C}, {bf:S}] (after
       {cmd:estat corr}){p_end}
{synopt:{cmd:e(r2_partial)}}R² of the model rows {bf:M} (missing for
       LPPinv){p_end}
{synopt:{cmd:e(nrmse)}}root mean square error of all rows of {bf:A},
       normalized by the standard deviation of {bf:b} (NRMSE){p_end}
{synopt:{cmd:e(nrmse_partial)}}NRMSE of the model rows {bf:M} (missing for
       LPPinv){p_end}
{synopt:{cmd:e(slack_sign)}}{bf:1} if the slacks of the inequality rows are
       non-negative, {bf:0} otherwise{p_end}
{synopt:{cmd:e(scale)}}{bf:1} if the columns of {bf:A}{bf:Z} are equilibrated,
       {bf:0} otherwise{p_end}
{synopt:{cmd:e(n_fixed)}}size of the final working set of Step 1 (the
       components of {bf:z} fixed at a bound; a free component can also end
       at a bound); not the number of binding bounds{p_end}
{synopt:{cmd:e(kkt_error)}}KKT error of the bounded Step 1; on
       convergence, each violation is at most its own tolerance{p_end}
{synopt:{cmd:e(bound_error)}}largest bound violation of {bf:z}{p_end}
{synopt:{cmd:e(eq_error)}}equality error ‖{bf:A}ₖ{bf:z} − {bf:w}*‖₂ of
       Step 2, whose rows are verified in their own terms (missing with
       {bf:nofinal}){p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(cmd)}}{cmd:lppinvl2}{p_end}
{synopt:{cmd:e(estat_cmd)}}program used to implement {cmd:estat}{p_end}
{synopt:{cmd:e(title)}}estimator title{p_end}
{synopt:{cmd:e(final)}}presence of the second step in estimation, {bf:True} or
       {bf:False}{p_end}
{synopt:{cmd:e(step1)}}status of Step 1 ({bf:converged},
       {bf:bvls fallback} or {bf:not converged: }{it:reason}){p_end}
{synopt:{cmd:e(rho_source)}}source of {bf:w}* ({bf:pinv}, {bf:bvls} or
       {bf:skipped}){p_end}
{synopt:{cmd:e(final_status)}}status of Step 2 ({bf:optimal},
       {bf:skipped} or {bf:fallback: }{it:reason}){p_end}
{synopt:{cmd:e(solver)}}solver of Step 2 ({bf:dual Newton (Mata)},
       {bf:none (anchor feasible)} or {bf:none (no equality rows)}; empty
       with {bf:nofinal}){p_end}
{synopt:{cmd:e(polish)}}{bf:True} if the Step 2 solution was polished,
       i.e. passed the checks of the exact solution, every row in its own
       terms, {bf:False} otherwise (also for a feasible anchor, which is
       already exact; empty with {bf:nofinal}){p_end}
{synopt:{cmd:e(seed)}}random seed of the t-test sample{p_end}
{synopt:{cmd:e(distribution)}}distribution of the simulated right-hand sides
       of the t-test{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(zhat0)}}vector of the unbounded first-step estimate
       {bf:A}ₖ⁺{bf:b}, the anchor of Step 2{p_end}
{synopt:{cmd:e(zhat)}}vector of the first-step estimate{p_end}
{synopt:{cmd:e(z)}}vector of the final solution. If the second step is
       disabled, it equals {bf:ẑ}{p_end}
{synopt:{cmd:e(x)}}vector containing the variable component of {bf:z} (after
       {bf:replacevalue()}){p_end}
{synopt:{cmd:e(y)}}vector containing the slack component of {bf:z}{p_end}
{synopt:{cmd:e(x_lb)}}vector of the lower bounds on {bf:x} (missing if
       unbounded){p_end}
{synopt:{cmd:e(x_ub)}}vector of the upper bounds on {bf:x} (missing if
       unbounded){p_end}
{synopt:{cmd:e(z_lower)}}lower bound of the diagnostic interval (sensitivity
       band) based on {it:κ}({bf:A}) for {bf:z}{p_end}
{synopt:{cmd:e(z_upper)}}upper bound of the diagnostic interval (sensitivity
       band) based on {it:κ}({bf:A}) for {bf:z}{p_end}
{synopt:{cmd:e(x_lower)}}lower bound of the diagnostic interval (sensitivity
       band) based on {it:κ}({bf:A}) for {bf:x}{p_end}
{synopt:{cmd:e(x_upper)}}upper bound of the diagnostic interval (sensitivity
       band) based on {it:κ}({bf:A}) for {bf:x}{p_end}
{synopt:{cmd:e(y_lower)}}lower bound of the diagnostic interval (sensitivity
       band) based on {it:κ}({bf:A}) for {bf:y}{p_end}
{synopt:{cmd:e(y_upper)}}upper bound of the diagnostic interval (sensitivity
       band) based on {it:κ}({bf:A}) for {bf:y}{p_end}

{p2col 5 23 26 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}
{p2colreset}{...}

{pstd}
{cmd:ereturn list, all} also shows the hidden results of {helpb clspl2} (see
{help clspl2##results:Stored results in clspl2}).

{pstd}
In addition to the above, the following is stored in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:r(inverse)}}type of the generalized inverse ({bf:Moore-Penrose} or
       {bf:Bott-Duffin}){p_end}
{synopt:{cmd:r(x_bounds)}}bounds on {bf:x} as displayed in the summary{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:r(rmsa_i)}}summary statistics for RMSA after dropping one row in
       [{bf:C}, {bf:S}] ({bf:i} indicates each row){p_end}
{synopt:{cmd:r(rmsa_dkappaC)}}summary statistics for changes in {bf:e(kappaC)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dkappaB)}}summary statistics for changes in {bf:e(kappaB)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dkappaA)}}summary statistics for changes in {bf:e(kappaA)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dnrmse)}}summary statistics for changes in {bf:e(nrmse)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dzhat)}}summary statistics for changes in {bf:e(zhat)}
       (L2 norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dz)}}summary statistics for changes in {bf:e(z)}
       (L2 norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dx)}}summary statistics for changes in {bf:e(x)}
       (L2 norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(z_lower)}}summary statistics for the lower bound of the
       diagnostic interval (sensitivity band) based on {it:κ}({bf:A}) for
       {bf:z}{p_end}
{synopt:{cmd:r(z_upper)}}summary statistics for the upper bound of the
       diagnostic interval (sensitivity band) based on {it:κ}({bf:A}) for
       {bf:z}{p_end}
{synopt:{cmd:r(x_lower)}}summary statistics for the lower bound of the
       diagnostic interval (sensitivity band) based on {it:κ}({bf:A}) for
       {bf:x}{p_end}
{synopt:{cmd:r(x_upper)}}summary statistics for the upper bound of the
       diagnostic interval (sensitivity band) based on {it:κ}({bf:A}) for
       {bf:x}{p_end}
{synopt:{cmd:r(y_lower)}}summary statistics for the lower bound of the
       diagnostic interval (sensitivity band) based on {it:κ}({bf:A}) for
       {bf:y}{p_end}
{synopt:{cmd:r(y_upper)}}summary statistics for the upper bound of the
       diagnostic interval (sensitivity band) based on {it:κ}({bf:A}) for
       {bf:y}{p_end}
{p2colreset}{...}

{pstd}
The results stored in r() are updated when the command is replayed and will
be replaced when any r-class command is run after the estimation command,
including {cmd:estat corr} and {cmd:estat ttest}.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:lppinvl2} reports numerical problems as notes ({cmd:note: ...}). The
estimates are still returned after a note, and the outcome is recorded in
{cmd:e(step1)} (Step 1: {it:converged}, {it:bvls fallback} (the active set was
continued after {cmd:iterationlimit()} passes) or {it:not converged: <reason>})
and {cmd:e(final_status)} (Step 2: {it:optimal}, {it:fallback: <reason>} or
{it:skipped}), together with the achieved errors {cmd:e(kkt_error)},
{cmd:e(bound_error)} and {cmd:e(eq_error)}. A fit is usable as intended if
{cmd:e(step1)} is {it:converged} or {it:bvls fallback} and
{cmd:e(final_status)} does not start with {it:fallback}.

{pstd}
{cmd:lppinvl2} issues no notes of its own: they come from the Mata engine of
{helpb clspl2}, i.e. from

{phang2}{c -} a bounded first step that did not converge,{p_end}
{phang2}{c -} a second step that fell back to {cmd:e(zhat)} or{p_end}
{phang2}{c -} rows of a connected block of {bf:A} that differ in scale by
more than 10¹² (the supported range): the small rows are met only to the
rounding of the large ones, also when {cmd:e(final_status)} is {it:optimal}
(check them, e.g. {bf:A}ₑ{bf:x} − {bf:b}ₑ, or measure the large and the small
quantities in units closer to each other).{p_end}

{pstd}
See
{help clspl2##warnings:Warnings and troubleshooting} in {helpb clspl2} for
their meaning and remedies (e.g. {cmd:scale} for columns of very different
magnitude, a larger {cmd:iterationlimit()} or {cmd:rcond()}).

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:The objective is not optimized.} LPPinv has no objective
function: an LP solver optimizes {bf:c}ᵀ{bf:x} over the feasible set, while
LPPinv ignores {bf:c} and, for feasible constraints, returns the minimum-norm
feasible point ({it:α} = 1), which is feasible but not optimal for the linear
program. For the optimum of a linear program, use an LP solver.{p_end}
{phang}{c -} {bf:Soft constraint rows.} The inequality and equality rows are
least-squares rows: for infeasible constraints, they are traded off against
each other, although an individual row may still be met exactly; a
hard-constraint mode is not implemented. Only the bounds on {bf:x} and the
signs of the slacks are enforced exactly. A large row weight approximates a
hard row at the cost of a larger {it:κ}({bf:A}).{p_end}
{phang}{c -} {bf:The norm includes the slacks.} The minimum-norm selection of
Step 2 ({it:α} = 1) minimizes ‖{bf:x}‖₂² + ‖{bf:s}‖₂², not ‖{bf:x}‖₂² alone,
so that the result depends on how the inequality rows are scaled (with
{cmd:scale}, the selection is made in the scaled variables).{p_end}
{phang}{c -} {bf:Numerical range.} All steps use {bf:A}ₖ, so that a singular
value below the cutoff {cmd:rcond()} is treated as an exact zero, and {it:ρ}
is the smallest residual only within the numerical range of {bf:A}. A
feasible but ill-conditioned system can thus be returned with
{it:ρ} > 0.{p_end}
{phang}{c -} {bf:Accuracy of Step 2.} The second step is solved by a dual
semismooth Newton method, polished and verified (bounds, equality rows and
objective, every row in its own terms and every variable in its own size). A
polished solution ({cmd:e(polish)} = {bf:True}) is exact up to rounding
within the supported range of row scales.{p_end}
{phang}{c -} {bf:Rows of very different scales.} Within a connected block of
the canonical matrix, the rows are met to their own terms only while their
scales differ by at most 10¹²; beyond that, a note is displayed, and small
rows may be inaccurate although {cmd:e(final_status)} is {it:optimal}.{p_end}
{phang}{c -} {bf:No model rows.} LPPinv has no model rows, so that
{cmd:r()} > 1, the partial NRMSE and R² and {cmd:estat ttest, partial} have no
effect or are not informative.{p_end}
{phang}{c -} {bf:Dense linear algebra.} All matrices are dense, and every
solve computes a singular value decomposition of the canonical matrix, so
that time and memory grow quickly with the number of variables (see
{help clsp##limitations:clsp} for indicative timings).{p_end}

{marker whatsnew}{...}
{title:What's new in version 2.1.0}

{pstd}
Version 2.1.0 follows {bf:pylppinv} 5.1.0 (with {bf:pyclsp} 5.1.0) at
{it:α} = 1 and requires {helpb clspl2} 2.1.0, which ports the CLSP 5.1
methodology to Mata:

{p 8 10 2}
- componentwise tolerances: every row and variable is judged in its own
terms, so that small variables next to large ones are no longer set to their
bounds, and Step 2 checks every row of its result;{p_end}
{p 8 10 2}
- blocks of the canonical matrix with no variable in common are solved apart
when their scales differ by more than 10⁶, and a new note reports a connected
block whose rows differ in scale by more than 10¹², the supported
range;{p_end}
{p 8 10 2}
- the solution of the dual Newton method of Step 2 is polished on its active
set and, with a diagonal {bf:Z}, to the exact minimizer, as in {bf:pyclsp}
5.1.0; {cmd:e(polish)} is {bf:True} or {bf:False} (it was {bf:n/a});{p_end}
{p 8 10 2}
- {it:ρ}, {cmd:e(residual)}, {cmd:e(eq_error)}, the NRMSE and the sensitivity
bands are computed without overflow or underflow;{p_end}
{p 8 10 2}
- a bound too large for a double (e.g. {bf:1e400}), which {bf:pylppinv} 5.1.0
rejects as a Python integer, is read by Stata as a missing value, i.e. an
unbounded side; the help says so;{p_end}
{p 8 10 2}
- {cmd:lowerbound()}, {cmd:upperbound()} and {cmd:replacevalue()} keep the
numbers as typed,
at full double precision; read as a {it:numlist}, they were rounded to 13
significant digits (a fixed bound of 1866501084.0716588 became
1866501084.072, and another unknown of the same fit moved by 10⁻³);
ranges such as {bf:0/5} are expanded as before;{p_end}
{p 8 10 2}
- results of an earlier fit are no longer kept in {cmd:e()}: after a reduced
{helpb tmpinvl2} fit, {cmd:e(sweeps)}, {cmd:e(reduced)} and {cmd:e(model_i)}
remained next to the results of {cmd:lppinvl2};{p_end}
{p 8 10 2}
- {cmd:e(seed)} is stored with all its digits (it had three, e.g.
{bf:1.23e+08}, so that a later {cmd:estat ttest} without {cmd:seed()} used
the seed 123000000 instead of 123456789);{p_end}
{p 8 10 2}
- an {cmd:lclspl2.mlib} older than 2.1.0 produces an error that names the
library.{p_end}

{title:What's new in version 2.0.0}

{pstd}
Version 2.0.0 ports the CLSP 5.0 methodology of {bf:pylppinv} 5.0.0 at
{it:α} = 1 to Mata (full parity: the results agree with {bf:pylppinv} up
to rounding) and requires {helpb clspl2} 2.0.0:

{p 8 10 2}
- the bounds on {bf:x} (including the default non-negativity of {bf:nonneg})
and non-negative slacks of the inequality rows are enforced exactly in both
steps (bounded-variable least squares in Step 1, an exact dual semismooth
Newton method in Step 2) instead of being repaired afterwards;
{bf:replacevalue()} is a safeguard, and the new {bf:keepestimates} disables
it;{p_end}
{p 8 10 2}
- rows of {bf:bub()} with a missing value ({bf:+∞}) are dropped;{p_end}
{p 8 10 2}
- new options {bf:noslacksign} and {bf:scale};{p_end}
{p 8 10 2}
- new stored results: {cmd:e(rank)}, {cmd:e(rho)}, {cmd:e(residual)},
{cmd:e(zhat0)}, {cmd:e(x_lb)}, {cmd:e(x_ub)}, the statuses of both steps and
the achieved errors;{p_end}
{p 8 10 2}
- an unknown option produces an error instead of being ignored,
{cmd:estat ttest} without a finite NRMSE sample (e.g. {bf:sd(b)} = 0) only a
note instead of the error "no observations", and a missing or older
{cmd:lclspl2.mlib} an error that names the library.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
    Thanks for citing this software and my works on the topic:

{p 8 8 2}
Bolotov, I. (2026). LPPINVL2: Stata module providing Linear Programming via
    Regularized Least Squares (LPPinv) is a modular two-step estimator for
    solving underdetermined, ill-posed, or structurally constrained linear and
    quadratic programming problems using least-squares and convex
    optimization. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s459696.html"}.

{p 8 8 2}
    Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13(21), 3476. Available from
    {browse "https://doi.org/10.3390/math13213476"}.
