{smcl}
{* *! version 2.1.0  05dec2026}{...}
{viewerjumpto "Syntax" "clspl2##syntax"}{...}
{viewerjumpto "Description" "clspl2##description"}{...}
{viewerjumpto "Methods" "clspl2##methods"}{...}
{viewerjumpto "Postestimation" "clspl2##postestimation"}{...}
{viewerjumpto "Remarks" "clspl2##remarks"}{...}
{viewerjumpto "Examples" "clspl2##examples"}{...}
{viewerjumpto "Stored results" "clspl2##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "clspl2##warnings"}{...}
{viewerjumpto "Limitations" "clspl2##limitations"}{...}
{viewerjumpto "What's new" "clspl2##whatsnew"}{...}

{title:Title}
{phang}
{cmd:clspl2} {hline 2} Convex Least Squares Programming (CLSP), a two-step
estimator for underdetermined, ill-posed or structurally constrained
least-squares problems, based on the L2 norm (i.e. the special case
{it:α} = 1, in Mata)

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:clspl2}
{help strings:{it:string}}
{ifin}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Problem definition}
{synopt :{it:string}}Problem type, matched case-insensitively by a substring:
        {bf:ap} or {bf:tm} {hline 1} allocation (tabular matrix) problem,
        AP (TM); {bf:cmls} or {bf:rp} {hline 1} constrained-model least
        squares (regression) problem, CMLS (RP); anything else {hline 1}
        general CLSP problem with {bf:constraints({help strings:{it:string}})}
        and/or {bf:model({help strings:{it:string}})}; see
        {help clspl2##methods:Methods}.{p_end}

{syntab:Right-hand side}
{synopt :{opth b:(strings:string)}}Right-hand side vector {bf:b},
        {help varname:{it:varname}} or {it:name of an existing matrix}, with
        one row per row of the design matrix {bf:A}: the constraint rows,
        then the model rows. For AP (TM), it starts with the row sums and
        the column sums; with {bf:zerodiagonal}, it holds the rows of {bf:C}
        and {bf:M} only (the zeros of the diagonal rows are appended).
        Required.{p_end}

{syntab:Left-hand side}
{synopt :{opth c:onstraints(strings:string)}}Block {bf:C} of the constraint
        rows of {bf:A} = [{bf:C}, {bf:S}, {bf:0} \ {bf:M}, {bf:0}, {bf:Q}],
        {help varlist:{it:varlist}} or {it:name of an existing matrix}. For
        AP (TM), the row- and column-sum rows are built automatically, and a
        supplied {bf:C} (with {it:m}·{it:p} columns) is appended below
        them.{p_end}
{synopt :{opth s:lackvars(strings:string)}}Block {bf:S} of the coefficients
        of the slacks of the constraint rows ({it:S}ᵢᵢ = +1 for a "≤" row,
        {it:S}ᵢᵢ = −1 for a "≥" row), {help varlist:{it:varlist}} or
        {it:name of an existing matrix}, with as many rows as {bf:C}. The
        slacks are unrestricted unless {bf:slacksign} is specified.{p_end}
{synopt :{opth mod:el(strings:string)}}Block {bf:M} of the model rows,
        {help varlist:{it:varlist}} or {it:name of an existing matrix}, e.g.
        a regression design matrix or, for AP (TM), the selection of known
        cells (rows of the identity matrix).{p_end}
{synopt :{opth m:(#)}}Number of rows of {bf:X} ∈ ℝᵐˣᵖ in AP (TM) problems
        (required there). In other problems, {bf:m()} and {bf:p()} only
        shape {cmd:e(x)}; {it:m}·{it:p} must then match the number of
        columns of {bf:C} and {bf:M}.{p_end}
{synopt :{opth p:(#)}}Number of columns of {bf:X} ∈ ℝᵐˣᵖ, as
        {bf:m()}.{p_end}
{synopt :{opth i:(#)}}Group size of the row sums in AP (TM): each row-sum row
        covers {it:i} consecutive rows of {bf:X}, and {it:m} must be
        divisible by {it:i} (default {bf:1}).{p_end}
{synopt :{opth j:(#)}}Group size of the column sums in AP (TM), as {bf:i()}
        (default {bf:1}).{p_end}
{synopt :{opt zerod:iagonal}}Append the model rows {it:x}ₖₖ = 0 for the
        diagonal of {bf:X} in AP (TM). They are least-squares rows like all
        others; for exact zeros, use equal bounds, e.g. a {bf:lowerbound()}
        and {bf:upperbound()} of {bf:0} on the diagonal cells.{p_end}

{syntab:Prior information}
{synopt :{opth lower:bound(numlist)}}Lower bounds on {bf:x}: one value for
        all elements or one value per element of {bf:x} (a column shared by
        {bf:C} and {bf:M}; in AP (TM), a cell of {bf:X}, row by row). A
        missing value ({bf:.}) denotes an unbounded side. The bounds apply to
        {bf:x} only, not to the slacks (see {bf:slacksign}), are enforced
        exactly in both steps and require a diagonal (0/1) {bf:Z}.{p_end}
{synopt :{opth upper:bound(numlist)}}Upper bounds on {bf:x}, specified as in
        {bf:lowerbound()}.{p_end}
{synopt :{opt slacks:ign}}Require the slacks of {bf:S} to be non-negative, so
        that an inequality row is free on its feasible side and a
        least-squares row on its infeasible side. The residual slacks of
        {bf:Q} are never restricted.{p_end}
{synopt :{opt scale}}Equilibrate the columns of {bf:A}{bf:Z} to unit L2 norm
        and solve both steps in the scaled variables (the minimum-norm
        selection is then made in these variables). Requires a diagonal (0/1)
        {bf:Z}.{p_end}

{syntab:Estimation (first step)}
{synopt :{opth r:(#)}}Number of refinement iterations of Step 1 (default
        {bf:1}); {bf:r()} > 1 rebuilds {bf:Q} from the signs of the
        residuals of the model rows and has no effect without model
        rows.{p_end}
{synopt :{opth z:(name)}}Symmetric idempotent matrix (projector) {bf:Z} on the
        space of {bf:z}, with one row and column per column of [{bf:C},
        {bf:S}]. By default, the identity matrix is used, and the Bott-Duffin
        inverse reduces to the Moore-Penrose inverse.{p_end}
{synopt :{opth rcond:(real)}}Relative cutoff on the singular values of
        {bf:A}{bf:Z}: the singular values {it:σ} ≤
        {cmd:rcond()}·{it:σ}ₘₐₓ are set to zero in {bf:A}ₖ, which is used
        in both steps. If {bf:0}, the default cutoff
        √(max(rows, columns)·{it:ε}) is applied; if {bf:-1}, the cutoff
        equals {bf:tolerance({help real:{it:real}})}; a number in (0, 1) is
        the cutoff itself (default {bf:0}).{p_end}
{synopt :{opth tol:erance(real)}}Tolerance of the estimator: the bounds and
        the KKT conditions of the bounded Step 1, the convergence of the
        NRMSE between refinement iterations and the verification of Step 2.
        If {bf:-1}, the {it:square root of machine epsilon} is applied;
        otherwise, a number in (0, 1) (default {bf:-1}).{p_end}
{synopt :{opth iter:ationlimit(#)}}Limit of the refinement iterations (the
        refinement stops once they exceed it, i.e. after at most
        {bf:iterationlimit()} + 1) and of the active-set passes of the
        bounded Step 1 (beyond which the
        active set is continued; see {help clspl2##warnings:Warnings}). If
        {bf:0}, the default of {bf:50} is applied (default {bf:0}).{p_end}

{syntab:Estimation (second step)}
{synopt :{opt nofinal}}Skip Step 2, which selects, among the solutions with
        the fit of Step 1, the one closest to the unbounded estimate
        {bf:ẑ}₀ in the L2 norm; {bf:z} = {bf:ẑ} is then returned.{p_end}

{syntab:Other}
{synopt :{opth condtol:erance(real)}}Relative singular-value cutoff of the
        condition numbers, in [0, 1) (default {bf:1e-14}); a missing value
        also gives {bf:1e-14}. It is reused by {cmd:estat corr}.{p_end}

{synoptline}
{p2colreset}{...}
{p 4 6 2}
{help varname} and {help varlist} in {bf:b({help strings:{it:string}})},
{bf:constraints({help strings:{it:string}})},
{bf:slackvars({help strings:{it:string}})} and
{bf:model({help strings:{it:string}})} may not contain time-series operators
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
{cmd:clspl2} implements the {bf:Convex Least Squares Programming (CLSP)}
estimator (Bolotov 2025) at {it:α} = 1, in Mata and without a
convex-programming solver. CLSP writes an estimation problem as one linear
system {bf:A}{bf:z} = {bf:b} whose rows are of two kinds: {it:constraint rows}
({bf:C}), e.g. known totals or linear restrictions on the unknowns {bf:x},
and {it:model rows} ({bf:M}), e.g. the observations of a regression or the
known cells of a table. An inequality is written as an equality with a slack
variable ({bf:S}). The system is usually underdetermined, inconsistent or
both.

{phang2}
1. {bf:Step 1} finds the best least-squares fit: the minimum-norm
pseudoinverse solution or, with bounds on {bf:x} or signed slacks, a bounded
least-squares solution (bounded-variable least squares, BVLS).{p_end}

{phang2}
2. {bf:Step 2} (optional) keeps this fit and selects, among all solutions
that attain it, the one closest to the unbounded pseudoinverse estimate
{bf:ẑ}₀ in the L2 norm, subject to the bounds. This is the special case
{it:α} = 1 (Ridge) of {helpb clsp}, which also offers the Lasso and the
Elastic Net.{p_end}

{pstd}
The command then reports condition numbers and goodness-of-fit statistics;
{cmd:estat corr} and {cmd:estat ttest} add a row-deletion correlogram of the
constraint rows and t-tests on the NRMSE. Three properties matter most in
practice:

{phang2}
{c -} {bf:All rows are least-squares rows}, the constraint rows {bf:C}
included: in an inconsistent system, their fit is traded off against that of
the model rows, although an individual row may still be met exactly. Only the
bounds on {bf:x} and the signs of the slacks ({bf:slacksign}) are enforced
exactly; a hard-constraint mode is not implemented.{p_end}

{phang2}
{c -} {bf:Both steps work with the numerical range of A}: singular values
below the relative cutoff {cmd:rcond()} are treated as zero. {it:ρ}
({cmd:e(rho)}) measures the fit of this {it:retained} system, and
{cmd:e(residual)} that of the returned estimate on the {it:original}
{bf:A}.{p_end}

{phang2}
{c -} {bf:Ill-conditioning is made visible, not removed.} The cutoff, the
condition numbers and the verification of Step 2 make it visible and
controllable; the sensitivity of an ill-conditioned problem itself
remains.{p_end}

{marker methods}{...}
{title:Methods}

{pstd}
{bf:Problem types.} The argument {it:string} selects how {bf:A} is built. It
is matched case-insensitively by a substring ({bf:ap} or {bf:tm}, {bf:cmls}
or {bf:rp} anywhere in it, so that e.g. {bf:tmp} also selects AP):

{phang2}
1. {bf:General problems} (any other string): {bf:A} is assembled from the
supplied blocks {cmd:constraints()}, {cmd:slackvars()} and {cmd:model()}, at
least one of {bf:C} and {bf:M}; a missing block is a zero block of
conformable size.{p_end}

{phang2}
2. {bf:Allocation and tabular matrix problems}, AP (TM) ({bf:ap}, {bf:tm}):
the unknowns are the cells of {bf:X} ∈ ℝᵐˣᵖ, stored row by row in {bf:x} and
returned as an {it:m} × {it:p} matrix in {cmd:e(x)}. The constraint rows are
the row and column sums built from {cmd:m()}, {cmd:p()}, {cmd:i()} and
{cmd:j()}; for {it:i} = {it:j} = 1,
{bf:C} = [{bf:I}ₘ ⊗ {bf:1}ₚᵀ \ {bf:1}ₘᵀ ⊗ {bf:I}ₚ]. {bf:b} starts with these
totals; a supplied {bf:C} is appended below them, and {bf:M} holds the model
rows, e.g. the selection of known cells.{p_end}

{phang2}
3. {bf:Regression-type problems}, CMLS (RP) ({bf:cmls}, {bf:rp}): as for a
general problem, but both {bf:C} and {bf:M} are required, e.g. {bf:M} a
regression design matrix with the dependent variable as its right-hand side
and {bf:C} linear restrictions on the coefficients.{p_end}

{pstd}
{bf:Canonical form.} Every problem is written as

{p 8 8 2}
{bf:A}{bf:z} = {bf:b},{space 4}{bf:A} = [{bf:C}, {bf:S}, {bf:0} \ {bf:M},
{bf:0}, {bf:Q}],{space 4}{bf:z} = ({bf:x}ᵀ, {bf:y}ᵀ, {bf:y}ᵣᵀ)ᵀ,{space 4}{bf:b}
= ({bf:b}_Cᵀ, {bf:b}_Mᵀ)ᵀ,{p_end}

{pstd}
with the following notation:

{p2colset 9 27 29 2}{...}
{p2col:{bf:x} ∈ ℝⁿ}unknowns of interest, {cmd:e(x)} (in AP (TM), the cells of
{bf:X} row by row, {it:n} = {it:mp}){p_end}
{p2col:{bf:C} ({it:k} × {it:n})}constraint rows with the right-hand side
{bf:b}_C{p_end}
{p2col:{bf:S} ({it:k} × {it:s})}coefficients of the slacks {bf:y} of the
constraint rows{p_end}
{p2col:{bf:M} ({it:l} × {it:n})}model rows with the right-hand side
{bf:b}_M{p_end}
{p2col:{bf:Q} ({it:l} × {it:l})}coefficients of the residual slacks
{bf:y}ᵣ; empty unless {cmd:r()} > 1 and rebuilt by every fit{p_end}
{p2col:{bf:Z}}projector on the space of {bf:z} ({bf:Z} = {bf:I}:
Moore-Penrose; otherwise Bott-Duffin){p_end}
{p2col:{bf:A}ₖ}{bf:A}{bf:Z} with the singular values
{it:σ} ≤ {cmd:rcond()}·{it:σ}ₘₐₓ set to zero; its rank is
{cmd:e(rank)}{p_end}
{p2col:{bf:ẑ}₀}unbounded Step 1 estimate {bf:A}ₖ⁺{bf:b}, the anchor of
Step 2 ({cmd:e(zhat0)}){p_end}
{p2col:{bf:ẑ}}Step 1 estimate: {bf:ẑ}₀ without bounds, otherwise the BVLS
solution on {bf:A}ₖ ({cmd:e(zhat)}){p_end}
{p2col:{bf:w}*}fitted vector {bf:A}ₖ{bf:ẑ}, the target of Step 2{p_end}
{p2col:{it:ρ}}‖{bf:b} − {bf:w}*‖₂, the smallest residual norm of {bf:A}ₖ
under the bounds ({cmd:e(rho)}){p_end}
{p2colreset}{...}

{pstd}
The slacks ({bf:y}, {bf:y}ᵣ) are returned together in {cmd:e(y)}.

{pstd}
{bf:Step 1: pseudoinverse estimate.} With {bf:A}ₖ = {bf:U}ₖ{bf:Σ}ₖ{bf:V}ₖᵀ,
the singular value decomposition of {bf:A}{bf:Z} without the discarded
singular values, the unbounded estimate is

{p 8 8 2}
{bf:ẑ}₀ = {bf:A}ₖ⁺{bf:b},{p_end}

{pstd}
i.e. the minimum-norm least-squares solution of {bf:A}ₖ{bf:z} = {bf:b},
which is that of {bf:A}{bf:z} = {bf:b} when {bf:Z} = {bf:I} and no singular
value is discarded. {bf:A}ₖ is computed as {bf:A}{bf:Z} less its discarded
part, {bf:A}{bf:Z} − {bf:U}_d{bf:Σ}_d{bf:V}_dᵀ, which equals
{bf:U}ₖ{bf:Σ}ₖ{bf:V}ₖᵀ up to rounding but keeps the entries of
{bf:A}{bf:Z} exact where nothing is discarded from them; an entry that the
subtraction cancels to its rounding is set to 0, as it is in
{bf:U}ₖ{bf:Σ}ₖ{bf:V}ₖᵀ (rebuilt from
{bf:U}ₖ{bf:Σ}ₖ{bf:V}ₖᵀ in Mata, a known cell of 8.44 in a table with totals
of 3.9·10⁸ was met only to 6.8·10⁻⁷, against 2.8·10⁻⁹ in {bf:pyclsp}).
{bf:A}ₖ replaces {bf:A}{bf:Z} in the Step 1 estimate,
in the bounded least-squares problem and its KKT check, in {bf:w}* and
{it:ρ} and in the constraint of Step 2. Two other cutoffs exist: the reduced
least-squares problems inside these steps (the free variables of BVLS, the
face solve of Step 2) and {bf:C}_canon⁺ of {cmd:e(kappaB)} use pseudoinverses
with the machine-precision cutoff max(rows, columns)·{it:ε}·{it:σ}ₘₐₓ, and
the condition numbers use {cmd:condtolerance()}.

{phang2}
{c -} {it:Exact zero rows.} A row of {bf:A}{bf:Z} whose coefficients are all
exactly 0 is left out of {bf:A}ₖ: with {it:b}ᵢ = 0 it changes nothing, and
with {it:b}ᵢ ≠ 0 (an inconsistent zero row) it only adds {it:b}ᵢ² to
{it:ρ}² and to {cmd:e(residual)}² (its {it:w}*ᵢ is 0); it does not count in
the default cutoff (a zero row appended to diag(1, 2.3·10⁻⁸) discarded
2.3·10⁻⁸), and {cmd:e(sv_discarded)}, which holds min({it:m}, {it:n}) −
{cmd:e(rank)} values ({it:m} × {it:n} the shape of {bf:A}{bf:Z}), shows a zero
for it only while the rows kept are fewer than the columns. Kept in, it made
the rows of {bf:A}ₖ dependent, which switched on tolerances in the scale of
the largest rows.{p_end}

{phang2}
{c -} {it:Iterative refinement.} {bf:ẑ}₀ = {bf:V}ₖ{bf:Σ}ₖ⁻¹{bf:U}ₖᵀ{bf:b}
and the least-squares solutions of BVLS on the free columns (see below) are
refined once: the residual of every row of {bf:A}ₖ is solved again with the
same pseudoinverse, and the correction is kept if no row's residual grows by
more than its rounding, 10·{it:ε}·({it:n}ᵢ + 1)·(|{bf:A}ₖ|·|{bf:z}| +
|{bf:b}|)ᵢ ({it:n}ᵢ: the nonzero coefficients of row {it:i}). The SVD and the
basis {bf:U}ₖ mix the rows at the rounding level of the largest ones (with
OpenBLAS in {bf:pyclsp}, the rows of 23 of the model with seven unknowns in
{help clspl2##whatsnew:What's new} next to a row of 8.2·10¹⁴ were met only to
about {it:ε}·8.2·10¹⁴); the correction solves the residual of each row in its
own scale and lies in the range of the pseudoinverse, so that {bf:ẑ}₀ stays
the minimum-norm solution.{p_end}

{phang2}
{c -} {it:Cutoff.} The default ({cmd:rcond(0)}) is
√(max({it:m}, {it:n})·{it:ε}) with the machine epsilon {it:ε}, {it:m} the rows
of {bf:A} that are not exactly zero and {it:n} its columns; it grows with the
number of rows (see {help clspl2##limitations:Limitations}).
{cmd:rcond(-1)} uses {cmd:tolerance()}, and a number in (0, 1) is used as
given. With {cmd:scale}, the cutoff applies to the equilibrated
{bf:A}{bf:Z}.{p_end}

{phang2}
{c -} {it:A discarded singular value is an exact zero.} With
{bf:C} = diag(1, 10⁻⁹) and {bf:b} = (1, 2)ᵀ, the default cutoff gives
{bf:x} = (1, 0)ᵀ and {it:ρ} = 2, although (1, 2·10⁹)ᵀ fits {bf:b}
exactly.{p_end}

{phang2}
{c -} {it:Bott-Duffin form.} For {bf:Z} ≠ {bf:I}, {bf:ẑ}₀ equals
({bf:Z}{bf:A}ᵀ{bf:A}{bf:Z})⁺{bf:Z}{bf:A}ᵀ{bf:b} with the cutoff squared on
its eigenvalues, which restricts the estimate to the range of {bf:Z}, but it
is computed without squaring the condition number of {bf:A}{bf:Z}.{p_end}

{pstd}
{it:Bounds and signed slacks.} With a finite bound on {bf:x} or with
{cmd:slacksign} and slack columns {bf:S}, Step 1 solves

{p 8 8 2}
{bf:ẑ} ∈ argmin ‖{bf:b} − {bf:A}ₖ{bf:z}‖₂{space 3}subject to{space 3}{bf:l}
≤ {bf:z} ≤ {bf:u}{p_end}

{pstd}
by bounded-variable least squares, the Lawson-Hanson active-set method in the
bounded form of Stark and Parker. Its iterates are always feasible, so that
{bf:ẑ} satisfies the bounds exactly. A missing bound is no bound:
{cmd:lowerbound(.)} gives the unbounded estimate.

{phang2}
{c -} {it:Algorithm.} The method starts with the variables whose bounds
enclose 0 ({it:l}ⱼ < 0 < {it:u}ⱼ) free at 0 and all others fixed at their
bound nearest to 0. It solves the least-squares problem of the free variables
in the orthonormal basis {bf:U}ₖ of the range of {bf:A}ₖ (refined once in the
rows of {bf:A}ₖ, see above) and steps toward that solution up to the first
blocking bound. A solution within the bound tolerance of a bound is clipped
to it, but a variable whose clipping changes a row of {bf:A}ₖ{bf:z} by more
than its rounding level, |{it:a}ᵢⱼ|·|{it:z}ⱼ − bound| > {it:e}ᵢ({bf:z}), is
fixed at that bound and the free problem is solved again (a clipped variable
left free would leave the others off their optimum: with the rows
{it:x}₁ = −1, {it:x}₂ = 1, {it:x}₁ + {it:x}₂ = 0, {it:x}₃ = 10⁸ and
{bf:x} ≥ 0, {it:x}₂ = 1 instead of 0.5). The method then releases the fixed
variable with the largest violation of the Karush-Kuhn-Tucker (KKT)
conditions above the rounding level {it:f}ⱼ of its gradient until none is
left. The KKT check uses the gradient per unit length of each column,
{it:g}ⱼ = {bf:a}ⱼᵀ({bf:A}ₖ{bf:z} − {bf:b})/{it:w}ⱼ with
{it:w}ⱼ = ‖{bf:a}ⱼ‖₂/maxₖ‖{bf:a}ₖ‖₂, so that it does not depend on the units of
a single column.{p_end}

{phang2}
{c -} {it:Tolerances.} Every tolerance is that of a variable or a row in its
own terms. The rounding level of row {it:i} is
{it:e}ᵢ({bf:z}) = 10·{it:ε}·(({it:n}ᵢ + 1)·(|{bf:A}ₖ|·|{bf:z}| + |{bf:b}|)ᵢ +
(|{bf:A}ₖ|·{it:σ})ᵢ), plus 30·{it:ε}·(|{bf:U}ₖ|·{bf:Σ}ₖ·|{bf:V}ₖ|ᵀ·|{bf:z}|)ᵢ
if singular values were discarded ({it:n}ᵢ: the coefficients of row {it:i}
above the rounding noise; {it:σ}ⱼ: the size of {it:z}ⱼ in its largest row,
over the coefficients above √{it:ε} of the largest of column {it:j}); a
variable is released above {it:f}ⱼ = (|{bf:A}ₖ|ᵀ{bf:e})ⱼ/{it:w}ⱼ, made up of
the rounding levels of its own rows, and the KKT conditions are accepted
within tolⱼ = max({cmd:tolerance()}·(|{bf:A}ₖ|ᵀ(|{bf:A}ₖ|·|{bf:z}| +
|{bf:b}|))ⱼ/{it:w}ⱼ, {it:f}ⱼ), i.e. relative to the terms of {it:g}ⱼ. The
bound tolerance of {it:z}ⱼ is {cmd:tolerance()} times its size in its smallest
row, minᵢ (|{bf:A}ₖ|·|{bf:z}| + |{bf:b}|)ᵢ/|{it:a}ᵢⱼ| (0 in no row), at least
minᵢ {it:e}ᵢ/|{it:a}ᵢⱼ|. One normwise tolerance for every variable (2.0.1:
{cmd:tolerance()}·min(max(1, ‖{bf:A}ₖᵀ{bf:b}‖_∞), ‖{bf:A}ₖ‖_F·‖{bf:b}‖₂) for the
KKT check and {cmd:tolerance()}·max|{bf:b}|/max|{bf:A}{bf:Z}| for the bounds)
hid the violation of a small variable next to large ones: with row totals,
column totals and a known diagonal all equal to (10⁸, 1, 1, 1) and the bounds
(0, 2·10⁸), the three unit cells were returned as 0 ({it:ρ} = 3). The
tolerances follow a common rescaling of {bf:C} and {bf:b}, so that the
estimate does not depend on the units. They are per variable, not per row:
if the rows of one variable differ in scale by more than about 10⁵, the
residual of its small rows can stay below the tolerance of {it:g}ⱼ (see
{help clspl2##limitations:Limitations}).{p_end}

{phang2}
{c -} {it:Outcome.} {cmd:e(step1)} is {bf:converged} (the KKT conditions of
every variable hold within its tolerance, i.e. {bf:ẑ} is a minimizer up to
these tolerances; a repeated active set, a cycle, at a point that passes this
check also ends here), {bf:bvls fallback} (after a cycle at a point that fails
the check or {cmd:iterationlimit()} passes, the active set was continued for
up to 10·{it:n} more passes with Bland's rule, i.e. releasing the first
violated variable, converged and was verified in the same way; the
counterpart of the scipy BVLS fallback of {bf:pyclsp}) or
{bf:not converged: }{it:reason} (the last feasible point is kept); the last
two come with a note. {cmd:e(kkt_error)} is the largest KKT violation
(without bounds, the unweighted max|{bf:A}ₖᵀ({bf:A}ₖ{bf:ẑ}₀ − {bf:b})|).{p_end}

{phang2}
{c -} {it:Uniqueness.} The fitted vector {bf:A}ₖ{bf:ẑ} is unique; {bf:ẑ}
itself is unique only if the free columns have full column rank.{p_end}

{phang2}
{c -} {it:Working set.} {cmd:e(n_fixed)} is the size of the final working
set, i.e. of the variables the method fixed at a bound. It is not the number
of binding bounds: with {bf:C} = {bf:I}₂, {bf:b} = (2, 1)ᵀ and the bounds
(0, 2), {bf:x} = (2, 1)ᵀ with no variable fixed. Count binding bounds from
{cmd:e(x)} and the bounds with an explicit tolerance.{p_end}

{phang2}
{c -} {it:Requirements.} Bounds require a diagonal (0/1) {bf:Z}, and the
coordinates excluded by {bf:Z} ({it:Z}ⱼⱼ = 0) must admit 0.{p_end}

{pstd}
{it:Residual-sign refinement (r() > 1).} If the problem has model rows,
Step 1 is repeated with {bf:Q} = diag(−sign({bf:e}_M)),
{bf:e}_M = {bf:b}_M − {bf:M}{bf:x}, which moves the misfit of the model rows
into the residual slacks {bf:y}ᵣ.

{phang2}
{c -} {it:When it acts.} Only if {bf:e}_M ≠ 0, i.e. when the model rows
cannot be fitted exactly together with the constraint rows; in a consistent
system, the estimate equals that of {cmd:r(1)}.{p_end}

{phang2}
{c -} {it:What it changes.} For {bf:Z} = {bf:I} and nonzero residuals in all
model rows, the constraint rows are met exactly (if they are consistent), and
{bf:x} is a Ridge-type compromise rather than the least-squares fit of
{bf:M}. {cmd:e(nrmse)} and {cmd:e(residual)} then refer to the augmented
system and may be close to 0; {cmd:e(nrmse_partial)} and
{cmd:e(r2_partial)} still measure {bf:b}_M − {bf:M}{bf:x}.{p_end}

{phang2}
{c -} {it:Stopping.} Entries of {bf:e}_M with
|{it:e}ᵢ| ≤ {cmd:tolerance()}·(|{bf:b}_M| + |{bf:M}|·|{bf:x}|)ᵢ, in the terms
of their own row, count as zeros (2.0.1:
{cmd:tolerance()}·max(‖{bf:b}‖₂, ‖{bf:M}{bf:x}‖₂), which zeroed the misfit of
a small row next to large ones).
The iteration stops when the NRMSE changes by less than {cmd:tolerance()},
after {cmd:r()} iterations or once the iterations exceed
{cmd:iterationlimit()}; {cmd:e(r)} reports the iterations performed.{p_end}

{pstd}
{bf:Step 2: L2 correction.} Unless {cmd:nofinal} is specified, Step 2
computes

{p 8 8 2}
{bf:w}* = {bf:A}ₖ{bf:ẑ},{space 3}{it:ρ} = ‖{bf:b} − {bf:w}*‖₂,{p_end}
{p 8 8 2}
{bf:z}* = argmin ‖{bf:z} − {bf:ẑ}₀‖₂²{space 3}subject to{space 3}{bf:A}ₖ{bf:z}
= {bf:w}*,{space 2}{bf:l} ≤ {bf:z} ≤ {bf:u}.{p_end}

{pstd}
{bf:w}* is unique: it is the projection of {bf:b} onto the convex set
{c -(}{bf:A}ₖ{bf:z} : {bf:l} ≤ {bf:z} ≤ {bf:u}{c )-}. Step 2 thus keeps the
fit of Step 1 and selects, among all solutions that attain it, the one
closest to {bf:ẑ}₀; this is the case {it:α} = 1 of the objective
(1 − {it:α})‖{bf:z} − {bf:ẑ}₀‖₁ + {it:α}‖{bf:z} − {bf:ẑ}₀‖₂² of
{helpb clsp}.

{pstd}
{it:ρ and the residual.} {it:ρ} ({cmd:e(rho)}) is the smallest residual
norm of the {it:retained} system {bf:A}ₖ under the bounds, i.e. within the
numerical range of {bf:A}; {cmd:e(residual)} = ‖{bf:b} − {bf:A}{bf:z}‖₂ uses
the {it:original} {bf:A}. The two agree up to rounding unless singular values
were discarded. Two consequences follow:

{phang2}
{c -} a fit can be {bf:optimal} with {it:ρ} > 0, in an inconsistent system
or when {cmd:rcond()} discarded a direction needed for an exact
solution;{p_end}

{phang2}
{c -} {it:ρ} = 0 means feasibility within the numerical rank, not that
{bf:A}{bf:z} = {bf:b} holds exactly. With {bf:C} = diag(1, 10⁻⁹),
{bf:b} = (1, 0)ᵀ and 1 ≤ {it:x}₂ ≤ 2, the default cutoff discards 10⁻⁹, and
the fit is {bf:optimal} with {bf:x} = (1, 1)ᵀ, {it:ρ} = 0 and
{cmd:e(residual)} = 10⁻⁹.{p_end}

{pstd}
Properties of the program:

{phang2}
{c -} it is always feasible, since {bf:ẑ} satisfies its constraints, and its
objective is strictly convex, so that {bf:z}* is unique;{p_end}
{phang2}
{c -} the residual ‖{bf:b} − {bf:A}ₖ{bf:z}*‖₂ equals {it:ρ}, the residual of
Step 1;{p_end}
{phang2}
{c -} for {bf:Z} = {bf:I}, {bf:z}* is the minimum-norm solution among all
(bounded) least-squares solutions (in the scaled variables with
{cmd:scale}), since {bf:z}ᵀ{bf:ẑ}₀ is constant on
{c -(}{bf:z} : {bf:A}ₖ{bf:z} = {bf:w}*{c )-};{p_end}
{phang2}
{c -} without active bounds or {cmd:slacksign} and with a diagonal {bf:Z},
{bf:ẑ} already satisfies {bf:A}ₖ{bf:z} = {bf:w}* and is the anchor, so that
{bf:z}* = {bf:ẑ} in consistent and inconsistent systems alike. Step 2 changes
the estimate only when bounds or signed slacks are present.{p_end}

{pstd}
{it:Solution and verification.} The program is solved exactly in Mata (with
{cmd:scale}, in the scaled variables). Every tolerance of a row or a variable
is componentwise and follows the units of {bf:C} and {bf:b}: a row is held to
its own terms, (|{bf:A}ₖ|·|{bf:z}| + |{bf:w}*|)ᵢ, and a variable to its own
size, each with an absolute floor equal to the rounding error of the quantity
computed, so that a small row or variable is checked in its own scale next to
large ones. The floor of row {it:i} is
flᵢ = 10·{it:ε}·(|{bf:A}ₖ|·{it:σ})ᵢ, plus
30·{it:ε}·(|{bf:U}ₖ|·{bf:Σ}ₖ·|{bf:V}ₖ|ᵀ·|{bf:z}|)ᵢ if singular values were
discarded (the noise of a truncated {bf:A}ₖ), where
{it:σ}ⱼ = maxᵢ (|{bf:A}ₖ|·|{bf:ẑ}| + |{bf:w}*|)ᵢ/|{it:a}ᵢⱼ| (over the
coefficients above √{it:ε} of the largest of their column; 0 in no row) is the
size of {it:z}ⱼ in its largest row: {bf:ẑ}, a least-squares solution, is
rounded at about {it:ε}·{it:σ}ⱼ. Two checks of the whole point remain
normwise; they can only reject a point and use {it:s} = ‖{bf:ẑ}‖_∞ (else
‖{bf:ẑ}₀‖_∞; 1 if both are 0), the scale of the unknowns: the error in the
units of {bf:z} and the objective.

{phang2}
{c -} {it:Feasible anchor.} The clipped anchor clip({bf:ẑ}₀) is returned
without a solver ({cmd:e(solver)} is {bf:none (anchor feasible)}) if every
component of {bf:ẑ}₀ lies within {cmd:tolerance()}·|{it:ẑ}₀ⱼ| of its bounds
(plus the rounding of {bf:A}ₖ⁺{bf:b},
30·{it:ε}·(|{bf:V}ₖ|·{bf:Σ}ₖ⁻¹·|{bf:U}ₖ|ᵀ·|{bf:b}|)ⱼ), its error in the units of
{bf:z}, ‖{bf:A}ₖ⁺({bf:A}ₖ{bf:z} − {bf:w}*)‖₂, is ≤ {cmd:tolerance()}·{it:s},
and every row satisfies |{bf:A}ₖ{bf:z} − {bf:w}*|ᵢ ≤ ({cmd:tolerance()} +
30·{it:ε})·(|{bf:A}ₖ|·|{bf:z}| + |{bf:w}*|)ᵢ + flᵢ, each in its own
terms. This is always the case without active bounds or signed slacks. The
check of each row matters next to large rows: for {it:x} + {it:y} = 0,
{it:y} + {it:z} = 1, {it:t} = 10⁸ and {bf:x} ≥ 0, the clipped anchor
(0, 1/3, 2/3, 10⁸) misses the first row by 100%, but by only 1/3 normwise,
while {bf:ẑ} = (0, 0, 1, 10⁸) is exact (2.0.1 returned the clipped anchor). If
the anchor is not feasible and {bf:A}ₖ has no rows or no columns, the clipped
anchor is the exact minimizer ({bf:none (no equality rows)}).{p_end}

{phang2}
{c -} {it:Dual Newton method.} Otherwise, the program is solved by a
semismooth Newton method on its dual ({cmd:e(solver)} is
{bf:dual Newton (Mata)}, the counterpart of the CVXPY solver of
{bf:pyclsp}), in the correction {bf:y} = ({bf:z} − {bf:ẑ})/{it:s}_d from the
bounded Step 1 fit {bf:ẑ}, which meets every row, with
{it:s}_d = min(‖{bf:ẑ} − {bf:ẑ}₀‖_∞, {it:s}): the rows become
{bf:V}ₖᵀ{bf:y} = 0, and the rounding errors scale with the correction, not
with the largest unknown or row. For the multipliers {it:λ},
clip({bf:y}₀ − {bf:V}ₖ{it:λ}) satisfies the bounds, and regularized Newton
steps with an exact line search on the piecewise quadratic dual drive the
equality error to zero. The method has converged ({cmd:e(final_status)}
{bf:optimal}) if every row is met within 10⁻¹² of its own terms plus its
floor and the rounding of its own computation (2.0.1: normwise, in the scale
of the largest unknowns); near the solution and if the multipliers stall in
floating point, the program is solved in the primal on the face of {it:λ},
which is the solution if it meets the rows and the KKT conditions of the
face. A point that is accurate only normwise is passed on as
{bf:optimal_inaccurate}. The solver retries of {bf:pyclsp} (CLARABEL, SCS,
a smaller static regularization) do not apply, and {cmd:e(retry)} is
empty.{p_end}

{phang2}
{c -} {it:Bounds met within tolerance.} The convex solvers of {bf:pyclsp}
meet the bounds only within their accuracy, whereas the dual Newton method
meets them exactly. The program is therefore solved a second time with each
bound relaxed by 10⁻¹⁰·max(|{it:ẑ}ⱼ|, {it:s}_d), the accuracy that {bf:pyclsp}
asks of its solvers (10⁻¹⁰, in units of the correction {it:s}_d) times the
size of the variable (not for {it:l}ⱼ = {it:u}ⱼ or the variables held at a
bound by their row). This point is kept only if it crosses no bound by more
than √{it:ε} times its move, i.e. only along a direction whose component on
the bound is below the resolution of a computed null direction; it is then
clipped to the bounds, polished and verified like the first one and
replaces it only if its objective is lower by more than the tolerance of the
comparison with {bf:ẑ} (or if the first one fails). It matters where a bound
blocks a direction only by rounding: with two columns of {bf:C} equal up to
10⁻¹¹, the bounds (−0.3, 0.9) and {it:x}₅ at its bound 0.9, the step to the
minimizer along the nearly null direction moves {it:x}₅ by 3.2·10⁻¹¹, so
that the exactly feasible set is {bf:ẑ} alone (objective 0.557), while the
relaxed program gives the point of {bf:pyclsp} (objective 0.0936, rows met to
10⁻¹¹); likewise, a variable at a bound of 0 that blocks a move of 0.57
along (1, −2·10⁻¹², −1) by 1.1·10⁻¹² (objective 0.322 instead of 2.8·10⁻⁵,
the value of {bf:pyclsp} and {bf:rclsp}). Where the bounds do bind, the
relaxed points crossed them by 2.4·10⁻⁷ to 1.1·10⁻⁶ of their move and are
not kept. A larger relaxation, {cmd:tolerance()} times the size of the
variable, would cross bounds that {bf:pyclsp} keeps: a direction with a
component of 3·10⁻⁶ on a variable at its bound gave the objective 0.679
instead of 0.686, that of {bf:ẑ}, the exact minimizer returned by
{bf:pyclsp}.{p_end}

{phang2}
{c -} {it:Variables held by their rows.} If a row's target {it:w}*ᵢ lies
within the rounding of its own terms (plus its floor and its part on the
coefficients counted as rounding noise, below √{it:ε} times its largest one)
of the smallest (or largest) value that the row can take over the bounds,
every variable of the row must lie at the bound that attains it, e.g. every
cell of a zero total with {bf:x} ≥ 0; a value of the solution within
√{cmd:tolerance()}·max(|{it:ẑ}ⱼ|, {it:s}_d) of that bound is set to it.{p_end}

{phang2}
{c -} {it:Polish.} The solution is polished on its active set: the variables
within √{cmd:tolerance()}·max(|{it:ẑ}ⱼ|, {it:s}_d) of a finite bound are
fixed at it (then within the geometric mean of this and
{cmd:tolerance()}·max(|{it:ẑ}ⱼ|, {it:s}_d), then within the latter), and
{bf:ẑ}₀ is projected onto {bf:A}ₖ{bf:z} = {bf:w}* on the free set. The
polished point is accepted only if each variable's bound violation is within
{cmd:tolerance()} times its own size, every row satisfies
|{bf:A}ₖ{bf:z} − {bf:w}*|ᵢ ≤ {cmd:tolerance()}·(|{bf:A}ₖ|·|{bf:z}| +
|{bf:w}*|)ᵢ + flᵢ, the KKT sign conditions hold for the fixed variables
(if the equality multipliers are not unique, a small linear program, solved
by a dense simplex method in Mata, searches for multipliers with the correct
signs) and its objective does not exceed that of the solution beyond the
tolerance of the comparison with {bf:ẑ}. A point that fails the check of the
rows has the variables that it fixed in its unmet rows released (not those
with equal bounds or with coefficients at the rounding noise in these rows)
and is projected again, until an active set repeats (at most 21 per
detection); a point so reached is accepted only if it meets every row and the
sign conditions at the rounding level. If no polished point meets every row,
the one closest to them is returned if it is closer than the solution, which
is kept otherwise. Without the check of each row, a small variable within the
tolerance of its bound would be fixed there next to large ones: a 2×2 table
with row totals (10⁸ + 1, 10⁷), column totals (1, 1.1·10⁸) and {bf:x} ≥ 0
would be returned with the column total 1 fitted as 0.{p_end}

{phang2}
{c -} {it:Exact polish.} With a diagonal {bf:Z}, the point is then replaced
by the exact minimizer of the program, found by a primal active-set method
started from it: every variable is free or fixed at a bound (or at its anchor
value), the equality problem on the free variables is solved through the
pseudoinverse of their columns of {bf:A}ₖ and refined twice in the rows, a
variable that reaches a bound is fixed there, and the fixed variable whose
optimality condition is violated most is released (Bland's rule after a
repeated active set), until all of them hold. Every tolerance is that of its
own terms: a row is met within 10·{it:ε}·({it:n}ᵢ + 1)·(|{bf:A}ₖ|·|{bf:z}| +
|{bf:w}*|)ᵢ plus flᵢ; a variable lies on a bound within the rounding of
its own value plus the largest move that keeps each of its rows within its
tolerance; an optimality condition holds within the rounding of its own
terms. The exact point is accepted only if it meets every row in these terms
and passes the normwise checks below, and its objective is not larger; else
the solution is kept. {cmd:e(polish)} is {bf:True} if one of the polishes
was accepted and {bf:False} otherwise (also for a feasible anchor, which is
exact; empty with {bf:nofinal}). {bf:True} means that the point passed these
checks, each row in its own terms plus its floor; it does not guarantee that
every small total is met outside the supported range of row scales (see
below).{p_end}

{phang2}
{c -} {it:Verification.} The returned point must cross each bound by at most
√{cmd:tolerance()}·max(|{it:ẑ}ⱼ|, {it:s}_d) (it is then clipped to the
bounds), have an error in the units of {bf:z},
‖{bf:A}ₖ⁺({bf:A}ₖ{bf:z} − {bf:w}*)‖₂, of at most
tol_v = √{cmd:tolerance()}·{it:s} ({cmd:e(tol_v)}), an objective not larger
than that of {bf:ẑ} (which is feasible) beyond
√{cmd:tolerance()}·max({it:f}({bf:ẑ}), {cmd:tolerance()}·({it:s} + {it:s}²)),
and meet every row within √{cmd:tolerance()}·(|{bf:A}ₖ|·|{bf:z}| +
|{bf:w}*|)ᵢ + flᵢ; ‖{bf:A}ₖ{bf:z} − {bf:w}*‖₂, in the scale of the
largest rows, is no longer compared with a tolerance (2.0.1:
√{cmd:tolerance()}·{it:f}, {it:f} ≈ ‖{bf:b}‖₂), since it does not see a small
row missed by 100%. The checks of the error in the units of {bf:z} and of
each row are applied once more to the returned point on every path. If a
check fails, {bf:z} = {bf:ẑ} (which meets every row) is returned with a note,
and {cmd:e(final_status)} is {bf:fallback: }{it:reason}.
{cmd:e(bound_error)} and {cmd:e(eq_error)} report the achieved errors.{p_end}

{pstd}
{bf:Connected blocks and row scales.} The rows of {bf:A}{bf:Z} and its unknowns
form connected blocks: two rows belong to one block if a chain of exact
nonzero coefficients joins them (e.g. the totals of one table; two tables with
no cell in common are two blocks). The blocks share no unknown, so that both
steps separate into one problem per block, but a joint computation mixes them
at the rounding level of the largest ones.

{phang2}
{c -} {it:Split.} With {cmd:r(1)} (or without model rows) and a diagonal
{bf:Z}, the blocks are found from the exact nonzeros of {bf:A}{bf:Z} (no
threshold). If their scales differ by more than 10⁶ (the scale of a block is
its largest row term |{it:b}ᵢ| + (|{bf:A}|·|{bf:c}|)ᵢ, {bf:c} the point of
the bounds nearest 0, and a block of scale 0 differs from any other), each
block is solved as a model of its own, Step 1 and Step 2 with all their
tolerances at its own scales, but with the singular-value cutoff of the whole
model, so that the split changes the computation, not the estimator.
Otherwise, the model is solved whole.{p_end}

{phang2}
{c -} {it:Assembly.} {bf:ẑ}₀, {bf:ẑ}, {bf:z} and the working set are
assembled from the blocks; an unknown in no row takes its anchor 0 clipped to
its bounds, and a zero row adds {it:b}ᵢ² to {it:ρ}². {cmd:e(rank)} adds up,
{cmd:e(sv_discarded)} joins the discarded values of the blocks (padded with
zeros to min({it:m}, {it:n}) − {cmd:e(rank)} values), and
{it:ρ} = √(∑ {it:ρ}ₖ² + ∑ {it:b}ᵢ²). The statuses are combined as in
{bf:pyclsp}: {cmd:e(step1)} is the first one other than {bf:converged},
{cmd:e(final_status)} the first fallback (else {bf:optimal_inaccurate} if a
block has it, else {bf:optimal}), {cmd:e(solver)} the solvers that ran (else
the first {bf:none (...)}), {cmd:e(polish)} {bf:True} if every block that ran
a solver was polished, {cmd:e(tol_v)} and {cmd:e(kkt_error)} the largest;
{cmd:e(residual)}, {cmd:e(bound_error)} and {cmd:e(eq_error)}
(√(∑ eq_errorₖ²)) are those of the whole model. In one solve, the rounding of
a large block reached the rows of a small one: {bf:C} = {bf:I}₂,
{bf:b} = (1, 10¹⁵)ᵀ and 0 ≤ {it:x}₁ ≤ 2 gave {it:x}₁ = 0 in Step 1 of
{bf:pyclsp} 5.0.1.{p_end}

{phang2}
{c -} {it:Supported range.} Within a connected block, every tolerance is
componentwise, but the SVD, the least-squares solves and the dual Newton
method mix its rows at about {it:ε} times the largest of them. A row is
therefore met to its own terms only while the row scales
(|{bf:A}|·|{bf:ẑ}| + |{bf:b}|)ᵢ of its block differ by at most 10¹²; a row
whose terms are rounding noise (e.g. a zero total of cells at 0) does not
count. Beyond that, a note says that the small rows may be inaccurate, and
{bf:optimal} or {cmd:e(polish)} {bf:True} do not guarantee that they are
met.{p_end}

{pstd}
{bf:Diagnostics.} All diagnostics are heuristic: none of them has a
demonstrated statistical coverage or significance level.

{phang2}
{c -} {it:Condition numbers.} {cmd:e(kappaC)} = {it:κ}({bf:C}_canon),
where {bf:C}_canon = [{bf:C}, {bf:S}, {bf:0}] are the constraint rows of
{bf:A}; {cmd:e(kappaB)} = {it:κ}({bf:A}{bf:C}_canon⁺);
{cmd:e(kappaA)} = {it:κ}({bf:A}). {it:κ} = {it:σ}ₘₐₓ/{it:σ}ₘᵢₙ over the
singular values {it:σ} > {cmd:condtolerance()}·{it:σ}ₘₐₓ, which keeps the
results reproducible across platforms. The condition numbers are computed
from {bf:A} itself and do not depend on {cmd:rcond()}.{p_end}

{phang2}
{c -} {it:Goodness of fit.} NRMSE = ‖{bf:b} − {bf:A}{bf:z}‖₂ /
(√{it:N}·sd({bf:b})), with {it:N} the number of rows of {bf:A} and the
population standard deviation sd(·); the partial NRMSE and the partial
R² = 1 − ‖{bf:b}_M − {bf:M}{bf:x}‖₂²/‖{bf:b}_M − mean({bf:b}_M)‖₂² use the
model rows only. A zero standard deviation, i.e. all entries of {bf:b} (of
{bf:b}_M for the partial statistics) exactly equal, gives a missing value (the
standard deviation of three entries of 0.1 computed from their rounded mean,
1.4·10⁻¹⁷, is not used). The norms, the standard deviations and R² are
computed without overflow or underflow, each vector divided by the power of 2
of its largest entry (exactly, so that results within the usual range are
unchanged). The statistics remain defined for underdetermined problems.{p_end}

{phang2}
{c -} {it:RMSA and correlogram.} The root mean square alignment of the
{it:k} rows {bf:c}ᵢ of {bf:C}_canon is
RMSA = √(2/({it:k}({it:k} − 1))·∑ cos²({bf:c}ᵢ, {bf:c}ⱼ)) over the pairs
{it:i} < {it:j}, and RMSAᵢ = √(1/({it:k} − 1)·∑ cos²({bf:c}ᵢ, {bf:c}ⱼ))
over {it:j} ≠ {it:i}. Both lie in [0, 1]; values close to 1 indicate
near-collinear rows. {cmd:estat corr} deletes each constraint row in turn,
refits the model with the fitted settings ({it:k} refits) and reports the
RMSAᵢ together with the changes of the condition numbers, of the NRMSE and
of the norms of {bf:ẑ}, {bf:z} and {bf:x}.{p_end}

{phang2}
{c -} {it:t-test.} {cmd:estat ttest} tests H₀: the mean of a sample of NRMSE
values equals the observed NRMSE, by a one-sample t-test on
{cmd:samplesize()} − 1 degrees of freedom. The bootstrap (default)
resamples the fitted residuals with replacement; their expected sum of
squares equals the observed one, so that the null mean is close to the
observed NRMSE by construction, and the test checks the resampling
variability, not the fit. {cmd:simulate} replaces {bf:b} (or {bf:b}_M with
{cmd:partial}) by draws from a standard normal, uniform (between −1 and 1) or
Laplace distribution and re-estimates the model; it tests whether the
observed NRMSE equals the mean NRMSE of a pure-noise right-hand side. The
denominator of {it:t} is the Monte Carlo standard error, which shrinks as
{cmd:samplesize()} grows, so that any nonzero difference becomes significant
with enough draws: the p-values are descriptive. The one-sided p-values are
the tail probabilities P({it:T} ≤ {it:t}) and P({it:T} ≥ {it:t}) of
{it:T} ~ {it:t}({cmd:samplesize()} − 1), the latter computed directly, not as
1 − P({it:T} ≤ {it:t}) (which is 0 for a large {it:t}).{p_end}

{phang2}
{c -} {it:Sensitivity bands.} {bf:z} ∓ |{bf:z}|·{it:κ}({bf:A})·‖{bf:b} −
{bf:A}{bf:z}‖₂/‖{bf:b}‖₂ (and the corresponding parts for {bf:x} and
{bf:y}) are a condition-weighted measure of sensitivity, with range-safe
norms. They have zero width for exact fits or zero components, are missing
for {bf:b} = 0 and imply no statistical coverage.{p_end}

{marker postestimation}{...}
{title:Postestimation}

{pstd}
For the total RMSA and the sensitivity of [{bf:C}, {bf:S}] to dropping one
row:
{break}
{cmdab:. clspl2 estat corr}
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
{cmdab:. clspl2 estat ttest}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt reset:}}Force a new generation of the t-test sample instead of
        replaying previously stored results (a sample is reused only for the
        same settings).{p_end}
{synopt :{opth sample:size(#)}}Size of the sample of NRMSE values under
        H₀, a whole number ≥ 2 (default {bf:50}).{p_end}
{synopt :{opth seed:(#)}}Random seed of the sample (default: the seed
        stored in {cmd:e(seed)}, initially {bf:123456789}; see
        {help clspl2##remarks:Remarks}).{p_end}
{synopt :{opth dist:ribution(string)}}Distribution of the simulated
        right-hand sides: {bf:normal}, {bf:uniform} or {bf:laplace} (default
        {bf:normal}). Used with {bf:simulate}.{p_end}
{synopt :{opt part:ial}}Run the t-test on the partial NRMSE of the model
        rows: the bootstrap resamples their residuals, and the simulation
        keeps {bf:b}_C and simulates {bf:b}_M.{p_end}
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
{cmd:clspl2} is the Mata counterpart of {helpb clsp} at {it:α} = 1.
{helpb clsp} calls the Python package
{browse "https://pypi.org/project/pyclsp/":pyclsp}, solves Step 2 for any
{it:α} ∈ [0, 1] with a convex solver and chooses {it:α} by cross-validation.
For {it:α} = 1, both commands give the same results up to rounding: both
polish the solution of Step 2 to the exact minimizer in the terms of each row
and variable (see {help clspl2##methods:Methods}); the differences are
usually of the order of {it:ε} times the largest values of the problem (see
{help clspl2##limitations:Limitations} for the exceptions).

{pstd}
The same estimator is available in Python
({browse "https://pypi.org/project/pyclsp/":pyclsp}), R
({browse "https://cran.r-project.org/package=rclsp":rclsp}), Julia
({browse "https://github.com/econcz/CLSPModels.jl":CLSPModels.jl}, a port of rclsp) and
MATLAB ({browse "https://github.com/econcz/mclspl2":mclspl2}, without
toolboxes, also in GNU Octave 11). The MATLAB package is also on
{browse "https://www.mathworks.com/matlabcentral/fileexchange/185404-mclspl2":MATLAB Central File Exchange}
and, as {cmd:matlab-mclspl2}, in the conda channel {cmd:ilyabolotov}. Like this
command, the Julia and MATLAB ports follow the CLSP 5.1 methodology; their
READMEs contain similar examples with their output (examples with random data
differ by the random-number generator).

{pstd}
The Mata class {cmd:CLSPL2} is compiled into the library {cmd:lclspl2.mlib}
(Stata 16.0 or higher); to rebuild it from the source, run
{cmd:do mata_clspl2.mata}.

{pstd}
For reproducibility across platforms, all CLSP implementations compute the
condition numbers from the singular values above the relative cutoff
{cmd:condtolerance()}·{it:σ}ₘₐₓ.

{marker examples}{...}
{title:Examples}

        * AP (TM), based on a symmetric input-output table, with 10% of
        * known values measured with noise
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset)
        {cmd:. local m      = 20}
        {cmd:. local p      = 20}
        {cmd:. mata: X_true =   rnormal(`m', `p',  0,  1 )}
        {cmd:. mata: X_true =       abs( X_true + X_true') / 2.0}
        {cmd:. mata: st_matrix("X_true", X_true)}
        {cmd:. mata: idx    = }{...}
{cmd:runiformint(trunc(0.1 * (`m' * `p')), 1, 1, `m' * `p')}

        * model
        {cmd:. mata: M      = I(`m' * `p')[idx,.]}
        {cmd:. mata: st_matrix("M",      M)}
        {cmd:. mata: b_row  = quadrowsum(X_true) }
        {cmd:. mata: b_col  = quadcolsum(X_true)'}
        {cmd:. mata: b_val  =        vec(X_true')[idx,.] :* }{...}
{cmd:(1 :+ 0.1 * rnormal(rows(idx), 1, 0, 1))}
        {cmd:. mata: st_matrix("rhs",    b_row\b_col\b_val)}
        {cmd:. quiet clspl2 ap, b(rhs) model(M) m(`m') p(`p') lowerbound(0)}
        {cmd:. quiet estat corr,  bar}

        * results
        {cmd:. display "true X:"}
        {cmd:. matlist X_true, nohalf}
        {cmd:. display "X_hat: "}
        {cmd:. matlist e(x)}
        {cmd:. mata: ss_res = }{...}
{cmd:sum((st_matrix("X_true")  - st_matrix("e(x)"))         :^2)}
        {cmd:. mata: ss_tot = }{...}
{cmd:sum((st_matrix("X_true") :- mean(st_matrix("X_true"))) :^2)}
        {cmd:. mata: st_numscalar("r2_user", 1 - ss_res/ss_tot)}
        {cmd:. di as res %-32s "R2_user_defined:" %5.4f r2_user}
        {cmd:. estat ttest, samplesize(30) seed(`seed')}

        * CMLS (RP), based on known stationary points and curvature signs of
        * y = Dx + e, x to be estimated (x is labeled beta in regression
        * analysis); the curvature rows are inequalities (slacksign)
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset): a cubic trend f(t) = 2 - 3t + 4t^3 on an
        * ordered grid
        {cmd:. local k      = 100}
        {cmd:. local c      = 3}
        {cmd:. set obs `k'}
        {cmd:. mata: t      = rangen(-1, 1, `k')}
        {cmd:. mata: D      = J(`k', 1, 1), t, t:^2, t:^3}
        {cmd:. mata: b_true = (2 \ -3 \ 0 \ 4)}
        {cmd:. mata: st_matrix("b_true",  b_true)}
        {cmd:. mata: t_s    = (-0.5 \ 0.5)}
        {cmd:. mata: y      = D * b_true + rnormal(`k', 1, 0, 0.5)}
        {cmd:. mata: st_addvar("double", (("D" :+ strofreal(1..4)), "y"))}
        {cmd:. mata:  st_store(1::`k', 1..5, (D, y))}

        * model: f(1) = c (a row of ones), the signs of f''(t_i) (S_ii = +1
        * encodes f''(t_i) <= 0 for t_i < 0, S_ii = -1 encodes f''(t_i) >= 0
        * for t_i > 0), and f'(t_s) = 0 at the known stationary points t_s
        {cmd:. mata: st_matrix("b", `c' \ J(`k', 1, 0) \ J(2, 1, 0) \ y)}
        {cmd:. mata: C_f2   = J(`k', 2, 0), J(`k', 1, 2), 6 :* t}
        {cmd:. mata: C_f1   = J(2, 1, 0), J(2, 1, 1), 2 :* t_s, 3 :* t_s:^2}
        {cmd:. mata: st_matrix("C", J(1, 4, 1) \ C_f2 \ C_f1)}
        {cmd:. mata: st_matrix("S", J(1, `k', 0) \ diag(-sign(t)) \ J(2, }{...}
{cmd:`k', 0))}
        {cmd:. quiet clspl2 cmls, b(b) c(C) s(S) mod(D*) r(1) slacksign}

        * results (e(n_fixed) is the size of the working set of Step 1,
        * here the slacks fixed at 0, not the number of binding rows)
        {cmd:. display "true beta (x_M):"}
        {cmd:. matlist b_true'}
        {cmd:. display "beta hat (x_M hat):"}
        {cmd:. matlist e(x)'}
        {cmd:. display "slacks fixed at 0 (violated curvature rows): " }{...}
{cmd:e(n_fixed)}
        {cmd:. estat ttest, samplesize(30) seed(`seed') partial}

        * CMLS (RP) with an inequality restriction beta_1 + beta_2 <= 1
        * encoded in S (S_11 = +1): without slacksign, the row is absorbed by
        * the free slack e(y) < 0; with slacksign, it is free on its feasible
        * side and a least-squares row on its infeasible side
        {cmd:. clear}
        {cmd:. set seed 1}
        {cmd:. set obs 50}
        {cmd:. generate double D1 = 1}
        {cmd:. generate double D2 = rnormal()}
        {cmd:. generate double y  = 0.8*D1 + 0.6*D2 + 0.1*rnormal()}
        {cmd:. mkmat y, matrix(Y)}
        {cmd:. matrix b = (1 \ Y)}
        {cmd:. matrix C = (1, 1)}
        {cmd:. matrix S = (1)}
        {cmd:. quiet clspl2 cmls, b(b) c(C) s(S) mod(D1 D2)}
        {cmd:. matlist e(x)'}
        {cmd:. matlist e(y)'}
        {cmd:. quiet clspl2 cmls, b(b) c(C) s(S) mod(D1 D2) slacksign}
        {cmd:. matlist e(x)'}
        {cmd:. matlist e(y)'}
        {cmd:. estat ttest, samplesize(30) seed(1) simulate }{...}
{cmd:distribution(laplace) partial}

        * AP (TM) with inconsistent totals (row sums: 21, column sums: 22) and
        * x >= 0: Step 2 attains the smallest residual e(rho) = e(residual)
        * and selects the solution closest to the unbounded estimate
        {cmd:. clear}
        {cmd:. matrix b = (1, 10, 10, 1, 10, 11)'}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0)}
        {cmd:. display e(rho) "  " e(residual) "  " e(final_status) "  " }{...}
{cmd:e(solver)}
        {cmd:. matlist e(x)}

        * AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows
        * (zerodiagonal) vs. exact zeros via equal bounds on the diagonal
        * cells (a single lowerbound() value applies to all cells)
        {cmd:. matrix b = (10, 1, 1, 10, 1, 1)'}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0) zerodiagonal}
        {cmd:. matlist e(x)}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0) }{...}
{cmd:upperbound(0 . . . 0 . . . 0)}
        {cmd:. matlist e(x)}

        * AP (TM) 4 x 4 with grouped totals: sums of row pairs (i = 2) and of
        * column pairs (j = 2)
        {cmd:. matrix b = (10, 20, 12, 20)'}
        {cmd:. quiet clspl2 ap, b(b) m(4) p(4) i(2) j(2)}
        {cmd:. matlist e(x)}

        * Linear regression with the 4th coefficient excluded by a diagonal
        * Z (a general problem without C rows): the other coefficients equal
        * OLS without the 4th regressor
        {cmd:. clear}
        {cmd:. set seed 3}
        {cmd:. set obs 30}
        {cmd:. mata: st_addvar("double", "D" :+ strofreal(1..4))}
        {cmd:. mata: st_store(., ., (J(30, 1, 1), rnormal(30, 3, 0, 1)))}
        {cmd:. generate double y = D1 + 0.5*D2 - 0.5*D3 + 0.2*rnormal()}
        {cmd:. mkmat y, matrix(b)}
        {cmd:. matrix Z = diag((1, 1, 1, 0))}
        {cmd:. quiet clspl2 general, b(b) mod(D*) z(Z)}
        {cmd:. matlist e(x)'}
        {cmd:. display e(rank)}
        {cmd:. regress y D2 D3}

        * General problem: the constraint row x_1 + x_2 = 1 conflicts with the
        * model rows x_1 = 1 and x_2 = 2; with r() > 1, the residual slacks Q
        * absorb the misfit of the model rows, and the constraint row is met
        {cmd:. clear}
        {cmd:. matrix C = (1, 1)}
        {cmd:. matrix M = I(2)}
        {cmd:. matrix b = (1 \ 1 \ 2)}
        {cmd:. quiet clspl2 general, b(b) c(C) model(M)}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) model(M) r(10)}
        {cmd:. matlist e(x)'}
        {cmd:. display "iterations: " e(r)}

        * General problem with two nearly collinear constraint rows: rcond()
        * discards the small singular value (e(rank) = 1, e(rho) > 0)
        {cmd:. matrix C = (1, 1 \ 1, 1.000001)}
        {cmd:. matrix b = (2 \ 2.001)}
        {cmd:. quiet clspl2 general, b(b) c(C)}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) rcond(1e-4)}
        {cmd:. matlist e(x)'}
        {cmd:. display e(rank) "  " e(rho)}

        * General problem: one budget row whose columns differ in magnitude by
        * a factor of 1000; the minimum-norm solution uses almost only the
        * large column, while scale equilibrates the columns (each contributes
        * 500), also with bounds (x_2 <= 300)
        {cmd:. matrix C = (1000, 1)}
        {cmd:. matrix b = (1000)}
        {cmd:. quiet clspl2 general, b(b) c(C)}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) scale}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) lowerbound(0) }{...}
{cmd:upperbound(. 300) scale}
        {cmd:. matlist e(x)'}

        * AP (TM), based on known row and column sums of X (3 x 3), X to be
        * estimated, without and with non-negativity bounds
        {cmd:. clear}
        {cmd:. matrix b = (1 \ 10 \ 10 \ 1 \ 10 \ 10)}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3)}
        {cmd:. matlist e(x), format(%9.4f)}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0)}
        {cmd:. matlist e(x), format(%9.4f)}
        {cmd:. display "fixed: " e(n_fixed) ", residual = " %8.1e e(residual)}

        * Reading the results: CMLS (RP) with non-negative coefficients and a
        * (soft) sum of 1
        {cmd:. clear}
        {cmd:. set seed 11}
        {cmd:. quiet set obs 25}
        {cmd:. quiet mata: D = rnormal(25, 3, 0, 1); y = D * }{...}
{cmd:(0.7 \ 0.4 \ -0.1) + 0.1 * rnormal(25, 1, 0, 1)}
        {cmd:. quiet mata: (void) }{...}
{cmd:st_addvar("double", ("d1", "d2", "d3", "y")); }{...}
{cmd:st_store(., ("d1", "d2", "d3", "y"), (D, y))}
        {cmd:. matrix C = (1, 1, 1)}
        {cmd:. mata: st_matrix("b", 1 \ st_data(., "y"))}
        {cmd:. quiet clspl2 cmls, b(b) c(C) mod(d1 d2 d3) lowerbound(0)}
        {cmd:. matlist (e(x)' \ e(zhat)' \ e(zhat0)'), format(%9.4f)}
        {cmd:. display "rho = " %6.4f e(rho) ", residual = " %6.4f }{...}
{cmd:e(residual) ", rank = " e(rank) ", fixed: " e(n_fixed)}
        {cmd:. display "step1: " e(step1) ", rho: " e(rho_source) }{...}
{cmd:", final: " e(final_status) ", solver: " e(solver)}
        {cmd:. display "kkt_error = " %8.1e e(kkt_error) }{...}
{cmd:", bound_error = " %8.1e e(bound_error) ", eq_error = " %8.1e e(eq_error)}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:clspl2} stores the following in {cmd:e()}:
{break}(developers may be interested in {cmd:. ereturn list, all})

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations in the estimation sample (with
       matrix inputs only, the observations in memory selected by
       {ifin}){p_end}
{synopt:{cmd:e(r)}}number of refinement iterations performed in the first step
       {p_end}
{synopt:{cmd:e(rcond)}}relative cutoff on the singular values ({bf:0} {hline 1}
       the default cutoff, {bf:-1} {hline 1} the tolerance){p_end}
{synopt:{cmd:e(tolerance)}}tolerance of the estimator{p_end}
{synopt:{cmd:e(cond_tolerance)}}cutoff of the condition numbers
       ({cmd:condtolerance()}), reused by {cmd:estat corr}{p_end}
{synopt:{cmd:e(alpha)}}weight {it:α} of the Step 2 objective; for
       {cmd:clspl2} always {bf:1} (stored for compatibility with
       {helpb clsp}){p_end}
{synopt:{cmd:e(rank)}}effective rank of {bf:A}{bf:Z} (the rank of
       {bf:A}ₖ; of a split model, the sum of the ranks of its blocks){p_end}
{synopt:{cmd:e(rho)}}smallest residual norm ‖{bf:b} − {bf:w}*‖₂ of the
       retained system {bf:A}ₖ under the bounds, with the exact zero rows
       of {bf:A}{bf:Z} ({it:w}*ᵢ = 0; of a split model,
       √(∑ {it:ρ}ₖ² + ∑ {it:b}ᵢ²) over its blocks and zero rows; missing
       with {bf:nofinal}){p_end}
{synopt:{cmd:e(residual)}}residual norm ‖{bf:b} − {bf:A}{bf:z}‖₂ on the
       original {bf:A}{p_end}
{synopt:{cmd:e(kappaC)}}spectral condition number of [{bf:C}, {bf:S},
       {bf:0}]{p_end}
{synopt:{cmd:e(kappaB)}}spectral condition number of {bf:B} = {bf:A}[{bf:C},
       {bf:S}, {bf:0}]⁺{p_end}
{synopt:{cmd:e(kappaA)}}spectral condition number of {bf:A}{p_end}
{synopt:{cmd:e(rmsa)}}total RMSA of [{bf:C}, {bf:S}, {bf:0}] (after
       {cmd:estat corr}){p_end}
{synopt:{cmd:e(r2_partial)}}R² of the model rows {bf:M}{p_end}
{synopt:{cmd:e(nrmse)}}root mean square error of all rows of {bf:A},
       normalized by the standard deviation of {bf:b} (NRMSE){p_end}
{synopt:{cmd:e(nrmse_partial)}}NRMSE of the model rows {bf:M}{p_end}
{synopt:{cmd:e(slack_sign)}}{bf:1} if the slacks of {bf:S} are non-negative,
       {bf:0} otherwise{p_end}
{synopt:{cmd:e(scale)}}{bf:1} if the columns of {bf:A}{bf:Z} are equilibrated,
       {bf:0} otherwise{p_end}
{synopt:{cmd:e(n_fixed)}}size of the final working set of Step 1 (the
       components of {bf:z} fixed at a bound); not the number of binding
       bounds{p_end}
{synopt:{cmd:e(kkt_error)}}largest KKT violation of Step 1 (of a split
       model, the largest over its blocks){p_end}
{synopt:{cmd:e(bound_error)}}largest bound violation of {bf:z}{p_end}
{synopt:{cmd:e(eq_error)}}equality error ‖{bf:A}ₖ{bf:z} − {bf:w}*‖₂ of
       Step 2, not compared with a tolerance (each row is verified in its own
       terms; of a split model, √(∑ eq_errorₖ²); missing with
       {bf:nofinal}){p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(cmd)}}{cmd:clspl2}{p_end}
{synopt:{cmd:e(estat_cmd)}}program used to implement {cmd:estat}{p_end}
{synopt:{cmd:e(title)}}estimator title{p_end}
{synopt:{cmd:e(final)}}presence of the second step in estimation, {bf:True} or
       {bf:False}{p_end}
{synopt:{cmd:e(step1)}}status of Step 1 ({bf:converged},
       {bf:bvls fallback} or {bf:not converged: }{it:reason}){p_end}
{synopt:{cmd:e(rho_source)}}source of {bf:w}* ({bf:pinv}, {bf:bvls} or
       {bf:skipped}){p_end}
{synopt:{cmd:e(final_status)}}status of Step 2 ({bf:optimal},
       {bf:optimal_inaccurate}, {bf:skipped} or
       {bf:fallback: }{it:reason}){p_end}
{synopt:{cmd:e(solver)}}solver of Step 2 ({bf:dual Newton (Mata)},
       {bf:none (anchor feasible)} or {bf:none (no equality rows)}; empty
       with {bf:nofinal}){p_end}
{synopt:{cmd:e(retry)}}reasons of the Step 2 retries of {bf:pyclsp}; always
       empty, since {cmd:clspl2} runs one solver{p_end}
{synopt:{cmd:e(polish)}}{bf:True} if the solution of Step 2 was polished
       (on its active set or, with a diagonal {bf:Z}, to the exact
       minimizer), {bf:False} otherwise (also for a feasible anchor); empty
       with {bf:nofinal}{p_end}
{synopt:{cmd:e(seed)}}random seed of the t-test sample{p_end}
{synopt:{cmd:e(distribution)}}distribution of the simulated right-hand sides
       of the t-test{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(zhat0)}}vector of the unbounded first-step estimate
       {bf:A}ₖ⁺{bf:b}, the anchor of Step 2{p_end}
{synopt:{cmd:e(zhat)}}vector of the first-step estimate{p_end}
{synopt:{cmd:e(z)}}vector of the final solution. If the second step is
       disabled or falls back, it equals {bf:ẑ}{p_end}
{synopt:{cmd:e(x)}}m×p matrix or vector containing the variable component of
       {bf:z}{p_end}
{synopt:{cmd:e(y)}}vector containing the slack component of {bf:z} (not
       stored without slacks){p_end}
{synopt:{cmd:e(x_lb)}}vector of the lower bounds on {bf:x} (missing if
       unbounded){p_end}
{synopt:{cmd:e(x_ub)}}vector of the upper bounds on {bf:x} (missing if
       unbounded){p_end}
{synopt:{cmd:e(sv_discarded)}}vector of the discarded singular values of
       {bf:A}{bf:Z} (of {bf:A}{bf:Z}{bf:D} with {cmd:scale}), padded with
       zeros to min({it:m}, {it:n}) − {cmd:e(rank)} values (hidden){p_end}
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
{cmd:ereturn list, all} also shows the hidden results: the scalars
{cmd:e(iteration_limit)}, {cmd:e(r_max)} (the requested {cmd:r()}),
{cmd:e(tol_v)} (√{cmd:tolerance()}·{it:s}, the tolerance of the error in the
units of {bf:z}; of a split model, the largest), {cmd:e(m)}, {cmd:e(p)},
{cmd:e(i)}, {cmd:e(j)},
{cmd:e(zero_diagonal)}, {cmd:e(rmsa_failures)} and
{cmd:e(nrmse_ttest_failures)} (the failed refits of {cmd:estat}); the macro
{cmd:e(problem)}; and the matrices {cmd:e(A)}, {cmd:e(A_base)} ({bf:A}
without {bf:Q}), {cmd:e(C_idx)}, {cmd:e(S_idx)}, {cmd:e(rhs)} ({bf:b}),
{cmd:e(Z)}, {cmd:e(sv_discarded)}, the correlogram {cmd:e(rmsa_i)},
{cmd:e(rmsa_dkappaC)}, {cmd:e(rmsa_dkappaB)}, {cmd:e(rmsa_dkappaA)},
{cmd:e(rmsa_dnrmse)}, {cmd:e(rmsa_dzhat)}, {cmd:e(rmsa_dz)},
{cmd:e(rmsa_dx)} and the t-test sample {cmd:e(nrmse_ttest)} (after
{cmd:estat}).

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
       (L2 or Frobenius norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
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
The summary statistics are the minimum, the maximum, the mean and the
standard deviation (missing if not computed). The results stored in r() are
updated when the command is replayed and will be replaced when any r-class
command is run after the estimation command, including {cmd:estat corr} and
{cmd:estat ttest}.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:clspl2} reports numerical problems as notes ({cmd:note: ...}). The
estimates are still returned after a note, and the outcome is recorded in
{cmd:e(step1)} (Step 1: {it:converged}, {it:bvls fallback} or
{it:not converged: <reason>}) and {cmd:e(final_status)} (Step 2:
{it:optimal}, {it:optimal_inaccurate}, {it:fallback: <reason>} or
{it:skipped}), together with the achieved errors {cmd:e(kkt_error)},
{cmd:e(bound_error)} and {cmd:e(eq_error)}. A fit is usable as intended if
{cmd:e(step1)} is {it:converged} or {it:bvls fallback} and
{cmd:e(final_status)} does not start with {it:fallback}; small rows next to
large ones are met in their own terms only within the supported range of row
scales (see the note on row scales below).

{pstd}
The notes, their meaning and remedies:

{phang}{bf:note: Bounded least-squares active set did not converge}
{bf:(<reason>); the active set was continued with Bland's rule (<N> passes)}
{p_end}
{pmore}The active-set method of the bounded Step 1 cycled at a point that
failed the KKT verification ({it:cycle}) or reached {cmd:iterationlimit()}
passes ({it:iteration_limit}); it was continued with Bland's rule (the first
violated variable is released), converged after {it:N} passes and passed the
KKT verification of every variable; {cmd:e(step1)} is {it:bvls fallback} (the
counterpart of the scipy BVLS fallback of {bf:pyclsp}). {it:Remedy:} usually
none, since the result is a verified bounded least-squares solution. If the
note occurs often, equilibrate the columns ({cmd:scale}) or, for
{it:iteration_limit}, increase {cmd:iterationlimit()}.{p_end}

{phang}{bf:note: Bounded least-squares active set did not converge}
{bf:(<reason>[; continued with Bland's rule: no verified point]); the last}
{bf:feasible estimate is kept}{p_end}
{pmore}The active-set method failed the KKT verification ({it:KKT error …,}
{it:… times its componentwise tolerance}), or it cycled or used up its passes
and the continuation failed as well. {cmd:e(zhat)} is the last feasible point
of the active-set method: it satisfies the bounds but is not a verified
minimizer; {cmd:e(step1)} is {it:not converged: <reason>}, and
{cmd:e(kkt_error)} reports its KKT violation. Step 2 is still run, but its
target {bf:w}* is then not the bounded least-squares fit. {it:Remedy:} do not
use the estimate as a least-squares solution; equilibrate the columns with
{cmd:scale} (or rescale the columns and the bounds yourself), or discard
near-null directions with a larger {cmd:rcond()}.{p_end}

{phang}{bf:note: Step 2 failed (<reason>); falling back to zhat}{p_end}
{pmore}The solution of Step 2 was not accepted: the dual Newton method did not
converge ({it:dual Newton did not converge (‖V_k'·y‖₂ = …)}), or its solution
failed the verification ({it:verification failed: a bound is crossed by …}
{it:times its tolerance}, {it:… ‖A_k⁺·(A_k·z - w*)‖₂ = … > tol_v = …},
{it:… a row of A_k·z = w* is unmet by … times its tolerance} for a row missed
in its own terms, e.g. a small row next to large ones, or
{it:objective … exceeds that of zhat, …}; {it:final verification failed: …}
for the check of the returned {bf:z}). The Step 1 estimate, which meets every
row, is returned ({cmd:e(z)} = {cmd:e(zhat)}), {cmd:e(final_status)} is
{it:fallback: <reason>}, and {cmd:e(residual)} is that of {bf:ẑ}. Unlike
{bf:pyclsp}, which retries other solvers first, {cmd:clspl2} runs one exact
method. {it:Remedy:} the Step 1 estimate remains a (bounded) least-squares
solution, and only the minimum-norm selection is lost. Try {cmd:scale} or,
for a nearly rank-deficient system, a larger {cmd:rcond()}. Without active
bounds or signed slacks and with a diagonal {bf:Z}, Step 2 does not change
{bf:ẑ}, and {cmd:nofinal} skips it.{p_end}

{phang}{bf:note: the rows of a connected block of A differ in scale by a}
{bf:factor of … (> 1e+12): its small rows are met only to the rounding of its}
{bf:large ones, and their fit may be inaccurate}{p_end}
{pmore}In a connected block of {bf:A}ₖ, the row scales
(|{bf:A}|·|{bf:ẑ}| + |{bf:b}|)ᵢ differ by more than the supported range,
10¹² (see {it:Connected blocks and row scales} in
{help clspl2##methods:Methods}): the SVD, the least-squares solves and the
dual Newton method meet the small rows only to about {it:ε} times the large
ones. The result is still returned, also as {it:optimal} with
{cmd:e(polish)} {it:True}. {it:Remedy:} check the small rows of the block
({bf:b} − {bf:A}{bf:z}); measure the large and the small quantities in units
closer to each other, or model them as separate blocks (no unknown in
common), which are solved apart.{p_end}

{phang}{bf:note: corr(): <N> of <k> refits failed (<reasons>)}{p_end}
{pmore}{it:N} of the {it:k} row-deletion refits of {cmd:estat corr} had a
Step 1 that did not converge ({it:step1: …}) or a Step 2 fallback
({it:final: …}). Their values are still included in the correlogram.
{it:Remedy:} interpret the affected rows with care; the causes are those of
the notes above.{p_end}

{phang}{bf:note: ttest(): <N> of <S> refits failed (<reasons>)}{p_end}
{pmore}The same for the refits of {cmd:estat ttest, simulate}; their NRMSE
values are still included in the null sample. {it:Remedy:} as above.{p_end}

{phang}{bf:note: No M-block present in A; falling back to full NRMSE}
{bf:t-test.}{p_end}
{pmore}{cmd:estat ttest, partial} for a model without model rows; the test
uses the NRMSE of all rows. {it:Remedy:} omit {cmd:partial}.{p_end}

{phang}{bf:note: The NRMSE is not finite (sd(b) = 0); p-values are undefined}
{bf:(nan).}{p_end}
{pmore}The observed NRMSE or a value of the null sample is infinite, i.e.
sd({bf:b}) = 0 (the standard deviation of the right-hand side of the model
rows is 0 for {cmd:partial}); the p-values are missing, and so are the mean
and the standard deviation of the null sample if it is not finite.
{it:Remedy:} expected for a constant right-hand side; use {cmd:e(residual)}
instead of the normalized statistics.{p_end}

{phang}{bf:note: The null NRMSE sample has zero variance; p-values are}
{bf:undefined (nan).}{p_end}
{pmore}All values of the (finite) null sample are equal, e.g. for an exact
fit, so that no t statistic exists. {it:Remedy:} none; check the
model.{p_end}

{pstd}
With sd({bf:b}) = 0, i.e. all entries of {bf:b} (of {bf:b}_M for R² and the
partial NRMSE) exactly equal, {cmd:clspl2} issues no note: the NRMSE and R²
are missing, and the p-values of {cmd:estat ttest} are missing with the note
above (the standard deviation of equal entries computed from their rounded
mean, 1.4·10⁻¹⁷ for three entries of 0.1, is not used).

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:Soft constraint rows.} The rows of {bf:C} are least-squares
rows like those of {bf:M}: in an inconsistent system, they are traded off
against the model rows and are in general not met exactly, although an
individual row may still be met exactly. A hard-constraint mode is
not implemented. Exact restrictions are available only as bounds on {bf:x}
({cmd:lowerbound()}, {cmd:upperbound()}; box and sign restrictions, and equal
bounds to fix a value). A large row weight approximates a linear restriction
at the cost of a larger {it:κ}({bf:A}), and {cmd:r()} > 1 meets the
constraint rows exactly only by changing the estimator (see Step 1 in
{help clspl2##methods:Methods}).{p_end}
{phang}{c -} {bf:Signed slacks are not hard inequalities.} {cmd:slacksign}
restricts the sign of the slacks of {bf:S}, so that an inequality row is free
on its feasible side; on its infeasible side, it remains a least-squares
row.{p_end}
{phang}{c -} {bf:Step 2 needs active bounds.} Without active bounds or
{cmd:slacksign} and with a diagonal {bf:Z} (in particular, {bf:Z} = {bf:I}),
Step 2 returns {bf:ẑ}, for consistent and inconsistent systems
alike.{p_end}
{phang}{c -} {bf:Numerical range.} All steps use {bf:A}ₖ, so that {it:ρ},
{cmd:e(rank)} and the estimate depend on the cutoff {cmd:rcond()}: a
discarded singular value is treated as an exact zero, even if the full system
has an exact solution, and {it:ρ} is the smallest residual only within the
numerical range of {bf:A}. {cmd:e(kappaA)} and the sensitivity bands are
computed from {bf:A} itself. The default cutoff √(max(rows, columns)·{it:ε})
grows with the number of rows (exact zero rows do not count), so that
duplicating rows can discard a
direction near the cutoff: {bf:C} = diag(1, 2.5·10⁻⁸) with
{bf:b} = (1, 1)ᵀ gives {bf:x} = (1, 4·10⁷)ᵀ, but the same rows stacked twice
give (1, 0)ᵀ. Specify a numeric {cmd:rcond()} to compare fits of different
sizes on the same numerical range.{p_end}
{phang}{c -} {bf:Rows of very different scales.} Blocks of {bf:A} with no
unknown in common are solved apart when their scales differ by more than
10⁶, but within a connected block the rows are met to their own terms only
while their scales (|{bf:A}|·|{bf:ẑ}| + |{bf:b}|)ᵢ differ by at most 10¹² (see
{it:Connected blocks and row scales} in {help clspl2##methods:Methods}).
Beyond that, a note is displayed, and small rows (e.g. totals of 1 in a table
with totals of 10¹⁴) may be inaccurate although {cmd:e(final_status)} is
{it:optimal} and {cmd:e(polish)} is {it:True}. Within the range, a variable
whose own rows differ in scale by more than about 10⁵ can still stop short of
its minimizer in Step 1 (its tolerances are per variable, not per row), and
values of the order of {it:ε} times the largest ones (e.g. 10⁻⁵ in a table
with totals of 10¹⁰) depend on rounding and can differ from {bf:pyclsp} by
that amount.{p_end}
{phang}{c -} {bf:Ill-conditioning is reported, not removed.} A singular value
above the cutoff is kept, and the estimate inherits its sensitivity: for
{bf:M} = diag(1, 10⁻⁶), changing {it:b}₂ from 10⁻⁶ to 2·10⁻⁶ changes
{it:x}₂ from 1 to 2. {cmd:rcond(1e-5)} discards that direction ({it:x}₂ = 0
in both cases) at the cost of a larger residual. Step 2 selects among
solutions with the same fit and does not regularize this sensitivity away;
{cmd:e(kappaA)} and the sensitivity bands show it.{p_end}
{phang}{c -} {bf:Which minimizer.} With bounds, Step 1 returns a bounded
least-squares minimizer on {bf:A}ₖ: its fitted vector is unique, but {bf:ẑ}
itself is unique only if the free columns have full column rank. The
minimum-norm (bounded) least-squares solution is obtained only by Step 2 with
{bf:Z} = {bf:I} (exact up to rounding if {cmd:e(polish)} is {it:True} or the
anchor is feasible, within the supported range of row scales). Where a
bound blocks a direction only by rounding, Step 2 returns the minimizer of
the program with the bounds met within 10⁻¹⁰ times the size of each
variable or of the correction, as the solvers of {bf:pyclsp} do, not the
exactly feasible point (see {it:Bounds met within tolerance} in
{help clspl2##methods:Methods}).{p_end}
{phang}{c -} {bf:Residual signs across implementations.} With {cmd:r()} > 1,
the sign of each model-row residual determines its slack in the next fit.
A residual of rounding size can take a sign: a known zero cell fitted as
10⁻¹⁶ can exceed its row's zero cutoff, which does not account for rounding
in {bf:x}, and a small known cell that shares a row or column with large
cells is fitted only to their rounding, about {it:ε} times the largest values
(a residual of 1.6·10⁻⁴ next to a cell of 1.7·10¹¹). {cmd:clspl2},
{bf:pyclsp} and {bf:rclsp} can therefore assign different signs (including
zero) and return substantially different estimates of {bf:x}. The default
{cmd:r(1)} skips this refinement.{p_end}
{phang}{c -} {bf:Units and r() > 1.} Multiplying {bf:C}, {bf:S}, {bf:M} and
{bf:b} by a common factor leaves the estimate unchanged for {cmd:r()} = 1
(with or without {cmd:scale}), since the tolerances follow the scale of the
problem. For {cmd:r()} > 1 without {cmd:scale}, it does not: the refinement
block {bf:Q} = diag(−sign({bf:e})) has entries ±1 in any units, so that the
minimum-norm trade-off between {bf:x} and the residual slacks depends on the
units of {bf:M} and {bf:b}. With {cmd:scale}, the columns of {bf:Q} are
equilibrated like the others, and the estimate does not depend on a common
factor.{p_end}
{phang}{c -} {bf:Scaling.} The tolerances are relative (to the terms of
each row and of each gradient component, to the size of each unknown, to the
scale of the unknowns and to {it:σ}ₘₐₓ), but by default the columns are not
scaled, and columns of very different magnitude are hard for both steps. In
30 random bounded regression problems ({cmd:lowerbound(0)}) for each of three
ranges of column scales, spanning 10¹², 10¹⁶ and 10²⁰, the bounded Step 1
did not end with {it:converged} in 0, 8 and 9 problems, and
Step 2 fell back to {bf:ẑ} in 1, 11 and 8 problems; with {cmd:scale} (or with
columns rescaled to unit norm before the fit), there were no such failures.
If no singular values are discarded, scaling does not change the (bounded)
least-squares fit, but it changes the minimum-norm selection of
underdetermined problems, which is then made in the scaled
variables.{p_end}
{phang}{c -} {bf:Heuristic diagnostics.} The t-tests compare the observed
NRMSE with the mean of a resampled or simulated null sample (for the
bootstrap, close to the observed value by construction); the sensitivity
bands are condition-weighted heuristics without statistical coverage; and
the RMSA and the correlogram describe the geometry of the constraint rows and
the effect of deleting them, not statistical significance. Diagnostic refits
that failed are counted but still included.{p_end}
{phang}{c -} {bf:Dense linear algebra and problem size.} All matrices are
dense, including the projector {bf:Z} of size ({it:n} + {it:s}) ×
({it:n} + {it:s}), which is stored also when it is the identity. Every solve
computes a singular value decomposition of {bf:A}{bf:Z} (in every refinement
iteration), and the polishes of Step 2 solve dense least-squares problems and
small linear programs (by a dense simplex method) on the free variables, so
that time and memory grow quickly with the number of unknowns;
{cmd:estat corr} ({it:k} refits) and {cmd:estat ttest, simulate}
({cmd:samplesize()} refits) multiply the cost.{p_end}

{marker whatsnew}{...}
{title:What's new in version 2.1.0}

{pstd}
Version 2.1.0 ports the methodology of {bf:pyclsp} 5.1.0 at {it:α} = 1: every
tolerance of a row or a variable is componentwise, so that small values next
to large ones are no longer set to their bound or fitted as 0, blocks of
{bf:A} with no unknown in common are solved apart, and a note reports rows
outside the supported range of scales (see
{help clspl2##methods:Methods}):

{p 8 10 2}
- the bounded first step releases a variable from its bound above the
rounding level of its own gradient and accepts a solution when the KKT
condition of every variable holds within its own tolerance, instead of one
normwise tolerance: with row totals, column totals and a known diagonal all
equal to (10⁸, 1, 1, 1) and the bounds (0, 2·10⁸), the three unit cells were
returned as 0 ({it:ρ} = 3, {it:converged}), and {bf:C} = {bf:I}₂,
{bf:b} = (6·10⁷, 1)ᵀ with the bounds (0, 1.2·10⁸) gave (6·10⁷, 0)ᵀ for data
in units of 10⁻⁶; a cycle at a verified point ends with {it:converged}, and
the fallback continues the active set with Bland's rule;{p_end}
{p 8 10 2}
- in the bounded first step, a variable whose clipping to its bound changes a
row by more than its rounding level is fixed there and the free problem is
solved again (with the rows {it:x}₁ = −1, {it:x}₂ = 1,
{it:x}₁ + {it:x}₂ = 0, {it:x}₃ = 10⁸ and {bf:x} ≥ 0, {it:x}₂ was 1 instead
of 0.5), and the bound tolerance is that of each variable;{p_end}
{p 8 10 2}
- Step 2 checks every row in its own terms, with an absolute floor equal to
the rounding of its unknowns, instead of ‖{bf:A}ₖ{bf:z} − {bf:w}*‖₂: for
{it:x} + {it:y} = 0, {it:y} + {it:z} = 1, {it:t} = 10⁸ and {bf:x} ≥ 0, the
clipped anchor (0, 1/3, 2/3, 10⁸)ᵀ, which misses the first row by 100%, was
returned as {it:optimal} instead of (0, 0, 1, 10⁸)ᵀ, and the rows
{it:x}₁ + 2{it:x}₂ + {it:x}₃ + {it:x}₄ = 23 and 2({it:x}₂ + {it:x}₃ +
{it:x}₄) = 23 next to {it:x}₅ + 2{it:x}₆ + 2{it:x}₇ = 8.2·10⁹ (0 ≤ {it:x}₂ ≤
4, {it:x}₃, …, {it:x}₇ ≥ 0) were returned as (4.6, 4, 2.3, 2.3) instead of
(7.5, 4, 3.75, 3.75); the dual Newton method is solved in the correction from
{bf:ẑ}, with componentwise stopping tests, the variables that a row holds
at a bound are set to it, and the program is also solved with each bound
relaxed by 10⁻¹⁰ times the size of its variable or of the correction, as
the solvers of {bf:pyclsp} meet the bounds, where a bound blocks a direction
only by rounding (with two columns of {bf:C} equal up to 10⁻¹¹ and a variable
at its bound that blocks the nearly null direction by rounding, 2.0.1
returned nearly {bf:ẑ}, objective 0.557, instead of 0.0936; a variable at a
bound of 0 blocked a move of 0.57, objective 0.322 instead of 2.8·10⁻⁵);{p_end}
{p 8 10 2}
- the solution of Step 2 is polished on its active set, every row checked in
its own terms and the variables that an unmet row needs released, and, with
a diagonal {bf:Z}, to the exact minimizer; {cmd:e(polish)} is {bf:True} or
{bf:False} (2.0.1: {bf:n/a});{p_end}
{p 8 10 2}
- exact zero rows of {bf:A}{bf:Z} are left out of {bf:A}ₖ (an inconsistent one
adds {it:b}ᵢ² to {it:ρ}²), the default cutoff counts the other rows, and
{cmd:e(sv_discarded)} holds min({it:m}, {it:n}) − {cmd:e(rank)} values;
{bf:ẑ}₀ and the least-squares solutions of the first step are refined once in
the rows;{p_end}
{p 8 10 2}
- with {cmd:r(1)} (or without model rows) and a diagonal {bf:Z}, the
connected blocks of {bf:A}{bf:Z} are solved apart when their scales differ by
more than 10⁶ ({bf:C} = {bf:I}₂, {bf:b} = (1, 10¹⁵)ᵀ and 0 ≤ {it:x}₁ ≤ 2
gave {bf:ẑ} = (0, 10¹⁵)ᵀ, {it:ρ} = 1), and a note reports a connected block
whose rows differ in scale by more than 10¹²;{p_end}
{p 8 10 2}
- the residual signs of {cmd:r()} > 1 are cut off in the terms of each model
row;{p_end}
{p 8 10 2}
- {it:ρ}, {cmd:e(residual)}, {cmd:e(eq_error)}, the NRMSE, R², the
sensitivity bands and the norms of {cmd:estat corr} are computed without
overflow or underflow, the column lengths of {cmd:scale} as well
({bf:C} = (s, 2s) and {bf:b} = s gave (0.2, 0.4)ᵀ instead of (0.5, 0.25)ᵀ at
s = 10⁻¹⁷⁰), the standard deviation of exactly equal entries is 0 (NRMSE and
R² missing; for three entries of 0.1, they were 5.9·10¹⁵ and −3.5·10³¹), and
R² of model rows of 7·10³⁰⁷ is no longer missing;{p_end}
{p 8 10 2}
- {cmd:estat ttest} computes the right-tail p-value as P({it:T} ≥ {it:t})
instead of 1 − P({it:T} ≤ {it:t}), which was 0 for a large {it:t};{p_end}
{p 8 10 2}
- {cmd:lowerbound()} and {cmd:upperbound()} keep the numbers as typed, at full
double precision; read as a {it:numlist}, they were rounded to 13
significant digits (a fixed bound of 1866501084.0716588 became
1866501084.072, and another unknown of the same fit moved by 10⁻³);
ranges such as {bf:0/5} are expanded as before;{p_end}
{p 8 10 2}
- {cmd:e(seed)} is stored with all its digits (it had three, e.g.
{bf:1.23e+08}, so that a later {cmd:estat ttest} without {cmd:seed()} used
the seed 123000000 instead of 123456789);{p_end}
{p 8 10 2}
- {cmd:lclspl2.mlib} 2.1.0 (reported by {cmd:clspl2_version()}) is required;
the public interface of the Mata class {cmd:CLSPL2} is unchanged.{p_end}

{title:What's new in version 2.0.1}

{pstd}
Version 2.0.1 fixes the defects found in an external review:

{p 8 10 2}
- the bound tolerance of the bounded first step no longer has a floor of 1: it
is {bf:tolerance()}·max|{bf:b}|/max|{bf:A}·{bf:Z}| in the units of {bf:z} (so
that the fit no longer depends on the units of the data);{p_end}

{p 8 10 2}
- with {bf:zerodiagonal}, a {bf:b()} with more rows than {bf:C} and {bf:M} is
an error (code 503) instead of being truncated;{p_end}

{p 8 10 2}
- {cmd:estat corr} refits with the {bf:condtolerance()} of the fit (new
{cmd:e(cond_tolerance)});{p_end}

{p 8 10 2}
- the error for an invalid {bf:z()} says whether its shape is wrong or it is
not symmetric and idempotent;{p_end}

{p 8 10 2}
- the check that {bf:z()} is symmetric and idempotent is absolute, within
{bf:tolerance()} (a relative term of 1e-5 accepted e.g. {bf:z()} = 0.999995
with {bf:tolerance(1e-12)}).{p_end}

{title:What's new in version 2.0.0}

{pstd}
Version 2.0.0 is a port of the CLSP 5.0 methodology of {bf:pyclsp} 5.0.0 and
{bf:rclsp} 3.0.0 at {it:α} = 1 to Mata (full parity: the results agree
with {bf:pyclsp} up to rounding):

{p 8 10 2}
- bounds on {bf:x} ({bf:lowerbound()}, {bf:upperbound()}) and non-negative
slacks ({bf:slacksign}) are enforced exactly in both steps (bounded-variable
least squares in Step 1, an exact dual semismooth Newton method in
Step 2);{p_end}
{p 8 10 2}
- the dual Newton method of Step 2 uses a regularized Newton direction and
the exact maximizer of the dual along it, rejects steps that leave the
multipliers unchanged, and solves the program on the identified face if the
multipliers stall in floating point, so that it converges also when the
solution lies on the bounds;{p_end}
{p 8 10 2}
- the singular values of {bf:A}{bf:Z} below a relative cutoff are discarded by
default ({bf:rcond(0)}); Step 2 is centered at {bf:ẑ}₀ and constrained to
{bf:A}ₖ{bf:z} = {bf:w}*, and its solution is verified;{p_end}
{p 8 10 2}
- new option {bf:scale}; new stored results: {cmd:e(rank)}, {cmd:e(rho)},
{cmd:e(residual)}, {cmd:e(zhat0)}, {cmd:e(x_lb)}, {cmd:e(x_ub)}, the statuses
of both steps and the achieved errors;{p_end}
{p 8 10 2}
- the summary displays integers (iterations, rank, fixed variables) without
decimals, and the RMSA block only after {cmd:estat corr};{p_end}
{p 8 10 2}
- a fit with {bf:model()} only (no rows of {bf:C}) failed while labeling the
results, and {cmd:estat corr} failed after a fit with fewer than two rows of
{bf:C}; both are fixed;{p_end}
{p 8 10 2}
- an unknown option produces an error instead of being ignored,
{cmd:estat ttest} without a finite NRMSE sample (e.g. {bf:sd(b)} = 0) only a
note instead of the error "no observations", and a missing or older
{cmd:lclspl2.mlib} an error that names the library;{p_end}
{p 8 10 2}
- a command line with quotes (e.g. a quoted {bf:saving()} of
{helpb tmpinvl2}) is kept in {cmd:e(cmdline)} of a nested fit; it caused an
error or was truncated;{p_end}
{p 8 10 2}
- {cmd:clspl2} requires Stata 16.0 or higher, and the library
{cmd:lclspl2.mlib} is compiled for Stata 16.0.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
    Thanks for citing this software and my works on the topic:

{p 8 8 2}
Bolotov, I. (2026). CLSPL2: Stata module providing Convex Least Squares
    Programming (CLSP) is a modular two-step estimator for solving
    underdetermined, ill-posed, or structurally constrained least-squares
    problems. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s459695.html"}.

{p 8 8 2}
    Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13(21), 3476. Available from
    {browse "https://doi.org/10.3390/math13213476"}.
