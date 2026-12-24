{smcl}
{* *! version 2.1.0  05dec2026}{...}
{viewerjumpto "Syntax" "tmpinvl2##syntax"}{...}
{viewerjumpto "Description" "tmpinvl2##description"}{...}
{viewerjumpto "Methods" "tmpinvl2##methods"}{...}
{viewerjumpto "Postestimation" "tmpinvl2##postestimation"}{...}
{viewerjumpto "Remarks" "tmpinvl2##remarks"}{...}
{viewerjumpto "Examples" "tmpinvl2##examples"}{...}
{viewerjumpto "Stored results" "tmpinvl2##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "tmpinvl2##warnings"}{...}
{viewerjumpto "Limitations" "tmpinvl2##limitations"}{...}
{viewerjumpto "What's new" "tmpinvl2##whatsnew"}{...}

{title:Title}
{phang}
{cmd:tmpinvl2} {hline 2} Tabular Matrix Problems via Pseudoinverse Estimation
(TMPinv), a two-step estimator for underdetermined, ill-posed or structurally
constrained allocation problems, based on the L2 norm (i.e. the special case
{it:α} = 1, in Mata)

{title:Requirements}

{phang}
{helpb clspl2}: Convex Least Squares Programming (CLSP) is a modular two-step
estimator for solving underdetermined, ill-posed or structurally constrained
least-squares problems, based on the L2 norm (i.e. implementing the
{bf:alpha = 1} special case), version {bf:2.1.0} or later.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:tmpinvl2}
{help strings:{it:string}}
{ifin}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Problem definition}
{synopt :{it:string}}{bf:full} (or any text without digits, e.g.
        {bf:general}) {hline 1} the full model, one CLSP fit of the whole
        table; or {bf:# #} {hline 1} the reduced model with the given block
        dimensions (rows columns), estimated by block-coordinate
        (Gauss-Seidel) sweeps over contiguous submatrices of the table: each
        block is fitted with the other blocks fixed. The data blocks have one
        row and one column fewer than the given dimensions, as in
        {helpb tmpinv}, where they hold the slacks: e.g. {bf:6 6} gives
        5 × 5 data blocks (edge blocks may be smaller). The minimum is
        {bf:3 3}; see {help tmpinvl2##methods:Methods}.{p_end}
{synopt :{opth red:uced(#)}}Block of the reduced model whose results are
        loaded into {cmd:e()}, from {bf:-number of reduced problems}
        (equivalent to {bf:1}) to {bf:number of reduced problems} (equivalent
        to {bf:-1}) (default {bf:-1}, the last block). Used with the reduced
        model.{p_end}

{syntab:Right-hand side}
{synopt :{opth brow:(strings:string)}}Right-hand side vector of the row
        totals, {help varname:{it:varname}} or
        {it:name of an existing matrix}, with at least two entries.
        Required.{p_end}
{synopt :{opth bcol:(strings:string)}}Right-hand side vector of the column
        totals, {help varname:{it:varname}} or
        {it:name of an existing matrix}, with at least two entries.
        Required.{p_end}
{synopt :{opth bval:(strings:string)}}Right-hand side vector of the known cell
        values, {help varname:{it:varname}} or
        {it:name of an existing matrix}, one per row of {bf:model()} (both are
        required together).{p_end}

{syntab:Left-hand side}
{synopt :{opth s:lackvars(strings:string)}}Block {bf:S} of the design matrix
        {bf:A} = [{bf:C}, {bf:S} \ {bf:M}, {bf:Q}], {help varlist:{it:varlist}}
        or {it:name of an existing matrix}, with one row per total (the row
        totals, then the column totals) and entries in
        {c -(}{bf:0}, {bf:±1}{c )-}, each row and column with at most one
        nonzero entry (a zero-padded subset of ±{bf:I}). A row of zeros keeps
        the total an equality, {bf:1} makes it a less-than-or-equal (≤) row
        and {bf:-1} a greater-than-or-equal (≥) row. By default, the slacks
        are non-negative (see {bf:noslacksign}), so that a row is free on its
        feasible side and a least-squares row on its infeasible side. In the
        reduced model, {bf:S} is ignored (with a note).{p_end}
{synopt :{opth mod:el(strings:string)}}Block {bf:M} of the model rows,
        {help varlist:{it:varlist}} or {it:name of an existing matrix}, with
        {it:mp} columns, one per cell of {bf:X} (row by row); each row is a
        linear restriction on the cells with its value in
        {bf:bval({help strings:{it:string}})}, e.g. a row of the identity
        matrix for a known cell. In the reduced model, {bf:M} must consist of
        rows of the identity matrix (known cells; a cell may repeat);
        otherwise, an error is issued.{p_end}
{synopt :{opth i:(#)}}Group size of the row totals: each row total covers
        {it:i} consecutive rows of {bf:X}, so that {bf:X} has
        {it:i}·rows({bf:brow()}) rows (default {bf:1}). Full model
        only.{p_end}
{synopt :{opth j:(#)}}Group size of the column totals, as {bf:i()} (default
        {bf:1}). Full model only.{p_end}
{synopt :{opt zerod:iagonal}}Add the soft model rows {it:x}ₖₖ = 0 for the
        diagonal of {bf:X} (least-squares rows). Mutually exclusive with
        {bf:exactdiagonal}.{p_end}
{synopt :{opt exact:diagonal}}Enforce exact zeros on the diagonal of {bf:X} by
        setting the bounds of the diagonal cells to (0, 0); the bounds must
        admit 0 on the diagonal. Mutually exclusive with
        {bf:zerodiagonal}.{p_end}
{synopt :{opt sym:metric}}Replace the estimate by
        {bf:e(X)} = {bf:0.5}·({bf:e(X)} + {bf:e(X)}') after the fit (after
        the sweeps in the reduced model); requires a square table and applies
        to {bf:e(X)} only. For a symmetric model, add explicit symmetry rows
        to {bf:M} in a full-model fit instead.{p_end}

{syntab:Prior information}
{synopt :{opth lower:bound(numlist)}}Lower bounds on the cells: one value for
        all {it:mp} cells or one value per cell (row by row). A missing value
        ({bf:.} or {bf:.a-z}) denotes an unbounded side ({bf:-∞}). The bounds
        are enforced exactly by CLSP (block by block in the reduced
        model).{p_end}
{synopt :{opth upper:bound(numlist)}}Upper bounds on the cells, specified as
        in {bf:lowerbound()} (a missing value denotes {bf:∞}); each lower
        bound must not exceed its upper bound.{p_end}
{synopt :{opth replace:value(numlist)}}Replacement value (a real number or a
        missing value {bf:.} or {bf:.a-z}) in {cmd:e(X)} for the cells of a
        full model or block whose bounded Step 1 did not converge and for the
        cells that violate their bounds by more than
        {bf:tolerance({help real:{it:real}})} after symmetrization (with
        {bf:symmetric}, also their mirror cells) (default {bf:.}). The
        replaced cells are marked in {cmd:e(replaced)}; in the reduced model,
        a replaced cell sets {cmd:e(converged)} to {bf:0} and
        {cmd:e(check_residual)} to missing. Mutually exclusive with
        {bf:keepestimates}.{p_end}
{synopt :{opt keep:estimates}}Do not replace any cell; {cmd:e(replaced)} is a
        zero matrix.{p_end}
{synopt :{opt noslacks:ign}}Do not require the slacks of {bf:S} to be
        non-negative (by default, they are if {bf:S} is supplied). Ignored in
        the reduced model.{p_end}
{synopt :{opt scale}}Equilibrate the columns of {bf:A}{bf:Z} to unit L2 norm
        and solve both steps in the scaled variables.{p_end}
{synopt :{opth sweep:limit(#)}}Maximum number of block sweeps in the reduced
        model (default {bf:100}). The sweeps stop when the change of every
        cell between two sweeps is at most
        {bf:tolerance({help real:{it:real}})} times its own scale plus a
        rounding floor (times {it:q}/(1 − {it:q}) while they contract slowly
        by a factor {it:q}; see {help tmpinvl2##methods:Methods}); otherwise,
        a note is displayed and the last table is returned
        ({cmd:e(converged)} = {bf:0}).{p_end}

{syntab:Estimation (first step)}
{synopt :{opth r:(#)}}Number of refinement iterations of Step 1 (default
        {bf:1}); {bf:r()} > 1 has no effect without model rows. In the
        reduced model with more than one block, {bf:r()} > 1 is an
        error.{p_end}
{synopt :{opth z:(name)}}Symmetric idempotent matrix (projector) {bf:Z} on the
        space of {bf:z} for the Bott-Duffin pseudoinverse. By default, the
        identity matrix is used, and the Bott-Duffin inverse reduces to the
        Moore-Penrose inverse.{p_end}
{synopt :{opth rcond:(real)}}Relative cutoff on the singular values of
        {bf:A}{bf:Z}: the singular values {it:σ} ≤
        {cmd:rcond()}·{it:σ}ₘₐₓ are set to zero in {bf:A}ₖ, which is used
        in both steps (in the reduced model, for each block separately). If
        {bf:0}, the default cutoff √(max(rows, columns)·{it:ε}) is applied;
        if {bf:-1}, the cutoff equals {bf:tolerance({help real:{it:real}})};
        a number in (0, 1) is the cutoff itself (default {bf:0}).{p_end}
{synopt :{opth tol:erance(real)}}Tolerance of the estimator: the convergence
        of the NRMSE between refinement iterations, the bounded least squares
        of Step 1, the verification of Step 2, the bound check of
        {bf:replacevalue()} and the stopping rule and the check of the sweeps
        of the reduced model. If {bf:-1}, the
        {it:square root of machine epsilon} is applied; otherwise, a number
        in (0, 1) (default {bf:-1}).{p_end}
{synopt :{opth iter:ationlimit(#)}}Maximum number of refinement iterations
        and of active-set passes of the bounded Step 1 (beyond which the
        active set is continued). If {bf:0}, the default of {bf:50} is applied
        (default {bf:0}).{p_end}

{syntab:Estimation (second step)}
{synopt :{opt nofinal}}Skip Step 2, which selects, among the solutions with
        the fit of Step 1, the one closest to the unbounded estimate
        {bf:ẑ}₀ in the L2 norm; {bf:z} = {bf:ẑ} is then returned.{p_end}

{syntab:Other}
{synopt :{opth condtol:erance(real)}}Relative singular-value cutoff of the
        condition numbers (default {bf:1e-14}); a missing value also gives
        {bf:1e-14}.{p_end}
{synopt :{opth sa:ving(strings:string)}}Path of the {cmd:.ster} file of the
        blocks of the reduced model, from which a block is loaded on replay
        and by {cmd:estat}; by default, each estimation saves its own file in
        {cmd:c(tmpdir)}. If the file was overwritten by another estimation,
        replay stops with an error.{p_end}

{synoptline}
{p2colreset}{...}
{p 4 6 2}
{help varname} and {help varlist} in {bf:brow({help strings:{it:string}})},
{bf:bcol({help strings:{it:string}})}, {bf:bval({help strings:{it:string}})},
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
{cmd:tmpinvl2} implements
{bf:Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv)}, an
application of the Convex Least Squares Programming (CLSP) estimator
(Bolotov 2025) to allocation problems (AP), or tabular matrix problems (TM)
for flow variables, such as transaction matrices and input-output tables: a
matrix {bf:X} ∈ ℝᵐˣᵖ is estimated from its known row and column totals, known
cells and bounds on the cells. {cmd:tmpinvl2} is the special case {it:α} = 1
of {helpb tmpinv}, in Mata without a convex-programming solver, and uses the
Mata engine of {helpb clspl2}.

{pstd}
Three properties matter most in practice:

{phang2}
{c -} {bf:The totals and the known cells are least-squares rows}: in an
inconsistent system, they are traded off against each other, although an
individual row may still be met exactly. Only the bounds on the cells and the
signs of the slacks are enforced exactly.{p_end}

{phang2}
{c -} {bf:The full model is one fit, the reduced model many.} A reduced model
fits contiguous blocks of the table in turn; its result depends on the
partition and can differ from that of the full model.{p_end}

{phang2}
{c -} {bf:e(X) is the whole table, the other results one fit.} The CLSP
results ({cmd:e(x)}, {cmd:e(z)}, {cmd:e(rho)}, …) refer to the full model or
to one block of the reduced model ({cmd:e(model_i)}).{p_end}

{marker methods}{...}
{title:Methods}

{pstd}
{bf:Canonical form of TMPinv.} The unknowns are the cells of {bf:X} stored
row by row, {bf:x} = vec({bf:X}ᵀ), {it:n} = {it:mp}. The constraint rows are
the row and column totals; for {it:i} = {it:j} = 1,

{p 8 8 2}
{bf:C} = [{bf:I}ₘ ⊗ {bf:1}ₚᵀ \ {bf:1}ₘᵀ ⊗ {bf:I}ₚ],{p_end}

{pstd}
and grouped totals ({it:i}, {it:j} > 1) sum {it:i} consecutive rows or
{it:j} consecutive columns. The right-hand side stacks the row totals
({cmd:brow()}), the column totals ({cmd:bcol()}) and the known values
({cmd:bval()}) of the model rows {bf:M} ({cmd:model()}). In the canonical
system {bf:A}{bf:z} = {bf:b} of CLSP,

{p 8 8 2}
{bf:A} = [{bf:C}, {bf:S}, {bf:0} \ {bf:M}, {bf:0}, {bf:Q}],{space 4}{bf:z}
= ({bf:x}ᵀ, {bf:y}ᵀ, {bf:y}ᵣᵀ)ᵀ,{p_end}

{pstd}
{bf:S} holds the signs of the slacks {bf:y} of the totals ({cmd:slackvars()};
none by default), and {bf:Q} the residual slacks {bf:y}ᵣ of the model rows
(empty unless {cmd:r()} > 1). {cmd:zerodiagonal} adds the model rows
{it:x}ₖₖ = 0, whereas {cmd:exactdiagonal} fixes the diagonal cells at zero by
bounds.

{pstd}
{bf:The estimator.} {helpb clspl2} solves this system in two steps; see
{help clspl2##methods:Methods in clspl2} for the details.

{phang2}
1. {bf:Step 1} computes the minimum-norm estimate {bf:ẑ}₀ = {bf:A}ₖ⁺{bf:b},
where {bf:A}ₖ is {bf:A}{bf:Z} with the singular values
{it:σ} ≤ {cmd:rcond()}·{it:σ}ₘₐₓ set to zero, and, with bounds on the cells
or signed slacks, a bounded least-squares solution {bf:ẑ} by bounded-variable
least squares (BVLS), whose iterates satisfy the bounds exactly.{p_end}

{phang2}
2. {bf:Step 2} keeps the fit {bf:w}* = {bf:A}ₖ{bf:ẑ} and selects the solution
closest to {bf:ẑ}₀ in the L2 norm:
{bf:z}* = argmin ‖{bf:z} − {bf:ẑ}₀‖₂² subject to {bf:A}ₖ{bf:z} = {bf:w}*,
{bf:l} ≤ {bf:z} ≤ {bf:u}. For {bf:Z} = {bf:I}, this is the minimum-norm
table among the (bounded) least-squares solutions. The solution is computed
exactly in Mata (the clipped anchor if it is feasible, a dual semismooth
Newton method otherwise) and verified; if the verification fails,
{bf:z} = {bf:ẑ} is returned with a note.{p_end}

{pstd}
{it:ρ} = ‖{bf:b} − {bf:w}*‖₂ ({cmd:e(rho)}) is the residual of the
{it:retained} system {bf:A}ₖ under the bounds, and {cmd:e(residual)} that of
the returned estimate on the {it:original} {bf:A}; they agree up to rounding
unless singular values were discarded, and
{it:ρ} = 0 means feasibility within the numerical rank, not exactness. The
condition numbers use {cmd:condtolerance()}, not {cmd:rcond()};
{cmd:e(n_fixed)} is the size of the BVLS working set, not the number of
binding bounds.

{pstd}
{bf:Reduced model.} For large tables, the table is split into contiguous
blocks of ({it:r} − 1) × ({it:c} − 1) cells for the dimensions {bf:r c}
given instead of {bf:full}, and the blocks are fitted by block-coordinate
(Gauss-Seidel) sweeps:

{phang2}
{c -} {it:Start.} The minimum-norm table of the totals (with a
least-squares shift if the row and column totals have different sums), with
the known cells inserted and clipped to the bounds.{p_end}

{phang2}
{c -} {it:Sweep.} In turn, every block is fitted as an AP (TM) problem to the
row and column totals minus the sums of the other blocks, with its known
cells and bounds; {cmd:zerodiagonal} enters as known zeros, {cmd:slackvars()}
is ignored and {cmd:rcond()} is applied to the singular values of each block
separately.{p_end}

{phang2}
{c -} {it:Stop.} The sweeps stop when the change of every cell between two
sweeps is at most {cmd:tolerance()} times its own scale, the larger of
|{it:x}ᵢⱼ| and the terms |{it:b}ₖ| + Σ|{it:x}| of its smallest row, column
or known value, plus a rounding floor 30·{it:ε}·max(‖{bf:b}‖₂, max|{it:x}|)
({bf:b}: the totals and the known values), or after {cmd:sweeplimit()}
sweeps (with a note); {cmd:e(sweeps)} reports their number. A tolerance of
the largest cell, {cmd:tolerance()}·max|{bf:X}| (until version 2.0.1),
stopped the 4 × 4 table diag(10⁸, 1, 1, 1), with its diagonal known,
{bf:x} ≥ 0 and blocks {bf:3 3}, after 23 sweeps at 1.40, 0.82 and 0.82 on the
unit diagonal instead of 1 (in every unit).{p_end}

{phang2}
{c -} {it:Slow contraction.} While the last three sweeps contract steadily by
a factor {it:q} (0.5 ≤ {it:q} < 1), a change within tolerance can still leave
a distance of about {it:q}/(1 − {it:q}) times it to the fit, so that the
change times {it:q}/(1 − {it:q}) must meet the rule; the table is then
extrapolated along the last sweep by {it:q}/(1 − {it:q}) (clipped to the
bounds), the extrapolation is undone if the next sweep changes the table more
than the last one did, and the sweep from it does not end the sweeps.{p_end}

{phang2}
{c -} {it:Check.} When the sweeps stop, every total and known value of the
table is compared with its tolerance, √{cmd:tolerance()} times its terms (as
the row check of CLSP) plus 4 times the tolerances of the stopping rule of
its cells. If one is unmet while the row and column totals agree (their sums
differ by at most the smallest tolerance of a total), a note is displayed:
known values or bounds conflict with the totals, or the sweeps stopped far
from the fit. Totals that disagree cannot be met by any table, and their
least-squares fit, as in the full model, is not noted.{p_end}

{phang2}
{c -} {it:Convergence results.} {cmd:e(converged)} is {bf:1} if the sweeps
met the stopping rule, every block fit of the last sweep converged and no
cell was replaced; it does not cover the totals and known values (an
inconsistent table also converges). {cmd:e(check_change)} is the stopping
criterion of the last sweep (the largest change of a cell in units of its
tolerance, times {it:q}/(1 − {it:q}) of a slow contraction), and
{cmd:e(check_residual)} the largest residual of a total or known value of
{cmd:e(X)} in units of its tolerance (≤ 1: met). They are displayed below the
summary of a block.{p_end}

{phang2}
{c -} {it:Convergence.} If every block keeps the nonzero singular directions
needed for its least-squares update, the sweeps converge toward a
least-squares fit of the full problem, but not necessarily toward the
minimum-norm (Step 2) solution of the full model. Because {cmd:rcond()} acts
on each block, the result depends on the partition. The number of sweeps
depends on the problem (a few to a few dozen in the examples); the tolerances
scale with the cells, the totals and the known values, so that the units of
the table hardly change it (the 4 × 4 table above takes the same number of
sweeps in units of 10⁻⁹, 1 and 10⁶).{p_end}

{pstd}
{bf:Symmetric tables and replaced cells.} With {cmd:symmetric}, the estimate
is averaged with its transpose after the fit, ({bf:X} + {bf:X}ᵀ)/2: for a
symmetric problem ({cmd:brow()} = {cmd:bcol()}, symmetric known values and
bounds), the average is again a least-squares fit, but, like the sweeps, not
necessarily the one of the full model. {cmd:e(check_residual)} describes the
symmetrized table (which can miss a known value whose mirror cell differs, as
in the full model), the note of the check the table of the sweeps. Then the
cells of a full model or block whose Step 1 did not converge and the cells
that violate a bound by more than {cmd:tolerance()} (with {cmd:symmetric},
also their mirror cells) are set to {cmd:replacevalue()} in {cmd:e(X)} and
marked in {cmd:e(replaced)}, unless {cmd:keepestimates} is specified.

{pstd}
{bf:Diagnostics.} The RMSA, the correlogram of {cmd:estat corr}, the t-tests
of {cmd:estat ttest} and the sensitivity bands are heuristic diagnostics of
the full model or of the block {cmd:e(model_i)}; see
{help clspl2##methods:clspl2}.

{marker postestimation}{...}
{title:Postestimation}

{pstd}
For the total RMSA and the sensitivity of [{bf:C}, {bf:S}] to dropping one
row:
{break}
{cmdab:. tmpinvl2 estat corr}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opth red:uced(#)}}Block of the reduced model whose results are
        loaded into {cmd:e()} before the diagnostics, from
        {bf:-number of reduced problems} (equivalent to {bf:1}) to
        {bf:number of reduced problems} (equivalent to {bf:-1}) (default
        {bf:-1}, the last block, also after a replay of another
        block).{p_end}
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
{cmdab:. tmpinvl2 estat ttest}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opth red:uced(#)}}Block of the reduced model whose results are
        loaded into {cmd:e()} before the test, as in {cmd:estat corr}
        (default {bf:-1}, the last block).{p_end}
{synopt :{opt reset:}}Force a new generation of the t-test sample instead of
        replaying previously stored results.{p_end}
{synopt :{opth sample:size(#)}}Size of the sample of NRMSE values under
        H₀ (default {bf:50}).{p_end}
{synopt :{opth seed:(#)}}Random seed of the sample (default: the seed stored
        in {cmd:e(seed)}, initially {bf:123456789}; see
        {help tmpinvl2##remarks:Remarks}).{p_end}
{synopt :{opth dist:ribution(string)}}Distribution of the simulated
        right-hand sides: {bf:normal}, {bf:uniform} or {bf:laplace} (default
        {bf:normal}). Used with {bf:simulate}.{p_end}
{synopt :{opt part:ial}}Run the t-test on the partial NRMSE of the model
        rows: the bootstrap resamples their residuals, and the simulation
        keeps the totals and simulates the known values.{p_end}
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
{it:α} ∈ [0, 1] and chooses {it:α} by cross-validation, consult
{helpb tmpinv}; for a wrapper with pre- and postestimation options, consult
{helpb tmpinvi}. For {it:α} = 1, {cmd:tmpinvl2} and {helpb tmpinv} give the
same results (up to the solver accuracy of {helpb tmpinv}; in the reduced
model, up to the tolerances of the sweeps, whose number can then differ by a
few, since the stopping rule and the extrapolation react to rounding
differences of the block fits).

{pstd}
The same estimator is available in Python
({browse "https://pypi.org/project/pytmpinv/":pytmpinv}), R
({browse "https://cran.r-project.org/package=rtmpinv":rtmpinv}), Julia
({browse "https://github.com/econcz/TMPinv.jl":TMPinv.jl}, a port of rtmpinv)
and MATLAB ({browse "https://github.com/econcz/mtmpinvl2":mtmpinvl2}, without
toolboxes, also in GNU Octave 11). The MATLAB package is also on
{browse "https://www.mathworks.com/matlabcentral/fileexchange/185406-mtmpinvl2":MATLAB Central File Exchange}
and, as {cmd:matlab-mtmpinvl2}, in the conda channel {cmd:ilyabolotov}. Like
this command, the Julia and MATLAB ports follow the CLSP 5.1 methodology; their
READMEs contain similar examples with their output (examples with random data
differ by the random-number generator). The Python and R packages solve Step 2
for any {it:α} ∈ [0, 1].

{pstd}
For reproducibility across platforms, all CLSP implementations compute the
condition numbers from the singular values above the relative cutoff
{cmd:condtolerance()}·{it:σ}ₘₐₓ.

{marker examples}{...}
{title:Examples}

        * AP (TM), based on a symmetric input-output table, with 10% of
        * known values
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset)
        {cmd:. local m      = 20}
        {cmd:. local p      = 20}
        {cmd:. mata: X_true =     rnormal(`m', `p',  0,  1 )}
        {cmd:. mata: X_true =         abs( X_true + X_true') / 2.0}
        {cmd:. mata:            st_matrix("X_true", X_true)}
        {cmd:. mata: P      =       order(runiform(`m' * `p', 1), 1)}
        {cmd:. mata: idx    = (1::(`m' * `p'))[P][1..floor(0.1 * (`m' * `p'))]}

        * model
        {cmd:. mata: M      = I(`m' * `p')[idx,.]}
        {cmd:. mata:            st_matrix("M",    M    )}
        {cmd:. mata: b_row  =  quadrowsum(X_true)}
        {cmd:. mata:            st_matrix("brow", b_row)}
        {cmd:. mata: b_col  =  quadcolsum(X_true)'}
        {cmd:. mata:            st_matrix("bcol", b_col)}
        {cmd:. mata: b_val  =        vec(X_true')[idx,.]}
        {cmd:. mata:            st_matrix("bval", b_val)}
        {cmd:. local l      = 0}
        {cmd:. local u      = .}
        {cmd:. local LHS    "brow(brow) bcol(bcol) bval(bval) model(M) sym"}
        {cmd:. quiet tmpinvl2 full,  `LHS' lower(`l') upper(`u') r(1)}

        * results
        {cmd:. display "true X:"}
        {cmd:. matlist X_true, nohalf}
        {cmd:. display "X_hat: "}
        {cmd:. matlist e(X), nohalf}
        {cmd:. mata: ss_res = }{...}
{cmd:sum((st_matrix("X_true")  - st_matrix("e(X)"))         :^2)}
        {cmd:. mata: ss_tot = }{...}
{cmd:sum((st_matrix("X_true") :- mean(st_matrix("X_true"))) :^2)}
        {cmd:. mata: st_numscalar("r2_user", 1 - ss_res/ss_tot)}
        {cmd:. di as res %-32s "R2_user_defined:" %5.4f r2_user}
        {cmd:. estat ttest, samplesize(30) seed(`seed')}

        * AP (TM), based on a trade matrix, with a zero diagonal and 20% of
        * known values, as a reduced model of (20, 20), as in Example 4 of the
        * pytmpinv README
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset)
        {cmd:. local m      = 40}
        {cmd:. local p      = 40}
        {cmd:. mata: X_true = abs(rnormal(`m', `p',  0,  1))}
        {cmd:. mata:                _diag(X_true, 0)}
        {cmd:. mata:            st_matrix("X_true", X_true)}
        {cmd:. mata: P      =       order(runiform(`m' * `p', 1), 1) }
        {cmd:. mata: idx    = (1::(`m' * `p'))[P][1..floor(0.2 * (`m' * `p'))]}

        * model
        {cmd:. mata: M      = I(`m' * `p')[idx,.]}
        {cmd:. mata:            st_matrix("M",    M    )}
        {cmd:. mata: b_row  =  quadrowsum(X_true)}
        {cmd:. mata:            st_matrix("brow", b_row)}
        {cmd:. mata: b_col  =  quadcolsum(X_true)'}
        {cmd:. mata:            st_matrix("bcol", b_col)}
        {cmd:. mata: b_val  =        vec(X_true')[idx,.]}
        {cmd:. mata:            st_matrix("bval", b_val)}
        {cmd:. local l      = 0}
        {cmd:. local u      = .}
        {cmd:. local LHS    }{...}
{cmd:"brow(brow) bcol(bcol) bval(bval) model(M) exactdiagonal"}
        {cmd:. quiet tmpinvl2 20 20, `LHS' lower(`l') upper(`u') r(1)}

        * results
        {cmd:. display "sweeps = " e(sweeps) ", converged = " }{...}
{cmd:e(converged) ", change = " %6.4f e(check_change) ", residual = " }{...}
{cmd:%6.4f e(check_residual)}
        {cmd:. display "true X:"}
        {cmd:. matlist X_true, nohalf}
        {cmd:. display "X_hat: "}
        {cmd:. matlist e(X), nohalf}
        {cmd:. mata: ss_res = }{...}
{cmd:sum((st_matrix("X_true")  - st_matrix("e(X)"))         :^2)}
        {cmd:. mata: ss_tot = }{...}
{cmd:sum((st_matrix("X_true") :- mean(st_matrix("X_true"))) :^2)}
        {cmd:. mata: st_numscalar("r2_user", 1 - ss_res/ss_tot)}
        {cmd:. di as res %-32s "R2_user_defined:" %5.4f r2_user}
        {cmd:. estat ttest, samplesize(30) seed(`seed')}

        * AP (TM) 3 x 3 with known row and column sums: lower, upper and
        * cell-specific bounds
        {cmd:. clear}
        {cmd:. matrix brow = (1 \ 10 \ 10)}
        {cmd:. matrix bcol = (1 \ 10 \ 10)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. display "step1: " e(step1) ", rho = " %6.4f e(rho)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) }{...}
{cmd:lower(0 0 0 0 0 0 0 0 5) upper(. . . . 4.5 . . . 5)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. display "step1: " e(step1) ", rho = " %6.4f e(rho)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0) upper(4.6)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. display "step1: " e(step1) ", rho = " %6.4f e(rho) }{...}
{cmd:", residual = " %6.4f e(residual)}

        * AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows vs.
        * exact zeros via bounds
        {cmd:. matrix brow = (10 \ 1 \ 1)}
        {cmd:. matrix bcol = (10 \ 1 \ 1)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0) zerodiagonal}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. display "zerodiagonal: rho = " %6.4f e(rho)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0) }{...}
{cmd:exactdiagonal}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. display "exactdiagonal: rho = " %6.4f e(rho)}

        * AP (TM) 5 x 5 trade matrix with a zero diagonal and feasible totals
        {cmd:. set seed 42}
        {cmd:. mata: X_true = (2 * runiform(5, 5)) :* (1 :- I(5)); }{...}
{cmd:st_matrix("X_true", X_true)}
        {cmd:. mata: st_matrix("brow", rowsum(X_true)); }{...}
{cmd:st_matrix("bcol", colsum(X_true)')}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0) }{...}
{cmd:exactdiagonal}
        {cmd:. mata: diagonal(st_matrix("e(X)"))'}
        {cmd:. display "residual = " %8.1e e(residual)}

        * AP (TM) 3 x 3 with inconsistent totals (row sums: 21, column sums:
        * 22)
        {cmd:. matrix brow = (1 \ 10 \ 10)}
        {cmd:. matrix bcol = (1 \ 10 \ 11)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol)}
        {cmd:. display "unbounded: rho = " %6.4f e(rho) ", final = " }{...}
{cmd:e(final_status) ", solver = " e(solver)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0)}
        {cmd:. display "x >= 0: rho = " %6.4f e(rho) ", final = " }{...}
{cmd:e(final_status) ", solver = " e(solver)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}

        * AP (TM) 5 x 5 with x >= 0 and 6 noisy known values (an inconsistent
        * system), followed by the results
        {cmd:. clear}
        {cmd:. set seed 4}
        {cmd:. mata: X_true = 3 * runiform(5, 5); X_true = X_true :* }{...}
{cmd:(runiform(5, 5) :>= 0.3)}
        {cmd:. mata: idx = order(runiform(25, 1), 1)[1..6]; M = I(25)[idx, .]}
        {cmd:. mata: st_matrix("M", M); }{...}
{cmd:st_matrix("bval", M * vec(X_true') + 0.3 * rnormal(6, 1, 0, 1))}
        {cmd:. mata: st_matrix("brow", rowsum(X_true)); }{...}
{cmd:st_matrix("bcol", colsum(X_true)')}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) bval(bval) }{...}
{cmd:model(M) lower(0)}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. display "rho = " %6.4f e(rho) ", residual = " %6.4f }{...}
{cmd:e(residual) ", rank = " e(rank)}
        {cmd:. display "step1: " e(step1) ", rho: " e(rho_source) }{...}
{cmd:", final: " e(final_status) ", solver: " e(solver)}
        {cmd:. display "kkt_error = " %8.1e e(kkt_error) }{...}
{cmd:", bound_error = " %8.1e e(bound_error) ", eq_error = " %8.1e e(eq_error)}
        {cmd:. tmpinvl2}
        {cmd:. estat ttest, samplesize(30) seed(4) partial}

        * AP (TM) 3 x 3 symmetric table with an asymmetric cell-specific
        * bound: replacevalue() and keepestimates
        {cmd:. matrix brow = (3 \ 5 \ 4)}
        {cmd:. matrix bcol = (3 \ 5 \ 4)}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0) }{...}
{cmd:upper(. 0.1 . . . . . . .) symmetric}
        {cmd:. matlist e(X), format(%9.4f) nohalf}
        {cmd:. matlist e(replaced), nohalf}
        {cmd:. quiet tmpinvl2 full, brow(brow) bcol(bcol) lower(0) }{...}
{cmd:upper(. 0.1 . . . . . . .) symmetric keepestimates}
        {cmd:. matlist e(X), format(%9.4f) nohalf}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:tmpinvl2} stores the following in {cmd:e()}:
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
       {cmd:tmpinvl2} always {bf:1} (stored for compatibility with
       {helpb tmpinv}){p_end}
{synopt:{cmd:e(rank)}}effective rank of {bf:A}{bf:Z} (the rank of
       {bf:A}ₖ){p_end}
{synopt:{cmd:e(rho)}}smallest residual norm ‖{bf:b} − {bf:w}*‖₂ of the
       retained system {bf:A}ₖ under the bounds (missing with
       {bf:nofinal}){p_end}
{synopt:{cmd:e(residual)}}residual norm ‖{bf:b} − {bf:A}{bf:z}‖₂ on the
       original {bf:A}{p_end}
{synopt:{cmd:e(kappaC)}}spectral condition number of [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:e(kappaB)}}spectral condition number of {bf:B} = {bf:A}[{bf:C},
       {bf:S}, {bf:0}]⁺{p_end}
{synopt:{cmd:e(kappaA)}}spectral condition number of {bf:A}{p_end}
{synopt:{cmd:e(rmsa)}}total RMSA of [{bf:C}, {bf:S}] (after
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
       components of {bf:z} fixed at a bound; a free component can also end
       at a bound); not the number of binding bounds{p_end}
{synopt:{cmd:e(kkt_error)}}KKT error of the bounded Step 1{p_end}
{synopt:{cmd:e(bound_error)}}largest bound violation of {bf:z}{p_end}
{synopt:{cmd:e(eq_error)}}equality error ‖{bf:A}ₖ{bf:z} − {bf:w}*‖₂ of
       Step 2 (missing with {bf:nofinal}){p_end}
{synopt:{cmd:e(converged)}}reduced model: {bf:1} if the sweeps met their
       stopping rule within {bf:sweeplimit()}, every block fit of the last
       sweep converged and no cell was replaced, {bf:0} otherwise (missing in
       the full model); the totals and the known values are not part of it
       (see {cmd:e(check_residual)}){p_end}
{synopt:{cmd:e(check_change)}}reduced model: the stopping criterion of the
       last sweep, the largest change of a cell in units of its tolerance,
       times {it:q}/(1 − {it:q}) of a slow contraction (≤ 1: settled; missing
       in the full model){p_end}
{synopt:{cmd:e(check_residual)}}reduced model: the largest residual of a
       total or known value of {cmd:e(X)} in units of its tolerance (≤ 1:
       met; missing if a cell was replaced and in the full model){p_end}
{p 8 8 2}(the scalars and macros of the CLSP model and all matrices except
{cmd:e(X)} and {cmd:e(replaced)} refer to the full model or to the block at
{cmd:e(model_i)}; {cmd:e(sweeps)}, {cmd:e(converged)}, {cmd:e(check_change)}
and {cmd:e(check_residual)} to the whole table){p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(cmd)}}{cmd:tmpinvl2}{p_end}
{synopt:{cmd:e(estat_cmd)}}program used to implement {cmd:estat}{p_end}
{synopt:{cmd:e(title)}}estimator title{p_end}
{synopt:{cmd:e(model_i)}}position within the reduced model{p_end}
{synopt:{cmd:e(model_n)}}number of reduced problems{p_end}
{synopt:{cmd:e(sweeps)}}number of block sweeps in the reduced model ({bf:.} in
       the full model){p_end}
{synopt:{cmd:e(reduced)}}{cmd:.ster} file of the blocks (reduced model){p_end}
{synopt:{cmd:e(fit_id)}}identifier of the estimation{p_end}
{synopt:{cmd:e(final)}}presence of the second step in estimation, {bf:True} or
       {bf:False}{p_end}
{synopt:{cmd:e(step1)}}status of Step 1 ({bf:converged},
       {bf:bvls fallback} or {bf:not converged: }{it:reason}){p_end}
{synopt:{cmd:e(rho_source)}}source of {bf:w}* ({bf:pinv}, {bf:bvls} or
       {bf:skipped}){p_end}
{synopt:{cmd:e(final_status)}}status of Step 2 ({bf:optimal},
       {bf:skipped} or {bf:fallback: }{it:reason}){p_end}
{synopt:{cmd:e(solver)}}solver of Step 2 ({bf:dual Newton (Mata)} or
       {bf:none (anchor feasible)}; empty with {bf:nofinal}){p_end}
{synopt:{cmd:e(polish)}}{bf:True} if the solution of Step 2 was polished
       (on its active set or, with a diagonal {bf:Z}, to the exact
       minimizer), {bf:False} otherwise (also for a feasible anchor); empty
       with {bf:nofinal}{p_end}
{synopt:{cmd:e(seed)}}random seed of the t-test sample{p_end}
{synopt:{cmd:e(distribution)}}distribution of the simulated right-hand sides
       of the t-test{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(X)}}m×p matrix of the whole table (after symmetrization and
       replacement){p_end}
{synopt:{cmd:e(replaced)}}m×p matrix of the cells of {cmd:e(X)} set to the
       replacement value ({bf:1}) or not ({bf:0}){p_end}
{synopt:{cmd:e(zhat0)}}vector of the unbounded first-step estimate
       {bf:A}ₖ⁺{bf:b}, the anchor of Step 2{p_end}
{synopt:{cmd:e(zhat)}}vector of the first-step estimate{p_end}
{synopt:{cmd:e(z)}}vector of the final solution. If the second step is
       disabled, it equals {bf:ẑ}{p_end}
{synopt:{cmd:e(x)}}m×p matrix (block size in the reduced model) containing the
       variable component of {bf:z}{p_end}
{synopt:{cmd:e(y)}}vector containing the slack component of {bf:z} (not
       stored without slacks){p_end}
{synopt:{cmd:e(x_lb)}}vector of the lower bounds on the cells (missing if
       unbounded){p_end}
{synopt:{cmd:e(x_ub)}}vector of the upper bounds on the cells (missing if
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
{cmd:ereturn list, all} also shows the macro {cmd:e(full)} ({bf:True} for the
full model) and the hidden results of {helpb clspl2} (see
{help clspl2##results:Stored results in clspl2}).

{pstd}
In addition to the above, the following is stored in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:r(inverse)}}type of the generalized inverse ({bf:Moore-Penrose} or
       {bf:Bott-Duffin}){p_end}
{synopt:{cmd:r(x_bounds)}}bounds on the cells as displayed in the summary{p_end}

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
The results stored in r() are updated when the command is replayed and will
be replaced when any r-class command is run after the estimation command,
including {cmd:estat corr} and {cmd:estat ttest}.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:tmpinvl2} reports numerical problems as notes ({cmd:note: ...}). The
estimates are still returned after a note, and the outcome is recorded in
{cmd:e(step1)} (Step 1: {it:converged}, {it:bvls fallback} (the active set was
continued after {cmd:iterationlimit()} passes) or {it:not converged: <reason>})
and {cmd:e(final_status)} (Step 2: {it:optimal}, {it:fallback: <reason>} or
{it:skipped}), together with the achieved errors {cmd:e(kkt_error)},
{cmd:e(bound_error)} and {cmd:e(eq_error)}. A fit is usable as intended if
{cmd:e(step1)} is {it:converged} or {it:bvls fallback} and
{cmd:e(final_status)} does not start with {it:fallback}.

{pstd}
The notes, their meaning and remedies:

{phang}{bf:note: User-provided S is ignored in the reduced model.}{p_end}
{pmore}{cmd:slackvars()} together with a reduced model. {it:Remedy:} fit the
full model to use signed slacks.{p_end}

{phang}{bf:note: Reduced model: the block sweeps did not converge in …}
{bf:sweeps (largest change of a cell … times its tolerance…); increase}
{bf:sweep_limit.}{p_end}
{pmore}The last table is returned ({cmd:e(converged)} = {bf:0}); it may not
reproduce the totals. The change is reported in units of the tolerance of
the cell (and times {it:q}/(1 − {it:q}) of a slow contraction).
{it:Remedy:} increase {cmd:sweeplimit()} or use larger blocks.{p_end}

{phang}{bf:note: Reduced model: after … sweeps, a total or known value of}
{bf:the table is unmet by … times its tolerance, although the row and}
{bf:column totals agree (…); compare with the full model.}{p_end}
{pmore}Known values or bounds that conflict with the totals, or sweeps that
stopped far from the fit ({cmd:e(check_residual)} > 1). {it:Remedy:}
compare with the full model ({bf:full}), whose least-squares fit shows
whether the data conflict.{p_end}

{phang}{bf:note: Bounded least-squares active set did not converge}
{bf:(iteration_limit); the active set was continued (<N> passes)}{p_end}
{pmore}The active-set method of the bounded Step 1 reached
{cmd:iterationlimit()} passes; it was continued, converged after {it:N} passes
and passed the KKT verification; {cmd:e(step1)} is {it:bvls fallback}.
{it:Remedy:} usually none, since the result is a verified bounded
least-squares solution. If the note occurs often, equilibrate the columns
({cmd:scale}) or increase {cmd:iterationlimit()}.{p_end}

{phang}{bf:note: Bounded least-squares active set did not converge}
{bf:(<reason>); the last feasible estimate is kept}{p_end}
{pmore}The active-set method cycled ({it:cycle}), its solution failed the
KKT verification ({it:KKT error … > tol_g = …}) or it used up its passes
({it:iteration_limit}). {cmd:e(zhat)} is the last feasible point of the
active-set method: it satisfies the bounds but is not a verified minimizer;
{cmd:e(step1)} is {it:not converged: <reason>}, and {cmd:e(kkt_error)}
reports its KKT violation. Step 2 is still run, but its target {bf:w}* is
then not the bounded least-squares fit, and the cells of this model or block
are replaced ({cmd:replacevalue()}). {it:Remedy:} do not use the estimate as
a least-squares solution; equilibrate the columns with {cmd:scale} (or
rescale the totals, the known values and the bounds yourself), or discard
near-null directions with a larger {cmd:rcond()}.{p_end}

{phang}{bf:note: Step 2 failed (<reason>); falling back to zhat}{p_end}
{pmore}The solution of Step 2 was not accepted: the dual Newton method did not
converge ({it:dual Newton did not converge (‖B·u − c‖₂ = …)}), or its
solution failed the verification ({it:verification failed: …},
{it:objective … exceeds that of zhat, …}). The Step 1 estimate is returned
({cmd:e(z)} = {cmd:e(zhat)}), {cmd:e(final_status)} is
{it:fallback: <reason>}, and {cmd:e(residual)} is that of {bf:ẑ}.
{it:Remedy:} the Step 1 estimate remains a (bounded) least-squares solution,
and only the minimum-norm selection is lost. Try {cmd:scale} or, for a nearly
rank-deficient system, a larger {cmd:rcond()}. Without active bounds or
signed slacks and with a diagonal {bf:Z}, Step 2 does not change {bf:ẑ}, and
{cmd:nofinal} skips it.{p_end}

{pstd}
The notes of {cmd:estat corr} and {cmd:estat ttest} are those of
{help clspl2##warnings:clspl2}. Invalid inputs (e.g. totals of the wrong
length, {cmd:model()} without {cmd:bval()}, malformed bounds, an invalid
specification of the reduced model or {cmd:symmetric} for a non-square
table) stop with an error message that names the problem.

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:Soft totals and known values.} The totals, the known values
and the rows of {cmd:zerodiagonal} are least-squares rows: in an inconsistent
system, they are traded off against each other, although an individual row
may still be met exactly. Exact restrictions are available only as bounds
(non-negativity, upper limits, fixed cells by equal bounds,
{cmd:exactdiagonal}); signed slacks ({cmd:slackvars()}) make a total an
inequality only on its feasible side.{p_end}
{phang}{c -} {bf:Residual signs across implementations.} With {cmd:r()} > 1,
a model row for a known cell or a zero diagonal can have a residual near
zero, also one at the rounding of large cells in the same row or column
(about {it:ε} times the largest values). Rounding can change the sign used in
the next fit, so {cmd:tmpinvl2}, {bf:pytmpinv} and {bf:rtmpinv} can return
substantially different cell estimates. The default {cmd:r(1)} skips this
refinement (see {help clspl2##limitations:Limitations in clspl2}).{p_end}
{phang}{c -} {bf:Reduced model.} If every block keeps the nonzero singular
directions needed for its least-squares update (as with the default cutoff),
the sweeps of a reduced model converge toward a least-squares fit of the full
problem, but not necessarily toward the minimum-norm (Step 2) solution of the
full model, so that the estimate differs from the full-model estimate when
the least-squares solution is not unique. A cutoff {cmd:rcond()} applies to
the singular values of each block separately, so that the sweeps then fit
another objective than the full model with the same cutoff, and the result
depends on the partition. The tolerances of the sweeps scale with the cells,
the totals and the known values, so that the units of the table hardly
change the number of sweeps. The convergence is linear and can be slow (one
CLSP fit per block and sweep): the stopping rule allows for a slow
contraction, the extrapolation shortens it, reaching {cmd:sweeplimit()}
issues a note, and a total or known value left unmet although the totals
agree issues another ({cmd:e(check_residual)}). The model rows must select
cells, signed
slacks are ignored, grouped totals ({it:i}, {it:j} > 1) and {cmd:r()} > 1
with more than one block are errors, and the stored diagnostics refer to the
block fits of the last sweep only ({cmd:e(model_i)},
{cmd:e(model_n)}).{p_end}
{phang}{c -} {bf:Symmetrization after the fit.} {cmd:symmetric} averages the
estimate with its transpose after the fit: asymmetric bounds can then be
violated (the cells concerned and their mirror cells are set to
{cmd:replacevalue()}), and known cells are preserved only if their mirror
cells are known with the same values.{p_end}
{phang}{c -} {bf:Step 2 needs active bounds.} Without active bounds or signed
slacks and with a diagonal {bf:Z}, Step 2 returns the Step 1
estimate.{p_end}
{phang}{c -} {bf:α = 1 only.} {cmd:tmpinvl2} solves Step 2 at {it:α} = 1; the
Lasso and the Elastic Net require {helpb tmpinv} (Python).{p_end}
{phang}{c -} {bf:Heuristic diagnostics.} The t-tests, the sensitivity bands
and the correlogram are heuristic diagnostics without statistical coverage
(see {help clspl2##limitations:clspl2}).{p_end}
{phang}{c -} {bf:Dense matrices.} All matrices are dense, and the number of
unknowns is {it:mp}: the canonical matrix of a full model has
({it:m} + {it:p} + {it:l}) × {it:mp} entries (without slacks), and its
singular value decomposition and the ({it:mp}) × ({it:mp}) projector {bf:Z}
are computed and stored. Larger tables require the reduced model or another
method.{p_end}

{marker whatsnew}{...}
{title:What's new in version 2.1.0}

{pstd}
Version 2.1.0 ports the reduced model of {bf:pytmpinv} 5.1.0 to Mata:

{p 8 10 2}
- the sweeps stopped when the largest change of a cell was below
{bf:tolerance()}·max|{bf:X}|, a tolerance of the largest cell, so that small
cells next to large ones could stop far from the fit, converged and without a
note (the 4 × 4 table diag(10⁸, 1, 1, 1) with its diagonal known, {bf:x} ≥ 0
and blocks {bf:3 3} stopped after 23 sweeps at 1.40, 0.82 and 0.82 on the unit
diagonal instead of 1). The sweeps now stop when the change of every cell is at
most {bf:tolerance()} times its own scale plus a rounding floor and, while they
contract steadily by a factor {it:q}, when the change times {it:q}/(1 − {it:q})
is; such a contraction is extrapolated along the last sweep. The table above now
meets its diagonal after 27 sweeps, and Example 4 of the {bf:pytmpinv} README
takes 11 sweeps instead of 31 (known values met to 3.8·10⁻¹⁰ instead of
6.7·10⁻⁸), as in {bf:pytmpinv};{p_end}
{p 8 10 2}
- when the sweeps stop, every total and known value is checked, and a note
is displayed if one is unmet while the row and column totals agree; the note
at {bf:sweeplimit()} reports the largest change of a cell in units of its
tolerance;{p_end}
{p 8 10 2}
- new stored results {cmd:e(converged)}, {cmd:e(check_change)} and
{cmd:e(check_residual)} (missing in the full model), displayed below the
summary of a block of a reduced model;{p_end}
{p 8 10 2}
- {cmd:lowerbound()}, {cmd:upperbound()} and {cmd:replacevalue()} keep the
numbers as typed, at full double precision; read as a {it:numlist}, they were
rounded to 13 significant digits (a fixed bound of 1866501084.0716588 became
1866501084.072, and another unknown of the same fit moved by 10⁻³); ranges such
as {bf:0/5} are expanded as before;{p_end}
{p 8 10 2}
- results of an earlier fit are no longer kept in {cmd:e()}: a full-model fit
after a reduced one kept its {cmd:e(reduced)};{p_end}
{p 8 10 2}
- {cmd:e(seed)} is stored with all its digits (it had three, e.g.
{bf:1.23e+08}, so that a later {cmd:estat ttest} without {cmd:seed()} used
the seed 123000000 instead of 123456789);{p_end}
{p 8 10 2}
- requires {helpb clspl2} 2.1.0 ({bf:lclspl2.mlib}), the Mata port of
{bf:pyclsp} 5.1.0, for the fits of the full model and of the blocks.{p_end}

{title:What's new in version 2.0.1}

{pstd}
Version 2.0.1 fixes the defects found in an external review:

{p 8 10 2}
- in the reduced model with more than one block, {bf:r()} > 1 is an error
(code 198): the blocks built their slacks from their own residuals, so that
the sweeps did not minimize a common objective;{p_end}

{p 8 10 2}
- the sweeps stop when the largest change of a cell is below
{bf:tolerance()}·max|{bf:X}| (instead of max(1, max|{bf:X}|)): the threshold
scales with the table, which fixes the premature stop in small units (the
number of sweeps can still change with the units);{p_end}

{p 8 10 2}
- requires {bf:lclspl2.mlib} 2.0.1 (the bound tolerance of the first
step).{p_end}

{title:What's new in version 2.0.0}

{pstd}
Version 2.0.0 ports the CLSP 5.0 methodology of {bf:pytmpinv} 5.0.0 at
{it:α} = 1 to Mata (full parity: the results agree with {bf:pytmpinv} up
to rounding) and requires {helpb clspl2} 2.0.0:

{p 8 10 2}
- the bounds on the cells are enforced exactly by CLSP (block-wise in the
reduced model) instead of being repaired afterwards; {bf:replacevalue()} is a
safeguard for non-converged blocks and violations after symmetrization, with
the replaced cells marked in the new {cmd:e(replaced)}, and the new
{bf:keepestimates} disables it;{p_end}
{p 8 10 2}
- the reduced model is estimated by block-coordinate (Gauss-Seidel) sweeps
(new {bf:sweeplimit()} and {cmd:e(sweeps)}), so that the reduced solution is
fitted to the row and column totals of the full table; a reduced model
without {bf:model()} rows is supported, and {cmd:e(sample)} is kept when a
block is loaded (it was empty after the estimation of a reduced
model);{p_end}
{p 8 10 2}
- the default {bf:saving()} file is unique to each estimation (it was
{cmd:./tmpinvl2.ster}, so that a later reduced fit replaced the blocks of a
stored one), a block is loaded only from the file of its own estimation and
only if it is the requested block, and a quoted {bf:saving()} path (e.g. with
spaces) is accepted and kept in {cmd:e(cmdline)};{p_end}
{p 8 10 2}
- new options {bf:exactdiagonal}, {bf:noslacksign} (the slacks of {bf:S} are
non-negative by default) and {bf:scale};{p_end}
{p 8 10 2}
- new stored results of the CLSP model: {cmd:e(rank)}, {cmd:e(rho)},
{cmd:e(residual)}, {cmd:e(zhat0)}, {cmd:e(x_lb)}, {cmd:e(x_ub)}, the statuses
of both steps and the achieved errors; the summary of a block displays the
number of sweeps;{p_end}
{p 8 10 2}
- an unknown option produces an error instead of being ignored,
{cmd:estat ttest} without a finite NRMSE sample (e.g. no {bf:model()} rows)
only a note instead of the error "no observations", and a missing or older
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
Bolotov, I. (2026). TMPINVL2: Stata module solving Tabular Matrix Problems via
    Pseudoinverse Estimation (TMPinv) is a modular two-step estimator for
    solving underdetermined, ill-posed, or structurally constrained allocation
    problems using least-squares and convex optimization. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s459697.html"}.

{p 8 8 2}
    Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13(21), 3476. Available from
    {browse "https://doi.org/10.3390/math13213476"}.
