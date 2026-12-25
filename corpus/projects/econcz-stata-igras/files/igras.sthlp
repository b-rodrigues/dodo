{smcl}
{* *! version 1.0.4  19dec2026}{...}
{viewerjumpto "Syntax" "igras##syntax"}{...}
{viewerjumpto "Description" "igras##description"}{...}
{viewerjumpto "Methods" "igras##methods"}{...}
{viewerjumpto "Postestimation" "igras##postestimation"}{...}
{viewerjumpto "Remarks" "igras##remarks"}{...}
{viewerjumpto "Examples" "igras##examples"}{...}
{viewerjumpto "Stored results" "igras##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "igras##warnings"}{...}
{viewerjumpto "Limitations" "igras##limitations"}{...}
{viewerjumpto "What's new" "igras##whatsnew"}{...}

{title:Title}
{phang}
{cmd:igras} {hline 2} Imputation-Initialized Generalized RAS (iGRAS): the
missing cells of a table are estimated by {helpb tmpinvi} and the whole
table is then balanced to its row and column totals by generalized RAS
(GRAS), keeping its zeros and the signs of its cells

{title:Requirements}

{phang}
Stata 16 or later.

{phang}
{helpb tmpinvi} (version {bf:2.1.0} or later) for the imputation, with
{helpb tmpinvl2} (Mata, {it:α} = 1) or {helpb tmpinv} (Python) as the
backend. Not needed with {cmd:noimpute}, which only balances.

{phang}
{helpb igras_balance} (part of this package): the GRAS stage, which can
also be used on its own for a matrix.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:igras}
{c -(}{bf:full} | {it:block_rows block_cols}{c )-}
{ifin}{cmd:,}
{opt brow(vector)} {opt bcol(vector)}
[{it:options}]

{p 8 17 2}
{cmdab:igras}
[{cmd:,} {opth red:uced(#)} {opt l2} | {opt py:thon}]
{space 4}(replay)

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Problem definition}
{synopt :{bf:full} | {it:# #}}Model of the first stage: {bf:full}
        {hline 1} the full model (default); {it:# #} {hline 1} a reduced
        model of {helpb tmpinvi} with the given block dimensions (each at
        least 3).{p_end}
{synopt :{opt brow(vector)}}Row totals: a column vector (matrix) or a
        variable in the estimation sample (required).{p_end}
{synopt :{opt bcol(vector)}}Column totals: a row vector (matrix) or a
        variable (required). Both must have the same grand total.{p_end}
{synopt :{opth ival(varlist)}}Prior table, one variable per column and one
        observation per row; a missing value is an unknown cell, not a
        structural zero. Known cells are soft observations in the first
        stage.{p_end}

{syntab:Stage 1 (imputation)}
{synopt :{opt l2}}Call {helpb tmpinvl2} (Mata, {it:α} = 1).{p_end}
{synopt :{opt py:thon}}Call {helpb tmpinv} (Python) regardless of
        {cmd:alpha()}. {cmd:alpha(1)} selects L2 unless {cmd:python} is
        specified.{p_end}
{synopt :{it:tmpinvi_options}}Other options of {helpb tmpinvi} (e.g.
        {cmd:r()}, {cmd:alpha()}, {cmd:preestimation()},
        {cmd:postestimation()}, {cmd:ilowerbound()}, {cmd:iupperbound()},
        {cmd:loop}), passed unchanged to its single call. {cmd:i()} and
        {cmd:j()} other than 1, {cmd:slackvars()}, {cmd:z()} and
        {cmd:symmetric} are not allowed.{p_end}
{synopt :{opt noimp:ute}}Skip the first stage and balance the complete
        table in {cmd:ival()} itself (pure GRAS); {helpb tmpinvi} is then
        not needed.{p_end}

{syntab:Stage 2 (GRAS)}
{synopt :{opt grastol:erance(#)}}Relative stopping tolerance of GRAS in
        (0, 1); default {bf:1e-10}. See {it:Precision} in
        {ul:{bf:Methods}}.{p_end}
{synopt :{opt grasiter:ations(#)}}Maximum number of GRAS sweeps; default
        {bf:1000}.{p_end}
{synopt :{opt lower:bound(numlist)}}Lower bounds: one for all cells or one
        per cell, row by row; a dot is unbounded. Passed to the first stage
        and checked after balancing.{p_end}
{synopt :{opt upper:bound(numlist)}}Upper bounds, as {cmd:lowerbound()}.
        Equal finite bounds fix a cell in both stages.{p_end}
{synopt :{opt exact:diagonal}}Fix the diagonal at zero in both
        stages.{p_end}

{syntab:Output}
{synopt :{opt get(stub | namelist)}}Export the balanced columns to new
        variables {it:stub}1, {it:stub}2, ... (or one name per column)
        after success.{p_end}
{synopt :{opt double}}Store the exported variables as {cmd:double}.{p_end}
{synopt :{opt up:date}}Fill only the missing cells of existing
        variables; the observed values may then break the totals of the
        export.{p_end}
{synopt :{opt replace}}Overwrite the selected observations of existing
        variables.{p_end}
{synopt :{opt force}}Allow nonconformable matrices. Requires
        {cmd:get()}.{p_end}
{synopt :{opth for:mat(%fmt)}}Numeric {help format:{it:format}} of new
        variables. Requires {cmd:get()}.{p_end}
{synoptline}

{marker weight}{...}
{p 4 6 2}
{cmd:by} is allowed; {cmd:weight}s are not allowed.
{p_end}
{p 4 6 2}
See {ul:{bf:Postestimation}} for features available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:igras} completes and balances tables with known row and column
totals, such as input-output tables, supply and use tables, social
accounting matrices and transaction matrices. It works in two stages:
{helpb tmpinvi} first estimates the missing cells of a table (the
{it:seed}), and the generalized RAS method (GRAS) of Temurshoev, Miller and
Bouwmeester (2013) then rescales the whole seed so that it meets the totals
exactly within a tolerance, keeping its zeros and the signs of its cells.
Version 1.0.4 implements the methodology of version 1.0.2 of the Python
package {bf:pyigras}.

{pstd}
{bf:In plain terms.} You have a table whose row and column totals are
known, but some cells are missing or out of date.

{p 8 11 2}
1. {bf:Stage 1 (imputation)} guesses the missing cells from the totals and
the cells you know: TMPinvi finds the table that comes closest to the
totals and to your known cells at the same time. The result, the seed
{cmd:e(X_seed)}, is complete, but its totals are usually not exactly
right.{p_end}
{p 8 11 2}
2. {bf:Stage 2 (GRAS)} makes the totals exact. It goes through the rows one
by one and stretches or shrinks each row so that it adds up to its total:
the positive cells are multiplied by one factor and the negative cells are
divided by the same factor. Then it does the same for the columns. Fixing
the columns spoils the rows a little, so it repeats rows and columns (one
round is a {it:sweep}) until every row and column is within the tolerance.
The result is {cmd:e(X)}.{p_end}

{pstd}
Three properties matter most in practice:

{phang2}{c -} {bf:The pattern of the seed is preserved.} GRAS only rescales
cells: an empty cell stays empty, and no cell changes its sign. Large cells
absorb larger changes than small ones.{p_end}
{phang2}{c -} {bf:Every cell moves in proportion.} The balanced table is a
row factor times a column factor times the seed cell (divided by them for
negative cells), so the relative structure within each row and column is
kept as far as the totals allow.{p_end}
{phang2}{c -} {bf:The totals are met, the seed is not reproduced.} If the
seed and the totals disagree a lot, the balanced cells may be far from the
seed; GRAS does not say which of them is right.{p_end}

{pstd}
{bf:An example.} Take the observed cells (2.59, -2.53, 3.59) in row 1 and
(., -4.91, .) in row 2, row totals (8.9, -6.2) and column totals (5.4, -6,
3.3). The TMPinvi seed with {cmd:r(1)} is (4, -1.21, 5 \ 1.1, -5, -2): it
fills the two unknown cells, but row 1 adds up to 7.79 instead of 8.9. GRAS
returns (4.4, -1, 5.5 \ 1, -5, -2.2), which meets every total. Row 1, for
instance, has the positive mass 9 and the negative mass 1.21: its factor
{it:z} solves 9{it:z} - 1.21/{it:z} = 8.9, and the column sweeps that
follow refine the factors until all totals hold.

{marker methods}{...}
{title:Methods}

{pstd}
{bf:The two stages.} Stage 1 calls {helpb tmpinvi} exactly once per sample,
with the totals, the prior {cmd:ival()} and all solver options passed
through unchanged. Its fitted table becomes {cmd:e(X_seed)}; the stage 1
results of {helpb tmpinvi} remain in {cmd:e()}. Stage 2 applies
{helpb igras_balance} once to the whole fitted table, observed and imputed
cells alike. The {cmd:preestimation()} hook precedes the evaluation of the
{cmd:ilowerbound()} and {cmd:iupperbound()} string scalars;
{cmd:postestimation()} and {cmd:loop} refer to the solver fit.

{pstd}
{bf:Notation.} Let {bf:A} = ({it:a_ij}) be the {it:m} × {it:n} seed,
{bf:u} the row totals and {bf:v} the column totals, with sum({bf:u}) =
sum({bf:v}). A cell is {it:fixed} if its lower and upper bounds coincide,
{it:l_ij} = {it:h_ij} = {it:c_ij} ({cmd:exactdiagonal} sets {it:c_ii} = 0);
the other cells form the free set {it:F}. The free cells are split into
{it:p_ij} = max({it:a_ij}, 0) and {it:n_ij} = max(-{it:a_ij}, 0), and the
residual targets are {it:u~_i} = {it:u_i} - (sum of the fixed cells of row
{it:i}) and {it:v~_j} likewise.

{pstd}
{bf:Problem.} GRAS (Temurshoev, Miller and Bouwmeester 2013) seeks row
multipliers {it:r_i} > 0 and column multipliers {it:s_j} > 0 such that

{p 8 8 2}
{it:x_ij} = {it:r_i} {it:s_j} {it:p_ij} - {it:n_ij} / ({it:r_i} {it:s_j})
for ({it:i},{it:j}) in {it:F}, and {it:x_ij} = {it:c_ij} otherwise,

{pstd}
meets every row total {it:u_i} and every column total {it:v_j}. The
solution minimizes the information loss sum |{it:a_ij}| {it:z_ij}
ln({it:z_ij}/e) over the ratios {it:z_ij} = {it:x_ij}/{it:a_ij} subject to
the totals; hence {it:x_ij} = 0 whenever {it:a_ij} = 0, and every free cell
keeps its sign.

{pstd}
{bf:Algorithm.} Each sweep consists of a row step and a column step. In the
row step, with {it:P_i} and {it:N_i} the sums of {it:p_ij} and {it:n_ij} in
row {it:i}, the factor {it:rho_i} > 0 is the positive root of {it:P_i}
{it:rho} - {it:N_i}/{it:rho} = {it:u~_i},

{p 8 8 2}
{it:rho_i} = ({it:u~_i} + sqrt({it:u~_i}^2 + 4 {it:P_i} {it:N_i})) /
(2 {it:P_i}) if {it:P_i} > 0, and {it:rho_i} = -{it:N_i}/{it:u~_i} if
{it:P_i} = 0,

{pstd}
and the cells are updated as {it:p_ij} <- {it:rho_i} {it:p_ij} and
{it:n_ij} <- {it:n_ij}/{it:rho_i}. The column step is the same with the
column sums, the targets {it:v~_j} and factors {it:sigma_j}. A row or column
is feasible only if its free cells can reach the residual target with their
signs ({it:u~_i} > 0 requires {it:P_i} > 0, {it:u~_i} < 0 requires {it:N_i}
> 0, and a line without free nonzero cells requires a zero residual
target); otherwise the problem is rejected before the first sweep.

{pstd}
{bf:Stopping rule.} For each row, the gap is {it:e_i} = |sum_j {it:x_ij} -
{it:u_i}| and the scale {it:w_i} = max(1, |{it:u_i}|, max over free cells
|{it:x_ij}|), and likewise for each column. The iterate is accepted when
{it:e} <= {it:tau} {it:w} for every row and column, {it:tau} being the
tolerance. The test is made on the seed (sweep 0) and after every completed
sweep, in unrounded double precision; the reported error is max {it:e}/{it:w},
and a run that has not met the test after the sweep limit is an error. The
returned table therefore satisfies the totals within {it:tau} {it:w}, not
exactly.

{pstd}
{bf:Precision.} The test is made at the start (sweep 0) and after every
completed sweep, on unrounded values. A row or column is accepted when its
absolute gap is at most {cmd:grastolerance()} times its scale: the largest
of 1, the absolute target and the largest absolute free cell of that row or
column (fixed cells do not count). The tolerance is therefore relative to
the size of the data. {bf:A small net total of large cells can be missed}
{bf:completely or have the opposite sign}, even when the supplied table is
returned unchanged: with cells near 1e6 and a target near 0, the gap can
reach about 1e-4 at the default 1e-10 and about 1 at 1e-6. A warning is
displayed when a nonzero target is missed by at least its own size. Check
{cmd:e(gras_row_error)} and {cmd:e(gras_col_error)} against the precision
you need. A looser tolerance such as {cmd:grastolerance(1e-6)} needs fewer
sweeps; tolerances below about 1e-14 may be unattainable in double
precision. The tolerance is read at double precision; GRAS tolerance and
sweeps are independent of the solver's {cmd:tolerance()} and
{cmd:iterationlimit()}.

{pstd}
{bf:Relation to RAS and iterative proportional fitting.} For a nonnegative
seed, GRAS reduces to the classical RAS method of input-output analysis
(Stone 1961; Bacharach 1970), which is the same algorithm as iterative
proportional fitting (IPF) in statistics (Deming and Stephan 1940). The
solution is then the biproportional table diag({bf:r}) {bf:A} diag({bf:s}):
it minimizes the Kullback-Leibler divergence from the seed subject to the
totals and preserves every cross-product (odds) ratio of the seed. Classical
RAS fails for tables with negative entries, such as changes in inventories,
net taxes on products, subsidies and the balancing items of social
accounting matrices; Junius and Oosterhaven (2003) generalized it by
treating the positive and negative parts separately, and Temurshoev, Miller
and Bouwmeester (2013) gave the closed-form multipliers used here.
{cmd:igras} adds a first stage: classical RAS and GRAS need a complete seed,
whereas {cmd:igras} estimates the missing cells by TMPinvi from the totals
and the observed cells before balancing.

{pstd}
{bf:Applications.} Typical uses are the updating of input-output tables and
social accounting matrices to the totals of a later year (pure GRAS with the
base-year table as the seed); the completion of partially observed supply
and use tables, regional tables and bilateral trade matrices; the
regionalization or disaggregation of a national table; and the adjustment of
contingency tables to known marginal distributions (raking). Pure GRAS is
appropriate when a complete and trusted seed is available and only the
totals have changed; the imputation stage is appropriate when cells are
missing. In either case the balanced table reproduces the totals; its
quality depends on the quality of the seed.

{pstd}
{bf:Zeros, signs, fixed cells and bounds.} A zero cell of the seed stays
zero, and free cells keep their signs. Equal finite bounds and
{cmd:exactdiagonal} fix cells in both stages; other bounds are checked on
the balanced table, not imposed. See {helpb igras_balance} for the
rounding safeguards.

{pstd}
{bf:Pure GRAS.} With {cmd:noimpute} the complete table in {cmd:ival()} is
balanced directly; its zeros are structural. Bounds, {cmd:exactdiagonal},
the GRAS controls, {cmd:get()} and {cmd:by:} still apply. Block dimensions,
{cmd:i()}, {cmd:j()}, {cmd:update}, hooks and solver options are errors;
{cmd:replace} overwrites existing export variables.

{pstd}
{bf:Export.} {cmd:get()} writes the balanced columns after success;
{cmd:update} fills only missing cells of existing variables (observed
values may break the totals of the export); {cmd:replace} overwrites the
selected observations. Neither changes {cmd:e(X)}. If a new estimation
fails, {cmd:e()} is cleared so that neither a previous result nor an
intermediate fit can be mistaken for the requested table.

{marker postestimation}{...}
{title:Postestimation}

{pstd}
Typed without arguments, {cmd:igras} replays the last result. For a
reduced model, {cmd:reduced(}{it:#}{cmd:)} loads the results of a fitted
block of the first stage without rebalancing; the replay uses the original
backend, and an explicit {cmd:l2} or {cmd:python} must match it. After
{cmd:noimpute}, only the GRAS results are replayed. The postestimation
commands of {helpb tmpinvi} apply to the stage 1 results.

{marker remarks}{...}
{title:Remarks}

{pstd}
The same estimator is available in Python
({browse "https://github.com/econcz/pyigras":pyigras}), R
({browse "https://github.com/econcz/rigras":rigras}), Julia
({browse "https://github.com/econcz/ImputedGRAS.jl":ImputedGRAS.jl}) and
MATLAB and GNU Octave ({browse "https://github.com/econcz/migras":migras}).
They follow the same methodology and return the same tables up to
rounding. Accounting balance does not establish predictive accuracy.

{marker examples}{...}
{title:Examples}

        * Quick start: a 2 x 3 table, two cells unknown (missing)
        {cmd:. clear}
        {cmd:. input double(p1 p2 p3)}
        {cmd:  2.59 -2.53 3.59}
        {cmd:     . -4.91    .}
        {cmd:  end}
        {cmd:. matrix br = (8.9 \ -6.2)}
        {cmd:. matrix bc = (5.4, -6, 3.3)}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) grastol(1e-12)}
        {cmd:. matrix list e(X_seed)}
        {cmd:. matrix list e(X)}

        * 1. Pure GRAS: rebalancing a complete table
        {cmd:. matrix A  = (4, -1, 3 \ 1, -5, -2)}
        {cmd:. matrix br = (13.75 \ -8.5)}
        {cmd:. matrix bc = (8.5, -5.25, 2)}
        {cmd:. igras_balance A, brow(br) bcol(bc)}
        {cmd:. matrix list r(X)}
        {cmd:. clear}
        {cmd:. svmat double A, names(a)}
        {cmd:. igras, noimpute brow(br) bcol(bc) ival(a1 a2 a3)}
        {cmd:. matrix list e(X)}

        * 2. Fixed cells, an exact zero diagonal and bounds
        {cmd:. matrix S  = (1, 2, 3 \ 4, 1, 1 \ 2, 5, 1)}
        {cmd:. matrix br = (7 \ 6 \ 9)}
        {cmd:. matrix bc = (8, 9, 5)}
        {cmd:. igras_balance S, brow(br) bcol(bc) }{...}
{cmd:lowerbound(. . 3 . . . . . .) upperbound(. . 3 . . . . . .)}
        {cmd:. matrix list r(X)}
        {cmd:. igras_balance S, brow(br) bcol(bc) exactdiagonal}
        {cmd:. matrix list r(X)}
        {cmd:. capture noisily igras_balance S, brow(br) bcol(bc) }{...}
{cmd:lowerbound(0) upperbound(5)}

        * 3. Precision: small totals of large cells
        {cmd:. matrix L  = (1e6, -1e6 \ 2, 3)}
        {cmd:. matrix br = (1 \ 5)}
        {cmd:. matrix bc = (1000003, -999997)}
        {cmd:. igras_balance L, brow(br) bcol(bc)}
        {cmd:. igras_balance L, brow(br) bcol(bc) tolerance(1e-4)}

        * 4. Convergence and the sweep limit
        {cmd:. matrix A  = (4, -1, 3 \ 1, -5, -2)}
        {cmd:. matrix br = (13.75 \ -8.5)}
        {cmd:. matrix bc = (8.5, -5.25, 2)}
        {cmd:. capture noisily igras_balance A, brow(br) bcol(bc) tolerance(1e-12) iterations(5)}
        {cmd:. igras_balance A, brow(br) bcol(bc) tolerance(1e-4)}
        {cmd:. display r(iterations), r(error)}
        {cmd:. igras_balance A, brow(br) bcol(bc) tolerance(1e-12)}
        {cmd:. display r(iterations), r(error)}

        * 5. update: restoring the observed cells
        {cmd:. clear}
        {cmd:. input double(p1 p2 p3)}
        {cmd:  2.59 -2.53 3.59}
        {cmd:     . -4.91    .}
        {cmd:  end}
        {cmd:. matrix br = (8.9 \ -6.2)}
        {cmd:. matrix bc = (5.4, -6, 3.3)}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) get(p) update}
        {cmd:. list}

        * 6. Hooks and dynamic bounds
        {cmd:. clear}
        {cmd:. input double(p1 p2 p3)}
        {cmd:  2.59 -2.53 3.59}
        {cmd:     . -4.91    .}
        {cmd:  end}
        {cmd:. scalar lo = ". . . 0 . ."}
        {cmd:. scalar hi = ". . . . . 0"}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) }{...}
{cmd:preestimation(replace p1 = 1 in 2) ilowerbound(lo) iupperbound(hi)}
        {cmd:. matrix list e(X)}

        * 7. Reading the diagnostics
        {cmd:. display e(gras_converged), e(gras_iterations)}
        {cmd:. display e(gras_seed_error), e(gras_error)}
        {cmd:. display e(gras_row_error), e(gras_col_error)}
        {cmd:. matrix list e(gras_info)}
        {cmd:. display "`e(seed_cmd)'"}

        * 8. A larger table: occupational mobility in Britain, father's
        * (rows) by son's (columns) status (Glass 1954; Goodman 1979)
        {cmd:. matrix A = (50,19,26,8,7,11,6,2 \ 16,40,34,18,11,20,8,3 \ }{...}
{cmd:12,35,65,66,35,88,23,21 \ 11,20,58,110,40,183,64,32 \ }{...}
{cmd:2,8,12,23,25,46,28,12 \ 12,28,102,162,90,554,230,177 \ }{...}
{cmd:0,6,19,40,21,158,143,71 \ 0,3,14,32,15,126,91,106)}
        {cmd:. matrix br = A*J(8,1,1)}
        {cmd:. matrix bc = J(1,8,1)*A}
        {cmd:. matrix ur = J(8,1,1)*(J(1,8,1)*br)/8}
        {cmd:. matrix uc = ur'}
        {cmd:. igras_balance A, brow(ur) bcol(uc)}
        {cmd:. matrix list r(X), format(%6.1f)}
        {cmd:. display (A[2,2]*A[7,7])/(A[2,7]*A[7,2])}
        {cmd:. display (r(X)[2,2]*r(X)[7,7])/(r(X)[2,7]*r(X)[7,2])}
        {cmd:. clear}
        {cmd:. svmat double A, names(a)}
        {cmd:. replace a1 = . in 1/2}
        {cmd:. replace a2 = . in 1/2}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(a1-a8) r(1) lowerbound(0)}
        {cmd:. matrix list e(X), format(%6.2f)}

{pstd}
In the quick start, the two missing estimates are 1.1 and -2 before
balancing and 1 and -2.2 afterward. Example 1 returns (8, -0.25, 6 \ 0.5,
-5, -4), the seed with the row factors (4, 1) and the column factors (0.5,
1, 0.5) applied. In example 2, the balanced cell (3,2) = 5.58 exceeds the
upper bound 5, so error 459 is returned instead of a table. In example 3,
the default tolerance meets the total of row 1 in two sweeps, whereas
{cmd:tolerance(1e-4)} accepts the matrix unchanged at sweep 0 with a warning,
since a gap of 1 is within 1e-4 x 1e6. Example 4 fails with error 430 after
five sweeps and succeeds in 11 sweeps at 1e-4 and in 34 sweeps at 1e-12. In
example 5, {cmd:e(X)} meets the totals, whereas the exported variables keep
the observed cells. In example 6, the hook fills one unknown cell before the
bounds are read, and the bounds keep the signs of the two remaining unknown
cells. In example 8, the mobility table is standardized to uniform margins
(Mosteller 1968) with its odds ratios intact (119.17 for classes 2 and 7),
and the four unknown cells of classes 1 and 2 are estimated as 36.25, 32.75,
29.75 and 26.25 against the observed 50, 19, 16 and 40: the totals do not
identify the strong diagonal of the block.

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:igras} stores the results of {helpb tmpinvi} (stage 1; absent with
{cmd:noimpute}) and the following in {cmd:e()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(gras_converged)}}1 (failure is an error){p_end}
{synopt:{cmd:e(gras_iterations)}}number of completed GRAS sweeps (0 if the
       seed already meets the totals){p_end}
{synopt:{cmd:e(gras_seed_error)}}largest scaled gap of the seed{p_end}
{synopt:{cmd:e(gras_error)}}largest scaled gap of the balanced table{p_end}
{synopt:{cmd:e(gras_row_error)}}largest absolute row gap{p_end}
{synopt:{cmd:e(gras_col_error)}}largest absolute column gap{p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:igras}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(title)}}Imputation-Initialized Generalized RAS{p_end}
{synopt:{cmd:e(seed_cmd)}}backend of stage 1: {cmd:tmpinvl2},
       {cmd:tmpinv} or {cmd:none} (after {cmd:noimpute}){p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(X)}}balanced table{p_end}
{synopt:{cmd:e(X_seed)}}seed passed to GRAS (the fit of stage 1, or the
       supplied table after {cmd:noimpute}){p_end}
{synopt:{cmd:e(gras_info)}}the six GRAS scalars above, in that order:
       converged, iterations, seed error, row error, column error,
       error{p_end}

{p2col 5 23 26 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks the estimation sample{p_end}

{pstd}
Of the stage 1 results, {cmd:e(x)}, {cmd:e(replaced)}, {cmd:e(sweeps)},
{cmd:e(converged)}, {cmd:e(check_change)} and {cmd:e(check_residual)}
describe the solver fit; see {helpb tmpinvi}.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
The errors and notes of {helpb tmpinvi} and its backends are displayed
unchanged. The errors of the GRAS stage are listed in
{helpb igras_balance}; those specific to {cmd:igras} are:

{phang}
{bf:iGRAS requires ungrouped equality margins; no Z() or symmetric} (198){p_end}
{pmore}
Grouped totals, slack variables, {cmd:z()} and {cmd:symmetric} cannot be
balanced by GRAS.{p_end}

{phang}
{bf:noimpute does not accept blocks, i(), j(), update, preestimation() or}
{bf:postestimation()} (198){p_end}
{pmore}
Options that require the first stage, used without it.{p_end}

{phang}
{bf:noimpute requires a complete table; {it:var} has missing values} (416){p_end}
{pmore}
Pure GRAS needs every cell; a missing cell is not a zero.{p_end}

{phang}
{bf:iGRAS requires a complete fit without replaced cells} (459){p_end}
{pmore}
The first stage left missing or replaced cells; check its results.{p_end}

{phang}
{bf:get() must be a stub or one name per column} (198){p_end}
{pmore}
Give a stub or as many names as columns.{p_end}

{phang}
{bf:replay requires the backend used to estimate the seed} (198),
{bf:reduced() requires an imputed seed} (198){p_end}
{pmore}
Replay with the original backend; {cmd:reduced()} needs a reduced first
stage.{p_end}

{phang}
{bf:Warning: GRAS row/column ... misses its target}{p_end}
{pmore}
A nonzero total missed by at least its own size, accepted because the
cells of that line are large; tighten {cmd:grastolerance()}.{p_end}

{marker limitations}{...}
{title:Limitations}

{phang2}{c -} {bf:Totals, not accuracy.} A balanced table meets its totals;
it is not therefore a better estimate of the true table.{p_end}
{phang2}{c -} {bf:Ungrouped equality totals.} Inequality and grouped totals
are not supported.{p_end}
{phang2}{c -} {bf:Bounds are checked only.} Only fixed cells and an exact
zero diagonal are imposed during balancing.{p_end}
{phang2}{c -} {bf:Zeros cannot become nonzero.} A total that needs a cell
that is zero in the seed cannot be met.{p_end}
{phang2}{c -} {bf:Relative tolerance.} Small totals of large cells are met
only to the precision of the cells.{p_end}
{phang2}{c -} {bf:Slow convergence.} Nearly decomposable tables can need
many thousands of sweeps.{p_end}

{marker whatsnew}{...}
{title:What's new in version 1.0.4}

{pstd}
Version 1.0.4 changes the documentation only: the citation below points to
the entry of {cmd:igras} in RePEc. The results are those of version 1.0.2.

{title:What's new in version 1.0.2}

{p 8 10 2}
- Documentation and layout only; numerical results are unchanged.{p_end}
{p 8 10 2}
- Help files in the layout of the sibling commands, with a plain-language
account of imputation and GRAS, a worked example, runnable examples,
stored results, messages and limitations.{p_end}
{p 8 10 2}
- Sections on the relation to RAS and IPF and on applications, and an
example with an occupational mobility table.{p_end}
{p 8 10 2}
- Code wrapped at 79 columns; comments in US English.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
    Thanks for citing this software and the methods:

{p 8 8 2}
Bolotov, I. (2026). IGRAS: Stata module for Imputation-Initialized
    Generalized RAS. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s460101.html"}.

{p 8 8 2}
Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the
    GRAS method. Economic Systems Research, 25(3), 361-367. Available from
    {browse "https://doi.org/10.1080/09535314.2012.746645"}.

{p 8 8 2}
Bacharach, M. (1970). Biproportional Matrices and Input-Output Change.
    Cambridge University Press.

{p 8 8 2}
Deming, W. E., & Stephan, F. F. (1940). On a least squares adjustment of a
    sampled frequency table when the expected marginal totals are known. The
    Annals of Mathematical Statistics, 11(4), 427-444.

{p 8 8 2}
Glass, D. V. (Ed.). (1954). Social Mobility in Britain. Routledge & Kegan
    Paul.

{p 8 8 2}
Goodman, L. A. (1979). Simple models for the analysis of association in
    cross-classifications having ordered categories. Journal of the American
    Statistical Association, 74(367), 537-552.

{p 8 8 2}
Mosteller, F. (1968). Association and estimation in contingency tables.
    Journal of the American Statistical Association, 63(321), 1-28.

{p 8 8 2}
Junius, T., & Oosterhaven, J. (2003). The solution of updating or
    regionalizing a matrix with both positive and negative entries. Economic
    Systems Research, 15(1), 87-96.

{p 8 8 2}
Stone, R. (1961). Input-Output and National Accounts. Organisation for
    European Economic Co-operation.

{p 8 8 2}
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13(21), 3476. Available from
    {browse "https://doi.org/10.3390/math13213476"}.
