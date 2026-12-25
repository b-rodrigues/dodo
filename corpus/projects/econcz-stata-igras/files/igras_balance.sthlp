{smcl}
{* *! version 1.0.4  19dec2026}{...}
{viewerjumpto "Syntax" "igras_balance##syntax"}{...}
{viewerjumpto "Description" "igras_balance##description"}{...}
{viewerjumpto "Methods" "igras_balance##methods"}{...}
{viewerjumpto "Examples" "igras_balance##examples"}{...}
{viewerjumpto "Stored results" "igras_balance##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "igras_balance##warnings"}{...}
{viewerjumpto "Limitations" "igras_balance##limitations"}{...}
{viewerjumpto "What's new" "igras_balance##whatsnew"}{...}

{title:Title}
{phang}
{cmd:igras_balance} {hline 2} Generalized RAS (GRAS) for a complete
signed matrix: the matrix is rescaled to given row and column totals,
keeping its zeros and the signs of its cells

{title:Requirements}

{phang}
Stata 16 or later. No estimator is required.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:igras_balance}
{it:matname}
{ifin}{cmd:,}
{opt brow(vector)} {opt bcol(vector)}
[{it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Totals}
{synopt :{opt brow(vector)}}Row totals: a column vector (matrix) or a
        variable (required).{p_end}
{synopt :{opt bcol(vector)}}Column totals: a row vector (matrix) or a
        variable (required). Both must have the same grand total. {cmd:if}
        and {cmd:in} select observations for variable totals only.{p_end}

{syntab:Stopping}
{synopt :{opt tol:erance(#)}}Relative stopping tolerance in (0, 1);
        default {bf:1e-10}. See {it:Precision} in
        {ul:{bf:Methods}}.{p_end}
{synopt :{opt iter:ations(#)}}Maximum number of sweeps; default
        {bf:1000}.{p_end}

{syntab:Restrictions}
{synopt :{opt lower:bound(numlist)}}Lower bounds: one for all cells or one
        per cell, row by row; a dot is unbounded.{p_end}
{synopt :{opt upper:bound(numlist)}}Upper bounds, as
        {cmd:lowerbound()}. Equal finite bounds fix a cell; other bounds are
        checked on the result, never imposed or clipped.{p_end}
{synopt :{opt exact:diagonal}}Fix the diagonal at zero.{p_end}
{synoptline}

{marker description}{...}
{title:Description}

{pstd}
{cmd:igras_balance} balances the complete, finite matrix {it:matname} to
row and column totals by the generalized RAS method of Temurshoev, Miller
and Bouwmeester (2013), without fitting a model. It is the second stage of
{helpb igras} and can be used on its own, e.g. to rebalance last year's
accounts to new totals.

{pstd}
{bf:In plain terms.} Each row is stretched or shrunk until it adds up to
its total: the positive cells are multiplied by one factor and the
negative cells divided by it. Then the same is done for the columns.
Fixing the columns spoils the rows a little, so rows and columns are
repeated (one round is a {it:sweep}) until every row and column is within
the tolerance.

{pstd}
{bf:A worked example.} The matrix (4, -1, 3 \ 1, -5, -2) has row sums
(6, -6) and column sums (5, -6, 1); the new totals are (13.75, -8.5) and
(8.5, -5.25, 2).

{p 8 11 2}
1. {bf:Row pass.} Row 1 has the positive mass {it:p} = 7 and the negative
mass {it:n} = 1. The factor {it:z} solves 7{it:z} - 1/{it:z} = 13.75, i.e.
{it:z} = 2.0345, giving 8.138, -0.4915 and 6.1035. Row 2 ({it:p} = 1,
{it:n} = 7) gives {it:z} = 0.7562 and 0.7562, -6.6116 and -2.6446.{p_end}
{p 8 11 2}
2. {bf:Column pass.} The columns now add up to 8.8943, -7.1031 and 3.4589;
the column factors 0.9557, 1.353 and 0.8422 give (7.7773, -0.3633, 5.1402
\ 0.7227, -4.8867, -3.1402), whose rows add up to 12.5542 and
-7.3042.{p_end}
{p 8 11 2}
3. {bf:Repeat.} After 28 sweeps all gaps are below the default tolerance
and the result is (8, -0.25, 6 \ 0.5, -5, -4): the seed with the row
factors (4, 1) and the column factors (0.5, 1, 0.5) applied, positive cells
multiplied (4 x 0.5 x 4 = 8) and negative cells divided (-2/0.5 =
-4).{p_end}

{marker methods}{...}
{title:Methods}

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
{bf:Precision.} Both sets of totals are tested at the start (sweep 0) and
after every completed sweep, on unrounded values. A row or column is
accepted when its absolute gap is at most {cmd:tolerance()} times its scale:
the largest of 1, the absolute target and the largest absolute free cell of
that row or column (fixed cells do not count). The tolerance is therefore
relative to the size of the cells, not of the total. {bf:A small net total}
{bf:of large cells can be missed completely or have the opposite sign}, even
when the supplied matrix is returned unchanged: with cells near 1e6 and a
target near 0, the gap can reach about 1e-4 at the default 1e-10 and about 1
at 1e-6. A warning is displayed when a nonzero target is missed by at least
its own size. Check {cmd:r(row_error)} and {cmd:r(col_error)} against the
precision you need, and tighten the tolerance if necessary.

{phang2}{c -} {bf:Looser tolerances.} A value such as
{cmd:tolerance(1e-6)} needs fewer sweeps and suits tables in which such gaps
are immaterial.{p_end}
{phang2}{c -} {bf:Tighter tolerances.} Values below about 1e-14 may be
unattainable in double precision and end in error 430.{p_end}
{phang2}{c -} {bf:Slow tables.} Nearly decomposable tables (blocks joined by
a few small cells) converge slowly and may need a looser tolerance or more
{cmd:iterations()}.{p_end}
{phang2}{c -} {bf:Reported errors.} {cmd:r(error)} is the largest of the
individually scaled gaps and {cmd:r(seed_error)} the same for the supplied
matrix, before fixed values are installed. The tolerance is read at double
precision and the unrounded gap is compared with the unrounded product of
tolerance and scale, so a reported error can round to the tolerance even
when another sweep is needed.{p_end}

{pstd}
{bf:Zeros, signs, fixed cells and bounds.} A zero cell stays zero, and free
cells keep their signs. Equal finite bounds and {cmd:exactdiagonal} are
removed from the balancing and restored in the result. Other bounds are
checked on the result, never clipped.

{pstd}
{bf:Rounding safeguards.} An exactly balanced line keeps the factor one. A
sole free nonzero cell receives the residual target directly, and two
opposite cells at zero net share one scaled geometric mean. Negative targets
use the reciprocal factor so that opposite totals are treated alike. For
subnormal cells or a stalled table, successive single-cell lines may be
resolved directly; this is accepted only if every sign and both sets of
totals match exactly.

{marker examples}{...}
{title:Examples}

        * the worked example
        {cmd:. matrix A  = (4, -1, 3 \ 1, -5, -2)}
        {cmd:. matrix br = (13.75 \ -8.5)}
        {cmd:. matrix bc = (8.5, -5.25, 2)}
        {cmd:. igras_balance A, brow(br) bcol(bc)}
        {cmd:. matrix list r(X)}
        {cmd:. return list}

        * a fixed cell, an exact zero diagonal and bounds that fail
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

        * occupational mobility in Britain: father's (rows) by son's
        * (columns) status, 8 classes (Glass 1954; Goodman 1979)
        {cmd:. matrix A = (50,19,26,8,7,11,6,2 \ 16,40,34,18,11,20,8,3 \ }{...}
{cmd:12,35,65,66,35,88,23,21 \ 11,20,58,110,40,183,64,32 \ }{...}
{cmd:2,8,12,23,25,46,28,12 \ 12,28,102,162,90,554,230,177 \ }{...}
{cmd:0,6,19,40,21,158,143,71 \ 0,3,14,32,15,126,91,106)}
        {cmd:. matrix br = A*J(8,1,1)}
        {cmd:. matrix bc = J(1,8,1)*A}

        * pure GRAS (here classical RAS): standardize to uniform margins
        {cmd:. matrix ur = J(8,1,1)*(J(1,8,1)*br)/8}
        {cmd:. matrix uc = ur'}
        {cmd:. igras_balance A, brow(ur) bcol(uc)}
        {cmd:. matrix list r(X), format(%6.1f)}
        {cmd:. display (A[2,2]*A[7,7])/(A[2,7]*A[7,2])}
        {cmd:. display (r(X)[2,2]*r(X)[7,7])/(r(X)[2,7]*r(X)[7,2])}

        * precision: a small total of large cells
        {cmd:. matrix L  = (1e6, -1e6 \ 2, 3)}
        {cmd:. matrix br = (1 \ 5)}
        {cmd:. matrix bc = (1000003, -999997)}
        {cmd:. igras_balance L, brow(br) bcol(bc) tolerance(1e-4)}
        {cmd:. igras_balance L, brow(br) bcol(bc)}

{pstd}
With {cmd:tolerance(1e-4)} the gap of 1 in row 1 is within 1e-4 x 1e6, so
the matrix is accepted unchanged at sweep 0 with a warning; at the default
tolerance the total is met in two sweeps.

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:igras_balance} stores the following in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:r(converged)}}1 (failure is an error){p_end}
{synopt:{cmd:r(iterations)}}number of completed sweeps (0 if the matrix
       already meets the totals){p_end}
{synopt:{cmd:r(seed_error)}}largest scaled gap of the supplied
       matrix{p_end}
{synopt:{cmd:r(row_error)}}largest absolute row gap of the result{p_end}
{synopt:{cmd:r(col_error)}}largest absolute column gap of the
       result{p_end}
{synopt:{cmd:r(error)}}largest scaled gap of the result{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:r(X)}}balanced matrix{p_end}
{synopt:{cmd:r(info)}}the six scalars above, in that order{p_end}

{marker warnings}{...}
{title:Warnings and troubleshooting}

{phang}
{bf:GRAS requires positive iterations() and tolerance() in (0,1)} (198){p_end}
{pmore}
Invalid stopping controls.{p_end}

{phang}
{bf:GRAS: supply one target for each row and column} (503),
{bf:GRAS: use one bound or one per cell in row-major order} (503){p_end}
{pmore}
The totals or bounds do not conform to the matrix.{p_end}

{phang}
{bf:GRAS: seed and targets must be complete} (504){p_end}
{pmore}
Missing values in the matrix or the totals; a missing cell is not a zero.
Error 504 is also returned when the arithmetic leaves the range of double
precision; rescale the data.{p_end}

{phang}
{bf:GRAS: row and column grand totals disagree} (459){p_end}
{pmore}
The row and column totals must have the same sum (within the
tolerance).{p_end}

{phang}
{bf:GRAS: residual target incompatible with free-cell signs or zeros} (459){p_end}
{pmore}
A row or column cannot reach its target with the signs and zeros of the
matrix, e.g. a positive target with only negative or zero cells.{p_end}

{phang}
{bf:GRAS: lost free-cell sign or support} (459){p_end}
{pmore}
A cell lost its sign; usually a table with extreme cell ranges.{p_end}

{phang}
{bf:GRAS: balancing would violate a cell bound; no table posted} (459){p_end}
{pmore}
The balanced matrix breaks a bound that is not fixed; widen it or fix the
cells concerned. Diagonal bounds that exclude zero with
{cmd:exactdiagonal} also return 459, and lower bounds above upper bounds
198.{p_end}

{phang}
{bf:GRAS: no convergence in {it:N} sweeps at tolerance {it:T} (error {it:E})}
{bf:/ max row/column gaps ...; allow more sweeps or a looser tolerance} (430){p_end}
{pmore}
Increase {cmd:iterations()} or loosen {cmd:tolerance()}; very small
tolerances may be unattainable.{p_end}

{phang}
{bf:Warning: GRAS row/column {it:i} misses its target {it:t} by {it:g}}{p_end}
{pmore}
A nonzero total missed by at least its own size, accepted because the cells
of that line are large. The result is returned; tighten the
tolerance.{p_end}

{marker limitations}{...}
{title:Limitations}

{phang2}{c -} {bf:Bounds are checked only.} Only fixed cells and an exact
zero diagonal are imposed during balancing.{p_end}
{phang2}{c -} {bf:Zeros cannot become nonzero.} A total that needs a cell
that is zero in the matrix cannot be met.{p_end}
{phang2}{c -} {bf:Relative tolerance.} Small totals of large cells are met
only to the precision of the cells.{p_end}
{phang2}{c -} {bf:Slow convergence.} Nearly decomposable tables can need
many thousands of sweeps.{p_end}

{marker whatsnew}{...}
{title:What's new in version 1.0.4}

{pstd}
Version 1.0.4 changes the documentation only: the version number follows
that of {helpb igras}. The results are those of version 1.0.2.

{title:What's new in version 1.0.2}

{p 8 10 2}
- Documentation and layout only; numerical results are unchanged.{p_end}
{p 8 10 2}
- Help file in the layout of the sibling commands, with a plain-language
account of GRAS, a worked example, runnable examples and the list of
messages.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
    Thanks for citing this software and the method:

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

{pstd}
For incomplete tables see {helpb igras}.
