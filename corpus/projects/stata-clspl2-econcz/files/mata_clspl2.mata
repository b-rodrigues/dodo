* version 2.1.0  05dec2026

version 16.0
clear all

loc RS        real scalar
loc RV        real colvector
loc RM        real matrix
loc SS        string scalar
loc TM        transmorphic matrix
loc CC        class
loc VV        void

loc version   "version 16.0:"

mata:
mata set matastrict on

`CC' CLSPL2                                                        /* class   */
{
	public:
		`RS' rcond, tolerance, iteration_limit, slack_sign, scale, r, r_max, ///
		     rank, final, alpha, rho, residual, kappaC, kappaB, kappaA,      ///
		     rmsa, rmsa_failures, r2_partial, nrmse, nrmse_partial,          ///
		     nrmse_ttest_failures, seed, m, p, i, j, zero_diagonal, tol_v,   ///
		     kkt_error, bound_error, eq_error, n_fixed, cond_tolerance
		`SS' problem, distribution, step1, rho_source, final_status,       ///
		     solver, retry, polish, nrmse_ttest_key
		`RV' b, x_lb, x_ub, zhat, zhat0, sv_discarded, fixed, fixed_at, z, ///
		     y, rmsa_i, rmsa_dkappaC, rmsa_dkappaB, rmsa_dkappaA,          ///
		     rmsa_dnrmse, rmsa_dzhat, rmsa_dz, rmsa_dx, nrmse_ttest,       ///
		     z_lower, z_upper, y_lower, y_upper
		`RM' A, A_base, C_idx, S_idx, Z, x, x_lower, x_upper
		`TM' corr(), ttest()
		`SS' x_bounds(), inverse()
		`VV' new(), canonize(), solve()
	private:
		`RS' quiet, sub, cut_w, fl_trunc
		`RV' fl_rnd, fl_sk, p_w
		`RM' fl_Ua, fl_Va, p_A, p_U
		`RS' cond(), whole(), nrmse_(), r2_(), popsd(), allclose(),       ///
		     fnorm(), step2(), exact_step(), norm2_(), exp2_(), rtol_(),  ///
		     blocks_(), components_(), esol_(), rrow_(), rowratio_(),     ///
		     lp_(), simplex_(), polish_(), polish_en_(), ratio_test_(),   ///
		     step2_rr_(), lp_abs_(), step2_face_(), lpstd_()
		`RV' clip(), in_Z(), rnorm_(), runif_(), rlapl_(), refine_(),     ///
		     colnorm_(), dcol_(), flrow_(), lstsq_(), bvls_kkt_(),        ///
		     minr_(), en_erow_(), en_null_(), en_viol_(), en_allow_(),    ///
		     ix_(), g_(), sel_()
		`RM' pinv_(), ldexp_(), null_()
		`SS' fmt(), refit_failure()
		`VV' bvls(), refit(), warn(), svd_(), solve_blocks_(),            ///
		     warn_range_(), finish_(), move_(), bvls_lv_(), en_tcell_()
}

`VV' CLSPL2::new()                                                 /* public  */
{
	/*

		(void) new()

		class constructor: default order and values of member variables

		The class CLSPL2 stores a Convex Least Squares Programming (CLSP)
		problem in its canonical form A·z = b and the results of its two-step
		estimation. It implements the methodology of pyclsp 5.1.0 for α = 1
		(Ridge), the only case that needs no external convex solver. All rows
		of A, the constraint rows C included, are least-squares rows; only the
		bounds on x and the signs of the S slacks are enforced exactly. Every
		tolerance of a row or a variable is componentwise (in its own terms,
		with an absolute floor equal to the rounding error of the quantity
		computed), and norms and statistics are computed without overflow or
		underflow.

		Step 1 computes zhat0 = A_k⁺·b from one SVD of A·Z (A·Z·D with column
		scaling), refined once in the rows of A_k, where A_k keeps the
		singular values above the cutoff `rcond` and leaves out the exact
		zero rows. With bounds on x or signed slacks, zhat solves the bounded
		least-squares problem on A_k by an active-set BVLS method, verified by
		the KKT conditions of every variable in its own terms. If r > 1, the
		slack block Q is rebuilt from the signs of the residuals of the M
		rows and the estimate is refined.

		Step 2 (final = 1) returns the minimizer of ‖z − zhat0‖₂ subject to
		A_k·z = w* = A_k·zhat and to the bounds: the anchor zhat0 (clipped to
		the bounds) if it meets every row and bound, otherwise the solution
		of a semismooth Newton method on the dual (the counterpart of the
		CVXPY solver of pyclsp), solved in the correction from zhat and
		polished on its active set and, for a diagonal Z, to the exact
		minimizer. The result is verified as in pyclsp (every row and bound
		in its own terms, the error in the units of z and the objective
		compared with that of zhat); a failed verification falls back to zhat.

		With r = 1 (or no M rows) and a diagonal Z, the connected blocks of
		A·Z (no unknown in common) are solved apart if their scales differ by
		more than 1e6; a connected block whose rows differ in scale by more
		than 1e12 (the supported range) is reported by a note.

		corr() and ttest() provide the row-deletion correlogram of the
		constraint rows and bootstrap or Monte Carlo t-tests on the NRMSE.

		Attributes:
		----
		this.A : real matrix
		    Canonical design matrix [C, S, 0 \ M, 0, Q].

		this.A_base : real matrix
		    A without Q (the fit specification), from which every solve()
		    starts, also in the refits of corr() and ttest().

		this.C_idx : real matrix
		    Numbers of rows and columns (k, n) of the C block.

		this.S_idx : real matrix
		    First and last column of the S block in A (no S if last < first).

		this.b : real colvector
		    Right-hand side of A·z = b (b_C, then b_M).

		this.Z : real matrix
		    Symmetric idempotent matrix (projector) of the Bott–Duffin
		    inverse; the identity (Moore–Penrose) by default.

		this.rcond : real scalar
		    Relative cutoff on the singular values of A·Z that defines A_k:
		    0 (default) for sqrt(max(rows, cols)·ε) (rows: those that are
		    not exactly zero), −1 for `tolerance` or a number in (0, 1).

		this.tolerance : real scalar
		    Relative tolerance of the bounds and the KKT check of BVLS (in
		    the terms of each row and variable), of the residual signs and
		    the convergence of r > 1 and of the verification of Step 2 (each
		    row within sqrt(tolerance) of its terms plus its floor; tol_v =
		    sqrt(tolerance)·s_u for the error in the units of z).

		this.cond_tolerance : real scalar
		    Relative singular-value cutoff of the condition numbers (. for
		    1e-14), reused by the refits of corr().

		this.iteration_limit : real scalar
		    Limit of the BVLS passes (continued beyond it with Bland's rule
		    and a note) and of the iterations for r > 1.

		this.x_lb, this.x_ub : real colvector
		    Bounds on x (−maxdouble() and maxdouble() for an unbounded side).

		this.slack_sign, this.scale : real scalar
		    Whether the slacks of S are ≥ 0, and whether the columns of A·Z
		    are equilibrated in both steps.

		this.zhat0, this.zhat : real colvector
		    Unbounded and (bounded) Step 1 estimates; zhat0 is the anchor of
		    Step 2.

		this.fixed, this.fixed_at, this.n_fixed : real colvector, real scalar
		    Final working set of BVLS (the variables fixed at a bound), the
		    pass at which each was fixed (0 = free) and its size; it is not
		    the set of binding bounds.

		this.rank, this.sv_discarded : real scalar, real colvector
		    Effective rank of A·Z and the discarded singular values, padded
		    with zeros to min(m, n) − rank values (of a split model: the sum
		    of the blocks' ranks and their discarded values).

		this.z, this.x, this.y : real colvector, real matrix, real colvector
		    Final solution, its variable part (m × p if p is set, else a
		    column) and its slack part (y, then y_res).

		this.rho, this.residual : real scalar
		    ρ = ‖b − w*‖₂ on the retained system A_k (with the exact zero
		    rows of A·Z, w*_i = 0; of a split model, sqrt(Σ ρ_k² + Σ b_i²)),
		    and ‖b − A·z‖₂ on the original A.

		this.step1, this.rho_source, this.final_status, this.solver,
		this.retry, this.polish, this.tol_v, this.kkt_error, this.bound_error,
		this.eq_error : status of the last solve (polish "True" or "False"
		if Step 2 ran, "" if it is skipped; of a split model, combined over
		the blocks as in pyclsp).

		this.kappaC, this.kappaB, this.kappaA : real scalar
		    Condition numbers of C_canon, B^(r) = A·pinv(C_canon) and A^(r).

		this.rmsa, this.rmsa_i, this.rmsa_d*, this.rmsa_failures :
		    correlogram of corr() and the number of its failed refits.

		this.r2_partial, this.nrmse, this.nrmse_partial : goodness of fit
		    (NRMSE missing if sd(b) = 0).

		this.nrmse_ttest, this.nrmse_ttest_failures : real colvector, scalar
		    NRMSE sample generated by ttest() under H₀ and the number of its
		    failed refits.

		this.z_lower, this.z_upper, this.x_*, this.y_* : sensitivity bands
		    z ∓ |z|·κ(A)·‖b − A·z‖₂ / ‖b‖₂ (missing if b = 0).

		this.seed, this.distribution : Monte Carlo settings of ttest().
	*/
	// default values of member variables
	this.A                    = /* design matrix, [C|S;M|Q] */ J(0,0,.)
	this.A_base               = /* design matrix without Q  */ J(0,0,.)
	this.C_idx                = /* size  of the C block     */ J(1,2,.)
	this.S_idx                = /* columns of the S block   */ J(1,2,.)
	this.b                    = /* right-hand side          */ J(0,1,.)
	this.Z                    = /* B-D subspace matrix      */ J(0,0,.)
	this.problem              = /* fit specification        */ ""
	this.m                    =                                .
	this.p                    =                                .
	this.i                    =                                1
	this.j                    =                                1
	this.zero_diagonal        =                                0
	this.rcond                = /* cutoff (0: default)      */ 0
	this.tolerance            =                                sqrt(epsilon(1))
	this.cond_tolerance       = /* cutoff of κ (.: 1e-14)   */ .
	this.iteration_limit      = /* limit  of iterations     */ 50
	this.x_lb                 = /* lower bounds on x        */ J(0,1,.)
	this.x_ub                 = /* upper bounds on x        */ J(0,1,.)
	this.slack_sign           = /* S slacks ≥ 0             */ 0
	this.scale                = /* column scaling           */ 0
	this.r                    = /* number of iterations     */ 0
	this.r_max                = /* requested iterations     */ 1
	this.zhat                 = /* first-step estimate      */ J(0,1,.)
	this.zhat0                = /* unbounded estimate       */ J(0,1,.)
	this.rank                 = /* effective rank of A·Z    */ .
	this.sv_discarded         = /* discarded sing. values   */ J(0,1,.)
	this.fixed                = /* fixed components of z    */ J(0,1,.)
	this.fixed_at             = /* pass of fixing           */ J(0,1,.)
	this.n_fixed              =                                0
	this.final                = /* inclusion of second step */ 1
	this.alpha                = /* regularization parameter */ 1.0
	this.z                    = /* final solution           */ J(0,1,.)
	this.rho                  = /* min. residual norm       */ .
	this.residual             = /* residual norm of z       */ .
	this.step1                = /* solver statuses          */ ""
	this.rho_source           =                                ""
	this.final_status         =                                ""
	this.solver               =                                ""
	this.retry                =                                ""
	this.polish               =                                ""
	this.tol_v                =                                .
	this.kkt_error            =                                .
	this.bound_error          =                                .
	this.eq_error             =                                .
	this.x                    = /* variable component of z  */ J(0,0,.)
	this.y                    = /* slack component of z     */ J(0,1,.)
	this.kappaC               = /* spectral κ() for C_canon */ .
	this.kappaB               = /* spectral κ() for B^(r)   */ .
	this.kappaA               = /* spectral κ() for A^(r)   */ .
	this.rmsa                 = /* total RMSA               */ .
	this.rmsa_i               = /* list of row RMSA         */ J(0,1,.)
	this.rmsa_dkappaC         = /* list of Δκ(C)            */ J(0,1,.)
	this.rmsa_dkappaB         = /* list of Δκ(B)            */ J(0,1,.)
	this.rmsa_dkappaA         = /* list of Δκ(A)            */ J(0,1,.)
	this.rmsa_dnrmse          = /* list of ΔNRMSE           */ J(0,1,.)
	this.rmsa_dzhat           = /* list of Δzhat            */ J(0,1,.)
	this.rmsa_dz              = /* list of Δz               */ J(0,1,.)
	this.rmsa_dx              = /* list of Δx               */ J(0,1,.)
	this.rmsa_failures        = /* failed refits            */ 0
	this.r2_partial           = /* R^2   for the M block    */ .
	this.nrmse                = /* NRMSE for A              */ .
	this.nrmse_partial        = /* NRMSE for the M block    */ .
	this.nrmse_ttest          = /* list of NRMSE            */ J(0,1,.)
	this.nrmse_ttest_key      = /* key of nrmse_ttest       */ ""
	this.nrmse_ttest_failures = /* failed refits            */ 0
	this.z_lower              = /* lower sensitivity band   */ J(0,1,.)
	this.z_upper              = /* upper sensitivity band   */ J(0,1,.)
	this.x_lower              = /* lower sensitivity band   */ J(0,0,.)
	this.x_upper              = /* upper sensitivity band   */ J(0,0,.)
	this.y_lower              = /* lower sensitivity band   */ J(0,1,.)
	this.y_upper              = /* upper sensitivity band   */ J(0,1,.)
	this.seed                 = /* Monte Carlo              */ 123456789
	this.distribution         =                                "normal"
	this.quiet                = /* no notes (refits)        */ 0
	this.sub                  = /* a block of a split model */ 0
	this.cut_w                = /* cutoff of the whole A·Z  */ .
	this.fl_trunc             = /* floors of the Step 2 rows*/ 0
}

`VV' CLSPL2::canonize(|`SS' problem, `RM' C0, `RM' S0, `RM' M0, `RM' Q0, `RV' b,
									 `RS' m, `RS' p, `RS' i, `RS' j,
									 `RS' zero_diagonal)           /* public  */
{
	/*

		(void) canonize()

		This method assembles the canonical matrix A = [C, S, 0 \ M, 0, Q]
		from the supplied or generated blocks C, S, M and Q and sets the
		right-hand side b. solve() calls it for every new specification, and
		it stores the fit specification (A without Q, problem, m, p, i, j,
		zero_diagonal) for later solves.

		Parameters:
		----
		problem : string scalar
		    Structural template, matched by a substring of the lower-cased
		    string. One of:
		    - "ap"   or "tm" : allocation (tabular matrix) problem, AP (TM).
		    - "cmls" or "rp" : constrained-model least squares (regression
		                       problem); both C and M are required.
		    - ""     or other: general problem (C and/or M supplied).

		C, S, M : real matrix
		    Blocks of A; a missing block is a zero block of conformable size.

		Q : real matrix
		    Residual slack matrix of the M rows (r > 1); J(0,0,.) by default.

		b : real colvector
		    Right-hand side, with as many rows as A. Required. With
		    zero_diagonal, it holds the C and M rows only (the zeros of the
		    diagonal rows are appended).

		m, p : real scalar
		    Dimensions of X ∈ ℝ^{m×p}: required for "ap"; for other problems,
		    they only shape x (m·p must match the number of columns).

		i, j : real scalar, default = 1
		    Group sizes of the row and column sums in AP problems (each sum
		    covers i consecutive rows or j consecutive columns of X).

		zero_diagonal : real scalar
		    If 1, appends the rows x_kk = 0 to M (all rows are kept: a known
		    diagonal cell and its row x_kk = 0 are both least-squares rows).

		Returns
		----
		N/A, updates this.A, this.A_base, this.C_idx, this.S_idx, this.b and
		the fit specification
	*/
	`RS' M_flag, k, n_col, n_mp, ap, zd
	`RM' row_groups, col_groups, M_diag, C, S, M, Q
	C  = C0; S = S0; M = M0; Q = Q0                    // local copies: Mata
	i  = i < . ? i : 1                                 // passes by address
	j  = j < . ? j : 1
	ap = regexm(strlower(problem), "ap|tm")
	zd = zero_diagonal < . ? zero_diagonal : 0

	// (b) Ensure the right-hand side is defined and set `this.b`
	if (rows(b) == 0 | cols(b) == 0) {
		errprintf("Right-hand side vector b must be provided.\n")
		exit(198)
	}
	this.b = colshape(b, 1)

	// (A) Option 1. AP (TM) problems with an optional zero diagonal
	if (ap) {
		if (m >= . | p >= .) {
			errprintf("Both m and p must be specified.\n")
			exit(198)
		}
		m = this.whole(m, "m"); p = this.whole(p, "p")
		i = this.whole(i, "i"); j = this.whole(j, "j")
		if (mod(m, i) != 0) {
			errprintf("m = " + strofreal(m) + " must be divisible by "         +
			          "i = " + strofreal(i) + ".\n")
			exit(503)
		}
		if (mod(p, j) != 0) {
			errprintf("p = " + strofreal(p) + " must be divisible by "         +
			          "j = " + strofreal(j) + ".\n")
			exit(503)
		}
		/* the row- and column-sum rows of X (Kronecker products)          */
		row_groups = (I(trunc(m / i)) # J(1, i, 1)) # J(1, p, 1)
		col_groups =  J(1, m, 1) # (I(trunc(p / j)) # J(1, j, 1))
		if (rows(C) & cols(C)) {
			if (cols(C) != cols(row_groups)) {
				errprintf("C must have " + strofreal(cols(row_groups))         +
				          " columns.\n")
				exit(503)
			}
		}
		C = (rows(C) & cols(C) ? row_groups \ col_groups \ C
			                   : row_groups \ col_groups)
		/* append an optional identity matrix to M, keep all rows (each one   */
		/* is a least-squares row: a known cell and x_kk = 0 are both kept)   */
		if (zd) {
			M_flag = rows(M) == 0 | cols(M) == 0
			M_diag = J(min((m, p)),m * p,0)
			for (k = 1; k <= min((m, p)); k++) {
				M_diag[k, (k - 1) * p + k] = 1
			}
			/* b holds the C and M rows only; the zeros are appended here    */
			if (rows(this.b) != rows(C) + (M_flag ? 0 : rows(M))) {
				errprintf("b must have " +
				          strofreal(rows(C) + (M_flag ? 0 : rows(M))) +
				          " rows (C and M; the " + strofreal(min((m, p))) +
				          " zero-diagonal rows are appended), got " +
				          strofreal(rows(this.b)) + ".\n")
				exit(503)
			}
			M      = M_flag ? M_diag : M \ M_diag
			this.b = this.b[1::min((rows(C), rows(this.b)))]                  \
			         (M_flag ? J(min((m, p)),1,0)
			                 : (rows(this.b) > rows(C)
			                    ? this.b[|rows(C)+1\.|] : J(0,1,.))            \
			                   J(min((m, p)),1,0))
		}
	}

	// (A) Option 2. CMLS and RP problems
	if (regexm(strlower(problem), "cmls|rp")) {
		if (rows(C) == 0 | cols(C) == 0 | rows(M) == 0 | cols(M) == 0) {
			errprintf("Both C and M must be provided.\n")
			exit(198)
		}
	}

	// (A) Option 3. General problems
	if ((rows(C) == 0 | cols(C) == 0) & (rows(M) == 0 | cols(M) == 0)) {
		errprintf("At least one of C or M must be provided.\n")
		exit(198)
	}

	// (A) Convert missing blocks to conformable zero matrices
	n_col = rows(C) & cols(C) ? cols(C) : cols(M)
	C     = rows(C) & cols(C) ? C       : J(0,      n_col,0)
	M     = rows(M) & cols(M) ? M       : J(0,      n_col,0)
	S     = rows(S) & cols(S) ? S       : J(rows(C),0,    0)
	Q     = rows(Q) & cols(Q) ? Q       : J(rows(M),0,    0)
	if (rows(C) != rows(S)) {
		errprintf("C and S must have the same number of rows: "                +
		          strofreal(rows(C)) + " vs " + strofreal(rows(S)) + ".\n")
		exit(503)
	}
	if (cols(C) != cols(M)) {
		errprintf("C and M must have the same number of columns: "             +
		          strofreal(cols(C)) + " vs " + strofreal(cols(M)) + ".\n")
		exit(503)
	}
	if (rows(M) != rows(Q)) {                          // also Q without M
		errprintf("M and Q must have the same number of rows: "                +
		          strofreal(rows(M)) + " vs " + strofreal(rows(Q)) + ".\n")
		exit(503)
	}
	// (spec) m, p of other problems only shape x: m·p = number of columns
	if (! ap) {
		if (m < .) m = this.whole(m, "m")              // whole numbers ≥ 1
		if (p < .) p = this.whole(p, "p")
		n_mp = (m < . ? m : 1) * (p < . ? p : 1)
		if (mod(n_col, n_mp) != 0 | (m < . & p < . & n_mp != n_col)) {
			errprintf("m = " + (m < . ? strofreal(m) : "None") + " and p = "   +
			          (p < . ? strofreal(p) : "None") + " do not match the "   +
			          strofreal(n_col) + " columns of C and M (x is m × p).\n")
			exit(503)
		}
	}

	// (A) Pad C and Q with zeros and set `this.A`, `C_idx` and `S_idx`
	this.A     = C,S,J(rows(C),cols(Q),0) \ M,J(rows(M),cols(S),0),Q
	if (rows(this.A) != rows(this.b)) {                // checked here, also if
		errprintf("The matrix A and vector b must have the same number of "    +
		          "rows: A has " + strofreal(rows(this.A)) + ", but b has "    +
		          strofreal(rows(this.b)) + ".\n")     // called directly
		exit(503)
	}
	if (hasmissing(this.A) | hasmissing(this.b)) {
		errprintf("C, S, M, Q and b must be finite (no NaN or inf).\n")
		exit(504)
	}
	this.C_idx = rows(C), cols(C)
	this.S_idx = cols(C) + 1, cols(C) + cols(S)

	// (A_base), (spec) Store the specification for later solves
	this.A_base        = this.A
	this.problem       = problem
	this.m             = m
	this.p             = p
	this.i             = i
	this.j             = j
	this.zero_diagonal = zd
}

`VV' CLSPL2::solve(|`SS' problem, `RM' C, `RM' S, `RM' M, `RV' b,
								  `RS' m, `RS' p, `RS' i, `RS' j,
								  `RS' zero_diagonal,     `RS' r, `RM' Z,
								  `RS' rcond,             `RS' tolerance,
								  `RS' iteration_limit,
								  `RS' final,
								  `RS' cond_tolerance,
								  `RV' lb,                `RV' ub,
								  `RS' slack_sign,        `RS' scale)
								                                   /* public  */
{
	/*

		(void) solve()

		This method estimates the CLSP problem at α = 1 (Step 1, then Step 2
		if final = 1) and computes the condition numbers, the goodness of fit
		and the sensitivity bands. With r = 1 (or without M rows) and a
		diagonal Z, the connected blocks of A·Z are solved apart if their
		scales differ by more than 1e6 (solve_blocks_()).

		Parameters:
		----
		problem, C, S, M, b, m, p, i, j, zero_diagonal :
		    The fit specification (see canonize()). If C, M and (m, p) are all
		    missing, the stored A is reused (with a new b, if given).

		r : real scalar, default = 1
		    Number of refinement iterations (r > 1 rebuilds the slack block Q
		    from the signs of the residuals of the M rows).

		Z : real matrix
		    Symmetric idempotent matrix (J(0,0,.): the stored or the identity).

		rcond : real scalar
		    Relative singular-value cutoff of A_k: 0 for sqrt(max(rows, cols)·ε)
		    (default), −1 for `tolerance` or a number in (0, 1); . keeps the
		    stored value.

		tolerance, iteration_limit, final : real scalar
		    Tolerance (> 0), limit of the BVLS passes and of r (whole ≥ 1) and
		    inclusion of Step 2 (0 or 1); . keeps the stored value.

		cond_tolerance : real scalar
		    Singular-value cutoff of the condition numbers (. for 1e-14).

		lb, ub : real colvector
		    Bounds on x, of length 1 or one per element of x (a column shared
		    by C and M; . for an unbounded side); J(0,1,.) for no bounds. The
		    slacks are restricted by slack_sign only.

		slack_sign, scale : real scalar
		    Signed slacks of S (≥ 0) and column scaling (0 or 1); . keeps the
		    stored value.

		Returns
		----
		N/A, updates the estimates, the status and the diagnostics
	*/
	`RS' k, n_x, n_col, n_iter, nrmse_prev, Z_delta, bounded, Z_diag, cut,
	     s_u, s_d, f_hat, f_tol, tol_a, e_b, e_s, f_fin, ok, i_s, n_lb,
	     n_ub, r_mx, n_blk, eps, eps_r, a_in, kept, pol, r_f, pass, p_1,
	     p_2, f_1
	`RV' lb_z, ub_z, d, lb_u, ub_u, sv, keep, u0, u_hat, e, w, u_c, z_fin,
	     d_u, free, lbv, ubv, br, bc, rin, b_r, ik, s_k, t_row, sig, i_lo,
	     i_hi, r_lo, r_hi, f_lh, f_lo, f_hi, v_min, v_max, i_fix, v_fix,
	     d_a, s_try, t_v, lb_y, ub_y, y, z_p, hv, z_1
	`RM' AZ, AZd, U, Vt, U_k, V_k, A_k, Q, M_blk, A_r, noise, A_abs, a_sg,
	     a_big, pos, v_lo, v_hi, M_lo, M_hi, v_all, A_dd
	`SS' reason, s_fin, r_1, s_1
	`TM' fix, fat

	// (rmsa), (nrmse_ttest) Reset previous diagnostics
	this.rmsa         = .; this.rmsa_i       = J(0,1,.)
	this.rmsa_dkappaC = J(0,1,.); this.rmsa_dkappaB = J(0,1,.)
	this.rmsa_dkappaA = J(0,1,.); this.rmsa_dnrmse  = J(0,1,.)
	this.rmsa_dzhat   = J(0,1,.); this.rmsa_dz      = J(0,1,.)
	this.rmsa_dx      = J(0,1,.); this.nrmse_ttest  = J(0,1,.)
	this.nrmse_ttest_key = ""
	this.rmsa_failures   = 0; this.nrmse_ttest_failures = 0

	// (controls) Scalar options, validated before any use
	if (final         < . & final         != 0 & final         != 1) {
		errprintf("final must be None, True or False.\n")
		exit(198)
	}
	if (slack_sign    < . & slack_sign    != 0 & slack_sign    != 1) {
		errprintf("slack_sign must be None, True or False.\n")
		exit(198)
	}
	if (scale         < . & scale         != 0 & scale         != 1) {
		errprintf("scale must be None, True or False.\n")
		exit(198)
	}
	if (cond_tolerance < . & (cond_tolerance < 0 | cond_tolerance >= 1)) {
		errprintf("cond_tolerance must be None or a finite number in "         +
		          "[0, 1).\n")
		exit(198)
	}
	// kept for the refits of corr() (.: the internal cutoff)
	this.cond_tolerance = cond_tolerance

	// (A), (b) Construct a conformable canonical form for the CLSP estimator
	if ((rows(C) & cols(C)) | (rows(M) & cols(M)) | (m < . & p < .)) {
		this.canonize(problem, C, S, M, J(0,0,.), b, m, p, i, j,
		              zero_diagonal)
	} else if (rows(this.A_base) == 0 & cols(this.A_base) == 0) {
		errprintf("At least one of C, M, m, or p must be provided.\n")
		exit(198)
	} else if (rows(b) & cols(b)) {                    // stored A, new b
		if (rows(this.A_base) != rows(colshape(b, 1))) {
			errprintf("The matrix A and vector b must have the same number "   +
			          "of rows: A has " + strofreal(rows(this.A_base))         +
			          ", but b has " + strofreal(rows(colshape(b, 1))) + ".\n")
			exit(503)
		}
		this.b = colshape(b, 1)
	}
	this.A = this.A_base                               // A without Q
	if (rows(this.A) != rows(this.b)) {
		errprintf("The matrix A and vector b must have the same number of "    +
		          "rows: A has " + strofreal(rows(this.A)) + ", but b has "    +
		          strofreal(rows(this.b)) + ".\n")
		exit(503)
	}
	k     = this.C_idx[1]                              // rows    of C
	n_x   = this.C_idx[2]                              // columns of C

	// (zhat) (Iterated if r > 1) first-step estimate
	r     = r < . ? r : 1
	if (r < 1 | r != trunc(r)) {
		errprintf("Number of refinement iterations r must be ≥ 1.\n")
		exit(198)
	}
	n_col = cols(this.A)
	     if (rows(Z) & cols(Z))   this.Z = Z
	else if (rows(this.Z) == 0)   this.Z = I(n_col)
	else                          this.Z = this.Z[1::min((n_col,rows(this.Z))),
	                                              1..min((n_col,cols(this.Z)))]
	if (hasmissing(this.A) | hasmissing(this.b) | hasmissing(this.Z)) {
		errprintf("C, S, M, b and Z must be finite (no NaN or inf).\n")
		exit(504)
	}
	if (rcond < .) {
		if (! (rcond == 0 | rcond == -1 | (rcond > 0 & rcond < 1))) {
			errprintf("rcond must be 0 (default cutoff), -1 (tolerance) or "   +
			          "a finite number in (0, 1).\n")
			exit(198)
		}
		this.rcond = rcond
	}
	if (tolerance < .) {
		if (tolerance <= 0) {
			errprintf("tolerance must be a finite positive number.\n")
			exit(198)
		}
		this.tolerance = tolerance
	}
	if (iteration_limit < .) {
		if (iteration_limit < 1 | iteration_limit != trunc(iteration_limit)) {
			errprintf("iteration_limit must be a positive whole number.\n")
			exit(198)
		}
		this.iteration_limit = iteration_limit
	}
	if (slack_sign < .)  this.slack_sign = slack_sign
	if (scale      < .)  this.scale      = scale
	if (rows(this.Z) != cols(this.Z) | rows(this.Z) != n_col) {
		errprintf("Matrix Z must be symmetric, idempotent and match the "      +
		          "number of columns in A: expected ("                         +
		          strofreal(n_col) + ", " + strofreal(n_col) + "), got ("      +
		          strofreal(rows(this.Z)) + ", "                               +
		          strofreal(cols(this.Z)) + ").\n")
		exit(503)
	}
	/* the test is absolute (rtol = 0), since the entries of a projector are
	   at most 1 in absolute value; rtol = 1e-5 accepted e.g. Z = 0.999995
	   with tolerance(1e-12)                                                 */
	if (! this.allclose(this.Z, this.Z',          this.tolerance, 0)       |
	    ! this.allclose(this.Z * this.Z, this.Z,  this.tolerance, 0)) {
		errprintf("Matrix Z must be symmetric, idempotent and match the "      +
		          "number of columns in A: Z is (" + strofreal(n_col) + ", "   +
		          strofreal(n_col) + ") but not symmetric and idempotent "     +
		          "(within tolerance).\n")
		exit(503)
	}
	// (x_lb), (x_ub) Bounds on x and, if signed, on the S-block slacks
	lbv = rows(lb) & cols(lb) ? colshape(lb, 1) : J(1,1,.)  // local copies
	ubv = rows(ub) & cols(ub) ? colshape(ub, 1) : J(1,1,.)
	if (! ((rows(lbv) == 1 | rows(lbv) == n_x)                             &
	       (rows(ubv) == 1 | rows(ubv) == n_x))) {
		errprintf("bounds must be None, a (lo, hi) pair, or a sequence of "    +
		          strofreal(n_x) + " (or 1) (lo, hi) pairs with lo ≤ hi.\n")
		exit(503)
	}
	this.x_lb = rows(lbv) == 1 ? J(n_x,1,lbv) : lbv
	this.x_ub = rows(ubv) == 1 ? J(n_x,1,ubv) : ubv
	n_lb = rows(this.x_lb); n_ub = rows(this.x_ub)
	for (i_s = 1; i_s <= n_lb; i_s++) {                // . or -maxdouble(): no
		if (this.x_lb[i_s] >= . | this.x_lb[i_s] <= -maxdouble())
			this.x_lb[i_s] = -maxdouble()              // lower bound
	}
	for (i_s = 1; i_s <= n_ub; i_s++) {
		if (this.x_ub[i_s] >= . | this.x_ub[i_s] >=  maxdouble())
			this.x_ub[i_s] =  maxdouble()
	}
	if (any(this.x_lb :> this.x_ub)) {
		errprintf("bounds must be None, a (lo, hi) pair, or a sequence of "    +
		          strofreal(n_x) + " (or 1) (lo, hi) pairs with lo ≤ hi.\n")
		exit(503)
	}
	lb_z = J(n_col,1,-maxdouble())                     // bounds on z
	ub_z = J(n_col,1, maxdouble())
	if (n_x) {
		lb_z[1::n_x] = this.x_lb
		ub_z[1::n_x] = this.x_ub
	}
	if (this.slack_sign & this.S_idx[2] >= this.S_idx[1])
		lb_z[this.S_idx[1]::this.S_idx[2]] = J(this.S_idx[2]-this.S_idx[1]+1,
		                                       1, 0)
	bounded = any(lb_z :> -maxdouble()) | any(ub_z :< maxdouble())
	Z_diag  = this.allclose(this.Z, diag(diagonal(this.Z)), this.tolerance)
	if (bounded & ! Z_diag) {
		errprintf("bounds require a diagonal (0/1) Z.\n")
		exit(198)
	}
	if (bounded & any((diagonal(this.Z) :< 0.5)                           :&
	                  ((lb_z :> 0) :| (ub_z :< 0)))) {
		errprintf("bounds conflict with Z: a coordinate excluded by Z "     +
		          "(Z_jj = 0) is 0, but its bounds exclude 0.\n")
		exit(198)
	}
	if (this.scale & ! Z_diag) {
		errprintf("scale requires a diagonal (0/1) Z.\n")
		exit(198)
	}

	// (zhat) Bounded least squares on A_k, iterated if r > 1
	this.r_max = r
	r_mx       = rows(this.A) > k ? r : 1
	if (final < .) this.final = final
	this.alpha = 1                                     // Ridge (ℓ₂)
	// (blocks) the connected blocks of A·Z (its exact nonzeros), if their
	// scales differ by more than 1e6, are solved apart, Step 1 and Step 2
	// each at the scales of its own rows and unknowns (r = 1, a diagonal Z;
	// see blocks_()), with the cutoff rcond·σ_max of the whole A·Z·D (of
	// its rows that are not exactly zero): in one solve, the rounding of a
	// block of 1e15 reached the rows of a block of 1 (x = 0 for x = 1 in
	// x = 1, y = 1e15, 0 ≤ x ≤ 2, "optimal")
	if (! this.sub & r_mx == 1) {
		n_blk = this.blocks_(this.A, this.Z, this.b, lb_z, ub_z, br, bc)
		if (n_blk) {
			AZd = this.A * this.Z
			AZd = AZd :* this.dcol_(AZd)'
			AZd = AZd[this.ix_(rowsum(AZd :!= 0) :> 0), .]
			cut = this.rtol_(AZd) * max((svdsv(AZd) \ 0))
			this.solve_blocks_(n_blk, br, bc, lb_z, ub_z, cut)
			this.finish_()
			return
		}
	}
	for (n_iter = 1; n_iter <= r_mx; n_iter++) {
		// save NRMSE from the previous step, construct Q and Z
		if (n_iter > 1) {
			nrmse_prev = this.nrmse_(this.b - this.A * this.zhat, this.b)
			M_blk      = this.A[|k+1,1\.,n_x|]
			e          = this.b[|k+1\.|] - M_blk * this.zhat[1::n_x]
			// e_M = b_M − M·x; rounding noise, relative to the terms of
			// each row (2.0.1: to max(‖b‖₂, ‖M·x‖₂), which zeroed the
			// misfit of a small row next to large ones), is 0
			e          = e :* (abs(e) :> this.tolerance                        *
			             (abs(this.b[|k+1\.|]) + abs(M_blk)                   *
			              abs(this.zhat[1::n_x])))
			Q          = diag(-sign(e))
			this.A     = this.A_base[., 1..this.S_idx[2]],
			             (J(k, cols(Q), 0) \ Q)
			Z_delta    = cols(this.A) - rows(this.Z)
			if (Z_delta > 0) {                         // augment Z by I
				this.Z = this.Z, J(rows(this.Z),Z_delta,0)                     \
				         J(Z_delta,cols(this.Z),0), I(Z_delta)
				lb_z   = lb_z \ J(Z_delta,1,-maxdouble())
				ub_z   = ub_z \ J(Z_delta,1, maxdouble())
			}
		}
		// (optional) column scaling D = diag(d), u = D⁻¹·z
		AZ   = this.A * this.Z
		d    = this.dcol_(AZ)
		lb_u = lb_z; ub_u = ub_z                       // bounds on u
		for (i_s = 1; i_s <= rows(d); i_s++) {
			if (lb_z[i_s] > -maxdouble()) lb_u[i_s] = lb_z[i_s] / d[i_s]
			if (ub_z[i_s] <  maxdouble()) ub_u[i_s] = ub_z[i_s] / d[i_s]
		}
		// the exact zero rows of A·Z·D are left out of A_k (rin: the rows
		// kept): one with b_i = 0 changes nothing, one with b_i ≠ 0 only
		// adds b_i² to rho² (and residual²), and either made the rows of
		// A_k dependent
		AZd  = AZ :* d'
		rin  = rows(AZd) ? rowsum(AZd :!= 0) :> 0 : J(0,1,0)
		A_r  = AZd[this.ix_(rin), .]
		b_r  = this.sel_(this.b, rin)
		// A_k: A·Z·D with the singular values below the cutoff set to zero
		if (rows(A_r) & cols(A_r)) {
			this.svd_(A_r, U, sv, Vt)
			if (hasmissing(sv)) {
				errprintf("Pseudoinverse estimate zhat failed: SVD did not "   +
				          "converge.\n")
				exit(504)
			}
		} else {
			U = J(rows(A_r),0,0); sv = J(0,1,0); Vt = J(0,cols(A_r),0)
		}
		// the cutoff rcond·σ_max, the default rcond counting the rows kept,
		// or that of the whole model (a block, see solve_blocks_())
		cut  = this.cut_w < . ? this.cut_w : this.rtol_(A_r) * max((sv \ 0))
		keep = sv :> cut
		ik   = this.ix_(keep)
		U_k  = U[., ik]
		s_k  = this.g_(sv, ik)
		V_k  = Vt[ik, .]'
		// (A·Z·D less its discarded part, U_d·S_d·V_dᵀ: rebuilt from the
		// kept part, U_k·S_k·V_kᵀ, A_k carried the rounding of the largest
		// terms into every entry, e.g. 1e-15 next to a known cell of 8.44
		// in a table with totals of 3.9e8, which Step 1 then met only to
		// 6.8e-7). An entry that the subtraction cancels to its rounding,
		// 10·eps·max(|a_ij|, (|U_d|·S_d·|V_d|ᵀ)_ij), is 0, as in U_k·S_k·V_kᵀ:
		// a row (0.2, −0.1, −0.1) less a discarded singular value 0.245
		// left 1e-17, which no floor covers (the anchor was refused)
		ik   = this.ix_(! keep)
		A_k  = A_r
		if (any(! keep)) {
			A_dd = (abs(U[., ik]) :* this.g_(sv, ik)') * abs(Vt[ik, .])
			A_dd = A_dd + (abs(A_r) - A_dd) :* (abs(A_r) :> A_dd)  // max
			A_k  = A_r - (U[., ik] :* this.g_(sv, ik)') * Vt[ik, .]
			A_k  = A_k :* (abs(A_k) :> 10 * epsilon(1) * A_dd)
		}
		ik   = this.ix_(keep)
		this.rank         = sum(keep)
		// (with the zero singular values of the zero rows, min(m, n))
		this.sv_discarded = this.sel_(sv, ! keep)                             \
		                    J(min((rows(AZd), cols(AZd))) - rows(sv), 1, 0)
		// the minimum-norm least-squares estimate, refined once in the rows
		// of A_k (refine_()): an SVD mixes them, so that rows of 23 next to
		// one of 8.2e15 were met only to eps·8.2e15; the correction lies in
		// the row space, so that u0 stays minimum-norm
		u0         = this.in_Z(this.Z, this.refine_(A_k, b_r, U_k', s_k, V_k))
		this.zhat0 = d :* u0
		// bounded least squares on A_k (BVLS), with the tolerances of each
		// component in the scale of its own rows (see bvls(); 2.0.1:
		// tolerance·max|b| / max|A·Z| and one KKT tolerance for all)
		if (bounded) {
			free  = diagonal(this.Z) :> 0.5
			noise = any(! keep) ? (abs(U_k) :* s_k') * abs(V_k') : J(0,0,.)
			this.bvls(A_k, b_r, lb_u, ub_u, free, this.tolerance,
			          this.iteration_limit, U_k, noise, u_hat, fix, fat,
			          this.step1, this.kkt_error)
		} else {
			u_hat = u0
			fix   = J(cols(this.A),1,0)
			fat   = J(cols(this.A),1,0)
			this.step1     = "converged"
			this.kkt_error = max((abs(A_k' * (A_k * u_hat - b_r)) \ 0))
		}
		this.zhat  = this.clip(this.in_Z(this.Z, d :* u_hat), lb_z, ub_z)
		this.nrmse = this.nrmse_(this.b - this.A * this.zhat, this.b)
		// break on convergence (NRMSE missing in both steps if sd(b) = 0)
		this.r     = n_iter
		if (n_iter > 1) {
			if (this.nrmse == nrmse_prev                                       |
			    abs(this.nrmse - nrmse_prev) < this.tolerance                  |
			    n_iter > this.iteration_limit) break
		}
	}
	this.fixed    = fix
	this.fixed_at = fat
	this.n_fixed  = sum(fix)
	if (hasmissing(this.zhat)) {
		this.zhat = J(cols(this.A),1,.)
		errprintf("Pseudoinverse estimate zhat failed.\n")
		exit(504)
	}
	// (range) a connected block whose rows differ in scale by more than
	// 1e12: its small rows are met only to the rounding of its large ones
	this.warn_range_(A_r, u_hat, b_r)

	// (z) Final solution (if available), or set this.z = this.zhat
	w          = J(rows(A_k),1,0)
	if (this.final) {
		// (bounded) least-squares fitted vector (w) and its residual (rho),
		// also of the zero rows left out of A_k (b_i, with w*_i = 0)
		w               = A_k * u_hat                  // A_k·u0 if unbounded
		this.rho_source = bounded ? "bvls" : "pinv"
		this.rho        = this.norm2_((b_r - w) \ this.sel_(this.b, ! rin))
		// scale of the unknowns u: ‖u_hat‖_∞ (else ‖u0‖_∞, else 1), of the
		// normwise checks; the size of the correction s_d = min(‖u_hat −
		// u0‖_∞, s_u), in which the program is solved (y = (u − u_hat)/s_d)
		s_u    = max((abs(u_hat) \ 0))
		if (! (s_u > 0 & s_u < .)) s_u = max((abs(u0) \ 0))
		if (! (s_u > 0 & s_u < .)) s_u = 1
		s_d    = min((max((abs(u_hat - u0) \ 0)), s_u))
		if (! (s_d > 0 & s_d < .)) s_d = s_u
		// objective of zhat, which is feasible: z must not be worse
		d_u    = this.clip(u_hat, lb_u, ub_u) - u0
		f_hat  = d_u' * d_u
		f_tol  = sqrt(this.tolerance)                                          *
		         max((f_hat, this.tolerance * (s_u + s_u^2)))
		// every tolerance of a row or an unknown below is componentwise: in
		// the row's own terms or the unknown's own size, with a floor equal
		// to the rounding error of the quantity computed (2.0.1: in the
		// scale f of the largest rows or s_u of the largest unknowns, which
		// hid a small row or unknown next to large ones); t_row, the terms
		// of each row at u_hat, and σ_j, the size of each unknown in its
		// largest row, (|A_k|·|u_hat| + |w*|)_i / |a_ij| over the
		// coefficients above sqrt(eps) of the largest of their column (0
		// in no row): u_hat, a least-squares solution, is rounded at about
		// eps·σ_j
		eps    = epsilon(1)
		eps_r  = 30 * eps
		A_abs  = abs(A_k)
		t_row  = A_abs * abs(u_hat) + abs(w)
		sig    = J(cols(A_k),1,0)
		if (rows(A_k) & cols(A_k)) {
			a_sg = A_abs :> sqrt(eps) * colmax(A_abs)
			sig  = colmax((a_sg :* t_row) :/ (A_abs + ! a_sg))'
		}
		// absolute floor of each row (flrow_()): the rounding of its
		// unknowns, 10·eps·(|A_k|·σ)_i, and the noise of a truncated A_k,
		// 30·eps·(|U_k|·S_k·|V_k|ᵀ·|u|)_i
		this.fl_rnd   = 10 * eps * (A_abs * sig)
		this.fl_trunc = any(! keep)
		this.fl_Ua    = abs(U_k)
		this.fl_sk    = s_k
		this.fl_Va    = abs(V_k)
		this.p_A      = A_k
		this.p_U      = U_k
		this.p_w      = w
		// the normwise checks, which can only reject a point: tol_v of the
		// error in the units of u, ‖A_k⁺·(A_k·u − w*)‖₂ (esol_()), reported
		// in tol_v; tol_a, the same for the anchor
		this.tol_v = sqrt(this.tolerance) * s_u
		tol_a  = this.tolerance       * s_u
		// variables held at a bound by their row: if w*_i is, within f_lh,
		// the smallest (largest) value of row i over the bounds, each
		// variable of the row lies at the bound that attains it, and a
		// solver value within its tolerance (t_v) of that bound is set
		// there (i_fix, v_fix); coefficients below sqrt(eps) of the row's
		// largest count as 0 (the rounding noise of A_k = U_k·S_k·V_kᵀ)
		i_fix  = J(0,1,.)
		v_fix  = J(0,1,.)
		if (rows(A_k) & cols(A_k)) {
			a_big = A_abs :> sqrt(eps) * rowmax(A_abs)
			pos   = A_k :> 0
			v_lo  = pos :* lb_u' + (! pos) :* ub_u'    // attains the minimum
			v_hi  = pos :* ub_u' + (! pos) :* lb_u'    // the maximum
			i_lo  = rowsum(a_big :& ((v_lo :<= -maxdouble())                  :|
			                         (v_lo :>=  maxdouble()))) :== 0
			i_hi  = rowsum(a_big :& ((v_hi :<= -maxdouble())                  :|
			                         (v_hi :>=  maxdouble()))) :== 0
			r_lo  = rowsum(a_big :* A_k :* (v_lo :* (abs(v_lo) :< maxdouble())))
			r_hi  = rowsum(a_big :* A_k :* (v_hi :* (abs(v_hi) :< maxdouble())))
			// f_lh: the rounding of the row's own terms, plus its part of w*
			// on the coefficients that count as 0, plus its floor
			f_lh  = eps_r * t_row + rowsum((! a_big) :* A_abs :* abs(u_hat)')  +
			        this.flrow_(u_hat)
			f_lo  = i_lo :& (w - r_lo :<= f_lh)
			f_hi  = i_hi :& (r_hi - w :<= f_lh) :& ! f_lo
			M_lo  = a_big :& f_lo
			M_hi  = a_big :& f_hi
			v_all = (M_lo :* v_lo + M_hi :* v_hi) :/ (M_lo :| M_hi)
			v_min = colmin(v_all)'
			v_max = colmax(v_all)'
			i_fix = this.ix_((v_min :< .) :& (v_min :== v_max))
			v_fix = this.g_(v_min, i_fix)
		}
		// the clipped anchor and its distance to the bounds, within the
		// tolerance of its own size plus the rounding of u0 = A_k⁺·b,
		// 30·eps·(|V_k|·S_k⁻¹·|U_k|ᵀ·|b|)_j (2.0.1: tolerance·s_u)
		u_c    = this.clip(u0, lb_u, ub_u)
		d_a    = rowmax((lb_u - u0, u0 - ub_u, J(rows(u0),1,0)))
		a_in   = all(d_a :<= this.tolerance * abs(u0) +
		             eps_r * (this.fl_Va * ((this.fl_Ua' * abs(b_r)) :/ s_k)))
		if (! rows(u0)) a_in = 1
		reason = ""
		kept   = 0
		pol    = 0
		s_fin  = ""
		this.retry  = ""
		Z_diag = ! any(this.Z - diag(diagonal(this.Z)))
		// the anchor, without a solver: every row within tolerance + 30·eps
		// of its own terms plus its floor (2.0.1: ‖A_k·u0 − w*‖₂ ≤
		// tolerance·f, in the scale of the largest rows)
		if (a_in & this.esol_(u_c) <= tol_a                                    &
		    this.rrow_(u_c, this.tolerance + eps_r) <= 1) {
			z_fin       = u_c
			s_fin       = "optimal"
			kept        = 1
			this.solver = "none (anchor feasible)"
		} else if (rows(A_k) == 0 | cols(A_k) == 0) {
			// no rows or no columns: the objective is separable, and the
			// clipped anchor is the exact minimizer
			z_fin       = u_c
			s_fin       = "optimal"
			kept        = 1
			this.solver = "none (no equality rows)"
		} else {
			// the exact minimizer by the dual semismooth Newton method, in
			// the correction y = (u − u_hat)/s_d from the bounded Step 1 fit
			// u_hat, which meets every row: the rows become V_kᵀ·y = 0, and
			// the errors scale with the correction, not with the largest
			// unknown or row; the bounds are not scaled (as for OSQP), so
			// that the tolerance of each unknown is sqrt(tolerance) times
			// max(|u_hat_j|, s_d) (t_v)
			this.solver = "dual Newton (Mata)"
			s_try  = rowmax((abs(u_hat), J(rows(u_hat),1,s_d)))
			t_v    = sqrt(this.tolerance) * s_try
			// the program is solved twice: with the exact bounds and with
			// each bound relaxed by 1e-10·max(|u_hat_j|, s_d), the accuracy
			// that pyclsp asks of its solvers (OSQP eps_abs = eps_rel =
			// 1e-10, in units of the correction s_d) times the size of the
			// variable, since they return points that cross a bound within
			// it (not for lb = ub or the variables held at a bound by their
			// row): where a bound blocks a direction only by rounding (x₅ at
			// its bound 0.9 moved by 3.2e-11 along the near-null direction
			// of two columns equal up to 1e-11), the exact minimizer is zhat
			// (objective 0.557), the relaxed one that of pyclsp (0.0936).
			// The relaxed point is kept only if it crosses no bound by more
			// than sqrt(eps) times its move s_d·‖y‖∞ (a direction whose
			// component on a bound is below the resolution of a computed
			// null direction), if, clipped to the bounds and verified and
			// polished as the other, its objective is lower by more than
			// f_tol, or if the exact one fails. The floor s_d: a variable at
			// a bound of 0 has no size of its own (with 1e-10·|u_hat_j|,
			// x₂ = 0 blocked a move of 0.57 along (1, −2e-12, −1), crossing
			// by 1.1e-12: objective 0.322 instead of 2.8e-5 in pyclsp and
			// rclsp); the ratio test: the relaxed points of bounds that do
			// bind crossed them by 2.4e-7 to 1.1e-6 of their move, and moved
			// cells by up to 2e-4 next to a slack of 1.8e5 (those of rounding
			// by 1.9e-12 to 1e-10). A relaxation by tolerance·|u_hat_j|
			// (1.5e-8) crossed a bound that pyclsp keeps (a direction with a
			// component of 3e-6 on a variable at its bound: objective 0.679
			// instead of the exact 0.686 of zhat)
			hv     = J(rows(u_hat),1,0)                // (held by their row)
			for (i_s = 1; i_s <= rows(i_fix); i_s++) hv[i_fix[i_s]] = 1
			r_1    = "-"
			p_2    = 0
			for (pass = 1; pass <= 2; pass++) {
				reason = ""
				pol    = 0
				z_fin  = u_hat
				lb_y   = J(rows(u_hat),1,-maxdouble())     // (an unbounded side
				ub_y   = J(rows(u_hat),1, maxdouble())     // or one beyond the
				for (i_s = 1; i_s <= rows(u_hat); i_s++) { // range of y)
					e_b = (lb_u[i_s] - u_hat[i_s]) / s_d
					if (lb_u[i_s] > -maxdouble() & e_b > -maxdouble())
						lb_y[i_s] = e_b
					e_b = (ub_u[i_s] - u_hat[i_s]) / s_d
					if (ub_u[i_s] <  maxdouble() & e_b <  maxdouble())
						ub_y[i_s] = e_b
				}
				for (i_s = 1; pass == 2 & i_s <= rows(u_hat); i_s++) {
					if (lb_u[i_s] >= ub_u[i_s] | hv[i_s]) continue
					e_b = 1e-10 * max((abs(u_hat[i_s]), s_d)) / s_d
					if (lb_y[i_s] > -maxdouble()) lb_y[i_s] = lb_y[i_s] - e_b
					if (ub_y[i_s] <  maxdouble()) ub_y[i_s] = ub_y[i_s] + e_b
				}
				ok     = this.step2(V_k', (u0 - u_hat) / s_d, lb_y, ub_y, u_hat,
				                    s_d, y, reason, s_fin)
				if (pass == 2 & ok & r_1 == "") {      // worth a full check?
					z_fin = u_hat + s_d * y            // (largest crossing)
					e_b   = max(rowmax((lb_u - z_fin, z_fin - ub_u,
					                    J(rows(z_fin),1,0))) \ 0)
					if (e_b > sqrt(epsilon(1)) * s_d * max(abs(y) \ 0)) break
					z_fin = this.in_Z(this.Z, this.clip(z_fin, lb_u, ub_u))
					if (! (sum((z_fin - u0):^2) < f_1 - f_tol)) break
				}
				if (ok) {
					z_fin  = u_hat + s_d * y               // u = u_hat + s_d·y
					for (i_s = 1; i_s <= rows(i_fix); i_s++) {
						if (abs(z_fin[i_fix[i_s]] - v_fix[i_s]) <=
						    t_v[i_fix[i_s]]) z_fin[i_fix[i_s]] = v_fix[i_s]
					}
					// largest ratio of a bound's crossing to its tolerance
					e_b    = max(rowmax((lb_u - z_fin, z_fin - ub_u,
					                     J(rows(z_fin),1,0))) :/ t_v)
					z_fin  = this.in_Z(this.Z, this.clip(z_fin, lb_u, ub_u))
					if (e_b > 1)
						reason = "verification failed: a bound is crossed by " +
						         this.fmt(e_b) + " times its tolerance"
					e_s    = this.esol_(z_fin)             // in units of u
					if (reason == "" & e_s > this.tol_v)
						reason = "verification failed: "                       +
						         "‖A_k⁺·(A_k·z - w*)‖₂ = "                     +
						         this.fmt(e_s) + " > tol_v = "                 +
						         this.fmt(this.tol_v)
					f_fin  = sum((z_fin - u0):^2)         // not worse than zhat
					if (reason == "" & f_fin > f_hat + f_tol)
						reason = "objective "                                  +
						         strtrim(strofreal(f_fin, "%12.6g"))           +
						         " exceeds that of zhat, "                     +
						         strtrim(strofreal(f_hat, "%12.6g"))
				}
				if (reason == "") {
					// polish on the active set, every row within its own terms
					// (plus its floor); the tolerances of each unknown in its
					// own size (s_try)
					pol = this.polish_(A_k, U_k, w, u0, z_fin, lb_u, ub_u,
					                   this.tolerance * s_try, t_v, ., f_tol,
					                   this.tolerance, z_fin)
				}
				if (reason == "" & Z_diag) {
					// the exact polish, kept if every row is met in its own
					// terms, it passes the checks above and it is not worse
					if (this.polish_en_(A_k, w, z_fin, u0, lb_u, ub_u, z_p)) {
						z_p = this.in_Z(this.Z, this.clip(z_p, lb_u, ub_u))
						if (this.rowratio_(z_p) <= 1                           &
						    this.esol_(z_p) <= this.tol_v                      &
						    sum((z_p - u0):^2) <= sum((z_fin - u0):^2)         +
						                          f_tol) {
							z_fin = z_p
							pol   = 1
						}
					}
				}
				// every row of the polished point, else the fallback
				r_f    = (reason == "" ? this.rrow_(z_fin, sqrt(this.tolerance))
				                       : 0)
				if (r_f > 1)
					reason = "verification failed: a row of A_k·z = w* is "    +
					         "unmet by " + this.fmt(r_f) + " times its "       +
					         "tolerance"
				if (pass == 2) {
					p_2 = reason == "" & (r_1 != "" |
					      sum((z_fin - u0):^2) < f_1 - f_tol)
					break
				}
				z_1    = z_fin                         // the exact bounds
				s_1    = s_fin
				r_1    = reason
				p_1    = pol
				f_1    = reason == "" ? sum((z_fin - u0):^2) : .
			}
			if (! p_2) {                               // the exact bounds
				z_fin  = z_1
				s_fin  = s_1
				reason = r_1
				pol    = p_1
			}
			if (reason == "") kept = 1
		}
		if (kept) {                                    // common final check
			reason = ""
			e_s    = this.esol_(z_fin)
			r_f    = this.rrow_(z_fin, sqrt(this.tolerance))
			if (e_s > this.tol_v)
				reason = "final verification failed: ‖A_k⁺·(A_k·z - w*)‖₂ = "  +
				         this.fmt(e_s) + " > tol_v = " + this.fmt(this.tol_v)
			// every row, also a small one next to large ones, within
			// sqrt(tolerance) of its terms plus its floor (zhat meets them
			// all: w* = A_k·zhat)
			if (reason == "" & r_f > 1)
				reason = "final verification failed: a row of A_k·z = w* is "  +
				         "unmet by " + this.fmt(r_f) + " times its tolerance"
		}
		this.polish = pol ? "True" : "False"
		if (reason == "") {
			this.z            = this.clip(this.in_Z(this.Z, d :* z_fin), lb_z,
			                              ub_z)
			this.final_status = s_fin
			this.nrmse        = this.nrmse_(this.b - this.A * this.z, this.b)
		} else {
			this.warn("Step 2 failed (" + reason + "); falling back to zhat")
			this.z            = this.zhat
			this.final_status = "fallback: " + reason
		}
		this.eq_error = this.norm2_(A_k * (this.z :/ d) - w)
	} else {
		this.z            = this.zhat
		this.rho          = .
		this.rho_source   = "skipped"
		this.final_status = "skipped"
		this.solver       = ""
		this.retry        = ""
		this.polish       = ""
		this.tol_v        = .
		this.eq_error     = .
	}
	this.residual    = this.norm2_(this.b - this.A * this.z)
	this.bound_error = max((rowmax((lb_z - this.z, this.z - ub_z)) \ 0))
	if (this.sub) return                               // (a block)
	this.finish_()
}

`TM' CLSPL2::corr(|`RS' reset, `RS' threshold)                     /* public  */
{
	/*

		(transmorphic matrix) corr()

		Compute the structural correlogram of the CLSP constraint system.

		This method deletes each row of the canonical constraint matrix
		C_canon = [C, S, 0] in turn and refits the model with the fitted
		settings (final, r, rcond, Z, tolerance, iteration_limit,
		cond_tolerance, bounds, slack_sign, scale), i.e. k refits for k
		constraint rows. It reports the row-wise RMSA together with the
		changes of the condition numbers, of the NRMSE and of the norms of
		zhat, z and x. Refits whose Step 1 did not converge or whose Step 2
		fell back to zhat are counted and reported by one summary note.

		Parameters:
		----
		reset : real scalar, default = 0
		    If 1, forces recomputation of all diagnostic values.

		threshold : real scalar, default = 0
		    If positive, limits the output to constraints with
		    RMSA_i ≥ threshold.

		Returns
		----
		associative array with the keys "constraint" (1-based), "rmsa_i",
		"rmsa_dkappaC", "rmsa_dkappaB", "rmsa_dkappaA", "rmsa_dnrmse",
		"rmsa_dzhat", "rmsa_dz", "rmsa_dx", "rmsa" and "failures"
	*/
	`RS' k, p, i_r, j_r, rc
	`RV' norms, idx
	`RM' C_canon
	`SS' fail, reasons
	`CC' CLSPL2           scalar obj
	`CC' AssociativeArray scalar dict, seen
	reset     = reset     < 1 | reset     >= . ? 0 : 1
	threshold = threshold < .                  ? threshold : 0
	if (rows(this.z) == 0) {
		errprintf("corr() requires a fitted model.\n")
		exit(301)
	}
	k       = this.C_idx[1]
	p       = this.C_idx[2]
	C_canon = k ? this.A[1::k, .] : J(0, cols(this.A), 0)
	norms   = this.colnorm_(C_canon')                  // range-safe

	// (RMSA) Total RMSA
	if (this.rmsa >= . | reset) {
		rc = 0
		for (i_r = 1; i_r <= k - 1; i_r++) {
			for (j_r = i_r + 1; j_r <= k; j_r++) {
				rc = rc + ((C_canon[i_r,.] * C_canon[j_r,.]')                  /
				           (norms[i_r] * norms[j_r]))^2
			}
		}
		this.rmsa = k < 2 ? . : sqrt(2 / k / (k - 1) * rc)
	}

	// (RMSA) Constraint-wise RMSA, changes in condition numbers and GoF
	if (rows(this.rmsa_i) != k | cols(this.rmsa_i) != 1 | reset) {
		this.rmsa_i       = J(k,1,.); this.rmsa_dkappaC = J(k,1,.)
		this.rmsa_dkappaB = J(k,1,.); this.rmsa_dkappaA = J(k,1,.)
		this.rmsa_dnrmse  = J(k,1,.); this.rmsa_dzhat   = J(k,1,.)
		this.rmsa_dz      = J(k,1,.); this.rmsa_dx      = J(k,1,.)
		this.rmsa_failures = 0
		seen    = AssociativeArray()
		for (i_r = 1; i_r <= k; i_r++) {
			obj        = CLSPL2()
			obj.A_base = select(this.A_base, (1::rows(this.A_base)) :!= i_r)
			obj.b      = select(this.b,      (1::rows(this.b))      :!= i_r)
			if (rows(obj.b) == 0) {                    // no rows left: 0 x n
				obj.A_base = J(0, cols(this.A_base), 0)
				obj.b      = J(0, 1, 0)
			}
			obj.C_idx  = k - 1, p
			this.refit(obj, obj.b)
			fail       = this.refit_failure(obj)
			if (fail != "") {
				this.rmsa_failures = this.rmsa_failures + 1
				seen.put(fail, 1)
			}
			rc = 0
			for (j_r = 1; j_r <= k; j_r++) {
				if (j_r != i_r) rc = rc + ((C_canon[i_r,.] * C_canon[j_r,.]')  /
				                           (norms[i_r] * norms[j_r]))^2
			}
			this.rmsa_i[i_r]       = k < 2 ? . : sqrt(1 / (k - 1) * rc)
			this.rmsa_dkappaC[i_r] = obj.kappaC - this.kappaC
			this.rmsa_dkappaB[i_r] = obj.kappaB - this.kappaB
			this.rmsa_dkappaA[i_r] = obj.kappaA - this.kappaA
			this.rmsa_dnrmse[i_r]  = obj.nrmse  - this.nrmse
			this.rmsa_dzhat[i_r]   = this.norm2_(obj.zhat)                     -
			                         this.norm2_(this.zhat)
			this.rmsa_dz[i_r]      = this.norm2_(obj.z) - this.norm2_(this.z)
			this.rmsa_dx[i_r]      = this.fnorm(obj.x) - this.fnorm(this.x)
		}
		if (this.rmsa_failures) {
			reasons = invtokens(sort(seen.keys(), 1)', "; ")
			this.warn("corr(): " + strofreal(this.rmsa_failures) + " of "      +
			          strofreal(k) + " refits failed (" + reasons + ")")
		}
	}

	// Return the correlogram
	idx  = (k ? selectindex(this.rmsa_i :>= threshold :& this.rmsa_i :< .)
	          : J(0, 1, .))                            // NaN: not listed
	dict = AssociativeArray()
	dict.put("constraint",   idx)                      // 1-based indexing
	dict.put("rmsa_i",       this.rmsa_i[idx])
	dict.put("rmsa_dkappaC", this.rmsa_dkappaC[idx])
	dict.put("rmsa_dkappaB", this.rmsa_dkappaB[idx])
	dict.put("rmsa_dkappaA", this.rmsa_dkappaA[idx])
	dict.put("rmsa_dnrmse",  this.rmsa_dnrmse[idx])
	dict.put("rmsa_dzhat",   this.rmsa_dzhat[idx])
	dict.put("rmsa_dz",      this.rmsa_dz[idx])
	dict.put("rmsa_dx",      this.rmsa_dx[idx])
	dict.put("rmsa",         this.rmsa)
	dict.put("failures",     this.rmsa_failures)
	return(dict)
}

`TM' CLSPL2::ttest(|`RS' reset,        `RS' sample_size, `RS' seed,
					`SS' distribution, `RS' partial,
					`RS' simulate)                                 /* public  */
{
	/*

		(transmorphic matrix) ttest()

		Perform bootstrap or Monte Carlo t-tests on the NRMSE statistic from the
		CLSP estimator.

		The bootstrap (default) resamples the fitted residuals with replacement
		(A·z − b, or b_M − M·x with partial = 1); their expected sum of squares
		equals the observed one, so the null mean is close to the observed
		NRMSE by construction. The simulation (simulate = 1) replaces b (or
		only b_M) by draws from the standard normal, uniform or Laplace
		distribution and re-estimates the model with the fitted settings; it
		tests whether the observed NRMSE equals the mean NRMSE obtained when
		the right-hand side is pure noise. Failed refits are counted and
		reported by one summary note.

		Parameters:
		----
		reset : real scalar, default = 0
		    If 1, forces recomputation of the NRMSE null distribution (it is
		    otherwise reused only for the same settings).

		sample_size : real scalar, default = 50
		    Size of the sample under H₀ (a whole number ≥ 2).

		seed : real scalar
		    Optional random seed to override the default.

		distribution : string scalar
		    "normal" (default), "uniform" or "laplace".

		partial, simulate : real scalar, default = 0
		    t-test on the NRMSE of the M rows; Monte Carlo instead of bootstrap.

		Returns
		----
		associative array with the keys "p_one_left", "p_one_right",
		"p_two_sided", "nrmse", "mean_null", "std_null" and "failures"
		(missing p-values, with a note, if an NRMSE is missing or the null
		sample has zero variance)
	*/
	`RS' i_s, k, n, mean_null, std_null, t_stat, p_left, p_right, p_two, nrm,
	     finite, n_s
	`RV' residuals, bb, rows_M
	`SS' key, fail, reasons
	`CC' CLSPL2           scalar obj
	`CC' AssociativeArray scalar dict, seen
	reset       = reset    < 1 | reset    >= . ? 0  : 1
	partial     = partial  < 1 | partial  >= . ? 0  : 1
	simulate    = simulate < 1 | simulate >= . ? 0  : 1
	sample_size = sample_size >= . ? 50 : sample_size
	if (sample_size < 2 | sample_size != trunc(sample_size)) {
		errprintf("sample_size must be an integer ≥ 2, got "                   +
		          strofreal(sample_size) + ".\n")
		exit(198)
	}
	if (rows(this.z) == 0) {
		errprintf("ttest() requires a fitted model.\n")
		exit(301)
	}

	// Set the seed and distribution
	if (seed < .) {
		if (seed < 0 | seed != trunc(seed)) {
			errprintf("seed must be None or a non-negative integer, got "      +
			          strofreal(seed) + ".\n")
			exit(198)
		}
		this.seed = seed
	}
	if (strtrim(distribution) != "") this.distribution = strlower(strtrim(
	                                                     distribution))
	if (! anyof(("normal", "uniform", "laplace"), this.distribution)) {
		errprintf("Unsupported distribution: " + this.distribution + ".\n")
		exit(198)
	}
	k = this.C_idx[1]
	n = this.C_idx[2]
	if (partial & rows(this.A) == k) {
		this.warn("No M-block present in A; falling back to full NRMSE "       +
		          "t-test.")
		partial = 0
	}
	key = strofreal(sample_size) + "|" + strofreal(this.seed) + "|"            +
	      this.distribution + "|" + strofreal(partial) + "|"                   +
	      strofreal(simulate)

	// (t-test) Bootstrap-resampled or simulated NRMSE distribution under H0
	if (rows(this.nrmse_ttest) != sample_size | this.nrmse_ttest_key != key   |
	    reset) {
		rseed(this.seed)
		rows_M = rows(this.b) > k ? (k+1::rows(this.b)) : J(0,1,.)
		this.nrmse_ttest          = J(sample_size,1,.)
		this.nrmse_ttest_failures = 0
		seen                      = AssociativeArray()
		// (re)generate a nonparametric bootstrap sample
		if (! simulate) {
			residuals = (! partial ? this.A * this.z - this.b
			          : this.b[rows_M] - this.A[rows_M, 1..n] * this.z[1::n])
			bb        = ! partial ? this.b : this.b[rows_M]
			for (i_s = 1; i_s <= sample_size; i_s++) {
				this.nrmse_ttest[i_s] = this.nrmse_(residuals[
				                        runiformint(rows(residuals), 1, 1,
				                                    rows(residuals))], bb)
			}
		// (re)generate a parametric Monte Carlo sample
		} else {
			for (i_s = 1; i_s <= sample_size; i_s++) {
				obj        = CLSPL2()
				obj.A_base = this.A_base
				obj.C_idx  = this.C_idx
				if (! partial) {
					n_s = rows(this.b)
					bb  = (this.distribution == "normal"  ? this.rnorm_(n_s)
					    : (this.distribution == "uniform" ? this.runif_(n_s)
					    :                                   this.rlapl_(n_s)))
				} else {                               // simulate b_M only
					n_s = rows(rows_M)
					bb  = (k ? this.b[1::k] : J(0, 1, .))                    \
					      (this.distribution == "normal"  ? this.rnorm_(n_s)
					    : (this.distribution == "uniform" ? this.runif_(n_s)
					    :                                   this.rlapl_(n_s)))
				}
				obj.b = bb
				this.refit(obj, bb)
				this.nrmse_ttest[i_s] = (! partial ? obj.nrmse
				                                   : obj.nrmse_partial)
				fail  = this.refit_failure(obj)
				if (fail != "") {
					this.nrmse_ttest_failures = this.nrmse_ttest_failures + 1
					seen.put(fail, 1)
				}
			}
			if (this.nrmse_ttest_failures) {
				reasons = invtokens(sort(seen.keys(), 1)', "; ")
				this.warn("ttest(): " + strofreal(this.nrmse_ttest_failures) +
				          " of " + strofreal(sample_size)                     +
				          " refits failed (" + reasons + ")")
			}
		}
		this.nrmse_ttest_key = key
	}

	// Return the t-test (missing p-values if undefined)
	nrm       = ! partial ? this.nrmse : this.nrmse_partial
	finite    = ! hasmissing(this.nrmse_ttest)
	mean_null = finite ? mean(this.nrmse_ttest)            : .
	std_null  = finite ? sqrt(variance(this.nrmse_ttest))  : .
	if (! (finite & nrm < .)) {
		this.warn("The NRMSE is not finite (sd(b) = 0); p-values are "         +
		          "undefined (nan).")
		p_left = p_right = p_two = .
	} else if (std_null > 0) {
		t_stat  = (nrm - mean_null) / (std_null / sqrt(sample_size))
		p_left  = ttail(sample_size - 1, -t_stat)
		p_right = ttail(sample_size - 1,  t_stat)       // not 1 − p_left
		p_two   = 2 * ttail(sample_size - 1, abs(t_stat))
	} else {
		this.warn("The null NRMSE sample has zero variance; p-values are "     +
		          "undefined (nan).")
		p_left = p_right = p_two = .
	}
	dict = AssociativeArray()
	dict.put("p_one_left",  p_left)
	dict.put("p_one_right", p_right)
	dict.put("p_two_sided", p_two)
	dict.put("nrmse",       nrm)
	dict.put("mean_null",   mean_null)
	dict.put("std_null",    std_null)
	dict.put("failures",    this.nrmse_ttest_failures)
	return(dict)
}

`SS' CLSPL2::x_bounds()                                            /* public  */
{
	/*
		--
		s = `SS' x_bounds()
		                      -  -
		bounds on x for the summary: "none", "[lo, hi]" or the ranges of lo, hi

		returns: (s)                                                     (1 x 1)
	*/
	`RV' lo, hi
	if (! rows(this.x_lb)) return("none")
	lo = this.x_lb; hi = this.x_ub
	if (all(lo :<= -maxdouble()) & all(hi :>= maxdouble())) return("none")
	if (all(lo :== lo[1]) & all(hi :== hi[1]))
		return("[" + this.fmt(lo[1], 1) + ", " + this.fmt(hi[1], 1) + "]")
	return("lb∈[" + this.fmt(min(lo), 1) + ", " + this.fmt(max(lo), 1)        +
	       "], ub∈[" + this.fmt(min(hi), 1) + ", " + this.fmt(max(hi), 1) + "]")
}

`SS' CLSPL2::inverse()                                             /* public  */
{
	/*
		--
		s = `SS' inverse()
		                      -  -
		type of the generalized inverse of Step 1

		returns: ("Moore-Penrose" or "Bott-Duffin")                      (1 x 1)
	*/
	if (rows(this.Z) == 0) return("Moore-Penrose")
	return(max(abs(this.Z - I(rows(this.Z)))) > this.tolerance
	       ? "Bott-Duffin" : "Moore-Penrose")
}

`VV' CLSPL2::bvls(`RM' A, `RV' b, `RV' lb, `RV' ub, `RV' free, `RS' tolerance,
				  `RS' iteration_limit, `RM' U, `RM' noise, `RV' z,
				  `TM' fixed, `TM' fixed_at, `SS' status, `RS' e_z)
				                                                   /* private */
{
	/*
		--
		bvls(A, b, lb, ub, free, tol, limit, U, noise, z, fixed, fixed_at, ...)
		                      -  -
		min ‖b − A·z‖₂ s.t. lb ≤ z ≤ ub (bounded-variable least squares,
		Lawson–Hanson / Stark–Parker) on the variables with free = 1 (the
		others stay at 0). Each pass solves the least-squares problem on the
		free columns (in the basis U of the range of A, refined once in the
		rows of A), steps toward it up to the first blocking bound and
		releases the fixed component with the largest KKT violation above
		the rounding level of its gradient. Every tolerance is per component
		or row, in its own terms (bvls_lv_()): t_i = (|A|·|z| + |b|)_i and
		its rounding level e_i = 10·eps·((n_i + 1)·t_i + (|A|·σ)_i), plus
		30·eps·(noise·|z|)_i for a truncated A (noise = |U_k|·S_k·|V_k|ᵀ;
		n_i: the entries of row i above the noise of A; σ_j: the size of
		z_j in its largest row); the gradient per unit length of column j
		(relative to the longest one, w_j) is released above f_j =
		(|A|ᵀ·e)_j / w_j and accepted within tol_j = max(tolerance·(|A|ᵀ·
		t)_j / w_j, f_j); the bound tolerance of z_j is tolerance times its
		size in its smallest row, min_i t_i / |a_ij|, at least min_i e_i /
		|a_ij|: a step beyond it is interpolated to the first blocking
		bound, a step within it is clipped, and a component whose clipping
		changes a row of A·z by more than e_i is fixed there and the free
		set solved again.
		A repeated active set (a cycle) whose point passes the KKT check
		ends with "converged". A cycle at a point that fails it,
		iteration_limit passes or a failed check lead to the fallback (the
		counterpart of the scipy BVLS of pyclsp): the active set is
		continued for up to 10·n more passes with Bland's rule (the first
		violated component is released) and verified in the same way
		("bvls fallback", with a note); if it fails as well, the last
		feasible estimate is kept ("not converged: <reason>", with a note).

		returns: z, fixed, fixed_at, status and the KKT error e_z
	*/
	`RS' n, m, n_pass, n_max, t_min, k_rel, idx_j, mx, eps, tiny, bland,
	     r_z, phase
	`RV' var, F, zs, lo, hi, t, hit, g, kkt, c_n, c_w, iF, iN, n_r, t_r,
	     e_r, f_j, tol_j, tb, d_z, out, v_k
	`RM' A_abs, a_pos, A_one, a_sig, A_sig, P_F
	`SS' key, reason
	`CC' AssociativeArray scalar visited
	n        = cols(A)
	m        = rows(A)
	eps      = epsilon(1)
	tiny     = smallestdouble()
	var      = free :& (lb :< ub)                      // movable components
	F        = var :& ((lb :<= -maxdouble()) :| (ub :>= maxdouble())         :|
	                   ((lb :< 0) :& (ub :> 0)))       // free set
	z        = free :* this.clip(J(n,1,0), lb, ub)
	fixed_at = (free :& ! F)
	for (idx_j = 1; idx_j <= n; idx_j++) {             // feasible start
		if (var[idx_j] & ! F[idx_j])
			z[idx_j] = abs(lb[idx_j]) <= abs(ub[idx_j]) ? lb[idx_j] : ub[idx_j]
	}
	c_n      = this.colnorm_(A)                        // column lengths: the
	mx       = max((c_n \ tiny))                       // gradient per unit
	c_w      = (c_n :> 0) :* (c_n / mx) + (c_n :<= 0)  // length of column j
	// the terms of each row, their rounding level and the size of each
	// component in its largest row (bvls_lv_())
	A_abs    = abs(A)
	a_pos    = A_abs :> 0
	A_one    = A_abs + ! a_pos
	n_r      = rowsum(A_abs :> max((m, n)) * eps * max((vec(A_abs) \ 0))) :+ 1
	a_sig    = m ? A_abs :> sqrt(eps) * colmax(A_abs) : J(0,n,0)
	A_sig    = A_abs + ! a_sig
	visited  = AssociativeArray()
	reason   = "iteration_limit"
	k_rel    = .
	bland    = 0
	phase    = 1
	n_max    = max((1, iteration_limit))
	for (n_pass = 1; n_pass <= n_max; n_pass++) {
		// least-squares step on F, up to the first blocking bound
		while (any(F)) {
			// refined once in the rows of A (refine_()): the basis U mixes
			// them (x₁ = 7.44 instead of 7.5 in a block of rows of 23 next
			// to one of 8.2e14, with OpenBLAS)
			zs   = z
			// length(), not rows(): selectindex() of a 1 x 1 vector is 1 x 0
			iF   = this.ix_(F)
			iN   = this.ix_(! F)
			P_F  = this.pinv_(U' * A[., iF])
			zs[iF] = this.refine_(A[., iF], length(iN) ? b - A[., iN] * z[iN]
			                                           : b, U', 1, P_F)
			this.bvls_lv_(A_abs, b, zs, n_r, a_sig, A_sig, noise, t_r, e_r)
			tb   = rowmax((tolerance * this.minr_(a_pos, A_one, t_r),
			               this.minr_(a_pos, A_one, e_r)))
			lo   = F :& (zs :< lb - tb)
			hi   = F :& (zs :> ub + tb)
			if (! any(lo :| hi)) {
				// within tol_b of a bound: clipped; if the clip changes a row
				// of A·z by more than its rounding level, |a_ij|·|zs_j −
				// bound| > e_i(zs), also fixed there, and the free set is
				// solved again (2.0.1 left it free, the others off their
				// optimum: rows x₁ = −1, x₂ = 1, x₁ + x₂ = 0, x₃ = 1e8 and
				// x ≥ 0 gave x₂ = 1 instead of 0.5)
				d_z  = rowmax((lb - zs, zs - ub, J(n,1,0)))
				out  = F :& (colsum(A_abs :* d_z' :> e_r)' :> 0)
				z[iF] = this.clip(zs[iF], lb[iF], ub[iF])
				if (! any(out)) break
				F        = F :& ! out
				fixed_at = fixed_at :* ! out + n_pass * out
				continue
			}
			t    = J(n,1,.)                            // . = +∞
			for (idx_j = 1; idx_j <= n; idx_j++) {
				if (lo[idx_j]) t[idx_j] = (lb[idx_j] - z[idx_j])               /
				                          (zs[idx_j] - z[idx_j])
				if (hi[idx_j]) t[idx_j] = (ub[idx_j] - z[idx_j])               /
				                          (zs[idx_j] - z[idx_j])
			}
			t_min = max((0, min(t)))
			hit   = t :<= t_min + tolerance            // blocking bounds
			z[iF] = this.clip(z[iF] + t_min * (zs[iF] - z[iF]), lb[iF], ub[iF])
			for (idx_j = 1; idx_j <= n; idx_j++) {
				if (hit[idx_j] & lo[idx_j]) z[idx_j] = lb[idx_j]
				if (hit[idx_j] & hi[idx_j]) z[idx_j] = ub[idx_j]
				if (hit[idx_j]) {
					F[idx_j]        = 0
					fixed_at[idx_j] = n_pass
				}
			}
		}
		// KKT conditions with the column-weighted gradient (a short column
		// with a small raw gradient can still fit b), else release the
		// largest violation above the rounding level of its gradient
		g     = (A' * (A * z - b)) :/ c_w
		this.bvls_lv_(A_abs, b, z, n_r, a_sig, A_sig, noise, t_r, e_r)
		f_j   = (A_abs' * e_r) :/ c_w
		tol_j = rowmax((tolerance * (A_abs' * t_r) :/ c_w, f_j, J(n,1,tiny)))
		kkt   = J(n,1,-maxdouble())
		for (idx_j = 1; idx_j <= n; idx_j++) {
			if (var[idx_j] & ! F[idx_j] & z[idx_j] == lb[idx_j])
				kkt[idx_j] = -g[idx_j]
			else if (var[idx_j] & ! F[idx_j] & z[idx_j] == ub[idx_j])
				kkt[idx_j] =  g[idx_j]
		}
		if (! any(kkt :> f_j)) {
			v_k = this.bvls_kkt_(z, g, var, lb, ub)    // full KKT check
			e_z = max((v_k \ 0))
			r_z = max((v_k :/ tol_j \ 0))
			if (r_z <= 1) {
				fixed  = free :& ! F
				status = phase == 1 ? "converged" : "bvls fallback"
				if (phase == 2)
					this.warn("Bounded least-squares active set did not "      +
					          "converge (" + reason + "); the active set was " +
					          "continued with Bland's rule (" +
					          strofreal(n_pass) + " passes)")
				return
			}
			if (phase == 1)
				reason = "KKT error " + this.fmt(e_z) + ", "                   +
				         strtrim(strofreal(r_z, "%10.3g")) + " times its "     +
				         "componentwise tolerance"
			break                                      // (no fallback)
		}
		k_rel = (bland ? selectindex(kkt :> f_j)[1]
		               : selectindex((kkt :== max(select(kkt, kkt :> f_j))) :&
		                             (kkt :> f_j))[1])
		F[k_rel]        = 1
		fixed_at[k_rel] = 0
		key = invtokens(strofreal(F')) + "," +
		      invtokens(strofreal((z :* ! F)', "%21x"))
		if (visited.exists(key)) {
			F[k_rel]        = 0                        // last feasible point
			fixed_at[k_rel] = n_pass
			v_k = this.bvls_kkt_(z, g, var, lb, ub)
			if (max((v_k :/ tol_j \ 0)) <= 1) {        // accepted as above
				e_z    = max((v_k \ 0))
				fixed  = free :& ! F
				status = phase == 1 ? "converged" : "bvls fallback"
				if (phase == 2)
					this.warn("Bounded least-squares active set did not "      +
					          "converge (" + reason + "); the active set was " +
					          "continued with Bland's rule (" +
					          strofreal(n_pass) + " passes)")
				return
			}
			if (phase == 2) break
			// the fallback: Bland's rule from the last feasible point
			reason  = "cycle"
			phase   = 2
			bland   = 1
			n_max   = n_pass + 10 * n
			visited = AssociativeArray()
			continue
		}
		visited.put(key, 1)
		if (n_pass == n_max & phase == 1) {            // the fallback: the
			phase   = 2                                // active set continued
			bland   = 1                                // with Bland's rule
			n_max   = n_pass + 10 * n
			visited = AssociativeArray()
		}
	}
	if (k_rel < . & F[k_rel] & n_pass > n_max) {
		F[k_rel]        = 0                            // last feasible point
		fixed_at[k_rel] = n_pass - 1
	}
	g   = (A' * (A * z - b)) :/ c_w
	e_z = max((this.bvls_kkt_(z, g, var, lb, ub) \ 0))
	this.warn("Bounded least-squares active set did not converge (" + reason  +
	          (phase == 2 ? "; continued with Bland's rule: no verified "      +
	                        "point" : "") + "); the last feasible estimate "   +
	          "is kept")
	fixed  = free :& ! F
	status = "not converged: " + reason
}

`VV' CLSPL2::bvls_lv_(`RM' A_abs, `RV' b, `RV' z, `RV' n_r, `RM' a_sig,
					  `RM' A_sig, `RM' noise, `RV' t_r, `RV' e_r)
					                                               /* private */
{
	/*
		--
		bvls_lv_(A_abs, b, z, n_r, a_sig, A_sig, noise, t_r, e_r)
		                      -  -
		the terms of each row of A·z − b, t_r = |A|·|z| + |b|, and their
		rounding level e_r = 10·eps·(n_r·t_r + |A|·σ) (+ 30·eps·noise·|z|
		for a truncated A), σ_j = max_i t_r,i / |a_ij| over the entries
		above sqrt(eps) of the largest of column j (0 in no row)

		returns: t_r and e_r                                             (m x 1)
	*/
	`RV' sig
	t_r = A_abs * abs(z) + abs(b)
	sig = rows(A_abs) ? colmax((a_sig :* t_r) :/ A_sig)' : J(cols(A_abs),1,0)
	e_r = 10 * epsilon(1) * (n_r :* t_r + A_abs * sig)
	if (rows(noise)) e_r = e_r + 30 * epsilon(1) * (noise * abs(z))
}

`RV' CLSPL2::bvls_kkt_(`RV' z, `RV' g, `RV' var, `RV' lb, `RV' ub)
																   /* private */
{
	/*
		--
		v = `RV' bvls_kkt_(z, g, var, lb, ub)
		                      -  -
		KKT violation of each component: −g at a lower bound, g at an upper
		bound, |g| inside, 0 if not movable

		returns: (v)                                                     (n x 1)
	*/
	return(var :* ((z :<= lb) :* (-g) + (z :>= ub) :* (z :> lb) :* g          +
	               (z :> lb) :* (z :< ub) :* abs(g)))
}

`RV' CLSPL2::minr_(`RM' a_pos, `RM' A_one, `RV' v)                 /* private */
{
	/*
		--
		r = `RV' minr_(a_pos, A_one, v)
		                      -  -
		min_i v_i / |a_ij| over the entries a_ij ≠ 0 of column j (0 in no
		row): the size of a component in its smallest row

		returns: (r)                                                     (n x 1)
	*/
	if (! rows(a_pos)) return(J(cols(a_pos),1,0))
	return(editmissing(colmin((a_pos :* v) :/ (a_pos :* A_one))', 0))
}

`RS' CLSPL2::step2(`RM' B, `RV' u0, `RV' lb, `RV' ub, `RV' u_h, `RS' s_d,
				   `RV' u, `SS' reason, `SS' status)               /* private */
{
	/*
		--
		ok = `RS' step2(B, u0, lb, ub, u_h, s_d, u, reason, status)
		                      -  -
		min ‖u − u0‖₂² s.t. B·u = 0, lb ≤ u ≤ ub, where B (V_kᵀ) has
		orthonormal rows and u = 0 is feasible: the correction y = (z −
		u_h)/s_d of Step 2 from the bounded Step 1 fit u_h (which meets every
		row of A_k·z = w*). The program is solved exactly by a semismooth
		Newton method on its dual: for the multipliers λ, u(λ) = clip(u0 −
		B'·λ, lb, ub) satisfies the bounds, and the dual function is concave
		with the gradient F(λ) = B·u(λ). The minimizer is unique, so F(λ) =
		0 gives the solution.
		- Direction: the regularized Newton step (B_F·B_F' + μ·I)⁻¹·F on the
		  free set, μ = min(1, ‖F‖/s_0), s_0 = max(1, ‖u0‖_∞); a singular
		  B_F·B_F' (e.g. a solution on the bounds) still gives a direction,
		  and μ → 0 near the solution.
		- Step: the exact maximizer of the piecewise quadratic dual along the
		  direction (exact_step(); a flat segment is crossed to its
		  breakpoint), safeguarded by an Armijo backtracking and a gradient
		  step; a step that leaves λ unchanged is rejected.
		- Face solve (step2_face_()): near the solution (‖F‖ ≤ 1e-6·s_0) and
		  if λ stalls (when |u|, |u0| ≫ its own accuracy, rounding can lose
		  the digits of u), the program is solved in the primal on the face
		  of λ: u_F = B_F⁺·r + N·N'·u0_F, r = −B_A·u_A, N a basis of
		  null(B_F); it is the solution if it meets the rows and the KKT
		  conditions of the face (a degenerate bound, at the solution with a
		  zero multiplier, makes B_F·B_F' singular, and the Newton step along
		  it ran λ to 1e10, where the dual is lost in rounding); after a
		  stall, it is also kept if it is closer to convergence.
		- Exit: converged ("optimal") at ‖F‖ ≤ 1e-12 (in the units of the
		  correction) if every row of A_k·z = w* at z = u_h + s_d·u is met
		  within 1e-12 times its own terms plus its floor fl_i and the
		  rounding of the dual's own computation, 10·n·eps·s_d·(|A_k|·(|u| +
		  |u0| + |B'·λ|))_i (2.0.1: ‖F‖ ≤ 1e-12·s_u, in the scale of the
		  largest unknowns); an exit at ‖F‖ ≤ 1e-6 is left to the
		  verification of the caller ("optimal_inaccurate"). If |u0| exceeds
		  |u| by ~1/ε, binary64 separates neither the feasible points by
		  ‖u − u0‖² nor the signs of their KKT multipliers: the face solve is
		  then optimal on its face only.
		- A missing value in u0 or B fails at once.

		returns: (1 if solved, else 0 with a reason)                     (1 x 1)
	*/
	`RS' it, t, t_min, g0, g1, slope, nF, nF1, s_0, newton, acc, mu, k,
	     tolF
	`RV' lam, v, F, d, lam1, u1, F1, fr, iF, L, a
	`RM' BF, H, X
	if (hasmissing(u0) | hasmissing(B)) {
		u      = J(rows(u0),1,0)
		reason = "non-finite input (u0 or B)"
		return(0)
	}
	lam  = J(rows(B),1,0)
	tolF = 1e-12
	s_0  = max((1 \ abs(u0)))
	if (rows(B) == 0) {                                // A_k = 0: u = clip(u0)
		u      = this.clip(u0, lb, ub)
		status = "optimal"
		return(1)
	}
	for (it = 1; it <= 1000; it++) {
		v  = u0 - B' * lam
		u  = this.clip(v, lb, ub)
		F  = B * u
		nF = norm(F)
		a  = abs(u) + abs(u0) + abs(B' * lam)
		if (nF <= tolF) {                              // and every row
			if (this.step2_rr_(u, a, u_h, s_d) <= 1) {
				status = "optimal"
				return(1)
			}
		}
		// near the solution, the primal on the face of λ: a degenerate
		// bound (at the solution with a zero multiplier) makes B_F·B_F'
		// singular, and the Newton step along it ran λ to 1e10, where the
		// dual is lost in rounding (x₁ = x₆, duplicate columns, stopped at
		// zhat)
		if (nF <= 1e-6 * s_0) {
			if (this.step2_face_(B, u0, lb, ub, v, u, u1)) {
				F1 = B * u1
				if (norm(F1) <= tolF & this.step2_rr_(u1, a, u_h, s_d) <= 1) {
					u      = u1
					status = "optimal"
					return(1)
				}
			}
		}
		g0 = 0.5 * (u - u0)' * (u - u0) + lam' * F
		fr = (v :> lb) :& (v :< ub)                    // free coordinates
		iF = this.ix_(fr)
		for (newton = 1; newton >= 0; newton--) {
			if (newton) {                              // regularized Newton
				mu = min((1, nF / s_0))                // (the eigenvalues of
				if (length(iF)) {                      // B_F·B_F' are ≤ 1: B
					BF = B[., iF]                      // has orthonormal rows)
					H  = BF * BF'
					symeigensystem(H, X, L)
					L  = L :* (L :> 0)
					d  = (X :/ (L :+ mu)) * (X' * F)
				} else d = F
			} else d = F                               // gradient ascent
			slope = F' * d
			t     = this.exact_step(v, B' * d, lb, ub, slope)
			if (! (t > 0 & t < maxdouble())) t = 1     // else a unit step
			t_min = 1e-10 * min((1, t))
			acc   = 0
			while (t >= t_min) {
				lam1 = lam + t * d
				if (lam1 == lam) break                 // below its rounding
				u1   = this.clip(u0 - B' * lam1, lb, ub)
				F1   = B * u1
				nF1  = norm(F1)
				g1   = 0.5 * (u1 - u0)' * (u1 - u0) + lam1' * F1
				if (g1 < . & (g1 >= g0 + 1e-4 * min((1, t)) * slope          |
				    (g1 >= g0 - 1e-13 * max((1, abs(g0))) & nF1 < nF))) {
					acc = 1                            // Armijo ascent (or,
					break                              // a rounding guard, a
				}                                      // smaller ‖F‖ with g
				t    = t / 2                           // lower by no more
			}                                          // than its rounding)
			if (acc) break
		}
		if (! acc) break
		lam = lam1
	}
	v      = u0 - B' * lam
	u      = this.clip(v, lb, ub)
	F      = B * u
	a      = abs(u) + abs(u0) + abs(B' * lam)
	// primal, on the face: optimal if its KKT conditions hold, else kept if
	// it is closer to convergence
	if (! (norm(F) <= tolF & this.step2_rr_(u, a, u_h, s_d) <= 1)) {
		k  = this.step2_face_(B, u0, lb, ub, v, u, u1)
		if (rows(u1)) {
			F1 = B * u1
			if ((k & norm(F1) <= tolF & this.step2_rr_(u1, a, u_h, s_d) <= 1) |
			    max((norm(F1) / tolF, this.step2_rr_(u1, a, u_h, s_d)))      <
			    max((norm(F)  / tolF, this.step2_rr_(u,  a, u_h, s_d)))) {
				u  = u1
				F  = F1
			}
		}
	}
	if (norm(F) <= tolF & this.step2_rr_(u, a, u_h, s_d) <= 1) {
		status = "optimal"
		return(1)
	}
	if (norm(F) <= 1e-6) {                             // verified by the caller
		status = "optimal_inaccurate"
		return(1)
	}
	reason = "dual Newton did not converge (‖V_k'·y‖₂ = " + this.fmt(norm(F))  +
	         ")"
	return(0)
}

`RS' CLSPL2::step2_face_(`RM' B, `RV' u0, `RV' lb, `RV' ub, `RV' v,
						 `RV' u, `RV' u1)                          /* private */
{
	/*
		--
		ok = `RS' step2_face_(B, u0, lb, ub, v, u, u1)
		                      -  -
		the program of step2() in the primal on the face of λ (the closed
		free set F of v = u0 − B'·λ; the others at the bound that clips
		them): u1_F = B_F⁺·r + N·N'·u0_F, r = −B_A·u_A, N a basis of
		null(B_F), and whether u1 satisfies the KKT conditions of the face:
		u1_F within its bounds, and the multipliers μ_A = (u1 − u0)_A +
		B_A'·λ1, (u1 − u0)_F = −B_F'·λ1, ≥ 0 at a lower and ≤ 0 at an upper
		bound within 1e-9 of their terms (u1 is then the minimizer)

		returns: (1 if u1 is optimal, else 0) and u1 (J(0,1,.) if F is empty)
	*/
	`RS' k, ok
	`RV' fr, iF, iA, r, s, g, lam, mu, sg, tm
	`RM' BF, Uf, Vt, N, P
	u1 = J(0,1,.)
	fr = (v :>= lb) :& (v :<= ub) :& (lb :< ub)        // free (closed)
	iF = this.ix_(fr)
	iA = this.ix_(! fr)
	if (! length(iF)) return(0)
	BF = B[., iF]
	r  = length(iA) ? -B[., iA] * this.g_(u, iA) : J(rows(B),1,0)
	fullsvd(BF, Uf, s, Vt)
	k  = sum(s :> max((rows(BF), cols(BF))) * epsilon(1) * max((s \ 0)))
	P  = this.pinv_(BF)
	u1 = u
	u1[iF] = P * r
	if (k < cols(BF)) {                                // null(B_F)
		N = Vt[(k + 1)::cols(BF), .]'
		u1[iF] = u1[iF] + N * (N' * this.g_(u0, iF))
	}
	ok = all(this.g_(u1, iF) :>= this.g_(lb, iF))                           &
	     all(this.g_(u1, iF) :<= this.g_(ub, iF))
	u1 = this.clip(u1, lb, ub)
	if (! ok | ! length(iA)) return(ok)
	g   = u1 - u0
	lam = -P' * this.g_(g, iF)
	mu  = this.g_(g, iA) + B[., iA]' * lam
	tm  = 1e-9 * (abs(this.g_(g, iA)) + abs(B[., iA])' * abs(lam))          :+
	      1e-15 * max((1 \ abs(u0)))
	sg  = this.g_(v :< lb, iA) - this.g_((v :> ub) :& (lb :< ub), iA)
	return(all(sg :* mu :>= -tm))
}

`RS' CLSPL2::step2_rr_(`RV' u, `RV' a, `RV' u_h, `RS' s_d)         /* private */
{
	/*
		--
		r = `RS' step2_rr_(u, a, u_h, s_d)
		                      -  -
		largest ratio of the error of a row of A_k·z = w*, z = u_h + s_d·u,
		to 1e-12 times its terms plus its floor fl_i and the rounding of the
		dual Newton's computation, 10·n·eps·s_d·(|A_k|·a)_i (≤ 1: met)

		returns: (r)                                                     (1 x 1)
	*/
	`RV' z, t
	if (! rows(this.p_A)) return(0)
	z = u_h + s_d * u
	t = 1e-12 * (abs(this.p_A) * abs(z) + abs(this.p_w)) + this.flrow_(z)     +
	    10 * max((rows(this.p_A), cols(this.p_A))) * epsilon(1) * s_d         *
	    (abs(this.p_A) * a)
	return(max((abs(this.p_A * z - this.p_w) :/ rowmax((t,
	            J(rows(t),1,smallestdouble()))) \ 0)))
}

`RS' CLSPL2::exact_step(`RV' v, `RV' w, `RV' lb, `RV' ub, `RS' p)  /* private */
{
	/*
		--
		t = `RS' exact_step(v, w, lb, ub, p)
		                             -  -
		maximizer t > 0 of the concave φ(t) = g(λ + t·d), φ'(0) = p > 0, for
		the dual function g of step2(). With z(t) = v − t·w (w = B'·d),
		φ'(t) = p + w'·(clip(z(t)) − clip(v)) is continuous, nonincreasing and
		linear between the breakpoints (z_i at a finite lb_i < ub_i; a fixed
		lb_i = ub_i or an unbounded side, ±maxdouble(), has none). A bisection
		over the sorted breakpoints, with φ' evaluated exactly, finds the
		piece of the root; on it, φ'' = −Σ w_i² over the free i is computed
		exactly and the linear equation solved. t ≤ t_cap (larger breakpoints
		are dropped), and a numerically empty piece is stepped over.

		returns: (t, or . if none is found)                              (1 x 1)
	*/
	`RS' mw, t_cap, lo, hi, j, t0, t1, tm, p0, k, last
	`RV' u_c, il, iu, T, z
	if (! (p > 0 & p < .)) return(.)
	mw = max(abs(w))
	if (! (mw > 0 & mw < .)) return(.)
	t_cap = 1e300 / mw                                 // |t·w| ≤ 1e300
	if (! (t_cap < maxdouble())) t_cap = maxdouble()   // (an overflow)
	u_c   = this.clip(v, lb, ub)
	il    = selectindex((w :!= 0) :& (lb :< ub) :& (lb :> -maxdouble()))
	iu    = selectindex((w :!= 0) :& (lb :< ub) :& (ub :<  maxdouble()))
	T     = J(0,1,.)
	if (length(il)) T = T \ ((v[il] - lb[il]) :/ w[il])
	if (length(iu)) T = T \ ((v[iu] - ub[iu]) :/ w[iu])
	// the breakpoints in (0, t_cap] (an overflow is missing), sorted, ties
	// merged; the bisection keeps φ'(T[lo]) > 0 and φ'(T[hi]) ≤ 0
	if (rows(T)) T = select(T, (T :> 0) :& (T :<= t_cap))
	if (rows(T)) T = uniqrows(T)
	lo    = 0
	hi    = rows(T) + 1
	while (hi - lo > 1) {
		j = floor((lo + hi) / 2)
		if (p + w' * (this.clip(v - T[j] * w, lb, ub) - u_c) > 0) lo = j
		else                                                     hi = j
	}
	t0    = 0
	p0    = p
	if (lo > 0) {
		t0 = T[lo]
		p0 = p + w' * (this.clip(v - t0 * w, lb, ub) - u_c)
	}
	last  = (hi > rows(T))                             // the last piece
	if (! last) {
		t1 = T[hi]
		tm = (t0 + t1) / 2
	}
	else {
		t1 = t_cap
		tm = min((t0 + max((1, t0)), t_cap))
	}
	if (! (tm > t0 & tm < t1)) {                       // numerically empty
		if (! last) return(t1)
		return(.)
	}
	z     = v - tm * w
	k     = sum(((z :> lb) :& (z :< ub)) :* (w :^ 2))  // −φ'' on the piece
	if (k > 0)  return(min((t0 + p0 / k, t1)))
	if (! last) return(t1)
	return(.)
}

`VV' CLSPL2::finish_()                                             /* private */
{
	/*
		--
		finish_()
		                      -  -
		last part of the solve, after Step 1 and Step 2 (of every block of a
		split model): the variable and slack parts of z, the condition
		numbers of A, the statistics of the M rows and the sensitivity band

		returns: N/A, updates the estimates and the diagnostics
	*/
	`RS' k, n_x, n_b, dz
	`RV' res, b_M, d_u
	`RM' M_blk, C_canon
	k   = this.C_idx[1]                                // rows    of C
	n_x = this.C_idx[2]                                // columns of C

	// (x), (y) Variable and slack components of z
	this.x = colshape(this.z[1::n_x], this.p < . ? this.p : 1)
	this.y = (rows(this.z) > n_x ? this.z[|n_x+1\.|] : J(0,1,0))

	// (kappaC), (kappaB), (kappaA) Condition numbers
	C_canon     = k ? this.A[1::k, .] : J(0, cols(this.A), 0)
	this.kappaC = this.cond(C_canon,                          "e",
	                        this.cond_tolerance)
	this.kappaB = this.cond(this.A * this.pinv_(C_canon),     "e",
	                        this.cond_tolerance)
	this.kappaA = this.cond(this.A,                           "e",
	                        this.cond_tolerance)

	// (r2_partial), (nrmse_partial) M-block-based statistics (range-safe)
	this.r2_partial    = .                             // no M rows
	this.nrmse_partial = .
	if (rows(this.A) > k) {
		M_blk              = this.A[|k+1,1\.,n_x|]
		b_M                = this.b[|k+1\.|]
		res                = b_M - M_blk * this.z[1::n_x]
		this.r2_partial    = this.r2_(res,    b_M)
		this.nrmse_partial = this.nrmse_(res, b_M)
	}

	// (z_lower), (z_upper) Condition-weighted sensitivity band (range-safe
	// norms: 0 / 0 at b = (1e-170, 1e-170) and ∞ / ∞ at 1e155 before)
	n_b = this.norm2_(this.b)
	dz  = (n_b > 0 & this.kappaA < .
	    ? this.kappaA * this.norm2_(this.b - this.A * this.z) / n_b : .)
	d_u = dz < . ? abs(this.z) * dz : J(rows(this.z),1,.) // b = 0: unbounded
	this.z_lower = this.z - d_u
	this.z_upper = this.z + d_u

	// (x_lower), (x_upper), (y_lower), (y_upper)
	this.x_lower = colshape(this.z_lower[1::n_x], this.p < . ? this.p : 1)
	this.x_upper = colshape(this.z_upper[1::n_x], this.p < . ? this.p : 1)
	this.y_lower = (rows(this.z) > n_x ? this.z_lower[|n_x+1\.|] : J(0,1,0))
	this.y_upper = (rows(this.z) > n_x ? this.z_upper[|n_x+1\.|] : J(0,1,0))
}

`RS' CLSPL2::components_(`RM' A, `RV' lab_r, `RV' lab_c)           /* private */
{
	/*
		--
		k = `RS' components_(A, lab_r, lab_c)
		                      -  -
		connected components of the bipartite graph of the exact nonzeros of
		A (row i and column j joined if A_ij ≠ 0) that have rows, numbered by
		their first row; a zero row or a zero column has the label 0

		returns: (k), the label of each row and of each column
	*/
	`RS' i, k
	`RV' qr, nc, nr
	`RM' NZ
	NZ    = A :!= 0
	lab_r = J(rows(A),1,0)
	lab_c = J(cols(A),1,0)
	k     = 0
	for (i = 1; i <= rows(A); i++) {
		if (lab_r[i] | ! any(NZ[i, .])) continue
		k        = k + 1
		lab_r[i] = k
		qr       = i
		while (length(qr)) {                           // rows → columns → rows
			nc    = (colsum(NZ[qr, .]) :> 0)' :& (lab_c :== 0)
			if (! any(nc)) break
			lab_c = lab_c + k * nc
			nr    = (rowsum(NZ[., selectindex(nc)]) :> 0) :& (lab_r :== 0)
			lab_r = lab_r + k * nr
			qr    = selectindex(nr)
		}
	}
	return(k)
}

`RS' CLSPL2::blocks_(`RM' A, `RM' Z, `RV' b, `RV' lb, `RV' ub, `RV' br,
					 `RV' bc)                                      /* private */
{
	/*
		--
		k = `RS' blocks_(A, Z, b, lb, ub, br, bc)
		                      -  -
		the connected blocks of A·Z to be solved apart: the connected
		components of the exact nonzeros of A·Z (no threshold) that have
		rows and columns (its zero rows and zero columns belong to no block).
		The scale of a block is the largest term of its rows, |b_i| +
		(|A|·|c|)_i, c = clip(0, lb, ub) (the smallest feasible size of each
		unknown). The model is split if the scales of two blocks differ by
		more than 1e6 (a block of scale 0 next to any other); otherwise, as
		for one block or a non-diagonal Z, it is solved whole (k = 0), so
		that a model of similar blocks gives the results of one solve

		returns: (k, 0 if not split), the block of each row and column
	*/
	`RS' k, i
	`RV' t, sc
	`RM' A_z
	if (! rows(A) | ! cols(A) | any(Z - diag(diagonal(Z)))) return(0)
	A_z = A :* (diagonal(Z) :> 0.5)'                   // (a 0/1 mask)
	k   = this.components_(A_z, br, bc)
	if (k < 2) return(0)
	t   = abs(b) + abs(A_z) * abs(this.clip(J(cols(A),1,0), lb, ub))
	sc  = J(k,1,0)
	for (i = 1; i <= rows(A); i++) {
		if (br[i]) sc[br[i]] = max((sc[br[i]], t[i]))
	}
	if (max(sc) <= 1e6 * max((min(sc), smallestdouble()))) return(0)
	return(k)
}

`VV' CLSPL2::solve_blocks_(`RS' n_blk, `RV' br, `RV' bc, `RV' lb_z,
						   `RV' ub_z, `RS' cut)                    /* private */
{
	/*
		--
		solve_blocks_(n_blk, br, bc, lb_z, ub_z, cut)
		                      -  -
		solve the blocks of a split model apart and assemble it. Each block
		is solved as a model of its own (its rows, columns, bounds and the
		diagonal of Z, r = 1, the settings of the model): Step 1 and Step 2,
		with all their tolerances, at the scales of its own rows and
		unknowns, and with the absolute singular-value cutoff `cut` of the
		whole model. An unknown in no row takes its anchor 0 clipped to its
		bounds (the exact minimizer, also of the whole model); a zero row
		adds b_i² to rho² and residual². zhat0, zhat, z, fixed and fixed_at
		are assembled; rank adds up; the discarded singular values are
		joined (padded with zeros to min(m, n) − rank values); rho =
		sqrt(Σ rho_k² + Σ b_i²) over the zero rows; the statuses are
		combined: the first step1 status that is not "converged", the first
		fallback (else "optimal_inaccurate" if one is, else "optimal"), the
		solvers that ran (else the first label "none (...)"), the retries
		joined, polish if every block that ran a solver was polished, and
		the largest tol_v and kkt_error; residual, bound_error and eq_error
		are of the whole model

		returns: N/A, updates the estimates and the status
	*/
	`RS' m, n, bounded, kb, rank, n_run, n_pol, n_inc
	`RV' free, z_0, in_F, fix, fat, zhat0, zhat, z, r_out, R, Jc, svs,
	     rhos, tvs, kkts, eqs
	`SS' step1, fin, names, retry, s_1
	`CC' CLSPL2 scalar obj
	m       = rows(this.A)
	n       = cols(this.A)
	free    = diagonal(this.Z) :> 0.5
	bounded = any(lb_z :> -maxdouble()) | any(ub_z :< maxdouble())
	// unknowns in no row: the anchor 0 clipped to the bounds; fixed as by
	// Step 1 of the whole model (at a bound that excludes 0 or lb = ub, or
	// both bounds finite on one side of 0)
	z_0     = free :* this.clip(J(n,1,0), lb_z, ub_z)
	in_F    = free :& (lb_z :< ub_z) :& ((lb_z :<= -maxdouble())             :|
	          (ub_z :>= maxdouble()) :| ((lb_z :< 0) :& (ub_z :> 0)))
	fix     = bounded :* (free :& (! in_F :| (z_0 :!= 0)))
	fat     = fix
	zhat0   = J(n,1,0)
	zhat    = z_0
	z       = z_0
	r_out   = J(m,1,1)                                 // zero rows
	rank    = 0
	svs     = J(0,1,.); rhos = J(0,1,.); tvs = J(0,1,.)
	kkts    = J(0,1,.); eqs  = J(0,1,.)
	step1   = "converged"; fin = ""; names = ""; retry = ""; s_1 = ""
	n_run   = 0; n_pol = 0; n_inc = 0
	for (kb = 1; kb <= n_blk; kb++) {
		R            = selectindex(br :== kb)
		Jc           = selectindex(bc :== kb)
		obj          = CLSPL2()
		obj.A_base   = this.A[R, Jc]
		obj.C_idx    = rows(R), rows(Jc)               // all columns in x
		obj.S_idx    = rows(Jc) + 1, rows(Jc)          // (no S)
		obj.quiet    = this.quiet
		obj.sub      = 1
		obj.cut_w    = cut
		obj.solve("", J(0,0,.), J(0,0,.), J(0,0,.), this.b[R], ., ., ., .,
		          ., 1, diag(diagonal(this.Z)[Jc]), this.rcond,
		          this.tolerance, this.iteration_limit, this.final,
		          this.cond_tolerance, lb_z[Jc], ub_z[Jc], 0, this.scale)
		zhat0[Jc]    = obj.zhat0
		zhat[Jc]     = obj.zhat
		z[Jc]        = obj.z
		fix[Jc]      = obj.fixed
		fat[Jc]      = obj.fixed_at
		rank         = rank + obj.rank
		r_out[R]     = J(rows(R),1,0)
		svs          = svs  \ obj.sv_discarded
		rhos         = rhos \ (obj.rho < . ? obj.rho : 0)
		tvs          = tvs  \ obj.tol_v
		kkts         = kkts \ obj.kkt_error
		eqs          = eqs  \ obj.eq_error
		if (step1 == "converged" & obj.step1 != "converged")
			step1 = obj.step1
		if (fin == "" & substr(obj.final_status, 1, 8) == "fallback")
			fin = obj.final_status
		n_inc = n_inc + (obj.final_status == "optimal_inaccurate")
		if (kb == 1) s_1 = obj.solver
		if (substr(obj.solver, 1, 4) != "none") {      // the solvers that ran
			n_run = n_run + 1
			n_pol = n_pol + (obj.polish == "True")
			if (! strpos("|" + names + "|", "|" + obj.solver + "|"))
				names = names + (names != "" ? "|" : "") + obj.solver
		}
		if (obj.retry != "") retry = retry + (retry != "" ? "; " : "")       +
		                             obj.retry
	}
	if (fin == "") fin = n_inc ? "optimal_inaccurate" : "optimal"
	svs               = sort(svs, -1)
	this.zhat0        = zhat0
	this.zhat         = zhat
	this.z            = z
	this.rank         = rank
	this.sv_discarded = svs \ J(max((0, min((m, n)) - rank - rows(svs))),1,0)
	this.fixed        = fix
	this.fixed_at     = fat
	this.n_fixed      = sum(fix)
	this.r            = 1
	this.nrmse        = this.nrmse_(this.b - this.A * z, this.b)
	this.step1        = step1
	if (this.final) {
		this.rho          = this.norm2_(rhos \ this.sel_(this.b, r_out))
		this.rho_source   = bounded ? "bvls" : "pinv"
		this.final_status = fin
		this.solver       = names != "" ? subinstr(names, "|", ", ", .) : s_1
		this.retry        = retry
		this.polish       = n_run & n_pol == n_run ? "True" : "False"
		this.tol_v        = max(tvs)
		this.eq_error     = this.norm2_(eqs)
	} else {
		this.rho          = .
		this.rho_source   = "skipped"
		this.final_status = "skipped"
		this.solver       = ""
		this.retry        = ""
		this.polish       = ""
		this.tol_v        = .
		this.eq_error     = .
	}
	this.kkt_error   = max(kkts)
	this.residual    = this.norm2_(this.b - this.A * z)
	this.bound_error = max((rowmax((lb_z - z, z - ub_z)) \ 0))
}

`VV' CLSPL2::warn_range_(`RM' A, `RV' u, `RV' b)                   /* private */
{
	/*
		--
		warn_range_(A, u, b)
		                      -  -
		a note if, in a connected block of A (its exact nonzeros), the
		scales of the rows (|A|·|u| + |b|)_i differ by more than 1e12 (the
		supported range): its small rows are then met only to the rounding
		of its large ones (about eps times their scale, which exceeds 1e-4
		of the small rows' own terms), and their fit may be inaccurate. A
		row counts if b_i ≠ 0 or its terms exceed the rounding level 30·eps
		of the block's largest row (a zero total of cells at 0 is no small
		row)

		returns: N/A
	*/
	`RS' k, i, rate
	`RV' lab_r, lab_c, a_u, b_a, t, top, low, use
	if (! rows(A) | ! cols(A)) return
	k    = this.components_(A, lab_r, lab_c)
	a_u  = abs(A) * abs(u)
	b_a  = abs(b)
	t    = a_u + b_a
	top  = J(k,1,0)
	low  = J(k,1,.)
	for (i = 1; i <= rows(A); i++) {
		if (lab_r[i]) top[lab_r[i]] = max((top[lab_r[i]], t[i]))
	}
	use  = J(rows(A),1,0)
	for (i = 1; i <= rows(A); i++) {
		if (! lab_r[i]) continue
		use[i] = t[i] > 0 & (b_a[i] > 0 | a_u[i] > 30 * epsilon(1)          *
		                                          top[lab_r[i]])
		if (use[i]) low[lab_r[i]] = min((low[lab_r[i]], t[i]))
	}
	if (! any(use)) return
	rate = 1
	for (i = 1; i <= k; i++) {
		if (low[i] < . & low[i] > 0) rate = max((rate, top[i] / low[i]))
	}
	if (rate > 1e12)
		this.warn("the rows of a connected block of A differ in scale by a "  +
		          "factor of " + strtrim(strofreal(rate, "%9.1e")) + " (> "    +
		          "1e+12): its small rows are met only to the rounding of "    +
		          "its large ones, and their fit may be inaccurate")
}

`RV' CLSPL2::refine_(`RM' A, `RV' b, `RM' L1, `TM' s, `RM' L2)   /* private */
{
	/*
		--
		x = `RV' refine_(A, b, L1, s, L2)
		                      -  -
		least-squares solution x = L2·((L1·b) / s) of A·x ≈ b (a linear map,
		e.g. V_k·S_k⁻¹·U_kᵀ), refined once: the residual b − A·x of every row
		is solved again (iterative refinement), and the correction is kept
		if no row's residual grows by more than its rounding, 10·eps·(n_i +
		1)·(|A|·|x| + |b|)_i (n_i: the nonzero coefficients of row i), and x
		stays finite. A solve through an orthonormal basis or an SVD of A
		mixes its rows at the rounding level of the largest ones; the
		correction solves the residual of each row in its own scale. It
		lies in the range of the map, e.g. a minimum-norm solution stays one

		returns: (x)                                                     (n x 1)
	*/
	`RV' x, x_1, r_0, r_1, t
	x   = L2 * ((L1 * b) :/ s)
	r_0 = b - A * x
	x_1 = x + L2 * ((L1 * r_0) :/ s)
	r_1 = b - A * x_1
	t   = abs(A) * abs(x_1) + abs(b)
	if (hasmissing(x_1)) return(x)
	if (! rows(b))       return(x_1)
	if (all(abs(r_1) :<= abs(r_0) + 10 * epsilon(1) * (rowsum(A :!= 0) :+ 1)  :*
	        t)) return(x_1)
	return(x)
}

`RV' CLSPL2::colnorm_(`RM' A)                                      /* private */
{
	/*
		--
		c = `RV' colnorm_(A)
		                      -  -
		Euclidean length of each column of A, without overflow or underflow
		(Mata's norm() of a vector is scaled), 0 for a column of no rows

		returns: (c)                                                     (n x 1)
	*/
	`RS' j
	`RV' c
	c = J(cols(A),1,0)
	if (! rows(A)) return(c)
	for (j = 1; j <= cols(A); j++) c[j] = norm(A[., j])
	return(c)
}

`RV' CLSPL2::dcol_(`RM' AZ)                                        /* private */
{
	/*
		--
		d = `RV' dcol_(AZ)
		                      -  -
		column factors of the scaling D = diag(d): 1/‖(A·Z)_j‖₂ with
		range-safe column lengths (1 for a zero column) if scale = 1, else 1
		(the squares of the lengths gave d = 1 at s = 1e-170 and d = 0, rank
		0, at s = 1e155 for C = [[s, 2s]])

		returns: (d)                                                     (n x 1)
	*/
	`RV' c
	if (! this.scale) return(J(cols(AZ),1,1))
	c = this.colnorm_(AZ)
	return(1 :/ (c + (c :<= 0)))
}

`RS' CLSPL2::rtol_(`RM' A)                                         /* private */
{
	/*
		--
		c = `RS' rtol_(A)
		                      -  -
		relative singular-value cutoff of A_k: sqrt(max(m, n)·ε) for rcond =
		0 (m: the rows that are not exactly zero), tolerance for −1, else
		rcond

		returns: (c)                                                     (1 x 1)
	*/
	if (this.rcond == -1) return(this.tolerance)
	if (this.rcond !=  0) return(this.rcond)
	return(sqrt(max((rows(A), cols(A))) * epsilon(1)))
}

`RV' CLSPL2::flrow_(`RV' u)                                        /* private */
{
	/*
		--
		f = `RV' flrow_(u)
		                      -  -
		absolute floor fl_i of the tolerance of each row of A_k·u = w* in
		Step 2: the rounding of its unknowns, 10·eps·(|A_k|·σ)_i, plus the
		noise of a truncated A_k (singular values discarded), 30·eps·
		(|U_k|·S_k·|V_k|ᵀ·|u|)_i

		returns: (f)                                                     (m x 1)
	*/
	if (! this.fl_trunc) return(this.fl_rnd)
	return(this.fl_rnd + 30 * epsilon(1) * (this.fl_Ua * (this.fl_sk          :*
	                                        (this.fl_Va' * abs(u)))))
}

`RS' CLSPL2::esol_(`RV' u)                                         /* private */
{
	/*
		--
		e = `RS' esol_(u)
		                      -  -
		error of u in the units of u, ‖A_k⁺·(A_k·u − w*)‖₂ = ‖S_k⁻¹·U_kᵀ·
		(A_k·u − w*)‖₂ (along a small singular value, a large error in u
		changes A_k·u only slightly)

		returns: (e)                                                     (1 x 1)
	*/
	if (! rows(this.fl_sk)) return(0)
	return(this.norm2_((this.p_U' * (this.p_A * u - this.p_w)) :/ this.fl_sk))
}

`RS' CLSPL2::rrow_(`RV' u, `RS' c)                                 /* private */
{
	/*
		--
		r = `RS' rrow_(u, c)
		                      -  -
		largest ratio of the error of a row of A_k·u = w* to its tolerance
		c·(|A_k|·|u| + |w*|)_i + fl_i (≤ 1: every row met in its own terms;
		‖A_k·u − w*‖₂, in the scale of the largest rows, does not see a small
		row that is unmet by 100 %)

		returns: (r)                                                     (1 x 1)
	*/
	`RV' t
	if (! rows(this.p_A)) return(0)
	t = c * (abs(this.p_A) * abs(u) + abs(this.p_w)) + this.flrow_(u)
	return(max((abs(this.p_A * u - this.p_w) :/ rowmax((t,
	            J(rows(t),1,smallestdouble()))) \ 0)))
}

`RS' CLSPL2::rowratio_(`RV' u)                                     /* private */
{
	/*
		--
		r = `RS' rowratio_(u)
		                      -  -
		largest ratio of the error of a row of A_k·u = w* to its rounding
		level, 10·eps·(n_i + 1)·(|A_k|·|u| + |w*|)_i + fl_i (n_i: the entries
		of row i above the noise, max(m, n)·eps·max|A_k|; ≤ 1: every row met
		in its own terms)

		returns: (r)                                                     (1 x 1)
	*/
	`RV' t, nnz
	`RM' A_abs
	if (! rows(this.p_A)) return(0)
	A_abs = abs(this.p_A)
	nnz   = rowsum(A_abs :> max((rows(A_abs), cols(A_abs))) * epsilon(1)     *
	               max((vec(A_abs) \ 0)))
	t     = 10 * epsilon(1) * (nnz :+ 1) :* (A_abs * abs(u) + abs(this.p_w))  +
	        this.flrow_(u)
	return(max((abs(this.p_A * u - this.p_w) :/ rowmax((t,
	            J(rows(t),1,smallestdouble()))) \ 0)))
}

`RS' CLSPL2::polish_(`RM' A, `RM' U, `RV' w, `RV' u0, `RV' u, `RV' lb,
					 `RV' ub, `RV' tol, `RV' tol_set, `RS' tol_eq,
					 `RS' tol_f, `RS' tol_row, `RV' u_out)         /* private */
{
	/*
		--
		ok = `RS' polish_(A, U, w, u0, u, lb, ub, tol, tol_set, tol_eq, tol_f,
		                  tol_row, u_out)
		                      -  -
		polish a Step 2 solution u (α = 1) on its active set. The components
		within tol_set (then sqrt(tol_set·tol), then tol; one value per
		component) of a finite bound are fixed at it, and u0 is projected
		onto A·u = w on the free set (in the basis U of the range of A). The
		result is kept if its bound violation and the KKT sign violation
		are ≤ tol, ‖A·u − w‖₂ ≤ tol_eq (. = not checked), every row
		satisfies |A·u − w|_i ≤ tol_row·(|A|·|u| + |w|)_i + fl_i and its
		objective ‖u − u0‖₂² exceeds that of u by at most tol_f. A candidate
		that fails the check of the rows has the components it fixed in its
		unmet rows (not those with lb = ub, nor those whose entries there
		are rounding noise, ≤ n·eps·max|A|, n = max(m, n)) released and is
		projected again; then the components that cross a bound by more than
		tol are fixed again and those whose multipliers have the wrong sign
		are released, until an active set repeats (at most 21 sets of each
		detection). A candidate reached by a release is kept only if it
		meets the rows and the sign conditions at the rounding level (each
		row within 10·n·eps of its terms plus fl_i; each multiplier within
		100·n·eps of its own terms plus the largest ones, its coefficients
		at the rounding noise ignored). If none is kept, of the first
		candidates that failed only the rows, the one with the smallest
		largest ratio of a row's error to its tolerance is returned, not as
		polished, if that ratio is smaller than for u. The sign conditions
		are found by the linear program min max(−μ/d) over the free equality
		multipliers (lp_()).

		returns: (1 if polished, else 0) and the point u_out
	*/
	`RS' n, m, eps, f_max, e_r, e_c, a_tiny, r_min, it_s, n_seen, rel_c, q,
	     c_try, mx, e_ok, n_I
	`RV' u_s, u_min, at_lb, at_ub, F, I, u_p, iF, iN, iI, s_F, kk, lo, hi,
	     u_c, y, sg, h, dd, t, mu, r_i, rel, x_lp, tol_s, c_d
	`RM' A_abs, B, BF, U_F, Vt_F, P_inv, N, G
	`SS' key
	`CC' AssociativeArray scalar seen
	u_s    = u
	n      = rows(u_s)
	m      = rows(A)
	eps    = epsilon(1)
	f_max  = sum((u_s - u0):^2) + tol_f                // not worse than u
	e_r    = 100 * max((m, n)) * eps                   // rounding levels of a
	e_c    =  10 * max((m, n)) * eps                   // multiplier and a row
	A_abs  = abs(A)
	a_tiny = max((m, n)) * eps * max((vec(A_abs) \ 0))
	r_min  = .
	u_min  = J(0,1,.)
	B      = U' * A                                    // A in the U_k basis
	// the middle threshold separates, e.g. a cell of 0 that a solver left
	// at 2·tolerance from a cell of 51 within tol_set of the bound 0
	for (it_s = 1; it_s <= 3; it_s++) {
		tol_s = it_s == 1 ? tol_set : (it_s == 2 ? sqrt(tol_set :* tol) : tol)
		at_lb = (lb :> -maxdouble()) :& (u_s - lb :<= tol_s)
		at_ub = (ub :<  maxdouble()) :& (ub - u_s :<= tol_s) :& ! at_lb
		seen  = AssociativeArray()                     // active sets tried
		n_seen = 0
		while (n_seen <= min((2 * n, 20))) {           // ≤ 21 sets
			key = invtokens(strofreal((at_lb \ at_ub)'), "")
			if (seen.exists(key)) break
			seen.put(key, 1)
			n_seen = n_seen + 1
			rel_c  = n_seen > 1                        // after a release
			// projection on F; a near-null direction of B_F can move u_F
			// far along it, so the objective is checked as well
			F      = ! (at_lb :| at_ub)                // free set
			I      = (! F) :& (lb :< ub)               // sign conditions
			u_p    = at_lb :* lb + at_ub :* ub + F :* u_s
			iF     = this.ix_(F)
			iN     = this.ix_(! F)
			BF     = B[., iF]
			if (rows(BF) & cols(BF)) this.svd_(BF, U_F, s_F, Vt_F)
			else {
				U_F = J(rows(B),0,0); s_F = J(0,1,0); Vt_F = J(0,cols(BF),0)
			}
			kk     = this.ix_(s_F :> max((rows(BF), cols(BF))) * eps        *
			                   max((s_F \ 0)))         // cutoff of pinv_()
			P_inv  = (Vt_F[kk, .]' :/ this.g_(s_F, kk)') * U_F[., kk]'
			if (length(iF))
				u_p[iF] = this.g_(u0, iF) + P_inv * (U' * (w - (length(iN)
				          ? A[., iN] * u_p[iN] : J(m,1,0)))                   -
				          BF * this.g_(u0, iF))
			lo     = F :& (u_p :< lb - tol)            // bound violated
			hi     = F :& (u_p :> ub + tol) :& ! lo
			if (rel_c & any(lo :| hi)) {               // fixed again
				at_lb = at_lb :| lo
				at_ub = at_ub :| hi
				continue
			}
			u_c    = this.clip(u_p, lb, ub)            // verify the clipped
			if (any(lo :| hi) | sum((u_c - u0):^2) > f_max) break
			e_ok   = tol_eq >= . ? 1 : this.norm2_(A * u_c - w) <= tol_eq
			// bound multipliers μ = h − G·t ≥ 0 (t: free equality
			// multipliers) within tol, after a release within the rounding
			// level of their terms |u − u0| + |B|ᵀ·|y|
			y      = (length(iF) ? P_inv' * (this.g_(u_p, iF) - this.g_(u0, iF))
			                     : J(rows(B),1,0))
			N      = this.null_(U_F[., kk]')           // B_Fᵀ·N = 0
			iI     = this.ix_(I)
			n_I    = length(iI)
			sg     = this.g_(2 * at_lb :- 1, iI)
			h      = sg :* this.g_(u_p - u0 - B' * y, iI)
			G      = sg :* (B[., iI]' * N)
			if (rel_c)                                 // rounding noise of G
				G  = G :* (abs(G) :> e_r * (abs(B[., iI]') * abs(N)))
			q      = cols(N)
			t      = J(q,1,0)
			dd     = this.g_(abs(u_p - u0) + abs(B') * abs(y), iI)
			dd     = rel_c ? e_r * (dd :+ max((dd \ 0))) : this.g_(tol, iI)
			// min max(−μ/d); a first candidate first unscaled
			for (c_try = (rel_c ? 2 : 1); c_try <= 2; c_try++) {
				if (! (n_I & q & any(h - G * t :< -dd))) break
				c_d = c_try == 1 ? J(n_I,1,1) : dd
				if (! this.lp_((J(q,1,0) \ 1), (G :/ c_d, J(n_I,1,-1)),
				               h :/ c_d, q, x_lp)) t = x_lp[1::q]
			}
			mu     = h - G * t
			if (! rel_c & any(mu :< -dd)) break        // wrong signs
			// rows within tol_row (first candidate) or the rounding level
			r_i    = abs(A * u_c - w) :/ rowmax(((rel_c ? e_c : tol_row)       *
			         (A_abs * abs(u_c) + abs(w)) + this.flrow_(u_c),
			         J(m,1,smallestdouble())))
			mx     = max((r_i \ 0))
			if (e_ok & mx <= 1 & (! n_I | all(mu :>= -dd))) {
				u_out = u_c
				return(1)
			}
			if (! rel_c & e_ok & mx < r_min) {
				u_min = u_c
				r_min = mx
			}
			// a component fixed here, not by lb = ub, that an unmet row
			// needs is released, after a release also one with a wrong sign
			rel    = (colsum((A_abs :> a_tiny) :* (r_i :> 1)) :> 0)'
			if (n_I) rel[iI] = rel[iI] :| (mu :< -dd)
			rel    = rel :& I
			if (! any(rel)) break
			at_lb  = at_lb :& ! rel
			at_ub  = at_ub :& ! rel
		}
	}
	// no first candidate meets every row: the one closest to them, if it is
	// closer than u, not as polished
	if (rows(u_min)) {
		r_i = abs(A * u_s - w) :/ rowmax((tol_row * (A_abs * abs(u_s)         +
		      abs(w)) + this.flrow_(u_s), J(m,1,smallestdouble())))
		if (r_min < max((r_i \ 0))) {
			u_out = u_min
			return(0)
		}
	}
	u_out = u_s
	return(0)
}

`RM' CLSPL2::null_(`RM' X)                                         /* private */
{
	/*
		--
		N = `RM' null_(X)
		                      -  -
		orthonormal basis of the null space of X (scipy.linalg.null_space:
		the cutoff max(m, n)·ε·σ_max), the identity for a X with no rows

		returns: (N)                                                (n x k)
	*/
	`RS' k
	`RV' s
	`RM' U, Vt
	if (! rows(X)) return(I(cols(X)))
	if (! cols(X)) return(J(0,0,.))
	fullsvd(X, U, s, Vt)
	k = sum(s :> max((rows(X), cols(X))) * epsilon(1) * max((s \ 0)))
	if (k >= cols(X)) return(J(cols(X),0,0))
	return(Vt[(k + 1)::cols(X), .]')
}

`RV' CLSPL2::lstsq_(`RM' A, `RV' b)                                /* private */
{
	/*
		--
		x = `RV' lstsq_(A, b)
		                      -  -
		minimum-norm least-squares solution (numpy.linalg.lstsq, the cutoff
		max(m, n)·ε·σ_max)

		returns: (x)                                                     (n x 1)
	*/
	`RV' s, k
	`RM' U, Vt
	if (! rows(A) | ! cols(A)) return(J(cols(A),1,0))
	this.svd_(A, U, s, Vt)
	k = this.ix_(s :> max((rows(A), cols(A))) * epsilon(1) * max((s \ 0)))
	return(Vt[k, .]' * ((U[., k]' * b) :/ this.g_(s, k)))
}

`RS' CLSPL2::polish_en_(`RM' B, `RV' w, `RV' u_in, `RV' u0, `RV' lb,
						`RV' ub, `RV' u_out)                       /* private */
{
	/*
		--
		ok = `RS' polish_en_(B, w, u, u0, lb, ub, u_out)
		                      -  -
		exact Step 2 point (α = 1) by a primal active-set method from the
		verified point u (the exact polish of pyclsp, _polish_en): min
		‖u − u0‖₂² s.t. B·u = w, lb ≤ u ≤ ub. Each cell is fixed (on a bound
		or on its anchor, the kink of the Elastic Net) or free. On the free
		set F, the equality problem is solved for the correction of u: its
		rows by B_F⁺ (singular values of B_F below 10·max(m, n)·eps·‖B‖₂,
		the noise of a truncated SVD, dropped), then two passes of
		refinement of the rows and of the free conditions, each residual
		exact to its own terms. A step that would cross a bound (or the
		anchor) stops there and fixes that cell; at a full step, cells that
		end on (or by noise across) a bound or their anchor are fixed there,
		and then the most violated bound or anchor condition is released,
		one at a time. Rows that the free set cannot meet release one fixed
		cell in them. A repeated active set switches the release to Bland's
		rule. Every tolerance is componentwise: a row is met within 10·eps·
		(n_i + 1) of its own terms (n_i: its entries) plus fl_i; a cell is
		on a bound or its anchor within t_j, the rounding level of its own
		value and anchor plus the largest move that keeps each of its rows
		within its tolerance; a step below the rounding level of the cell
		does not block; a KKT condition holds within the rounding level of
		its own terms and of the multipliers λ (as propagated from the free
		conditions), plus 2 times that of its cell. If λ is not unique, it
		is shifted on the null space of B_Fᵀ by the linear program of
		lp_abs_(). Fails ("cycle", "limit", "overfixed", "free unmet",
		"rows") with 0.

		returns: (1 if polished, else 0) and the point u_out
	*/
	`RS' n, m, eps, it, it_max, a_tiny, s_cut, bland, n_F, rows_ok, j, tau,
	     j_b, r_c
	`RV' u, nnz_r, nnz_c, fix, at_lb, at_ub, kink, free, s, need, res, iF,
	     s_F, kk, n_V, d_F, p, u_r, u_n, r_n, bad, q_r, ii, g_r, okv, d_r,
	     g, lam, r_d, ex, t_b, t_u, t_k, acc, u_t, l_lb, l_ub, l_k, il, d,
	     g_F, T_F, v, e, e2, l2, v2, dl, e_nf, er, own, al
	`RM' B_abs, big, B_F, U_F, Vt_F, U_k, V_k, P, P_abs, V_abs, N, Qf, Rf
	`SS' key, kind
	`CC' AssociativeArray scalar seen
	B_abs  = abs(B)
	m      = rows(B)
	n      = cols(B)
	eps    = epsilon(1)
	u      = u_in
	it_max = 4 * n + 20
	// entries above the rounding noise of a truncated SVD (as in polish_())
	a_tiny = max((m, n)) * eps * max((vec(B_abs) \ 0))
	big    = B_abs :> a_tiny
	nnz_r  = rowsum(big)
	nnz_c  = colsum(big)'
	s_cut  = 10 * max((m, n)) * eps * (m & n ? max(svdsv(B)) : 0)
	this.en_tcell_(B_abs, big, nnz_r, w, u0, u, t_b, t_u)
	// fixed (lb = ub), lower, upper, anchor (kink) and free sets, a u_j
	// within t_b of a bound (the nearer one) or t_u of u0_j counting as on
	// it
	fix    = lb :>= ub
	at_lb  = (! fix) :& (lb :> -maxdouble()) :& (u - lb :<= t_b)          :&
	         (u - lb :<= ub - u)
	at_ub  = (! fix) :& (ub :<  maxdouble()) :& (ub - u :<= t_b) :& ! at_lb
	kink   = ! (fix :| at_lb :| at_ub) :& (abs(u - u0) :<= t_u)
	free   = ! (fix :| at_lb :| at_ub :| kink)
	s      = sign(u - u0)
	u      = (fix :| at_lb) :* lb + at_ub :* ub + kink :* u0 + free :* u
	seen   = AssociativeArray()
	bland  = 0                                         // anti-cycling rule
	need   = J(n,1,0)                                  // released for rows
	for (it = 1; it <= it_max; it++) {
		res     = w - B * u
		er      = this.en_erow_(B_abs, nnz_r, w, u)
		rows_ok = ! m | all(abs(res) :<= er)           // rows met at u
		key     = invtokens(strofreal((free \ at_lb \ at_ub)'), "") + "|"   +
		          invtokens(strofreal(this.sel_(s, free)'), ",") + "|"         +
		          strofreal(rows_ok)
		if (seen.exists(key)) {
			// a degenerate vertex: the smallest violated index is released
			// from now on (Bland)
			if (bland) return(0)                       // (cycle)
			bland = 1
			seen  = AssociativeArray()
		}
		seen.put(key, 1)
		iF    = this.ix_(free)
		n_F   = length(iF)
		B_F   = B[., iF]
		if (n_F & m) this.svd_(B_F, U_F, s_F, Vt_F)
		else {
			U_F = J(m,0,0); s_F = J(0,1,0); Vt_F = J(0,n_F,0)
		}
		// A_k (a truncated SVD) carries noise of eps·‖A_k‖ in each entry
		kk    = this.ix_(s_F :> max((max((m, n_F)) * eps * max((s_F \ 0)),
		                             s_cut)))
		U_k   = U_F[., kk]
		V_k   = Vt_F[kk, .]'
		P     = (V_k :/ this.g_(s_F, kk)') * U_k'      // B_F⁺
		P_abs = abs(P)
		V_abs = abs(V_k)
		n_V   = colsum(V_k :!= 0)' :+ cols(V_k)
		d_F   = this.g_(u, iF) - this.g_(u0, iF)
		// the rows: a minimum-norm step, refined twice
		p     = P * res
		for (r_c = 1; r_c <= 2; r_c++) {
			u_r     = u
			if (n_F) u_r[iF] = u_r[iF] + p
			p       = p + P * (w - B * u_r)
		}
		// rows that the free set cannot meet in their own terms: one cell
		// fixed in them is released
		u_n   = u
		if (n_F) u_n[iF] = u_n[iF] + p
		r_n   = w - B * u_n
		bad   = abs(r_n) :> this.en_erow_(B_abs, nnz_r, w, u_n)
		if (any(bad)) {
			// their residual that the free set cannot remove (on the null
			// space of B_Fᵀ) and the rows that share it
			q_r = r_n - U_k * (U_k' * r_n)
			ii  = this.ix_(bad :| (abs(q_r) :>= 1e-3                       *
			                       max(abs(this.sel_(q_r, bad)))))
			// the cell whose move reduces it most and is allowed: an anchor
			// in either direction, a bound only inwards
			g_r = B[ii, .]' * q_r[ii]
			okv = (colsum(big[ii, .]) :> 0)' :& (kink :| (at_lb :& g_r :> 0)  :|
			                                     (at_ub :& g_r :< 0))
			if (! any(okv)) return(0)                  // (overfixed)
			j   = selectindex(okv :* abs(g_r) - ! okv :== max(okv :* abs(g_r) -
			                                             ! okv))[1]
			if (kink[j]) {
				s[j]     = sign(g_r[j])
				kink[j]  = 0
			} else if (at_lb[j]) {
				s[j]     = sign(lb[j] - u0[j])
				if (s[j] == 0) s[j] = 1
				at_lb[j] = 0
			} else {
				s[j]     = sign(ub[j] - u0[j])
				if (s[j] == 0) s[j] = -1
				at_ub[j] = 0
			}
			free[j] = 1
			need[j] = 1
			continue
		}
		// the null-space part from d_F; then two passes of refinement of
		// the rows and of the free conditions (by their residual after the
		// fit of λ)
		if (n_F) {
			p = p - (d_F - V_k * (V_k' * d_F))
			for (r_c = 1; r_c <= 2; r_c++) {
				u_r     = u
				u_r[iF] = u_r[iF] + p
				d_r     = u_r[iF] - u0[iF]
				g       = 2 * d_r
				lam     = -P' * g
				lam     = lam - P' * (g + B_F' * lam)
				r_d     = g + B_F' * lam
				ex      = 4 * eps * (nnz_c[iF] :+ 2) :* (2 * abs(d_r)       +
				          B_abs[., iF]' * abs(lam))
				p       = p + P * (w - B * u_r)                             -
				          this.en_null_(r_d, ex, V_k, V_abs, n_V) / 2
			}
		}
		this.en_tcell_(B_abs, big, nnz_r, w, u0, u, t_b, t_u)
		// rounding level of a step on a free cell: t_j, or B_F⁺ applied to
		// the tolerances of the rows
		acc = t_u
		own = 4 * eps * (abs(u) + abs(u0))
		if (n_F) acc[iF] = rowmax((acc[iF], own[iF] + P_abs                  *
		                           this.en_erow_(B_abs, nnz_r, w, u)))
		if (n_F & any(p :!= 0)) {
			tau = this.ratio_test_(u, p, u0, lb, ub, s, free, 1, acc, j_b,
			                       kind)
			u_t     = u
			u_t[iF] = u[iF] + tau * p
			u[iF]   = this.clip(u_t[iF], lb[iF], ub[iF])
			if (j_b) {
				this.move_(j_b, kind, u, lb, ub, u0, at_lb, at_ub, kink, free,
				           t_u[j_b])
				continue
			}
			// a full step: free cells on (or by noise across) a bound or
			// their anchor are fixed there; a cell released for the rows
			// only if across
			this.en_tcell_(B_abs, big, nnz_r, w, u0, u, t_b, t_u)
			t_b  = t_b :* ! need
			t_k  = t_u :* ! need
			l_lb = free :& (lb :> -maxdouble()) :& (u_t - lb :<= t_b)
			l_ub = free :& (ub :<  maxdouble()) :& (ub - u_t :<= t_b) :& ! l_lb
			l_k  = free :& ! (l_lb :| l_ub) :& (s :* (u_t - u0) :<= t_k)
			if (any(l_lb :| l_ub :| l_k)) {
				il = this.ix_(l_lb :| l_ub :| l_k)
				for (j = 1; j <= rows(il); j++) {
					this.move_(il[j], l_lb[il[j]] ? "lb" : (l_ub[il[j]] ? "ub"
					           : "kink"), u, lb, ub, u0, at_lb, at_ub, kink,
					           free, t_u[il[j]])
				}
				continue
			}
			acc = t_u
			own = 4 * eps * (abs(u) + abs(u0))
			acc[iF] = rowmax((acc[iF], own[iF] + P_abs                       *
			                  this.en_erow_(B_abs, nnz_r, w, u)))
		}
		// multipliers of the free conditions (consistent at a full step)
		d   = u - u0
		g_F = 2 * this.g_(d, iF)
		lam = n_F ? -P' * g_F : J(m,1,0)
		for (r_c = 1; r_c <= 2; r_c++) {               // refinement, as above
			if (n_F) lam = lam - P' * (g_F + B_F' * lam)
		}
		// rounding level of each condition: of its own terms, of λ (B_F⁺ᵀ
		// applied to that of the free conditions) and 2·acc_j
		T_F = (this.g_(nnz_c, iF) :+ 2) :* (2 * abs(this.g_(d, iF))         +
		      B_abs[., iF]' * abs(lam))
		al  = this.en_allow_(B_abs, nnz_c, d, lam, P_abs, T_F, acc)
		v   = B' * lam
		e   = this.en_viol_(v, d, at_lb, at_ub, kink, free) :/ al
		if (max((this.sel_(e, ! free) \ 0)) > 1 & m) {
			// λ is not unique: the null space of B_Fᵀ (with the cutoff of
			// B_F⁺)
			if (n_F & cols(U_k)) {
				qrd(U_k, Qf, Rf)
				N = cols(U_k) < m ? Qf[., (cols(U_k) + 1)..m] : J(m,0,0)
			} else N = I(m)
			if (cols(N)) {
				if (this.lp_abs_(B, N, v, d, at_lb, at_ub, kink, dl)) {
					// the free conditions refitted
					l2 = lam + dl
					if (n_F) l2 = l2 - P' * (g_F + B_F' * l2)
					v2 = B' * l2
					e2 = this.en_viol_(v2, d, at_lb, at_ub, kink, free)      :/
					     this.en_allow_(B_abs, nnz_c, d, l2, P_abs, T_F, acc)
					// by the sum (as the LP); the free conditions must stay
					// met
					if (sum(e2) < sum(e) & max((this.sel_(e2, free) \ 0))   <=
					    max((1, max((this.sel_(e, free) \ 0))))) {
						v = v2
						e = e2
					}
				}
			}
		}
		if (max((e \ 0)) <= 1) {
			if (any(abs(w - B * u) :> this.en_erow_(B_abs, nnz_r, w, u)))
				return(0)                              // (rows)
			u_out = u
			return(1)
		}
		// release the most violated bound or anchor condition
		e_nf = (kink :| at_lb :| at_ub) :* e - ! (kink :| at_lb :| at_ub)
		j    = (bland & any(e_nf :> 1) ? selectindex(e_nf :> 1)[1]
		                               : selectindex(e_nf :== max(e_nf))[1])
		if (e_nf[j] <= 1) return(0)                    // (free unmet)
		if (kink[j]) {
			s[j]     = -sign(v[j] + 2 * d[j])
			kink[j]  = 0
		} else if (at_lb[j]) {
			s[j]     = abs(lb[j] - u0[j]) > t_u[j] ? sign(lb[j] - u0[j]) : 1
			at_lb[j] = 0
		} else {
			s[j]     = abs(ub[j] - u0[j]) > t_u[j] ? sign(ub[j] - u0[j]) : -1
			at_ub[j] = 0
		}
		free[j] = 1
	}
	return(0)                                          // (limit)
}

`RV' CLSPL2::en_erow_(`RM' B_abs, `RV' nnz_r, `RV' w, `RV' v)      /* private */
{
	/*
		--
		e = `RV' en_erow_(B_abs, nnz_r, w, v)
		                      -  -
		rounding level of each row of B·v = w at v, 10·eps·(n_i + 1)·(|B|·|v|
		+ |w|)_i + fl_i

		returns: (e)                                                     (m x 1)
	*/
	return(10 * epsilon(1) * (nnz_r :+ 1) :* (B_abs * abs(v) + abs(w))       +
	       this.flrow_(v))
}

`VV' CLSPL2::en_tcell_(`RM' B_abs, `RM' big, `RV' nnz_r, `RV' w, `RV' u0,
					   `RV' v, `RV' t_b, `RV' t_u)                 /* private */
{
	/*
		--
		en_tcell_(B_abs, big, nnz_r, w, u0, v, t_b, t_u)
		                      -  -
		rounding level of each cell at v on a bound (of its value, t_b) and
		on its anchor (also of its anchor, t_u), plus the largest move that
		keeps each of its rows within its tolerance

		returns: t_b and t_u                                             (n x 1)
	*/
	`RV' rho, e
	if (rows(B_abs)) {
		e   = this.en_erow_(B_abs, nnz_r, w, v)
		rho = editmissing(colmin((big :* e) :/ (big :* B_abs))', 0)
	} else rho = J(rows(v),1,0)
	t_b = 4 * epsilon(1) * abs(v) + rho
	t_u = 4 * epsilon(1) * (abs(v) + abs(u0)) + rho
}

`RV' CLSPL2::en_null_(`RV' x, `RV' ex, `RM' V_k, `RM' V_abs, `RV' n_V)
																   /* private */
{
	/*
		--
		q = `RV' en_null_(x, ex, V_k, V_abs, n_V)
		                      -  -
		N·Nᵀ·x = x − V_k·V_kᵀ·x with its entries at the rounding level of
		their terms (ex: that of x) set to 0

		returns: (q)                                                   (n_F x 1)
	*/
	`RV' q, rnd
	q   = x - V_k * (V_k' * x)
	rnd = ex + V_abs * (V_abs' * ex) + 2 * epsilon(1) * (abs(x)               +
	      V_abs * (n_V :* (V_abs' * abs(x))))
	return((abs(q) :> rnd) :* q)
}

`RV' CLSPL2::en_viol_(`RV' v, `RV' d, `RV' at_lb, `RV' at_ub, `RV' kink,
					  `RV' free)                                   /* private */
{
	/*
		--
		e = `RV' en_viol_(v, d, at_lb, at_ub, kink, free)
		                      -  -
		violation of each KKT condition (α = 1) in absolute (gradient)
		units, for v = Bᵀ·λ: |2·d_j + v_j| for a free cell or on its anchor,
		the part of −(2·d_j + v_j) above 0 at a lower and of 2·d_j + v_j at
		an upper bound, 0 for lb = ub

		returns: (e)                                                     (n x 1)
	*/
	`RV' g
	g = 2 * d + v
	return((free :| kink) :* abs(g) + at_lb :* (g :< 0) :* (-g)              +
	       at_ub :* (g :> 0) :* g)
}

`RV' CLSPL2::en_allow_(`RM' B_abs, `RV' nnz_c, `RV' d, `RV' l, `RM' P_abs,
					   `RV' T_F, `RV' acc)                         /* private */
{
	/*
		--
		a = `RV' en_allow_(B_abs, nnz_c, d, l, P_abs, T_F, acc)
		                      -  -
		rounding level of each KKT condition at the multipliers l (at least
		the smallest float)

		returns: (a)                                                     (n x 1)
	*/
	return(rowmax((4 * epsilon(1) * ((nnz_c :+ 2) :* (2 * abs(d)              +
	              B_abs' * abs(l)) + B_abs' * (P_abs' * T_F)) + 2 * acc,
	              J(rows(d),1,smallestdouble()))))
}

`RS' CLSPL2::lp_abs_(`RM' B, `RM' N, `RV' v, `RV' d, `RV' at_lb,
					 `RV' at_ub, `RV' kink, `RV' dl)               /* private */
{
	/*
		--
		ok = `RS' lp_abs_(B, N, v, d, at_lb, at_ub, kink, dl)
		                      -  -
		shift λ by N·t (N spans the null space of B_Fᵀ, which leaves the free
		conditions unchanged) to minimize the sum of the violations of the
		anchor and bound conditions (α = 1). The large part of t is removed
		first by least squares on the centers of the conditions, and the
		conditions that the linear program leaves active are then met by
		least squares to the rounding level

		returns: (1 and dl = N·t, or 0 without such conditions)
	*/
	`RS' q, K
	`RV' h, nf, t0, r, ik, il, iu, rhs, x, t, t_r, act, ia
	`RM' G, Gm
	nf = kink :| at_lb :| at_ub
	if (! any(nf)) return(0)
	G   = B' * N
	h   = v + 2 * d
	t0  = this.lstsq_(G[this.ix_(nf), .], -this.sel_(h, nf))
	r   = h + G * t0
	ik  = this.ix_(kink)
	il  = this.ix_(at_lb)
	iu  = this.ix_(at_ub)
	Gm  = G[ik, .] \ -G[ik, .] \ -G[il, .] \ G[iu, .]
	rhs = -this.g_(r, ik) \ this.g_(r, ik) \ this.g_(r, il) \ -this.g_(r, iu)
	q   = cols(N)
	K   = rows(rhs)
	// the sum of the violations, not their largest
	if (this.lp_((J(q,1,0) \ J(K,1,1)), (Gm, -I(K)), rhs, q, x)) {
		dl = N * t0
		return(1)
	}
	t   = x[1::q]
	// the conditions at their limit (within the tolerance of the LP)
	act = abs(Gm * t - rhs) :<= 1e-9 * (abs(Gm) * abs(t) + abs(rhs))
	if (any(act)) {
		ia  = this.ix_(act)
		t_r = t + this.lstsq_(Gm[ia, .], this.g_(rhs, ia) - Gm[ia, .] * t)
		if (sum(rowmax((Gm * t_r - rhs, J(K,1,0))))                          <=
		    sum(rowmax((Gm * t   - rhs, J(K,1,0))))) t = t_r
	}
	dl  = N * (t0 + t)
	return(1)
}

`RS' CLSPL2::ratio_test_(`RV' u, `RV' p, `RV' u0, `RV' lb, `RV' ub, `RV' s,
						 `RV' free, `RS' lim, `RV' thr, `RS' j_b,
						 `SS' kind)                                /* private */
{
	/*
		--
		tau = `RS' ratio_test_(u, p, u0, lb, ub, s, free, lim, thr, j_b, kind)
		                      -  -
		largest step τ ≤ lim along p (on the free set) before a free u_j
		reaches a bound or its anchor; the blocking index and its kind (the
		first index, then a bound before the anchor); a component |p_j| ≤
		thr_j (the rounding level of the step) does not block

		returns: (τ), j_b (0 if none) and kind ("lb", "ub" or "kink")
	*/
	`RS' i, k, jj, pk, tl, th, tk, tau
	`RV' idx
	idx  = this.ix_(free)
	tau  = .
	j_b  = 0
	kind = ""
	for (k = 1; k <= rows(idx); k++) {
		jj = idx[k]
		pk = p[k]
		if (! (pk != 0 & abs(pk) > thr[jj])) continue
		tl = (pk < 0 & lb[jj] > -maxdouble() ? max((0, (lb[jj] - u[jj]) / pk))
		                                     : .)
		th = (pk > 0 & ub[jj] <  maxdouble() ? max((0, (ub[jj] - u[jj]) / pk))
		                                     : .)
		tk = (s[jj] * pk < 0                 ? max((0, (u0[jj] - u[jj]) / pk))
		                                     : .)
		for (i = 1; i <= 3; i++) {
			if ((i == 1 ? tl : (i == 2 ? th : tk)) < tau) {
				tau  = i == 1 ? tl : (i == 2 ? th : tk)
				j_b  = jj
				kind = i == 1 ? "lb" : (i == 2 ? "ub" : "kink")
			}
		}
	}
	if (! (tau < lim)) {
		j_b  = 0
		kind = ""
		return(lim)
	}
	return(tau)
}

`VV' CLSPL2::move_(`RS' j, `SS' kind0, `RV' u, `RV' lb, `RV' ub, `RV' u0,
				   `RV' at_lb, `RV' at_ub, `RV' kink, `RV' free, `RS' r)
																   /* private */
{
	/*
		--
		move_(j, kind, u, lb, ub, u0, at_lb, at_ub, kink, free, r)
		                      -  -
		fix the free cell j on its constraint (lb, ub or its anchor, kink);
		an anchor within r of a bound goes on the bound

		returns: N/A, updates u and the sets
	*/
	`SS' kind
	kind    = kind0
	free[j] = 0
	if      (kind == "kink" & abs(u0[j] - lb[j]) <= r) kind = "lb"
	else if (kind == "kink" & abs(ub[j] - u0[j]) <= r) kind = "ub"
	if (kind == "lb") {
		at_lb[j] = 1
		u[j]     = lb[j]
	} else if (kind == "ub") {
		at_ub[j] = 1
		u[j]     = ub[j]
	} else {
		kink[j]  = 1
		u[j]     = u0[j]
	}
}

`RS' CLSPL2::lp_(`RV' c, `RM' G, `RV' h, `RS' nf, `RV' x)          /* private */
{
	/*
		--
		st = `RS' lp_(c, G, h, nf, x)
		                      -  -
		min cᵀ·x s.t. G·x ≤ h, x_1, …, x_nf free and the others ≥ 0 (the
		counterpart of HiGHS, scipy's linprog, in the polishes), by a dense
		bounded-variable two-phase simplex method (lpstd_()) on the
		coefficients of G above 1e-9 (smaller ones are 0, as in HiGHS). With
		fewer columns than rows and without a column x_j ≥ 0 that is
		negative in every row (which gives a feasible start of the primal;
		the dual of min s s.t. G·t − s ≤ h has a zero right-hand side and
		cycled at its degenerate vertices), it is solved on the dual,
		min hᵀ·y s.t. −G_Fᵀ·y = c_F, −G_Nᵀ·y ≤ c_N, y ≥ 0, where a column of
		G_N with the single entry −1 (in row i) is the bound y_i ≤ c_j, not
		a row (x = −π, the multipliers of its optimal basis, solved from its
		columns; such an x_j = max(0, (G·x)_i + x_j − h_i)); else on the
		primal (x = x⁺ − x⁻ for the free part, the basic solution solved
		from its columns)

		returns: (0 if optimal, else 1) and x                            (n x 1)
	*/
	`RS' m, n, nn, N0, j, i, nr, jp
	`RV' cost, slk, basis, kr, xs, xB, pi, ik, ub, bc, rb, rows_d, b_d,
	     atub
	`RM' Gs, Ae
	m  = rows(G)
	n  = cols(G)
	nn = n - nf
	if (! m) {                                         // no rows: x = 0
		x = J(n,1,0)
		return((nf ? any(c[|1\nf|] :!= 0) : 0) | any(c :< 0))
	}
	// coefficients of at most 1e-9 are 0 (as HiGHS, small_matrix_value):
	// with each row divided by its largest coefficient, rounding noise of
	// 1e-17 became a coefficient of order 1, and λ was shifted by 1e17
	Gs = G :* (abs(G) :> 1e-9)
	// bound columns: x_j ≥ 0 with the single entry −1 in a row of its own
	bc = J(n,1,0)
	rb = J(m,1,0)
	for (j = nf + 1; j <= n; j++) {
		if (c[j] < 0 | sum(Gs[., j] :!= 0) != 1) continue
		i = selectindex(Gs[., j] :!= 0)[1]
		if (Gs[i, j] != -1 | rb[i]) continue
		bc[j] = i
		rb[i] = j
	}
	nr = n - sum(bc :> 0)                              // rows of the dual
	jp = 0                                             // a column < 0 in all
	for (j = nf + 1; j <= n; j++) jp = jp | all(Gs[., j] :< 0) // rows
	if (nr < m & ! jp) {                               // the dual
		rows_d = this.ix_(bc :== 0)
		ub     = J(m,1,.)
		for (i = 1; i <= m; i++) if (rb[i]) ub[i] = c[rb[i]]
		Ae     = (-Gs')[rows_d, .]
		b_d    = this.g_(c, rows_d)
		slk    = J(nr,1,0)
		for (j = 1; j <= nr; j++) {                    // slacks of x_j ≥ 0
			if (rows_d[j] > nf) {
				Ae     = Ae, e(j, nr)'
				slk[j] = cols(Ae)
			}
		}
		ub     = ub \ J(cols(Ae) - m,1,.)
		cost   = h \ J(cols(Ae) - m,1,0)
		if (this.lpstd_(Ae, b_d, cost, ub, slk, basis, kr, atub)) return(1)
		ik = this.ix_(kr)
		pi = J(nr,1,0)                                 // (every row redundant:
		if (length(ik))                                // π = 0)
			pi[ik] = lusolve(Ae[ik, basis]', cost[basis])
		if (hasmissing(pi)) return(1)
		x  = J(n,1,0)
		x[rows_d] = -pi
		for (j = nf + 1; j <= n; j++) {
			if (! bc[j]) continue
			x[j] = max((0, Gs[bc[j], .] * x - h[bc[j]]))
		}
		return(0)
	}
	// the primal: x = (x⁺ − x⁻ of the free part, the others), slacks
	Ae   = (nf ? (Gs[|1,1\m,nf|], -Gs[|1,1\m,nf|]) : J(m,0,0)),
	       (nn ? Gs[|1,nf+1\m,n|] : J(m,0,0)), I(m)
	cost = (nf ? (c[|1\nf|] \ -c[|1\nf|]) : J(0,1,0))                         \
	       (nn ? c[|nf+1\n|] : J(0,1,0)) \ J(m,1,0)
	N0   = cols(Ae)
	jp   = .                                           // a column < 0 in all
	for (j = 2 * nf + 1; j <= 2 * nf + nn; j++) {      // rows (see lpstd_())
		if (all(Ae[., j] :< 0)) {
			jp = j
			break
		}
	}
	if (this.lpstd_(Ae, h, cost, J(N0,1,.), (2 * nf + nn) :+ (1::m), basis,
	                kr, atub, jp)) return(1)
	ik = this.ix_(kr)
	xs = J(N0,1,0)
	if (length(ik)) {
		xB = lusolve(Ae[ik, basis], this.g_(h, ik))
		if (hasmissing(xB)) return(1)
		xs[basis] = xB :* (xB :> 0)
	}
	x  = (nf ? xs[|1\nf|] - xs[|nf+1\2*nf|] : J(0,1,0))                       \
	     (nn ? xs[|2*nf+1\2*nf+nn|] : J(0,1,0))
	return(0)
}

`RS' CLSPL2::lpstd_(`RM' A, `RV' b, `RV' cost, `RV' ub, `RV' slk,
					`RV' basis, `RV' kr, `RV' atub, | `RS' jp)     /* private */
{
	/*
		--
		st = `RS' lpstd_(A, b, cost, ub, slk, basis, kr, atub)
		                      -  -
		min costᵀ·v s.t. A·v = b, 0 ≤ v ≤ ub (. for no upper bound), by a
		dense bounded-variable two-phase simplex method on the rows of A
		divided by their largest coefficients (simplex_()): slk_i is a
		column with a coefficient of 1 in row i only (0 if none), basic at
		the start for b_i ≥ 0; the other rows start with an artificial
		variable (phase I), which is then pivoted out (a row without another
		pivot is redundant and dropped). If every row has a slack and jp
		is a column with negative coefficients in all rows, it is pivoted
		in at the row of the most negative ratio instead, which makes the
		start feasible without a phase I (e.g. the variable s of
		min s s.t. G·t − s ≤ h)

		returns: (0 if optimal, else 1), the basis, the rows kept kr and
		the nonbasic variables at their upper bound atub
	*/
	`RS' m, N0, na, i, j, k
	`RV' rs, bs, sg, nd, ia, cand, cs, xb, us
	`RM' As, T
	m    = rows(A)
	N0   = cols(A)
	rs   = rowmax(abs(A))
	rs   = rs + (rs :<= 0)
	sg   = b :< 0
	As   = (A :/ rs) :* (1 :- 2 * sg)
	bs   = abs(b :/ rs)
	cs   = cost
	us   = ub
	for (i = 1; i <= m; i++) {                         // the slack columns
		if (! slk[i]) continue                         // keep their 1 (their
		As[., slk[i]] = As[., slk[i]] * rs[i]          // costs and bounds
		cs[slk[i]]    = cs[slk[i]]    * rs[i]          // follow)
		if (us[slk[i]] < .) us[slk[i]] = us[slk[i]] / rs[i]
	}
	if (jp < . & all(slk :> 0) & any(sg)) {            // a feasible start by
		As   = A :/ rs                                 // one pivot on jp
		bs   = b :/ rs
		for (i = 1; i <= m; i++) {
			As[., slk[i]] = As[., slk[i]] * rs[i]
			if (us[slk[i]] < .) us[slk[i]] = ub[slk[i]] / rs[i]
		}
		k    = this.ix_(bs :< 0)
		i    = k[1]
		for (j = 2; j <= rows(k); j++) {
			if (bs[k[j]] / As[k[j], jp] > bs[i] / As[i, jp]) i = k[j]
		}
		basis = slk
		kr    = J(m,1,1)
		atub  = J(N0,1,0)
		T     = As
		xb    = bs - (bs[i] / T[i, jp]) * T[., jp]
		xb[i] = bs[i] / T[i, jp]
		T     = T - T[., jp] * (T[i, .] / T[i, jp]) + e(i, m)' *
		        (T[i, .] / T[i, jp])
		basis[i] = jp
		xb    = xb :* (xb :> 0)
		return(this.simplex_(T, xb, basis, cs, us, atub) != 0)
	}
	nd   = (slk :== 0) :| sg                           // an artificial
	ia   = this.ix_(nd)
	na   = length(ia)
	basis = slk
	for (k = 1; k <= na; k++) basis[ia[k]] = N0 + k
	kr   = J(m,1,1)                                    // rows kept
	atub = J(N0 + na,1,0)
	xb   = bs
	if (na) {                                          // phase I
		T  = As, I(m)[., ia]
		// (stopped once the artificials are 0: at a degenerate start,
		// e.g. a zero right-hand side, the iterations cycled at 0)
		if (this.simplex_(T, xb, basis, (J(N0,1,0) \ J(na,1,1)),
		                  us \ J(na,1,.), atub,
		                  1e-9 * max((1, max(bs))))) return(1)
		if (sum((basis :> N0) :* xb) > 1e-9 * max((1, max(bs)))) return(1)
		for (i = 1; i <= m; i++) {                     // artificials out
			if (basis[i] <= N0) continue
			cand = (abs(T[i, 1..N0]) :> 1e-9)'
			for (k = 1; k <= m; k++) if (basis[k] <= N0) cand[basis[k]] = 0
			if (any(cand)) {
				j        = selectindex(cand)[1]
				T        = T - T[., j] * (T[i, .] / T[i, j])                  +
				           e(i, m)' * (T[i, .] / T[i, j])
				xb[i]    = atub[j] ? us[j] : 0         // its value is kept
				atub[j]  = 0
				basis[i] = j
			} else kr[i] = 0                           // a redundant row
		}
		T     = T[this.ix_(kr), 1..N0]
		xb    = this.sel_(xb, kr)
		basis = this.sel_(basis, kr)
		atub  = atub[1::N0]
	} else T = As
	return(this.simplex_(T, xb, basis, cs, us, atub) != 0)  // phase II
}

`RS' CLSPL2::simplex_(`RM' T, `RV' xb, `RV' basis, `RV' cost, `RV' ub,
					  `RV' atub, | `RS' stop)                      /* private */
{
	/*
		--
		st = `RS' simplex_(T, xb, basis, cost, ub, atub)
		                      -  -
		bounded-variable primal simplex iterations on the tableau T = B⁻¹·A
		with the basic values xb, the nonbasic variables at 0 or (atub) at
		their upper bound ub (. for none), for min costᵀ·v (Dantzig's rule,
		Bland's rule after 20 degenerate steps); an entering variable that
		reaches its own bound first is flipped without a pivot

		Phase I stops once the objective (of the basic variables) is at most
		`stop`.

		returns: (0 if optimal, 2 if unbounded, 3 at the iteration limit)
	*/
	`RS' m, N, it, it_max, stall, bland, tol_c, col, row, k, th, dl, up, val
	`RV' rc, cand, cv, a, lims, rr, ps, ng
	`RM' pr
	m      = rows(T)
	N      = cols(T)
	it_max = 50 * (m + N) + 100
	stall  = 0
	bland  = 0
	tol_c  = 1e-11 * max((1, max(abs(cost))))
	for (it = 1; it <= it_max; it++) {
		if (stop < .) {
			if (cost[basis]' * xb <= stop) return(0)
		}
		rc   = (cost' - cost[basis]' * T)'
		cand = ((! atub) :& (rc :< -tol_c) :& (ub :!= 0))  :|
		       (atub :& (rc :> tol_c))
		for (k = 1; k <= m; k++) cand[basis[k]] = 0
		if (! any(cand)) return(0)
		col  = (bland ? selectindex(cand)[1]
		              : selectindex(cand :& (abs(rc) :==
		                            max(this.sel_(abs(rc), cand))))[1])
		dl   = atub[col] ? -1 : 1                      // the direction
		cv   = T[., col]
		th   = ub[col]                                 // its own bound
		// the ratio test: a basic variable that reaches 0 (a > 0) or its
		// upper bound (a < 0) first, ties to the smallest basic index
		a    = dl * cv
		ps   = a :> 1e-11
		ng   = (a :< -1e-11) :& (ub[basis] :< .)
		lims = ps :* xb :/ (ps :* a + ! ps)                                  +
		       ng :* (editmissing(ub[basis], 0) - xb) :/ (-ng :* a + ! ng)
		lims = lims :/ (ps :| ng)                      // (. if no limit)
		lims = lims :* (lims :> 0)
		row  = 0
		up   = 0
		if (min(lims) < th - 1e-12 * (1 + abs(th))) {
			rr  = this.ix_(lims :<= min(lims) + 1e-12 * (1 + abs(min(lims))))
			row = rr[1]
			for (k = 2; k <= rows(rr); k++) {
				if (basis[rr[k]] < basis[row]) row = rr[k]
			}
			th  = lims[row]
			up  = a[row] < 0
		}
		if (th >= .) return(2)                         // unbounded
		xb   = xb - (th * dl) * cv
		stall = th <= 1e-14 ? stall + 1 : 0
		if (stall > 20) bland = 1
		if (! row) {                                   // a bound flip
			atub[col] = ! atub[col]
			continue
		}
		val  = dl > 0 ? th : ub[col] - th              // the entering value
		atub[basis[row]] = up                          // (the leaving one)
		pr        = T[row, .] / T[row, col]
		T         = T - T[., col] * pr
		T[row, .] = pr
		xb[row]   = val
		atub[col] = 0
		basis[row] = col
	}
	return(3)
}

`RS' CLSPL2::norm2_(`TM' X)                                        /* private */
{
	/*
		--
		n = `RS' norm2_(X)
		                      -  -
		‖X‖₂ of all entries (Frobenius) without overflow or underflow (the
		squares of 1e155 overflowed and those of 1e-170 underflowed: rho and
		residual of C = [[1], [0]], b = (s, s) were ∞ and 0), 0 for an empty
		X; Mata's norm() of a vector is scaled

		returns: (n)                                                     (1 x 1)
	*/
	if (! rows(X) | ! cols(X)) return(0)
	return(norm(colshape(X, 1)))
}

`RS' CLSPL2::exp2_(`RS' m)                                         /* private */
{
	/*
		--
		k = `RS' exp2_(m)
		                      -  -
		binary exponent k of m = f·2^k, 0.5 ≤ f < 1 (0 for m = 0 or missing,
		which the scaling by 2^−k then leaves as they are)

		returns: (k)                                                     (1 x 1)
	*/
	`RS' k
	if (! (m > 0 & m < .)) return(0)
	k = floor(ln(m) / ln(2)) + 1
	while (this.ldexp_(m, -k) >= 1)   k = k + 1
	while (this.ldexp_(m, -k) <  0.5) k = k - 1
	return(k)
}

`RM' CLSPL2::ldexp_(`RM' X, `RS' k)                                /* private */
{
	/*
		--
		Y = `RM' ldexp_(X, k)
		                      -  -
		X·2^k, exact for a result in the normal range (two factors of at
		most 2^±512, since 2^−1023 underflows in Mata's power)

		returns: (Y)                                                     (m x n)
	*/
	`RS' k1
	k1 = trunc(k / 2)
	return((X :* 2^k1) :* 2^(k - k1))
}

`RV' CLSPL2::ix_(`RV' v)                                           /* private */
{
	/*
		--
		i = `RV' ix_(v)
		                      -  -
		indices of the nonzero entries of v as a column (selectindex() of a
		1 x 1 vector is a row)

		returns: (i)                                                     (k x 1)
	*/
	if (! length(v)) return(J(0,1,.))
	return(colshape(selectindex(v), 1))
}

`RV' CLSPL2::g_(`RV' v, `RV' i)                                    /* private */
{
	/*
		--
		w = `RV' g_(v, i)
		                      -  -
		the entries i of v as a column (J(0,1,.) for no i; a 1 x 1 v is
		indexed as a row)

		returns: (w)                                                     (k x 1)
	*/
	if (! length(i)) return(J(0,1,.))
	return(colshape(v[i], 1))
}

`RV' CLSPL2::sel_(`RV' v, `RV' m)                                  /* private */
{
	/*
		--
		w = `RV' sel_(v, m)
		                      -  -
		the entries of v with m ≠ 0 as a column (J(0,1,.) for none)

		returns: (w)                                                     (k x 1)
	*/
	return(this.g_(v, this.ix_(m)))
}

`VV' CLSPL2::refit(`CC' CLSPL2 scalar obj, `RV' b)                 /* private */
{
	/*
		--
		refit(obj, b)
		                      -  -
		refit obj (its A_base, C_idx and b) with the fitted settings of this

		returns: N/A, updates obj
	*/
	obj.S_idx   = this.S_idx
	obj.m       = this.m
	obj.p       = this.p
	obj.problem = this.problem
	obj.Z       = this.Z
	obj.quiet   = 1                                    // notes are summarized
	obj.solve("", J(0,0,.), J(0,0,.), J(0,0,.), b, ., ., ., ., .,
	          this.r_max, J(0,0,.), this.rcond, this.tolerance,
	          this.iteration_limit, this.final, this.cond_tolerance,
	          this.x_lb, this.x_ub,
	          this.slack_sign, this.scale)
}

`SS' CLSPL2::refit_failure(`CC' CLSPL2 scalar obj)                 /* private */
{
	/*
		--
		s = `SS' refit_failure(obj)
		                      -  -
		reason of a failed diagnostic refit ("" if it succeeded)

		returns: (s)                                                     (1 x 1)
	*/
	if (! anyof(("converged", "bvls fallback"), obj.step1))
	                                        return("step1: " + obj.step1)
	if (substr(obj.final_status, 1, 8) == "fallback")
	                                        return("final: " + obj.final_status)
	return("")
}

`RV' CLSPL2::clip(`RV' v, `RV' lb, `RV' ub)                        /* private */
{
	/*
		--
		v = `RV' clip(v, lb, ub)
		                      -  -
		elementwise min(max(v, lb), ub)

		returns: (v)                                                     (n x 1)
	*/
	if (! rows(v)) return(v)
	return(rowmin((rowmax((v, lb)), ub)))
}

`RV' CLSPL2::in_Z(`RM' Z, `RV' u)                                  /* private */
{
	/*
		--
		u = `RV' in_Z(Z, u)
		                      -  -
		project u onto the subspace of Z: the coordinates with Z_jj ≤ 0.5 of a
		diagonal (0/1) Z are set to exactly 0, else Z·u (A·Z·(Z·u) = A·Z·u)

		returns: (u)                                                     (n x 1)
	*/
	if (! any(Z - diag(diagonal(Z)))) return(u :* (diagonal(Z) :> 0.5))
	return(Z * u)
}

`RM' CLSPL2::pinv_(`RM' X)                                         /* private */
{
	/*
		--
		P = `RM' pinv_(X)
		                      -  -
		Moore–Penrose pseudoinverse with the cutoff of scipy.linalg.pinv,
		also of an empty matrix

		returns: (P)                                                     (n x m)
	*/
	`RV' s, keep
	`RM' U, Vt
	if (rows(X) == 0 | cols(X) == 0) return(J(cols(X), rows(X), 0))
	this.svd_(X, U, s, Vt)
	keep = s :> max((rows(X), cols(X))) * epsilon(1) * max((s \ 0))
	if (! any(keep)) return(J(cols(X), rows(X), 0))
	return((Vt[selectindex(keep), .]' :/ s[selectindex(keep)]')               *
	       U[., selectindex(keep)]')
}

`VV' CLSPL2::svd_(`RM' X, `RM' U, `RV' s, `RM' Vt)                 /* private */
{
	/*
		--
		svd_(X, U, s, Vt)
		                      -  -
		thin SVD X = U·diag(s)·Vt of any shape (Mata's svd() requires
		rows(X) ≥ cols(X): a wide X is factored as X')

		returns: U (m × k), s (k × 1), Vt (k × n), k = min(m, n)
	*/
	`RM' U2, Vt2
	if (rows(X) >= cols(X)) {
		svd(X, U, s, Vt)
		return
	}
	svd(X', U2, s, Vt2)                                // X' = U2·S·Vt2
	U  = Vt2'
	Vt = U2'
}

`RS' CLSPL2::whole(`RS' v, `SS' name)                              /* private */
{
	/*
		--
		v = `RS' whole(v, name)
		                      -  -
		a finite, positive whole number, else an error

		returns: (v)                                                     (1 x 1)
	*/
	if (v >= . | v < 1 | v != trunc(v)) {
		errprintf(name + " must be a positive whole number.\n")
		exit(198)
	}
	return(v)
}

`RS' CLSPL2::popsd(`RV' v)                                         /* private */
{
	/*
		--
		s = `RS' popsd(v)
		                      -  -
		population standard deviation, scaled by the power of 2 of the
		largest entry (exactly: without overflow or underflow of the
		squares); 0 for an empty v and for finite entries that are all
		exactly equal (the deviations from a rounded mean of three entries
		of 0.1 gave 1.4e-17: NRMSE 5.9e15 and R² −3.5e31 instead of ∞ and
		missing)

		returns: (s)                                                     (1 x 1)
	*/
	`RS' k
	`RV' a
	if (! rows(v))                          return(0)
	if (! hasmissing(v) & all(v :== v[1]))  return(0)
	k = this.exp2_(max(abs(v)))
	a = this.ldexp_(v, -k)
	return(this.ldexp_(sqrt(mean((a :- mean(a)):^2)), k))
}

`RS' CLSPL2::nrmse_(`RV' res, `RV' b)                              /* private */
{
	/*
		--
		nrmse = `RS' nrmse_(res, b)
		                      -  -
		NRMSE = ‖res‖₂ / sqrt(n) / sd(b) (missing, i.e. ∞, if sd(b) = 0),
		range-safe

		returns: (nrmse)                                                 (1 x 1)
	*/
	`RS' s
	s = this.popsd(b)
	return(s > 0 & s < . ? this.norm2_(res) / sqrt(rows(b)) / s : .)
}

`RS' CLSPL2::r2_(`RV' res, `RV' b)                                 /* private */
{
	/*
		--
		r2 = `RS' r2_(res, b)
		                      -  -
		R² = 1 − ‖res‖² / ‖b − mean(b)‖² (missing if sd(b) = 0), with b and
		res divided by the same power of 2, that of the largest of their
		entries (exactly), so that neither the mean of b (whose sum
		overflowed at b = 7e307·(0.75, 0.6, 0.5)) nor the squares overflow

		returns: (r2)                                                    (1 x 1)
	*/
	`RS' s, k
	`RV' b_s, r_s
	s = this.popsd(b)
	if (! (s > 0 & s < .)) return(.)
	k   = this.exp2_(max((abs(b) \ abs(res))))
	b_s = this.ldexp_(b,   -k)
	r_s = this.ldexp_(res, -k)
	return(1 - norm(r_s)^2 / norm(b_s :- mean(b_s))^2)
}

`RS' CLSPL2::fnorm(`RM' X)                                         /* private */
{
	/*
		--
		n = `RS' fnorm(X)
		                      -  -
		Frobenius (Euclidean for vectors) norm, range-safe (norm2_())

		returns: (n)                                                     (1 x 1)
	*/
	return(this.norm2_(X))
}

`RS' CLSPL2::allclose(`RM' a, `RM' b, `RS' atol, |`RS' rtol)      /* private */
{
	/*
		--
		ok = `RS' allclose(a, b, atol[, rtol])
		                      -  -
		numpy.allclose: |a − b| ≤ atol + rtol·|b| (rtol = 1e-5 by default)

		returns: (0 or 1)                                                (1 x 1)
	*/
	if (rtol >= .) rtol = 1e-5
	if (rows(a) != rows(b) | cols(a) != cols(b)) return(0)
	if (! rows(a) | ! cols(a))                   return(1)
	return(all(abs(a - b) :<= atol :+ rtol * abs(b)))
}

`RS' CLSPL2::cond(`RM' X, |`SS' n, `RS' tol)                       /* private */
{
	/*
		--
		c = `RS' cond(X[, n, tol])
		                      -  -
		condition number σ_max / σ_min over the singular values σ > tol·σ_max
		of X (tol = 1e-14 by default; n other than "e": the Frobenius-norm
		condition number over the same singular values)

		returns: (c)                                                     (1 x 1)
	*/
	`RS' smax
	`RV' s
	n    = n != "" ? strlower(substr(strtrim(n), 1, 1)) : "e"
	tol  = tol < . ? tol : 1e-14

	if (! rows(X) | ! cols(X))  return(.)
	s    = select((s= svdsv(X)), s :> tol * (smax=max(s)))
	if (! rows(s))              return(.)
	if (n ==  "e")              return(smax            / min(s)                )
	else                        return(sqrt(sum(s:^2)) * sqrt(sum((1 :/ s):^2)))
}

`SS' CLSPL2::fmt(`RS' x, | `RS' g)                                 /* private */
{
	/*
		--
		s = `SS' fmt(x)
		                      -  -
		x as "%.3e" (or as "%g" if g = 1, ±inf for an unbounded side)

		returns: (s)                                                     (1 x 1)
	*/
	if (x <= -maxdouble()) return("-inf")
	if (x >=  maxdouble()) return("inf")
	if (g == 1)            return(strtrim(strofreal(x, "%12.0g")))
	return(strtrim(strofreal(x, "%10.3e")))
}

`VV' CLSPL2::warn(`SS' msg)                                        /* private */
{
	/*
		--
		warn(msg)
		                      -  -
		display a note (the counterpart of a Python RuntimeWarning)

		returns: N/A
	*/
	if (! this.quiet) printf("{txt}note: %s\n", msg)
}

`RV' CLSPL2::rnorm_(`RS'  n)                                       /* private */
{
	/*
		--
		b = `RV' rnorm_(n)
		                      -  -
		standard normal pseudorandom variates

		returns: (X)                                                     (n x 1)
	*/
	return(rnormal(n, 1, 0, 1))
}

`RV' CLSPL2::runif_(`RS'  n)                                       /* private */
{
	/*
		--
		b = `RV' runif_(n)
		                      -  -
		uniform pseudorandom variates between −1 and 1

		returns: (X)                                                     (n x 1)
	*/
	return(runiform(n, 1, -1, 1))
}

`RV' CLSPL2::rlapl_(`RS'  n)                                       /* private */
{
	/*
		--
		b = `RV' rlapl_(n)
		                      -  -
		Laplace pseudorandom variates (location 0, scale 1)

		returns: (X)                                                     (n x 1)
	*/
	return(rlaplace(n, 1, 0, 1))
}

`SS' clspl2_version()                                              /* public  */
{
	/*
		--
		v = `SS' clspl2_version()
		                      -  -
		version of the library, checked by clspl2, tmpinvl2 and lppinvl2 when
		they load (an older lclspl2.mlib has another interface of CLSPL2)

		returns: "2.1.0"                                                 (1 x 1)
	*/
	return("2.1.0")
}
end

* the library lclspl2.mlib (size(): more members since 2.1.0)
version 16.0: lmbuild lclspl2.mlib, replace size(96)
