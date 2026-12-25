*! version 1.0.0  13mar2026
*! contdid: Continuous Treatment Difference-in-Differences for Stata
*!
*! UNOFFICIAL Stata translation of the R package contdid by
*! Callaway, Goodman-Bacon & Sant'Anna (2024).
*! "Difference-in-Differences with a Continuous Treatment"
*! arXiv: 2107.02637
*!
*! Author: Sebastian F. Johansson, BI Norwegian Business School
*! DISCLAIMER: This is an unofficial community implementation.
*! It is not affiliated with or endorsed by the original authors.
*! Use at your own risk.

cap mata: mata drop _contdid_*()

mata:
mata set matastrict off

// ----------------------------------------------------------
// Build augmented knot vector
// ----------------------------------------------------------

real rowvector _contdid_make_knots(real colvector dose,
                                    real scalar num_knots,
                                    real scalar degree)
{
    real scalar dmin, dmax, k, idx
    real rowvector interior, left_pad, right_pad, knots, probs
    real colvector sorted_d

    dmin = min(dose)
    dmax = max(dose)

    if (num_knots == 0) {
        interior = J(1, 0, .)
    }
    else {
        probs = (1..num_knots) / (num_knots + 1)
        interior = J(1, num_knots, .)
        sorted_d = sort(dose, 1)
        for (k = 1; k <= num_knots; k++) {
            idx = ceil(probs[k] * rows(sorted_d))
            if (idx < 1) idx = 1
            if (idx > rows(sorted_d)) idx = rows(sorted_d)
            interior[k] = sorted_d[idx]
        }
    }

    left_pad  = J(1, degree + 1, dmin)
    right_pad = J(1, degree + 1, dmax)
    knots = left_pad, interior, right_pad

    return(knots)
}


// ----------------------------------------------------------
// B-spline basis via Cox-de Boor recursion
// ----------------------------------------------------------

real matrix _contdid_bspline_basis(real colvector x,
                                    real rowvector knots,
                                    real scalar degree)
{
    real scalar N, nk, p, j, i, ncols
    real scalar denom1, denom2
    real matrix B, Bnew
    real colvector w1, w2

    N  = rows(x)
    nk = cols(knots)

    // Order-0 basis: indicator on [t_j, t_{j+1})
    B = J(N, nk - 1, 0)
    for (j = 1; j <= nk - 1; j++) {
        for (i = 1; i <= N; i++) {
            if (j < nk - 1) {
                B[i, j] = (x[i] >= knots[j] & x[i] < knots[j + 1])
            }
            else {
                B[i, j] = (x[i] >= knots[j] & x[i] <= knots[j + 1])
            }
        }
    }

    // Recursive build for orders 1 through degree
    for (p = 1; p <= degree; p++) {
        ncols = nk - p - 1
        Bnew = J(N, ncols, 0)
        for (j = 1; j <= ncols; j++) {
            denom1 = knots[j + p] - knots[j]
            denom2 = knots[j + p + 1] - knots[j + 1]

            if (denom1 > 1e-12) {
                w1 = (x :- knots[j]) / denom1
            }
            else {
                w1 = J(N, 1, 0)
            }

            if (denom2 > 1e-12) {
                w2 = (knots[j + p + 1] :- x) / denom2
            }
            else {
                w2 = J(N, 1, 0)
            }

            Bnew[., j] = w1 :* B[., j] + w2 :* B[., j + 1]
        }
        B = Bnew
    }

    return(B)
}


// ----------------------------------------------------------
// Derivative of B-spline basis
// ----------------------------------------------------------

real matrix _contdid_bspline_deriv(real colvector x,
                                    real rowvector knots,
                                    real scalar degree)
{
    real scalar N, nk, nbasis, j
    real scalar denom1, denom2
    real matrix B_lower, dB
    real colvector term1, term2

    N  = rows(x)
    nk = cols(knots)
    nbasis = nk - degree - 1

    B_lower = _contdid_bspline_basis(x, knots, degree - 1)

    dB = J(N, nbasis, 0)
    for (j = 1; j <= nbasis; j++) {
        denom1 = knots[j + degree] - knots[j]
        denom2 = knots[j + degree + 1] - knots[j + 1]

        if (denom1 > 1e-12) {
            term1 = degree * B_lower[., j] / denom1
        }
        else {
            term1 = J(N, 1, 0)
        }

        if (denom2 > 1e-12) {
            term2 = degree * B_lower[., j + 1] / denom2
        }
        else {
            term2 = J(N, 1, 0)
        }

        dB[., j] = term1 - term2
    }

    return(dB)
}


// ----------------------------------------------------------
// Single-period estimator
// ----------------------------------------------------------

void _contdid_estimate_period(real colvector dy,
                               real colvector dose,
                               real colvector treated,
                               real rowvector knots,
                               real scalar degree,
                               real colvector dvals,
                               real scalar nocomp)
{
    real scalar N, n1, n0, mu0, ndvals, j, att_ovr, acrt_ovr
    real scalar att_d_min
    real colvector dy1, dose1, dy0, theta, resid, pred1
    real matrix X1, XpXi, B_eval, dB_eval, B1_full
    real colvector att_d, acrt_d, dB1_pred
    real matrix IF_att, IF_acrt
    real colvector IF_att_ovr, IF_acrt_ovr
    real matrix Xe1, meat
    real colvector basis_row, dbasis_row, idx1, idx0
    real colvector mean_basis, att_proj, mean_dbasis, acrt_proj
    real matrix dB1_basis

    N  = rows(dy)

    if (nocomp) {
        // No comparison group: use all units with dose > 0
        n1 = N
        n0 = 0
        dy1   = dy
        dose1 = dose
        mu0   = 0
    }
    else {
        n1 = sum(treated)
        n0 = N - n1
        dy1   = select(dy, treated)
        dose1 = select(dose, treated)
        dy0   = select(dy, treated :== 0)
        mu0   = mean(dy0)
    }

    // B-spline basis for treated units
    B1_full = _contdid_bspline_basis(dose1, knots, degree)

    // Design matrix: [1, B(D)]
    X1 = J(n1, 1, 1), B1_full

    // OLS: theta = (X'X)^{-1} X'dy
    XpXi  = invsym(cross(X1, X1))
    theta = XpXi * cross(X1, dy1)
    resid = dy1 - X1 * theta
    pred1 = X1 * theta

    // Evaluation grid
    ndvals = rows(dvals)
    B_eval  = _contdid_bspline_basis(dvals, knots, degree)
    dB_eval = _contdid_bspline_deriv(dvals, knots, degree)

    // ATT(d) and ACRT(d)
    att_d  = (J(ndvals, 1, 1), B_eval) * theta :- mu0
    acrt_d = dB_eval * theta[2..rows(theta)]

    if (nocomp) {
        // Normalize: ATT(d_min) = 0, so we measure relative to lowest dose
        att_d_min = att_d[1]
        att_d = att_d :- att_d_min
    }

    // Overall ATT = mean(predicted) - mu0
    att_ovr = mean(pred1) - mu0
    if (nocomp) att_ovr = att_ovr - att_d_min

    // Overall ACRT = mean over treated of dB(D_i)*beta
    dB1_pred = _contdid_bspline_deriv(dose1, knots, degree) * theta[2..rows(theta)]
    acrt_ovr = mean(dB1_pred)

    // -------------------------------------------------------
    // Influence functions
    // -------------------------------------------------------
    Xe1 = X1 :* resid  // n1 x K (OLS scores)

    IF_att  = J(N, ndvals, 0)
    IF_acrt = J(N, ndvals, 0)

    if (nocomp) {
        // All units are "treated"
        meat = Xe1 * XpXi

        for (j = 1; j <= ndvals; j++) {
            basis_row  = (1, B_eval[j, .])'
            dbasis_row = (0, dB_eval[j, .])'

            IF_att[., j]  = meat * basis_row
            IF_acrt[., j] = meat * dbasis_row
        }

        // Normalize ATT IF: subtract the IF at d_min
        {
            real colvector basis_min, IF_att_min
            basis_min = (1, B_eval[1, .])'
            IF_att_min = meat * basis_min
            for (j = 1; j <= ndvals; j++) {
                IF_att[., j] = IF_att[., j] - IF_att_min
            }
        }
    }
    else {
        idx1 = selectindex(treated)
        idx0 = selectindex(treated :== 0)

        // Treated component: (N/n1) * Xe * (X'X)^{-1} * basis_vector
        meat = (N / n1) * Xe1 * XpXi

        for (j = 1; j <= ndvals; j++) {
            basis_row  = (1, B_eval[j, .])'
            dbasis_row = (0, dB_eval[j, .])'

            IF_att[idx1, j]  = meat * basis_row
            IF_acrt[idx1, j] = meat * dbasis_row
        }

        // Comparison component for ATT(d): -(dy_i - mu0) / n0
        for (j = 1; j <= ndvals; j++) {
            IF_att[idx0, j] = -(dy0 :- mu0) / n0
        }
    }

    // Overall ATT influence function
    IF_att_ovr = J(N, 1, 0)
    if (nocomp) {
        mean_basis = (1 \ mean(B1_full)')
        IF_att_ovr = meat * mean_basis
        // Subtract normalization point
        {
            real colvector basis_min2
            basis_min2 = (1, B_eval[1, .])'
            IF_att_ovr = IF_att_ovr - meat * basis_min2
        }
        IF_att_ovr = IF_att_ovr + (pred1 :- mu0 :- att_d_min :- att_ovr) / n1
    }
    else {
        mean_basis = (1 \ mean(B1_full)')
        att_proj = (N / n1) * Xe1 * XpXi * mean_basis
        IF_att_ovr[selectindex(treated)] = att_proj + (pred1 :- mu0 :- att_ovr) / n1
        IF_att_ovr[selectindex(treated :== 0)] = -(dy0 :- mu0) / n0
    }

    // Overall ACRT influence function
    IF_acrt_ovr = J(N, 1, 0)
    dB1_basis = _contdid_bspline_deriv(dose1, knots, degree)
    mean_dbasis = (0 \ mean(dB1_basis)')
    if (nocomp) {
        acrt_proj = meat * mean_dbasis
        IF_acrt_ovr = acrt_proj + (dB1_pred :- acrt_ovr) / n1
    }
    else {
        acrt_proj = (N / n1) * Xe1 * XpXi * mean_dbasis
        IF_acrt_ovr[selectindex(treated)] = acrt_proj + (dB1_pred :- acrt_ovr) / n1
    }

    // Store results in external Mata globals
    external real colvector _contdid_att_d
    external real colvector _contdid_acrt_d
    external real scalar    _contdid_att_ovr
    external real scalar    _contdid_acrt_ovr
    external real matrix    _contdid_IF_att
    external real matrix    _contdid_IF_acrt
    external real colvector _contdid_IF_att_ovr
    external real colvector _contdid_IF_acrt_ovr

    _contdid_att_d      = att_d
    _contdid_acrt_d     = acrt_d
    _contdid_att_ovr    = att_ovr
    _contdid_acrt_ovr   = acrt_ovr
    _contdid_IF_att     = IF_att
    _contdid_IF_acrt    = IF_acrt
    _contdid_IF_att_ovr = IF_att_ovr
    _contdid_IF_acrt_ovr = IF_acrt_ovr
}


// ----------------------------------------------------------
// Multiplier bootstrap
// ----------------------------------------------------------

real rowvector _contdid_bootstrap_se(real matrix IF_mat,
                                      real scalar biters)
{
    real scalar N, K, b, j
    real colvector w
    real matrix boot_draws
    real rowvector se

    N = rows(IF_mat)
    K = cols(IF_mat)

    boot_draws = J(biters, K, 0)

    for (b = 1; b <= biters; b++) {
        w = (2 * (runiform(N, 1) :> 0.5)) :- 1
        boot_draws[b, .] = cross(w, IF_mat) / sqrt(N)
    }

    se = J(1, K, 0)
    for (j = 1; j <= K; j++) {
        se[j] = sqrt(variance(boot_draws[., j]))
    }

    return(se)
}


real scalar _contdid_bootstrap_crit(real matrix IF_mat,
                                     real rowvector se,
                                     real scalar biters,
                                     real scalar alpha)
{
    real scalar N, K, b, crit
    real colvector w, t_max
    real rowvector t_stat

    N = rows(IF_mat)
    K = cols(IF_mat)

    t_max = J(biters, 1, 0)

    for (b = 1; b <= biters; b++) {
        w = (2 * (runiform(N, 1) :> 0.5)) :- 1
        t_stat = abs(cross(w, IF_mat) / sqrt(N)) :/ (se :+ 1e-12)
        t_max[b] = max(t_stat)
    }

    t_max = sort(t_max, 1)
    crit = t_max[ceil((1 - alpha) * biters)]

    return(crit)
}


// ----------------------------------------------------------
// Main estimation driver (called from Stata program)
// ----------------------------------------------------------

void _contdid_main(string scalar yvar,
                    string scalar dosevar,
                    string scalar groupvar,
                    real scalar gval,
                    real scalar baseperiod,
                    real scalar degree,
                    real scalar nknots,
                    real scalar biters,
                    real scalar ndvals_req,
                    real scalar alpha,
                    string scalar post_str,
                    string scalar all_str,
                    string scalar att_mat_name,
                    string scalar acrt_mat_name,
                    string scalar period_mat_name,
                    real scalar nocomp)
{
    real colvector dose_all, group_all, treated_all, dose_treated, dvals
    real scalar N, n1, n0, ndvals, pp, t, n_post, n_all, aa
    real scalar ii, pct, idx, ch
    real colvector sorted_dt, yt, yb, dy
    real rowvector knots, post_periods, all_periods, se_att, se_acrt
    real scalar att_ovr_agg, acrt_ovr_agg, se_att_ovr, se_acrt_ovr
    real scalar crit_att_val, crit_acrt_val, z_alpha
    real matrix ATT_d_agg, ACRT_d_agg, IF_att_agg, IF_acrt_agg
    real colvector IF_att_ovr_agg, IF_acrt_ovr_agg
    string scalar yt_name, yb_name, base_col_name, tok, remaining
    real matrix att_result, acrt_result

    // Load dose and group from wide data
    dose_all  = st_data(., dosevar)
    group_all = st_data(., groupvar)

    if (nocomp) {
        // No comparison group: treat everyone as treated
        treated_all = J(rows(dose_all), 1, 1)
    }
    else {
        treated_all = (group_all :> 0)
    }

    N  = rows(dose_all)
    n1 = sum(treated_all)
    n0 = N - n1

    // Dose grid: percentiles of treated dose
    dose_treated = select(dose_all, treated_all)
    sorted_dt = sort(dose_treated, 1)
    dvals = J(ndvals_req, 1, .)
    for (ii = 1; ii <= ndvals_req; ii++) {
        pct = ii / (ndvals_req + 1)
        idx = ceil(pct * rows(sorted_dt))
        if (idx < 1) idx = 1
        if (idx > rows(sorted_dt)) idx = rows(sorted_dt)
        dvals[ii] = sorted_dt[idx]
    }
    dvals = uniqrows(dvals)
    ndvals = rows(dvals)

    // Build knot vector
    knots = _contdid_make_knots(dose_treated, nknots, degree)

    // Parse post-treatment periods from space-separated string
    post_periods = J(1, 0, .)
    remaining = post_str
    while (remaining != "") {
        tok = ""
        for (ch = 1; ch <= strlen(remaining); ch++) {
            if (substr(remaining, ch, 1) == " ") break
            tok = tok + substr(remaining, ch, 1)
        }
        if (tok != "") {
            post_periods = post_periods, strtoreal(tok)
        }
        if (ch <= strlen(remaining)) {
            remaining = strtrim(substr(remaining, ch + 1, .))
        }
        else {
            remaining = ""
        }
    }
    n_post = cols(post_periods)

    // Parse all periods (pre + post, excluding base) from space-separated string
    all_periods = J(1, 0, .)
    remaining = all_str
    while (remaining != "") {
        tok = ""
        for (ch = 1; ch <= strlen(remaining); ch++) {
            if (substr(remaining, ch, 1) == " ") break
            tok = tok + substr(remaining, ch, 1)
        }
        if (tok != "") {
            all_periods = all_periods, strtoreal(tok)
        }
        if (ch <= strlen(remaining)) {
            remaining = strtrim(substr(remaining, ch + 1, .))
        }
        else {
            remaining = ""
        }
    }
    n_all = cols(all_periods)

    // Accumulators
    ATT_d_agg       = J(ndvals, 1, 0)
    ACRT_d_agg      = J(ndvals, 1, 0)
    att_ovr_agg     = 0
    acrt_ovr_agg    = 0
    IF_att_agg      = J(N, ndvals, 0)
    IF_acrt_agg     = J(N, ndvals, 0)
    IF_att_ovr_agg  = J(N, 1, 0)
    IF_acrt_ovr_agg = J(N, 1, 0)

    // Per-period storage: overall ATT/ACRT by period
    real colvector att_ovr_by_t, acrt_ovr_by_t
    real colvector se_att_ovr_by_t, se_acrt_ovr_by_t
    real matrix IF_att_ovr_by_t, IF_acrt_ovr_by_t

    att_ovr_by_t  = J(n_post, 1, 0)
    acrt_ovr_by_t = J(n_post, 1, 0)
    IF_att_ovr_by_t  = J(N, n_post, 0)
    IF_acrt_ovr_by_t = J(N, n_post, 0)

    base_col_name = yvar + strofreal(baseperiod)

    // Loop over post-periods
    for (pp = 1; pp <= n_post; pp++) {
        t = post_periods[pp]

        yt_name = yvar + strofreal(t)
        yb_name = base_col_name

        yt = st_data(., yt_name)
        yb = st_data(., yb_name)
        dy = yt - yb

        _contdid_estimate_period(dy, dose_all, treated_all, knots, degree, dvals, nocomp)

        // Read back from externals
        external real colvector _contdid_att_d
        external real colvector _contdid_acrt_d
        external real scalar    _contdid_att_ovr
        external real scalar    _contdid_acrt_ovr
        external real matrix    _contdid_IF_att
        external real matrix    _contdid_IF_acrt
        external real colvector _contdid_IF_att_ovr
        external real colvector _contdid_IF_acrt_ovr

        // Accumulate (equal weights: 1/n_post)
        ATT_d_agg       = ATT_d_agg  + _contdid_att_d  / n_post
        ACRT_d_agg      = ACRT_d_agg + _contdid_acrt_d / n_post
        att_ovr_agg     = att_ovr_agg  + _contdid_att_ovr  / n_post
        acrt_ovr_agg    = acrt_ovr_agg + _contdid_acrt_ovr / n_post
        IF_att_agg      = IF_att_agg  + _contdid_IF_att  / n_post
        IF_acrt_agg     = IF_acrt_agg + _contdid_IF_acrt / n_post
        IF_att_ovr_agg  = IF_att_ovr_agg  + _contdid_IF_att_ovr  / n_post
        IF_acrt_ovr_agg = IF_acrt_ovr_agg + _contdid_IF_acrt_ovr / n_post

        // Store per-period overall estimates and IFs
        att_ovr_by_t[pp]  = _contdid_att_ovr
        acrt_ovr_by_t[pp] = _contdid_acrt_ovr
        IF_att_ovr_by_t[., pp]  = _contdid_IF_att_ovr
        IF_acrt_ovr_by_t[., pp] = _contdid_IF_acrt_ovr

        printf("  Period %g: ATT_overall = %9.4f, ACRT_overall = %9.4f\n", t, _contdid_att_ovr, _contdid_acrt_ovr)
    }

    // Bootstrap inference
    printf("\nRunning multiplier bootstrap (%g iterations)...\n", biters)

    se_att  = _contdid_bootstrap_se(IF_att_agg, biters)
    se_acrt = _contdid_bootstrap_se(IF_acrt_agg, biters)

    se_att_ovr  = _contdid_bootstrap_se(IF_att_ovr_agg, biters)[1]
    se_acrt_ovr = _contdid_bootstrap_se(IF_acrt_ovr_agg, biters)[1]

    crit_att_val  = _contdid_bootstrap_crit(IF_att_agg, se_att, biters, alpha)
    crit_acrt_val = _contdid_bootstrap_crit(IF_acrt_agg, se_acrt, biters, alpha)

    // Per-period bootstrap SEs (post-periods only, for post_results)
    se_att_ovr_by_t  = _contdid_bootstrap_se(IF_att_ovr_by_t, biters)'
    se_acrt_ovr_by_t = _contdid_bootstrap_se(IF_acrt_ovr_by_t, biters)'

    // Store results as Stata matrices
    z_alpha = invnormal(1 - alpha/2)

    att_result = dvals, ATT_d_agg, se_att', ATT_d_agg - z_alpha * se_att', ATT_d_agg + z_alpha * se_att', ATT_d_agg - crit_att_val * se_att', ATT_d_agg + crit_att_val * se_att'

    acrt_result = dvals, ACRT_d_agg, se_acrt', ACRT_d_agg - z_alpha * se_acrt', ACRT_d_agg + z_alpha * se_acrt', ACRT_d_agg - crit_acrt_val * se_acrt', ACRT_d_agg + crit_acrt_val * se_acrt'

    st_matrix(att_mat_name, att_result)
    st_matrix(acrt_mat_name, acrt_result)

    // -------------------------------------------------------
    // All-period event study (pre + post, excluding base)
    // -------------------------------------------------------
    {
        real colvector att_ovr_all, acrt_ovr_all
        real colvector se_att_ovr_all, se_acrt_ovr_all
        real matrix IF_att_ovr_all, IF_acrt_ovr_all
        real matrix period_result

        att_ovr_all  = J(n_all, 1, 0)
        acrt_ovr_all = J(n_all, 1, 0)
        IF_att_ovr_all  = J(N, n_all, 0)
        IF_acrt_ovr_all = J(N, n_all, 0)

        printf("\nEstimating all-period event study...\n")

        for (aa = 1; aa <= n_all; aa++) {
            t = all_periods[aa]

            yt = st_data(., yvar + strofreal(t))
            yb = st_data(., yvar + strofreal(baseperiod))
            dy = yt - yb

            _contdid_estimate_period(dy, dose_all, treated_all, knots, degree, dvals, nocomp)

            external real scalar _contdid_att_ovr
            external real scalar _contdid_acrt_ovr
            external real colvector _contdid_IF_att_ovr
            external real colvector _contdid_IF_acrt_ovr

            att_ovr_all[aa]  = _contdid_att_ovr
            acrt_ovr_all[aa] = _contdid_acrt_ovr
            IF_att_ovr_all[., aa]  = _contdid_IF_att_ovr
            IF_acrt_ovr_all[., aa] = _contdid_IF_acrt_ovr

            printf("  Period %g: ATT = %9.4f, ACRT = %9.4f\n", t, _contdid_att_ovr, _contdid_acrt_ovr)
        }

        se_att_ovr_all  = _contdid_bootstrap_se(IF_att_ovr_all, biters)'
        se_acrt_ovr_all = _contdid_bootstrap_se(IF_acrt_ovr_all, biters)'

        // period_results: [period, att, se_att, ci_lo_att, ci_hi_att, acrt, se_acrt, ci_lo_acrt, ci_hi_acrt]
        period_result = all_periods', att_ovr_all, se_att_ovr_all, att_ovr_all - z_alpha * se_att_ovr_all, att_ovr_all + z_alpha * se_att_ovr_all, acrt_ovr_all, se_acrt_ovr_all, acrt_ovr_all - z_alpha * se_acrt_ovr_all, acrt_ovr_all + z_alpha * se_acrt_ovr_all
        st_matrix(period_mat_name, period_result)
    }

    // Scalars
    st_numscalar("e(overall_att)", att_ovr_agg)
    st_numscalar("e(overall_acrt)", acrt_ovr_agg)
    st_numscalar("e(se_overall_att)", se_att_ovr)
    st_numscalar("e(se_overall_acrt)", se_acrt_ovr)
    st_numscalar("e(crit_att)", crit_att_val)
    st_numscalar("e(crit_acrt)", crit_acrt_val)
    st_numscalar("e(N)", N)
    st_numscalar("e(N_treated)", n1)
    st_numscalar("e(N_comparison)", n0)
    st_numscalar("e(n_post)", n_post)
    st_numscalar("e(ndvals)", ndvals)

    printf("\nDone.\n")
}


end  // end mata


cap program drop contdid
program define contdid, eclass
    version 14.0

    syntax varlist(min=1 max=1), Dose(varname) ///
        Time(varname) Id(varname) ///
        [Group(varname) DEGree(integer 3) NKnots(integer 0) ///
         BIters(integer 1000) BASEperiod(integer -1) ///
         NDvals(integer 50) ALPha(real 0.05) NOCOMParison ///
         COMPpctile(integer 0)]

    local yvar `varlist'
    local nocomp = ("`nocomparison'" != "")

    * Validate comppctile
    if `comppctile' < 0 | `comppctile' >= 100 {
        di as error "comppctile() must be between 0 and 99."
        exit 198
    }

    * Validate options
    if `nocomp' == 0 & "`group'" == "" & `comppctile' == 0 {
        di as error "group() is required unless nocomparison or comppctile() is specified."
        exit 198
    }

    * comppctile mode: recode bottom X% of dose as comparison
    if `comppctile' > 0 {
        if `baseperiod' == -1 {
            di as error "baseperiod() is required with comppctile()."
            exit 198
        }
        local gval = `baseperiod' + 1

        * Find the cutoff: bottom quartile of dose among units with dose > 0
        tempvar _dose_pos
        qui gen double `_dose_pos' = `dose' if `dose' > 0
        qui centile `_dose_pos', centile(`comppctile')
        local dose_cutoff = r(c_1)

        * Create group variable: 0 for comparison, gval for treated
        tempvar _grp
        qui gen int `_grp' = cond(`dose' <= `dose_cutoff', 0, `gval')
        local group `_grp'

        * Count groups for display
        qui count if `_grp' == 0 & `time' == `baseperiod'
        local n_comp = r(N)
        qui count if `_grp' == `gval' & `time' == `baseperiod'
        local n_treat = r(N)

        di as text ""
        di as text "Comparison group: bottom `comppctile'% of dose distribution"
        di as text "  Dose cutoff:    " as result %9.4f `dose_cutoff'
        di as text "  Comparison N:   `n_comp'"
        di as text "  Treated N:      `n_treat'"

        qui levelsof `time' if `time' >= `gval', local(post_periods)
        local n_post : word count `post_periods'
    }
    else if `nocomp' {
        * No comparison group mode: need baseperiod to determine post-periods
        if `baseperiod' == -1 {
            di as error "baseperiod() is required with nocomparison."
            exit 198
        }
        local gval = `baseperiod' + 1

        * Create a dummy group variable: everyone is treated
        tempvar _grp
        qui gen int `_grp' = `gval'
        local group `_grp'

        qui levelsof `time' if `time' >= `gval', local(post_periods)
        local n_post : word count `post_periods'
    }
    else {
        * Standard mode with comparison group
        tempvar is_treated
        qui gen byte `is_treated' = (`group' > 0)

        qui levelsof `group' if `is_treated', local(gvals)
        local n_groups : word count `gvals'
        if `n_groups' != 1 {
            di as error "contdid currently supports a single treatment cohort."
            di as error "Found `n_groups' distinct nonzero group values."
            exit 198
        }
        local gval : word 1 of `gvals'

        if `baseperiod' == -1 {
            local baseperiod = `gval' - 1
        }

        qui levelsof `time' if `time' >= `gval', local(post_periods)
        local n_post : word count `post_periods'
    }

    di as text ""
    di as text "Continuous Treatment DiD (Callaway, Goodman-Bacon & Sant'Anna)"
    di as text "{hline 60}"
    di as text "Outcome:           `yvar'"
    di as text "Dose:              `dose'"
    if `nocomp' {
        di as text "Mode:              No comparison group (relative ATT)"
    }
    else if `comppctile' > 0 {
        di as text "Mode:              Bottom `comppctile'% as comparison"
        di as text "Treatment cohort:  `gval'"
    }
    else {
        di as text "Treatment cohort:  `gval'"
    }
    di as text "Base period:       `baseperiod'"
    di as text "Post periods:      `n_post' (`post_periods')"
    di as text "B-spline degree:   `degree'"
    di as text "Interior knots:    `nknots'"
    di as text "Bootstrap iters:   `biters'"
    di as text "Dose eval points:  `ndvals'"
    di as text "{hline 60}"

    * Reshape to wide and pass to Mata
    preserve

    qui keep `id' `time' `yvar' `dose' `group'
    qui sort `id' `time'

    qui duplicates tag `id' `time', gen(_dup)
    qui count if _dup > 0
    if r(N) > 0 {
        di as error "Duplicate id-time observations found. Data must be a balanced panel."
        restore
        exit 198
    }
    qui drop _dup

    * Build list of all periods excluding base (before reshape drops time)
    qui levelsof `time' if `time' != `baseperiod', local(all_periods)
    local all_periods_str "`all_periods'"

    tempfile panel_data
    qui save `panel_data'

    qui bysort `id': keep if _n == 1
    qui keep `id' `dose' `group'
    tempfile unit_data
    qui save `unit_data'

    use `panel_data', clear
    qui keep `id' `time' `yvar'
    qui reshape wide `yvar', i(`id') j(`time')

    qui merge 1:1 `id' using `unit_data', nogen
    qui sort `id'

    * Call Mata driver
    tempname att_dose_mat acrt_dose_mat period_mat

    mata: _contdid_main("`yvar'", "`dose'", "`group'", `gval', `baseperiod', `degree', `nknots', `biters', `ndvals', `alpha', "`post_periods'", "`all_periods_str'", "`att_dose_mat'", "`acrt_dose_mat'", "`period_mat'", `nocomp')

    restore

    * Post matrices to e()
    mat `att_dose_mat' = `att_dose_mat'
    mat colnames `att_dose_mat' = dose att se ci_lo ci_hi ub_lo ub_hi
    ereturn matrix att_dose = `att_dose_mat'

    mat `acrt_dose_mat' = `acrt_dose_mat'
    mat colnames `acrt_dose_mat' = dose acrt se ci_lo ci_hi ub_lo ub_hi
    ereturn matrix acrt_dose = `acrt_dose_mat'

    * Post per-period results
    mat `period_mat' = `period_mat'
    mat colnames `period_mat' = period att se_att ci_lo_att ci_hi_att acrt se_acrt ci_lo_acrt ci_hi_acrt
    ereturn matrix period_results = `period_mat'

    ereturn local cmd "contdid"
    ereturn local yvar "`yvar'"
    ereturn local dose "`dose'"
    ereturn local group "`group'"
    ereturn local depvar "`yvar'"
    ereturn scalar nocomp = `nocomp'
    ereturn scalar comppctile = `comppctile'
    ereturn scalar baseperiod = `baseperiod'
    ereturn scalar gval = `gval'

    * Display results
    di as text ""
    di as text "{hline 60}"
    if `nocomp' {
        di as text "Overall Results (no comparison group, relative to d_min)"
    }
    else {
        di as text "Overall Results"
    }
    di as text "{hline 60}"
    di as text "  ATT  = " as result %9.4f e(overall_att) ///
       as text "  (SE = " as result %7.4f e(se_overall_att) as text ")"
    di as text "  ACRT = " as result %9.4f e(overall_acrt) ///
       as text "  (SE = " as result %7.4f e(se_overall_acrt) as text ")"
    di as text "{hline 60}"
    di as text "  Sup-t critical value (ATT):  " as result %6.3f e(crit_att)
    di as text "  Sup-t critical value (ACRT): " as result %6.3f e(crit_acrt)
    di as text "{hline 60}"
    if `nocomp' {
        di as text "  N = " as result e(N) as text " (all units, no comparison group)"
    }
    else {
        di as text "  N = " as result e(N) as text ///
           "  (treated: " as result e(N_treated) ///
           as text ", comparison: " as result e(N_comparison) as text ")"
    }
    di as text "  Post-treatment periods: " as result e(n_post)
    di as text "  Dose evaluation points: " as result e(ndvals)
    di as text "{hline 60}"
end
