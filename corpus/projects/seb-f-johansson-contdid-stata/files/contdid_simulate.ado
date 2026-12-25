*! version 1.0.0  13mar2026
*! contdid_simulate: Simulate data for contdid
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

cap program drop contdid_simulate
program define contdid_simulate
    syntax , N(integer) [Tmin(integer 2010) Tmax(integer 2019) ///
        Gval(integer 2013) Share_treated(real 0.7) ///
        Dose_linear(real 2) Dose_quadratic(real -1) SEED(integer 12345)]

    clear
    set seed `seed'
    set obs `n'

    gen long id = _n
    gen byte treated = (runiform() < `share_treated')
    gen double dose = runiform() * treated
    gen int group = `gval' * treated
    gen double eta = group/1000 + rnormal()

    local n_periods = `tmax' - `tmin' + 1
    expand `n_periods'
    bysort id: gen int time = `tmin' + _n - 1

    gen double eps = rnormal()
    gen double y0 = time + eta + eps

    gen byte post = (time >= `gval') & (group > 0)
    gen double tau = (`dose_linear' * dose + `dose_quadratic' * dose^2) * post

    gen double Y = y0 + tau

    keep id time Y dose group
    order id time Y dose group
    compress

    label var id    "Unit identifier"
    label var time  "Time period"
    label var Y     "Outcome"
    label var dose  "Treatment dose (0 = never-treated)"
    label var group "Treatment group (0 = never-treated)"

    di as text ""
    di as text "Simulated contdid data: `n' units x `n_periods' periods"
    di as text "  Treatment cohort: `gval'"
    di as text "  Share treated:    `share_treated'"
    di as text "  True ATT(d) = `dose_linear'*d + (`dose_quadratic')*d^2"
    di as text "  True ACRT(d) = `dose_linear' + 2*(`dose_quadratic')*d"
end
