# roisim

Monte Carlo return-on-investment simulation for Stata, with tornado export.

`roisim` reports a program's return on investment as a distribution that a
board can plan against, rather than a single ratio that may depend heavily
on one uncertain input. You give it an
effect estimate with its standard error, plausible bounds on the program
cost, and a discount rate and horizon. It draws every uncertain input
thousands of times, computes the return on investment for each draw, and
reports the percentile distribution alongside the break-even probability,
Pr(ROI > 0), the share of draws in which discounted benefits exceed the
cost. A median ROI of 1.5 with a tenth percentile of 0.4 means that 9 in 10
draws return at least forty cents net on the dollar, which the single ratio
of 1.5 does not show.

It also shows which inputs matter most. A one-way sensitivity sweep
holds every input at its central value, swings one input at a time from the
low to the high end of its plausible range, and records how far the ROI
moves. The `saving()` option writes that table to a CSV file, sorted longest
swing first, ready for a tornado bar chart. With the tornado in hand, a
board can focus its discussion on the one or two inputs that move the ROI
most.

The command touches no data in memory, ships no datasets, and makes no
network calls. Everything is left in `r()` for programmatic use.

## Install

From GitHub:

```stata
net install roisim, from("https://raw.githubusercontent.com/ericabooth/roisim-stata-public/main/") replace
help roisim
```

Requires Stata 16.0 or newer. No dependencies.

## Quick start

A job-training program: an estimated earnings gain of $3,000 per participant
per year (SE $900), a total cost between $3,800 and $4,600 for one participant,
benefits persisting 3 to 5 years, discounted at 2 to 7 percent:

```stata
roisim, effect(3000) se(900) costlow(3800) costhigh(4600) ///
    discountrange(0.02 0.07) horizonrange(3 5)            ///
    reps(10000) seed(20260706)                            ///
    saving(tornado.csv, replace)

display "median ROI  = " r(p50)
display "Pr(ROI > 0) = " r(prpos)

* tornado chart, longest bar at the top
import delimited using tornado.csv, clear
graph hbar (asis) swing, over(input, sort(1) descending) ///
    title("Tornado: what moves the ROI")
```

The model each replication: effect ~ Normal(effect, se); cost ~
Uniform(costlow, costhigh); annual benefit = njoiners x value x effect draw;
PV of benefits discounts that benefit over the horizon; ROI = (PV − cost) /
cost. ROI is a net return per dollar: 0 means discounted benefits exactly
equal the cost. With `discountrange()` or `horizonrange()`, the rate or the number
of years is drawn each replication too; otherwise they stay fixed and are
omitted from the tornado sweep (`r(n_swept)` records how many inputs were
swept).

See `help roisim` for the full model, all options, and more examples.

## Stored results

| Result | Meaning |
| --- | --- |
| `r(p1)` ... `r(p99)` | percentiles 1, 5, 10, 25, 50, 75, 90, 95, 99 of simulated ROI |
| `r(mean)`, `r(sd)`, `r(min)`, `r(max)` | moments and extremes of simulated ROI |
| `r(prpos)` | Pr(ROI > 0), the break-even probability |
| `r(roi_central)` | ROI with every input at its central value |
| `r(pv_central)`, `r(pvfactor)` | present value of benefits and annuity factor at central values |
| `r(reps)` | number of replications |
| `r(n_swept)` | number of inputs in the tornado sweep |
| `r(effect)`, `r(se)`, `r(costlow)`, `r(costhigh)`, `r(njoiners)`, `r(value)` | inputs as given |
| `r(pct)` | 1 x 9 matrix of the nine percentiles |
| `r(tornado)` | n_swept x 6 matrix: low, central, high, roi_low, roi_high, swing |
| `r(cmd)`, `r(saving)` | command name; CSV path when `saving()` was given |

## Limitations (v0.1.1)

The effect is Normal, the cost is Uniform, and draws are independent across
inputs; correlated draws and other distribution families are not supported.
Fix the accounting perspective (whose costs, whose benefits) before reaching
for the command, and consider reporting results at more than one discount
rate.

## Changelog

- 0.1.1 (2026-11-09): `saving()` adds `.csv` when the file name has no
  extension, and accepts a file name in compound quotes.
- 0.1.0 (2026-07-06): first release.

## License

MIT. See [LICENSE](LICENSE). Copyright (c) 2026 Eric A. Booth.

## Companion book

`roisim` is used in Chapter 8 of:

Booth, E. A., and E. Teas. January 2027. *Applied Program Evaluation Using Stata:
A Practical Workflow from Data to Deliverables*. Austin, TX: Applied Evidence Press.
<https://ericabooth.github.io/applied-evaluation-stata/>

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).
