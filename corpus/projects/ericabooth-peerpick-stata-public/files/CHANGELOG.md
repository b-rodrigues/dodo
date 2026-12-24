# Changelog

All notable changes to peerpick. Dates are the day the work landed locally.

## 0.3.0 — 2026-12-24

New: the methods side by side, and how unlike the peers are one by one. No peer
group, weight, gap, or interval from 0.2.1 changes.

- `peerpick compare` replays the last call and runs each other method it has the
  information for (Mahalanobis, Euclidean, coarsened cells, propensity score,
  predicted value, cluster, entropy, and, with `path()`, path, growth, both, and
  synthetic control). `with()` adds groups you already have. The runs
  share the candidates, except that the propensity score takes its peers only
  from outside `group()`. Every group is measured on the same factors and SDs,
  and the table gives the
  distance of the peers' mean, the distance of a typical peer, the factor that
  fits worst, the overlap with the call, and the gap if there is an outcome. A
  method without a group is listed with the reason. `pp_votes` counts the runs
  that picked each unit. Results are in `r(compare)`, `r(stddiff)`,
  `r(common)`, and `r(not_run)`.
- The balance table has a new last column, `spread`: the SD of the factor among
  the peers over the sample SD. `r(balance)` has five columns instead of four;
  the first four are as before.
- Under the balance table, and in `r(dist_mean)`, `r(dist_peer)`, and
  `r(dist_cand)`: the distance from the focal unit of the peers' mean, a typical
  peer, and a typical candidate, in SD per factor.
- New check `not_closer`: a typical peer is no closer to the focal unit than a
  typical candidate.
- `peerpick peers` lists the peers one by one beside the focal unit: rank, weight,
  distance in SD per factor, the factor on which each differs most, and the
  outcome. `values` adds the factor values. `mutual` reruns the call for each peer
  and says whether it would pick the focal unit in turn.
- `peerpick compare` has three options for the matches themselves: `grid` (units by
  methods), `keep` (each method's weights as variables), and `matches()` (one row
  per method and peer in a `.dta` or `.csv` file). `r(compare)` has a last
  column, `shared`, the weight a group has in common with the call's group.
- `peerpick validate` treats each candidate as the focal unit in turn and reports how
  well each method's peers predict its outcome, next to the mean of all
  candidates, for one or more values of `k()`. The focal unit of the call takes
  no part.
- The output lists the peers by name under the gap counts (`r(peer_names)`).
- Help: sections on choosing when no law, program rule, or design names the
  comparison group, on `peerpick compare`, on the matches as data, and on
  `peerpick validate`.

Fixed:

- `method(synth)` could stop with error 3200, depending on the sort order, when the
  donors match the focal unit's path exactly. Calls that ran before give the same
  weights.
- The ledger recorded the version as 0.2.1 whatever the version was. It now
  records the version that wrote it.

## 0.2.1 — 2026-12-21

- `caliper()` now works in every method that keeps the k nearest. In 0.2.0
  `cem`, `typology` with factors, `predicted`, and `trajectory` accepted it,
  printed "0 beyond the caliper", and ignored it, so a peer could be farther
  away than the caliper. `cluster`, `entropy`, `list`, and `synth` do not pick
  by distance and now stop with error 198 when `caliper()` is given. Results
  without `caliper()` do not change. With it in `knn` and `pscore` the peers do
  not change, and the `pscore` note now gives the nearest candidate's distance,
  as `knn` already did. `spec`, `placebo`, and `stability` skip a run with no
  unit inside the caliper and count it in `r(n_failed)`.
- `method(trajectory)` with factors stops with error 416 when the focal unit is
  missing a factor at the last pre period. In 0.2.0 it dropped the factors
  without saying so and matched on the outcome path alone.
- `method(trajectory)` finds peers when `if` or `in` leaves out the first
  periods in the data, and `method(synth)` no longer marks rows that `if` or
  `in` leaves out.
- `peerpick stability` and `peerpick spec, dropone` shorten `weights()` with the
  factor list. In 0.2.0 every drop-one run of a weighted call failed.
- `peerpick spec` stops with a clear error when no specification finds a group.
  `nostrata` and `distance(all)` add rows only when they change the call.
- A call that stops because it finds no peers (including an empty `cem` cell, or a
  focal unit alone in its cluster) removes the variables it created, so the
  corrected call runs without `replace`.
- New check `weights_unused`: `weights()` was given but had no effect, because
  the call does not use the standardized Euclidean distance.
- `method(cluster)` no longer changes the random-number state. In 0.2.0 it
  left Stata's seed at the value of `seed()`, so a later random draw in the
  caller's program depended on it.
- Help and README corrections: `nochecks`, the Euclidean fallback, the scale used
  by `method(list)`, the units in the placebo runs, and `r(n_outliers)`.
- Units tied on distance in the `ledger()` file are now in order of the id, so
  the same call writes the same file.

## 0.2.0 — 2026-12-20

New: pruning rules, a status for every unit, checks, and a ledger file;
factors and the outcome path matched together. `peermatch` 0.3.0 now runs
through this release.

- `ledger()` checks its path before any work: a missing folder stops with
  error 603 and says so, and an existing file without `replace` stops with
  602.
- `peerpick stability` without `outcome()` shows overlap only, with no empty
  gap column.
- The outlier test runs in Mata and no longer moves the random-number state
  (`hadimvo` draws `uniform()`, so every call used to change what `set seed`
  gives later). Up to 5,000 units in scope it is Hadi's test with `hadimvo`'s
  algorithm (the same flags and distances on 14 test data sets). Above 5,000 it
  is BACON (Billor, Hadi, and Velleman 2000), matching `mvBACON` in R's
  robustX on 11 test data sets: a full call on 50,000 units takes 0.3
  seconds, against 523 with `hadimvo`. `r(outlier_test)` says which ran.
  robustX, not Weber's Stata `bacon` 1.0.1, is the reference: `bacon` compares
  the unsquared distance with an unsquare-rooted chi-squared quantile (on
  `auto` it flags 0 cars where `mvBACON` and `hadimvo` flag 14), uses
  $1-\alpha$ instead of $1-\alpha/N$, and never drops a unit from the clean
  subset. The README gives the formulas and the tests.
- Test files now carry the package prefix (`peerpick_test01_methods.do` ...
  `peerpick_runall.do`), because SSC stores every package's files in shared
  folders by first letter.
- `r(prune_note)`: a one-line summary of the pruning counts for a graph note
  or dashboard label; the `graph` option adds it to its note, titles the graph
  with the focal unit's name, and puts the legend below the plot.
- `prune()` drops units before picking, only when asked: `size(var #)`,
  `flag(var)`, and `outliers[(#)]` (the multivariate outlier test, cross-section
  only). Missing values are always dropped, now counted by variable, and a
  focal unit with a missing value stops with error 416.
- New variable `pp_status` (codes 1 to 11, value label `pp_status`) for every
  unit in scope: focal, peer, candidate not picked, outside the stratum,
  pruned for missing, size, outlier, flag, or distance, excluded, outside the
  cell or cluster or list. `pp_dist` is now kept for every eligible
  candidate; `pp_rank` stays on the peers.
- The output adds `pruning rules:`, `units:` (counts by status and reason; a
  rule you asked for is listed even when it drops no one), `support:`, and one
  `check:` line per condition: `range`, `support`, `shortfall`, `sparse`
  (`mincell()`), `outliers`, `focal_outlier`, `collinear`, `fallback`,
  `weights`, `noconverge`, `outlier_skipped`, `focal_size`, `focal_flag`.
  `nochecks` turns off the default outlier test and the `sparse` check.
- `ledger(file[, replace])` writes one row per unit (`.dta` or `.csv`) with
  the status code and text, the reason, rank, distance, weight, outlier flag,
  factors, and the settings of the call.
- `covariance(sample|pool)`. The default is now `sample`: the Mahalanobis
  covariance and the Euclidean SDs come from every unit left after `if`/`in`,
  missing values, and pruning, not only from the focal unit's stratum.
  **This changes results when `strata()` is used, and for `method(cem)`**,
  which measures distance inside the focal unit's cell; `covariance(pool)`
  reproduces 0.1.x. For the other methods without `strata()` nothing changes,
  except the distances and ranks that `method(list)` reports.
- `path(varlist)` and `pathweight(#)` add the pre-period outcome path to the
  `knn` distance; `method(trajectory)` now uses factors in the distance the
  same way (they were only reported before).
- `r(peers)` lists the peers nearest first (by `pp_rank`; ties and unranked
  peers by id). Before, it was sorted by id.
- The subcommands stop with error 459 when a variable the last call names has
  changed or is gone since that call, instead of replaying on different data.
  Sorting, new variables, and changes to other variables are fine.
- `method(trajectory)` lists the outcome at each window period in the balance
  table, as `knn` lists the `path()` columns. `factorsonly` matches a
  trajectory call on the factors alone; `stability` uses it.
- `exclude()` and `dropfactor()` are documented.
- `caliper()` must be positive; the note gives the nearest candidate's
  distance when the caliper leaves fewer than k.
- Constant and collinear factors are named in a check line.
- `peerpick spec`, `placebo`, and `stability` count reruns that fail
  (`r(n_failed)`) instead of skipping them silently, keep the call's pruning
  rules, and do not rewrite the ledger. `stability` adds `covariates_only` and
  `path_only` rows when there is a path (`path()`, or `method(trajectory)`
  with factors), and a `shared` column in `r(dropfactor)`.
- New stored results: `r(k_asked)`, `r(N_scope)`, `r(N_pruned)`,
  `r(pruned_missing)`, `r(pruned_size)`, `r(pruned_flag)`,
  `r(pruned_outlier)`, `r(pruned_distance)`, `r(N_excluded)`,
  `r(N_stratum)`, `r(N_cell)`, `r(N_notpicked)`, `r(n_outliers)`,
  `r(kth_dist)`, `r(median_dist)`, `r(pathweight)`, `r(covariance)`,
  `r(path)`, `r(prune_rules)`, `r(prune_text)`, `r(checks)`,
  `r(checks_text)`, `r(ledger)`, and the matrices `r(status)` and `r(prune)`.
- Fix: `id()` (with `time()`, in a panel) must now be unique only within the
  sample `if` and `in` select, so one period of a panel can be used with
  `if year == 2019`; before, any duplicate anywhere in the data stopped the
  command with r(459).
- Fix: the replay subcommands failed with r(111) when the call held a quoted
  argument containing parentheses, such as `saving("a (1).png")`.
- New tests `peerpick_test04_v020.do` and `peerpick_test05_pruning.do`.

## 0.1.3 — 2026-12-20

Wording.

- The balance table's third column is now labeled `sample` and its header
  reads `/ sample SD`. The column and the SD have always been computed over
  every unit in the estimation sample; the old label `pool` collided with
  the `pool:` line, which counts the candidates left after `strata()`,
  `if`/`in`, and `exclude()`. The `r(balance)` column is renamed from `pool`
  to `sample` to match.

## 0.1.2 — 2026-11-09

Fixes.

- `peerpick spec`, `placebo`, and `stability` no longer drop a documented
  abbreviation when they replay the last call. In 0.1.1 any prefix of two
  or more letters matched an option being replaced, so `gr(border)` (the
  help's abbreviation of `group()`) was stripped as if it were `graph`,
  and the replays after `method(pscore)` failed with r(198). Each option
  is now matched against its own minimum abbreviation.
- When `distance(mahalanobis)` falls back to the standardized Euclidean
  distance (no more candidates than factors), `r(distance)` now says
  `euclidean` and `r(note)`, shown in the output, says why. Before, the
  fallback was silent and `r(distance)` said `mahalanobis`.
- An empty candidate pool (for example, a dataset holding only the focal
  unit) now exits with error 2001 and a message instead of a Mata
  conformability error.
- The examples do-file and the test files now run from the flat folder
  that `net get peerpick` fills as well as from a repo clone. Before,
  they looked only in `../data` and stopped with r(601) after `net get`.
- Help: the last example saves to the current folder (it named a
  `build/` folder that need not exist), and the Lawson and Hanson
  reference renders its title in italics instead of showing raw braces.
- `tests/build_testdata.do` quotes its temporary file, so it runs when
  the temporary folder path has a space.
- New checks in `tests/test03_regressions.do`.

## 0.1.1 — 2026-11-09

Fixes.

- The `graph` option no longer empties the stored results. In 0.1.0
  `graph dot` cleared `r()` before it was returned, so `r(gap)`,
  `r(peers)`, `r(balance)`, and the rest were missing after any call with
  `graph`.
- `method(cem)` with `strata()` and no factors now keeps the whole
  stratum, as the help says, and ignores `k()`. In 0.1.0 it kept an
  arbitrary 10 units of the stratum, chosen by the sort order.
- Candidates tied at the same distance are now taken in order of the id
  in every method that keeps the k nearest, so results no longer depend on
  the sort order or the Stata version. Untied results are unchanged.
- String ids that contain spaces (county names, for example) now stay
  whole: `r(peers)` quotes each id, and `peerpick stability` and the
  Jaccard overlap in `peerpick spec` work on whole ids. In 0.1.0
  `stability` split such ids into words, excluded nothing, and reported
  perfect stability.
- New `tests/test03_regressions.do` covers each fix.

## 0.1.0 — 2026-10-20

First release.

- Ten methods behind one syntax: `knn` (Mahalanobis or standardized
  Euclidean, with strata, caliper, and factor weights), `cem`, `typology`,
  `pscore`, `predicted`, `cluster`, `entropy`, `list`, `trajectory`, and
  `synth`.
- Every call leaves `pp_peer`, `pp_w`, `pp_dist`, `pp_rank`, a balance table
  of standardized differences, and the outcome gap with a t interval on the
  effective number of comparison units.
- `peerpick spec`, `peerpick placebo`, and `peerpick stability` replay the
  last call to check the choice.
- Synthetic-control weights solved by Lawson-Hanson nonnegative least
  squares with a sum-to-one constraint; entropy balancing by Newton's method
  on the dual, reporting the remaining imbalance when the focal unit lies
  outside the convex hull.
- `simulator/peer_simulator.html`: an offline, single-file companion page
  for making the same three choices by hand (unit, question, method) and
  watching the group, the gap, the balance, and the sensitivity change.
  Template, data, fonts, and build script included.
- Test battery on real data: Texas counties (ACS 2019-23, PLACES 2025 release,
  RUCC 2023), the SAIPE county poverty panel 2005-2023, and FRED state
  unemployment, income, and population 2000-2024.
