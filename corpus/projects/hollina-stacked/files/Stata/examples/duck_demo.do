* Demonstration: stacked's DuckDB backend on a panel far larger than what
* you would want in Stata memory. Generates a 60M-row staggered-adoption
* panel directly inside DuckDB (never in Stata), writes parquet, then runs
* kappa / build / reg against the file. Mirrors dev/duck-demo.R in the R
* package. Run from the repository root.
clear all
adopath ++ "ado"
adopath ++ "test"

stacked duckconnect

display as text "generating 2,000,000-unit x 30-year panel in DuckDB ..."
timer clear
timer on 1
jdbc exec "COPY (WITH units AS (SELECT u.range AS unit, CASE WHEN random() < 0.4 THEN NULL ELSE 2005 + CAST(floor(random() * 10) AS INTEGER) END AS adopt_year, random() * 10 AS unit_fe FROM range(2000000) u) SELECT un.unit, y.range AS year, un.adopt_year, un.unit_fe + 0.1 * (y.range - 2000) + CASE WHEN un.adopt_year IS NOT NULL AND y.range >= un.adopt_year THEN 2.0 ELSE 0 END + (random() - 0.5) AS outcome, un.unit % 500 AS cluster_id FROM units un, range(2000, 2030) y) TO 'test/big_panel.parquet' (FORMAT PARQUET)"
timer off 1

display as text "stacked kappa against 60M rows ..."
timer on 2
stacked kappa, parquet("test/big_panel.parquet") time(year) unit(unit) ///
    adopt(adopt_year) kpre(1/3) kpost(1/3)
timer off 2

display as text "stacked build (stack stays in DuckDB) ..."
timer on 3
stacked build, parquet("test/big_panel.parquet") time(year) unit(unit) ///
    adopt(adopt_year) kpre(3) kpost(2)
timer off 3

display as text "stacked reg on the DuckDB-backed stack ..."
timer on 4
stacked reg outcome, duck cluster(cluster_id)
timer off 4
stacked plot, title("Event study estimated from 75M rows via DuckDB")

display as text ""
display as text "timers: 1=generate  2=kappa  3=build  4=reg  (seconds)"
timer list

stacked duckdisconnect
