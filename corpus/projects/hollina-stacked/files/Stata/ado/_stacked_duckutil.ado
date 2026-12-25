*! version 0.2.0  02jul2026
*! Shared helpers for the stacked DuckDB (parquet) backend.
*! Subcommands (all return through r()):
*!   ensureconnect                       - connect with defaults if needed
*!   fromsql,  parquet(...)              - r(from): read_parquet/read_csv_auto source
*!   basesql,  parquet() time() adopt()  - r(base): SELECT with normalized time/adopt
*!                                         (numeric passthrough; DATE -> days since
*!                                         1970-01-01, matching the R package)
*!   checks,   parquet() time() unit() adopt() [popvar() weightvar() weighttype()]
*!                                       - column existence/type + unit-constant
*!                                         adoption (+ pop_constant) probes
*!   ctrlpred, controltype() a() focal() kq() [nythorizon()] - r(pred)
*!   qwexpr,   weighttype() [w() pop() unit()] - r(expr): q_weight window expression
program define _stacked_duckutil, rclass
    version 17
    gettoken fn 0 : 0, parse(" ,")

    if "`fn'" == "ensureconnect" {
        if "$STACKDID_DUCK_CONNECTED" == "" {
            _stacked_duckconnect, quietly2
        }
        exit
    }

    if "`fn'" == "fromsql" {
        syntax , PARQUET(string)
        local esc = subinstr(`"`parquet'"', "'", "''", .)
        if strpos(lower(`"`parquet'"'), ".csv") {
            return local from "read_csv_auto('`esc'')"
        }
        else {
            return local from "read_parquet('`esc'')"
        }
        exit
    }

    if "`fn'" == "basesql" {
        syntax , PARQUET(string) Time(name) Adopt(name)
        _stacked_duckutil fromsql, parquet(`"`parquet'"')
        local from "`r(from)'"

        * Column types, probed NUMERICALLY: Stata's jdbc load cannot read
        * DuckDB VARCHAR results (CLOB mapping), so DESCRIBE is used as a
        * FROM source and only numeric flags come back.
        preserve
        foreach v in `time' `adopt' {
            quietly jdbc load, exec("SELECT CAST(SUM(CASE WHEN column_type = 'DATE' THEN 1 ELSE 0 END) AS DOUBLE) AS isdate, CAST(SUM(CASE WHEN column_type LIKE 'TIMESTAMP%' THEN 1 ELSE 0 END) AS DOUBLE) AS ists, CAST(SUM(CASE WHEN column_type IN ('TINYINT','SMALLINT','INTEGER','BIGINT','HUGEINT','UTINYINT','USMALLINT','UINTEGER','UBIGINT','FLOAT','DOUBLE') OR column_type LIKE 'DECIMAL%' THEN 1 ELSE 0 END) AS DOUBLE) AS isnum, CAST(COUNT(*) AS DOUBLE) AS found FROM (DESCRIBE SELECT * FROM `from') WHERE column_name = '`v''") clear
            if found[1] == 0 {
                display as error "column `v' not found in parquet source"
                exit 111
            }
            if ists[1] > 0 {
                display as error "column `v' is a timestamp; convert to a date or numeric before using parquet()"
                exit 459
            }
            if isdate[1] > 0 {
                local x_`v' "CAST(datediff('day', DATE '1970-01-01', `v') AS DOUBLE) AS `v'"
            }
            else if isnum[1] > 0 {
                local x_`v' "CAST(`v' AS DOUBLE) AS `v'"
            }
            else {
                display as error "column `v' must be numeric or a date"
                exit 459
            }
        }
        restore
        return local base "SELECT * REPLACE (`x_`time'', `x_`adopt'') FROM `from'"
        exit
    }

    if "`fn'" == "ctrlpred" {
        syntax , CONTROLtype(string) A(string) FOCAL(string) KQ(string) [NYThorizon(integer -1)]
        local nyt "(`a' IS NOT NULL AND `a' > `focal' + `kq'"
        if `nythorizon' != -1 {
            local nyt "`nyt' AND `a' <= `focal' + `kq' + `nythorizon'"
        }
        local nyt "`nyt')"
        local never "(`a' IS NULL)"
        if "`controltype'" == "never_treated"        return local pred "`never'"
        else if "`controltype'" == "not_yet_treated" return local pred "`nyt'"
        else                                         return local pred "(`never' OR `nyt')"
        exit
    }

    if "`fn'" == "qwexpr" {
        syntax , WEIGHTtype(string) [W(string) POP(string) Unit(name)]
        if "`w'" == "" local w "1.0"
        local wpop "`pop'"
        if "`w'" != "1.0" & "`pop'" != "" local wpop "`w' * `pop'"

        * (sub-experiment sum)/(stack sum) of a weighted row expression
        local SF1 "(CAST(SUM("
        local SF2 ") OVER (PARTITION BY s.sub_exp) AS DOUBLE) / SUM("
        local SF3 ") OVER ())"

        if "`weighttype'" == "unit_weights" {
            local nx "s.treat * `w'"
            local cx "(1 - s.treat) * `w'"
        }
        else if "`weighttype'" == "population_between" {
            local nx "s.treat * `wpop'"
            local cx "(1 - s.treat) * `w'"
        }
        else if inlist("`weighttype'", "pop_constant", "pop_total_periods", "pop_period_specific") {
            local nx "s.treat * `wpop'"
            local cx "(1 - s.treat) * `wpop'"
        }
        else if "`weighttype'" == "sample_share" {
            local nx "`w'"
            local cx "(1 - s.treat) * `w'"
        }
        else {
            display as error "weighttype(`weighttype') not supported with parquet()"
            exit 198
        }

        local num "`SF1'`nx'`SF2'`nx'`SF3'"
        local ctl "`SF1'`cx'`SF2'`cx'`SF3'"
        local expr "CASE WHEN s.treat = 1 THEN `w' ELSE `w' * (`num' / `ctl') END"

        if inlist("`weighttype'", "pop_constant", "pop_period_specific") {
            local expr "(`expr') * `pop'"
        }
        else if "`weighttype'" == "pop_total_periods" {
            local expr "(`expr') * SUM(`pop') OVER (PARTITION BY s.`unit', s.sub_exp)"
        }
        return local expr "`expr'"
        exit
    }

    if "`fn'" == "checks" {
        syntax , PARQUET(string) Time(name) Unit(name) Adopt(name) ///
            [POPvar(name) WEIGHTvar(name) WEIGHTtype(string)]
        _stacked_duckutil fromsql, parquet(`"`parquet'"')
        local from "`r(from)'"

        preserve

        * columns exist? (numeric probes only; jdbc load cannot read VARCHAR)
        foreach v in `time' `unit' `adopt' `popvar' `weightvar' {
            quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS found FROM (DESCRIBE SELECT * FROM `from') WHERE column_name = '`v''") clear
            if found[1] == 0 {
                display as error "column `v' not found in parquet source"
                exit 111
            }
        }
        * internal names must not exist
        quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS bad FROM (DESCRIBE SELECT * FROM `from') WHERE column_name IN ('sub_exp','event_time','treat','post','q_weight')") clear
        if bad[1] > 0 {
            display as error "columns named sub_exp/event_time/treat/post/q_weight already exist in the parquet source; rename them before using parquet()"
            exit 110
        }

        * adoption constant within unit
        quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS bad FROM (SELECT `unit' FROM `from' GROUP BY `unit' HAVING COUNT(DISTINCT `adopt') + MAX(CASE WHEN `adopt' IS NULL THEN 1 ELSE 0 END) > 1)") clear
        if bad[1] > 0 {
            display as error "adoption variable `adopt' varies within unit; a unit-constant adoption time is required"
            exit 459
        }

        * pop_constant: population constant within unit
        if "`weighttype'" == "pop_constant" {
            quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS bad FROM (SELECT `unit' FROM `from' GROUP BY `unit' HAVING COUNT(DISTINCT `popvar') > 1)") clear
            if bad[1] > 0 {
                display as error "population variable `popvar' varies over time within units;"
                display as error "use weighttype(pop_total_periods) or weighttype(pop_period_specific) for time-varying populations"
                exit 459
            }
        }

        restore
        exit
    }

    display as error "unknown _stacked_duckutil function: `fn'"
    exit 198
end
