*! version 0.1.0  02jul2026
*! stacked: Stacked Difference-in-Differences (Wing, Hollingsworth & Freedman)
*! Stata port of the R stacked package
program define stacked, rclass
    version 16

    gettoken subcmd rest : 0, parse(" ,")
    local subcmd = lower("`subcmd'")

    if "`subcmd'" == "build" {
        _stacked_build `rest'
        return add
    }
    else if "`subcmd'" == "kappa" {
        _stacked_kappa `rest'
        return add
    }
    else if "`subcmd'" == "reg" {
        _stacked_reg `rest'
        return add
    }
    else if "`subcmd'" == "summary" {
        _stacked_summary `rest'
        return add
    }
    else if "`subcmd'" == "plot" {
        _stacked_plot `rest'
        return add
    }
    else if "`subcmd'" == "levels" {
        _stacked_levels `rest'
        return add
    }
    else if "`subcmd'" == "pscore" {
        _stacked_pscore `rest'
        return add
    }
    else if "`subcmd'" == "use" {
        _stacked_use `rest'
        return add
    }
    else if "`subcmd'" == "duckconnect" {
        _stacked_duckconnect `rest'
        return add
    }
    else if "`subcmd'" == "duckdisconnect" {
        capture jdbc disconnect
        global STACKDID_DUCK_CONNECTED ""
        global STACKDID_DUCK_TABLE ""
        display as text "DuckDB session closed"
    }
    else {
        display as error `"unknown subcommand "`subcmd'""'
        display as error "valid subcommands: build, kappa, reg, summary, plot, levels, pscore, duckconnect, duckdisconnect"
        exit 198
    }
end
