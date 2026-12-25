*! version 0.3.0  02jul2026
*! stacked use: load a dataset bundled with the stacked package
*! Searches (1) data/<name>.dta relative to the working directory (the repo
*! layout, or after net get stacked), (2) <name>.dta in the working
*! directory, (3) the adopath via findfile.
program define _stacked_use, rclass
    version 16

    syntax anything(name=dsname id="dataset name") [, CLEAR ]

    local dsname = subinstr(`"`dsname'"', ".dta", "", .)
    local dsname = trim(`"`dsname'"')

    local valid "medicaid smoke acs_micro signflip unparallel pscore_stack"
    if !strpos(" `valid' ", " `dsname' ") {
        display as error "unknown stacked dataset: `dsname'"
        display as error "available datasets: `valid'"
        exit 601
    }

    capture confirm file "data/`dsname'.dta"
    if _rc == 0 {
        use "data/`dsname'.dta", `clear'
        display as text "(loaded data/`dsname'.dta)"
        exit
    }
    capture confirm file "`dsname'.dta"
    if _rc == 0 {
        use "`dsname'.dta", `clear'
        display as text "(loaded `dsname'.dta)"
        exit
    }
    capture findfile "`dsname'.dta"
    if _rc == 0 {
        use "`r(fn)'", `clear'
        display as text "(loaded `r(fn)')"
        exit
    }

    display as error "dataset `dsname'.dta not found"
    display as error "if you installed with net install, fetch the bundled datasets into the"
    display as error "current directory once with:  net get stacked"
    display as error "or run Stata from the package repository, which contains data/`dsname'.dta"
    exit 601
end
