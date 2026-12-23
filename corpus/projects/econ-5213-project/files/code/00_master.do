/*******************************************************************************

    00_master.do
    ECON 5213 Replication and Extension Project, Fall 2026
    Nowshed Hossain Imran

    Paper replicated:
        Paaso, Mikael, Vesa Pursiainen, and Sami Torstila. 2026. "Entrepreneur
        Debt Aversion and Financing Decisions: Evidence from COVID-19 Support
        Programs." Management Science 72 (5): 4474-4498.
        https://doi.org/10.1287/mnsc.2022.03007

    This file sets the project root and runs every do-file in order. It
    recreates every table, figure and log in output/ from a clean session.

    HOW TO RUN
        1. Put the two survey files in data/raw/paaso/ (see README.md).
        2. In Stata, change the working directory to the project folder
           (the folder that holds code/, data/, output/ and report/):
               cd "path to ECON-5213-Project"
        3. do code/00_master.do

    ORDER
        01_clean.do     imports the raw survey files, checks them, builds the
                        variables and saves data/clean/
        02_analysis.do  summary statistics, replication, discrepancy checks,
                        extensions, figures

    AI use: The study design, hypotheses, model choices and interpretation are my
        own. The code was written with the help of Claude (Anthropic), which I
        used to build this do-file from the course do-files, find and fix
        errors, and implement the extension tests. I have reviewed the code
        extensively and would appreciate any suggestions for improvement.

    Software: Stata 15.1 or later. User-written package, installed by
    02_analysis.do if missing: estout (eststo, esttab, estpost).

*******************************************************************************/

version 15.1
clear all
set more off
set varabbrev off
set seed 5213           // as in the Ch05 do-file; no step draws random numbers, set for reproducibility
capture log close

* all paths are relative to the project folder; pwd shows where Stata is
pwd

* if Stata opened this file from the code/ folder (for example by
* double-clicking it), move up one level to the project folder
capture confirm file "code/00_master.do"
if _rc != 0 {
    capture confirm file "00_master.do"
    if _rc == 0 {
        cd ..
    }
}
pwd

* stop early if Stata is not in the project folder
capture confirm file "code/00_master.do"
if _rc != 0 {
    display as error "Stata is not in the project folder."
    display as error "Use File > Change Working Directory, or cd, first."
    exit 601
}

capture mkdir "data/clean"
capture mkdir "output"

* one log for the whole run
log using "output/replication_log.log", text replace
display "Run started: " c(current_date) " " c(current_time) "  Stata " c(stata_version)

do "code/01_clean.do"
do "code/02_analysis.do"

display "Run finished: " c(current_date) " " c(current_time)
log close
