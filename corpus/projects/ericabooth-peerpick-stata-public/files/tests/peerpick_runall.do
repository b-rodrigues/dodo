* peerpick_runall.do -- run the peerpick test battery from the tests/ folder
*   cd tests
*   do peerpick_runall.do
* The data builder needs the raw downloads two folders up (data/raw); when
* they are absent the shipped data files in ../data are used as they are.
version 16
clear all
capture confirm file "../../data/raw/saipe_tx_county_2005_2023.json"
if !_rc do build_testdata.do
else di as txt "raw downloads not present; testing against the shipped data files"
do peerpick_test01_methods.do
do peerpick_test02_panel_subcommands.do
do peerpick_test03_regressions.do
do peerpick_test04_v020.do
do peerpick_test05_pruning.do
do peerpick_test06_v021.do
do peerpick_test07_v030.do
do peerpick_test08_matches.do
do peerpick_test09_validate.do
di as res "peerpick: every test passed"
