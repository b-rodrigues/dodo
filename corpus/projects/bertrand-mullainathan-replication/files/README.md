# Replication of Bertrand and Mullainathan (2004), Tables 1 and 4 (Panel A)

Henry Moriarty, December 1, 2026

## Citation

Bertrand, Marianne, and Sendhil Mullainathan. 2004. "Are Emily and Greg More Employable than Lakisha and Jamal? A Field Experiment on Labor Market Discrimination." *American Economic Review* 94 (4): 991–1013. https://doi.org/10.1257/0002828042002561.

## Summary

This project replicates Tables 1 and 4 (Panel A) of Bertrand and Mullainathan (2004) from the original data. All callback rates and sample sizes match the paper; see [the write-up](<output/Write Up.pdf>) for results and discussion. The original paper looks at racial discrimination through fictitious resumes sent in response to real job ads in Boston and Chicago with either African American sounding or White sounding names.

## Data and licenses

Bertrand, Marianne, and Mullainathan, Sendhil. Replication data for: Are Emily and Greg More Employable Than Lakisha and Jamal? A Field Experiment on Labor Market Discrimination. Nashville, TN: American Economic Association [publisher], 2004. Ann Arbor, MI: Inter-university Consortium for Political and Social Research [distributor], 2019-12-06. https://doi.org/10.3886/E116023V1

COPYRIGHT 2004 American Economic Association

The data are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0): https://creativecommons.org/licenses/by/4.0/. The original data file is in `data/raw/` and is not modified. `01_clean.do` creates a modified version (race and sex recoded as 0/1 indicators, new `admin`, `boston` and `good_resume` indicators, added variable and value labels). The cleaned file, `capstone_cleaned.dta`, is written to the output folder and is not included in this repository.

The full data license text is included in `data/raw/LICENSE.txt`.

Code in `do/` is released under the MIT License (see `LICENSE`); the data are licensed separately under CC BY 4.0.

## Folder Structure
```
data/raw/     original data + LICENSE.txt (never modified)
do/           all do-files
output/       tables, logs, write-up
```
## How to run

Open `do/00_master.do` in Stata and change the `cd` line to the location of the project folder on your computer. Outputs are written to `C:/Users/<username>/Documents/stata_out` (set by `global out` in `00_master.do`). On Mac or Linux, change this to any writable folder. Then run `00_master.do`.

## Scripts
```
00_master.do  sets paths and runs everything
01_clean.do   raw to clean data
02_table1.do  Table 1 (regressions, prtest p-values, Black rates)
03_table4.do  Table 4 Panel A
```
## Software 

StataNow 19. `dtable` and `etable` need Stata 18 or later. No user-written packages are required.

## Outputs

A full run will produce `capstone.log`, `capstone_cleaned.dta`, `balance_table.docx`, `Table_1.docx`, and `Table_4.docx`. Copies of these from the final run (except the cleaned data) are in `output/`. The write-up was written separately.


