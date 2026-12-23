# Two Stata examples with input and output data

Two do-files with the data they read and the files they write. Everything sits in one folder because gists have no subfolders. Both were run with Stata 18 MP on Windows.

| Do-file | Input | Output |
|---|---|---|
| `01_corruption_worldbank.do` | `corruption_final.csv`, `worldbank_2018.csv` | `corruption_worldbank.dta`, `regressions_cpi.xlsx`, `regressions_cci.xlsx` |
| `02_lfs_maplestats.do` | `lfs_rates.csv` | `lfs_rates.dta`, `lfs_summary.xlsx`, `lfs_unemployment.png`, `lfs_alberta_gap.png` |

## Before running them

- Run each do-file from this folder, for example `StataMP-64.exe /e do 01_corruption_worldbank.do`.
- Both need internet. They download `worldbank_2018.csv` and `lfs_rates.csv` again and overwrite them, so later results can change when the sources revise their data. `corruption_final.csv` is read from disk.
- The first script installs `wbopendata` from SSC if it is missing.
- The second script downloads its data with Stata's built-in Python. Stata 18 failed with Python 3.14 and worked with 3.11. To choose a version, set the environment variable `STATA_PYTHON` to the path of its `python.exe`.

## Sources

- World Bank, World Development Indicators and Worldwide Governance Indicators, 2018.
- `corruption_final.csv`: [dsanchezp18/replication-holcombe](https://github.com/dsanchezp18/replication-holcombe).
- Statistics Canada, table 14-10-0287-01, seasonally adjusted.

## Licence

The do-files and this README are under the MIT licence (see `LICENSE`). The data are not: they keep the terms of their original sources. `corruption_final.csv` combines indicators from the World Bank, the Economic Freedom of the World index and other sources used in Holcombe & Boudreaux (2015), so check those terms before redistributing it or the files built from it.
