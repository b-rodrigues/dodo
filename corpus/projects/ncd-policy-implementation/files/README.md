# NCD-Policy-Implementation

**Implementation of non-communicable disease policies from 2015 to 2020: a geopolitical analysis of 194 countries**

Luke Allen, Hampus Holmer, and Simon Wigley  
[*The Lancet Global Health*, 9(11), e1528–e1538 (2021)](https://doi.org/10.1016/S2214-109X(21)00359-4)

This repository contains the datasets and replication code for the regression analyses in the article above[cite: 2].

**Last updated:** 1 August 2021[cite: 2]

## Repository Contents

| File | Format | Description |
| --- | --- | --- |
| `2015_dataset.csv` | `.csv` | Raw policy-implementation data from the 2015 WHO Noncommunicable Diseases Progress Monitor. |
| `2017_dataset.csv` | `.csv` | Raw policy-implementation data from the 2017 WHO Noncommunicable Diseases Progress Monitor. |
| `2020_dataset.csv` | `.csv` | Raw policy-implementation data from the 2020 WHO Noncommunicable Diseases Progress Monitor. |
| `ncd_imp_data.dta` | `.dta` | Panel dataset used for all regression models and the lasso analysis. |
| `ncd_imp_code.do` | `.do` | Stata script reproducing the main regression and remaining results. |
| `NCD_imp_rcode.txt` | `.txt` | R code for multiplicative interaction models (`interflex`) and the lasso procedure (`glmmLasso`). |
| `LICENSE` | — | Creative Commons Attribution 4.0 International (CC BY 4.0) license. |[cite: 2, 5]

## Data & Replication Notes

- **Cross-year comparability:** To ensure comparability across 2015, 2017, and 2020, the policy variables in `ncd_imp_data.dta` exclude the tobacco mass-media policy indicator and half-point scores introduced in the 2017 and 2020 monitoring reports.
- **Workflow:** Inspect the raw `.csv` files alongside `ncd_imp_data.dta`, run `ncd_imp_code.do` in Stata for the core estimates, and run the R commands in `NCD_imp_rcode.txt` for the `interflex` and `glmmLasso` analyses.

## Citation & License

This repository is licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)** (see `LICENSE`), matching the open-access license of the published article[cite: 5]. You may use, distribute, and reproduce the data and code in any medium, provided the original article below is properly cited[cite: 5]:

```bibtex
@article{allen2021implementation,
  title   = {Implementation of non-communicable disease policies from 2015 to 2020: a geopolitical analysis of 194 countries},
  author  = {Allen, Luke and Holmer, Hampus and Wigley, Simon},
  journal = {The Lancet Global Health},
  volume  = {9},
  number  = {11},
  pages   = {e1528--e1538},
  year    = {2021},
  doi     = {10.1016/S2214-109X(21)00359-4}
}
```
