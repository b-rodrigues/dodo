# Manual example datasets

These `.dta` files are the example datasets referenced by the Stata 19 Base
Reference Manual entries tested in `tests/r/manual-base/`. They are **not**
committed to the repository; `helper-manual.R` downloads any missing file on
demand into this gitignored directory.

- Source: <https://www.stata-press.com/data/r19/r.html> (Stata Press, Stata 19
  documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<name>.dta`).
- They are cached locally only as deterministic fixtures for the documentation
  example tests. The Stata Press page notes that some datasets are fictional and
  that the documentation datasets should not be used for substantive analysis.
- Datasets downloaded on demand: `sprogram`, `school`, `nhanes2`, `bball`, `class10`, `hsng`,
  `drugexp`, `fitness`, `bsample1`, `bsample2`, `petri`, `petrinone`, `promo`,
  `promonone`, `peas_normdist`, `peas_tdist`, `clogitid`, `lowbirth2`, `union`,
  `sysdsn1`, `cholesterol`, `bpchange`, `cont3way`, `cholesterol2`, `sat`,
  `cholesterol3`, `census3`, `hospital`, `jaw`, `census13`, `auto1`, `trips`,
  `citytemp`, `food_consumption`, `dotgr`, `dotdose`, `mortality`, `1962`,
  `hbp`, `popkahn`, `nhanes2l`, `lbw`, `nhanes2d`, `irxmpl`, `irxmpl2`, `rm`,
  `csxmpl`, `ugdp`, `ccxmpl`, `downs`, `depression`, `fuel`, `supDem`,
  `hiv1`, `hiv_n`, `schizophrenia`, `cerebacc`, `heartvalve`, `smokes`, `igg`,
  `legulcer2`, `smoking`, `401k`, `auto2`, `greene9`, `frontier1`, `ldose`,
  `beetle`, `hsng2`, `docvisits`, `nlswork4`, `sysdsn3`, `womenwk`, `twopart`,
  `womensat`, `patent`, `eathealth15`, `foodexp`, `salary`, `sp500`, `voter`,
  `judges`, `adoption`, `womenwage2`, `website`, `trip`, `laborsup`, `assets2`, `smedia`, `rate2`, `trocolen`, `ksxmpl`, `census`, `regress`, `lbw3`, `lbw`, `repair`, `auto7`, `lowess1`, `motorcycle`, `heart`, `margex`, `nhanes2`, `fuel`, `brcancer`, `cpswage`, `sysdsn1`, `rod93`, `census4`, `production`, `trafint`, `petridish`, `mfgcost`, `dui`, `migraine`, `fullauto`, `apple`, `permute2`, `auc`, `pkdata`, `chowliu`, `pksumm`, `airline`, `dollhill3`, `auto2`, `hsng`, `citytemp`, `yield`, `ncu`, `twogrp`, `fuel2`, `klein`, `supDem`, `nitrates`, `ct`, `hanley`, `nnhs`, `run1`, `assembly`, `cholesterol2`, `auto2yr`, `states2`, `ghanaage`, `auto4`, `sysdsn4`, `iran`, `nhanes2l`, `hiway`, `hiway2`, `census3`, `earnings`, `familyvalues`, `medpar`, `gpa`, `mroz87`, `total`, `runshoes`, `laborsub`, `vwlsxmpl`, `wagework`, `fish`, `tobacco`, `studentsurvey`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
