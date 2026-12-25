# SSC submission checklist — `stacked`

Status legend: [x] done in-repo · [ ] you must do

## Package identity
- [x] Package/command name `stacked` (confirmed free on SSC; `stackdid` is
      taken by J. Triplett, s459333).
- [x] Main command `stacked.ado` + help `stacked.sthlp`.
- [x] Internal helpers renamed `_stacked_*` (no collision with `stackdid`'s
      files if a user has both installed).
- [x] `stacked.pkg` lists all 11 ado files, the help file, and all 6
      bundled `.dta` datasets (incl. new `unparallel.dta`).
- [x] `Distribution-Date` bumped to 20260711 in `stacked.pkg`.
- [x] `stata.toc` advertises `p stacked`.
- [x] Help file has Title / Syntax / Description / Options / Stored results /
      References / Authors sections (SSC style).

## Before you submit
- [ ] **Run the certification suite in Stata**: `do test/cert_stacked.do`
      and confirm it passes clean (I could not run Stata in this environment).
- [ ] Smoke-test a fresh install from a scratch dir:
      `net install stacked, from(<path-or-URL>) replace` then
      `help stacked`, `stacked use signflip, clear`, `stacked use
      unparallel, clear`.
- [ ] Confirm minimum Stata version claim. Ado files declare `version 16`;
      state the same minimum in the SSC email if asked.
- [ ] Decide how bundled datasets ship. SSC installs the files listed in the
      `.pkg`; because they sit under `data/`, verify `stacked use` resolves
      them after a real `net install` (the loader searches `data/<name>.dta`,
      cwd, then the adopath). If SSC flattens paths, users may need
      `net get stacked` to fetch the `.dta` files — note this in the help.

## Submitting to SSC
- [ ] Email the package to Kit Baum (baum@bc.edu), the SSC archive maintainer:
      attach `stacked.pkg`, `stacked.ado`, all `_stacked_*.ado`,
      `stacked.sthlp`, and the `data/*.dta` files (or point him at the
      GitHub repo / a zip). Include a one-paragraph description and the
      Stata-version requirement.
- [ ] Optionally announce on Statalist after it goes live.
- [ ] After acceptance, users install with `ssc install stacked`.

## Notes
- `.log` files in the repo are not tracked and are not in the `.pkg`, so they
  will not ship.
- Repo folder name (`stacked_did_package_stata`) is cosmetic and independent
  of the SSC package name.
