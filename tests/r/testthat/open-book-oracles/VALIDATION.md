# Dodo oracle validation

The delivered open-book oracle package marks 105 cases oracle-ready. Of these, 104 have a `test.do`; `mixtape_first_edition/ols4_r_only` is R-only.

The 104 scripts were run with Dodo current main, commit b6f96f81 (CI build of PR 38, which adds only book-oracle tests), using the documented sandbox command and a 40-second timeout.

- 53 scripts completed without an error.
- 51 scripts stopped with an error or timed out.
- 10 of those failing scripts were repaired and then completed.

This checks execution, not every numerical result. Some repaired or originally completed scripts omit commands that Dodo does not support.

## Using the repairs

Copy the contents of this bundle's `cases/` directory into `dodo-open-book-oracles/cases/`, replacing the corresponding `test.do` files and preserving other files. Alternatively, apply `repairs.patch` from inside `dodo-open-book-oracles/` with `git apply repairs.patch`, and copy the missing dataset separately. The bundle contains no symbolic links.

No expected values were changed. See `validation.csv` for the error from every failing case and the changes made to repaired cases.

## Differences between companion scripts

- `mixtape_first_edition/lmb_6`: The original Stata script filters on lagdemvoteshare (2,441 observations), while the R oracle filters on demvoteshare (2,387 observations). Direct numerical comparison is invalid. An alternative test aligned to the R filter is included.
- `mixtape_first_edition/lmb_9`: The rdrobust command corresponding to the expected result is commented out because it requires a community package. Completion only reflects the remaining code.
- `mixtape_first_edition/lmb_10`: The rddensity command corresponding to the expected result is commented out because it requires a community package. Completion only reflects the remaining code.

For `lmb_6`, run `test_aligned_to_r.do` instead to compare against the stored R result. Copy that additional file into the same case folder.

Keep this bundle for local testing, under the same terms as the original package.
