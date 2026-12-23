# Command specs: `clonevar`, `isid`, `mvencode`, `mvdecode`

- **Manual references:**
  - <https://www.stata.com/manuals/dclonevar.pdf>
  - <https://www.stata.com/manuals/disid.pdf>
  - <https://www.stata.com/manuals/dmvencode.pdf>
- **Status in Dodo:** `implemented`

## Summary

| Command | Syntax | Behavior |
| --- | --- | --- |
| `clonevar` | `clonevar newvar = varname [if] [in]` | Copies values, storage type, display format, variable label, and value label name from `varname` (non-selected rows set to missing) |
| `isid` | `isid varlist [, sort missok]` | Verifies `varlist` uniquely identifies observations (and contains no missing values unless `, missok`); optionally sorts with `, sort` |
| `mvencode` | `mvencode varlist [if] [in], mv(# \| .=# \ .a=# ...)` | Replaces missing values with numeric codes (errors if code already exists in data unless `, override`) |
| `mvdecode` | `mvdecode varlist [if] [in], mv(numlist \| numlist=.a ...)` | Converts specified numeric sentinel values (e.g., `-99`, `999`) to `.` or extended missing `.a`–`.z` |
