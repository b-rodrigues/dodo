# Command specs: `describe` and `list`

- **Manual references:**
  - <https://www.stata.com/manuals/ddescribe.pdf>
  - <https://www.stata.com/manuals/dlist.pdf>
- **Status in Dodo:** `implemented` (core options and `r()` results)

## `describe` (`des`, `d`)
- **Syntax:** `describe [varlist] [, short simple]`
- **Printed output:** Observation count, variable count, and variable metadata table (name, storage type, display format, value label, variable label); suppressed under `quietly`.
- **Stored results:** `r(N)`, `r(k)`, `r(datalabel)`, `r(sortlist)`.

## `list` (`li`, `l`)
- **Syntax:** `list [varlist] [if] [in] [, clean noobs]`
- **Printed output:** Tabular display of selected observations (with 1-based observation index unless `, noobs` is specified); suppressed under `quietly`.
