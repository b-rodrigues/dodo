# Command specs: `import delimited` and `export delimited`

- **Manual reference:** <https://www.stata.com/manuals/dimportdelimited.pdf>
- **Status in Dodo:** `implemented` (CSV/TSV reading & writing with quoting, `clear`, `replace`, `delimiter()`, `varnames(1|nonames)`, `novarnames`, `if`/`in`)

## `import delimited`
- **Syntax:** `import delimited [using] filename [, clear delimiters("char") varnames(1|nonames)]`
- **Behavior:** Parses delimited text (RFC-4180 quoting), infers numeric (`double`) vs string (`str#`) columns, maps empty cells in numeric columns to `.`, and rejects overwriting data in memory without `, clear`.

## `export delimited`
- **Syntax:** `export delimited [varlist] using filename [if] [in] [, replace delimiter("char") novarnames]`
- **Behavior:** Exports selected variables and observations to delimited text (default comma `,`), quoting fields containing delimiter or quotes, writing empty fields for numeric missing values, and requiring `, replace` to overwrite existing files.
