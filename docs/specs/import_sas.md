# Command spec: `import sas`

- **Manual reference:** <https://www.stata.com/manuals/dimportsas.pdf>
- **Status in Dodo:** `implemented` (backed by the [`sas7bdat`](https://crates.io/crates/sas7bdat) crate, supporting `.sas7bdat` version 7+ files including RLE/RDC compression and `.sas7bcat` catalogs via `bcat()`)
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `import sas [using] filename [, options]` or `import sas [namelist] [if] [in] using filename [, options]` |
| Abbreviations | `import sas` (no shorter abbreviation for `sas`) |
| Prefixes | `quietly`, `noisily`, `capture` |
| Inputs | Version 7+ `.sas7bdat` file path (default extension `.sas7bdat` if omitted) or URL; optional `namelist` subset; optional `if`/`in` qualifiers |
| Options | `clear`, `case(lower\|upper\|preserve)` (default `preserve`), `encoding(enc)`, `bcat(filename)` |
| Data effects | Replaces the dataset in memory (requires `clear` if current dataset has unsaved changes or data exist); sets `r(N)` and `r(k)` |
| Printed output | `(<k> vars, <N> obs)` unless `quietly` |
| Returned results | `r(N)` (observations imported), `r(k)` (variables imported) |
| Errors | Data in memory without `clear` (`r(4)`), file or catalog not found (`r(601)`), invalid/corrupt SAS7BDAT, variable not found in `namelist` (`r(111)`), invalid syntax (`r(198)`) |
| Edge cases | Empty datasets (0 rows), 32-bit and 64-bit layouts, little- and big-endian files, RLE (`SASYZCRL`) and RDC (`SASYZCR2`) compression, SAS missing values (`.` and `.A`–`.Z` mapped to Stata `.` and `.a`–`.z`), SAS date (`%td`) and datetime (`%tc`) formats, trailing ASCII whitespace on character columns, non-Stata variable names (`v#` + characteristic), >80-char labels truncated with original stored as characteristic |

## Detailed semantics

- If `filename` has no extension, `.sas7bdat` is appended.
- Variable names are case-adjusted per `case(preserve|lower|upper)`. Names that do not satisfy Stata identifier rules are replaced with unique `v#` names and the original name is stored in a variable characteristic (`sas_orig_name`).
- Numeric values (widths 3–8 bytes) are decoded as IEEE-754 doubles (zero-padded in low-significance bytes when narrower than 8 bytes). NaN payloads with inverted byte `(bits >> 40) & 0xFF` in `'A'..='Z'` map to extended missing values `.a`..`.z`; all other NaN payloads map to system missing `.`.
- Variables with SAS date formats (`DATE`, `YYMMDD`, `MMDDYY`, `DDMMYY`, `MONYY`, `WORDDATE`, `WEEKDATE`, `E8601DA`, etc.) retain their day count since 1960-01-01 and receive Stata display format `%td`.
- Variables with SAS datetime formats (`DATETIME`, `E8601DT`, `DTDATE`, etc.) are multiplied by `1000.0` (seconds to milliseconds since 1960-01-01) and receive Stata display format `%tc`.
- Character values are decoded using the requested `encoding()` option or the encoding byte in the SAS header (UTF-8, Latin-1, Windows-1252), with trailing ASCII spaces trimmed.
- Variable labels longer than 80 characters are truncated to 80 characters and the full label is stored in a variable characteristic (`sas_orig_label`). Dataset labels longer than 80 characters are truncated similarly (`sas_orig_label` on `_dta`).
- `namelist` selects variables by SAS name (matched case-insensitively after loading). `if` and `in` qualifiers filter rows after loading.

## Returned results contract

- `r(N)` — scalar count of observations in the imported dataset (after `if`/`in` filtering).
- `r(k)` — scalar count of variables in the imported dataset (after `namelist` filtering).

## Verification test cases

1. Real SAS-generated `haven` fixture `examples/iris.sas7bdat` (32-bit, `align1=0x22`, `align2=0x33`, 150x5).
2. `haven::write_sas()` dataset (64-bit) containing numerics, strings, `.`, `.A`/`.Z` extended missings, dates, datetimes, and variable labels.
3. Options: `clear`, `case(lower)`, `case(upper)`, `namelist`, `if`/`in`, `r(N)`, `r(k)`.
4. Unit tests in `src/sas7bdat.rs` for RLE and RDC decompression, endian/width numeric decoding, and missing-value tag mapping.
