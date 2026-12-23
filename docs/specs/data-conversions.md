# Command specs: `destring`, `tostring`, `encode`, `decode`, `recode`

- **Manual references:**
  - <https://www.stata.com/manuals/ddestring.pdf>
  - <https://www.stata.com/manuals/dencode.pdf>
  - <https://www.stata.com/manuals/drecode.pdf>
- **Status in Dodo:** `implemented` (core options and semantics)

## Summary

| Command | Syntax | Behavior |
| --- | --- | --- |
| `destring` | `destring [varlist], {generate(newvarlist) \| replace} [force ignore("chars")]` | Parses string variables to `double`; `""`/`"."` -> `.`; non-numeric values error unless `, force` (which converts them to `.`) |
| `tostring` | `tostring varlist, {generate(newvarlist) \| replace} [force]` | Formats numeric variables to `str#`; missing `.` converts to `"."` |
| `encode` | `encode varname [if] [in], generate(newvar) [label(name)]` | Encodes unique non-empty strings alphabetically as `1..K` (`long`) with attached value label set (default name = `newvar`) |
| `decode` | `decode varname [if] [in], generate(newvar)` | Maps labeled numeric variable to `str#` using its attached value label set |
| `recode` | `recode varlist (rule) ... [if] [in] [, generate(newvarlist)]` | Rewrites numeric values according to ordered `(lhs = rhs)` rules (`val`, `v1 v2`, `a/b`, `min/b`, `a/max`, `missing`, `nonmissing`, `else`) |
