# Command Specification: `recast`

- **Official manual:** `[D] recast` — <https://www.stata.com/manuals/drecast.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
recast type varlist [, force]
```

where `type` is `byte`, `int`, `long`, `float`, `double`, or `str#` (`str1`..`str2045`).

## Semantics & Edge Cases

- Changes the storage type of each variable in `varlist`.
- Converting between numeric and string types is an error (use `destring`/`tostring`/`encode`/`decode`).
- Without `force`, `recast` refuses to change a variable if any nonmissing value would lose precision, overflow to missing, or (for strings) be truncated — printing `<var>: <n> values would be changed; not changed`, leaving the variable unchanged, and returning `_rc = 0` per `[D] recast`.
- With `force`, values are coerced into the target type (narrowing numeric values, setting out-of-range values to `.`, or truncating strings to the target byte length).
- Missing and extended missing values (`.` and `.a`–`.z`) are preserved across numeric type changes.
