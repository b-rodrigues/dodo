# Command Specification: `syntax`, `ereturn`, and `sreturn`

- **Official manuals:** `[P] syntax` (<https://www.stata.com/manuals/psyntax.pdf>), `[P] return` (<https://www.stata.com/manuals/preturn.pdf>)
- **Target Stata version:** Stata 19

## Syntax

```stata
program [define] progname [, rclass | eclass | sclass]
    syntax [varlist | varname | namelist | anything] [if] [in] [, optspec ...]
    ...
    [return | ereturn | sreturn] {scalar name = exp | local name value | clear}
end
```

## Semantics & Edge Cases

- `syntax` parses the invocation arguments passed to the current user-defined program and binds local macros:
  - `varlist` / `[varlist]` / `varname` / `[varname]` (validates variable existence; optional `[varlist]` defaults to all variables unless `default=none`).
  - `namelist` / `[namelist]`, `anything` / `[anything]`.
  - `[if]` and `[in]` bind `` `if' `` (including leading `if `) and `` `in' `` (including leading `in `).
  - Options: flag options (`MYopt`), typed options (`DOF(integer 50)`, `Level(real 95)`, `Title(string)`, `By(varname)`), required options (outside `[...]`), and optional options (inside `[...]`). Case-insensitive matching with uppercase prefix minimum abbreviation.
- `eclass` programs populate `e()` via `ereturn scalar`, `ereturn local`, `ereturn clear`.
- `sclass` programs populate `s()` via `sreturn local`, `sreturn clear`; `s(name)` is readable in expressions and `display`.
