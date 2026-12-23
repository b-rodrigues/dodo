# Command specs: `program`, `args`, `return`

- **Manual references:**
  - <https://www.stata.com/manuals/pprogram.pdf>
  - <https://www.stata.com/manuals/preturn.pdf>
- **Status in Dodo:** `partial` (`program [define] name [, rclass]` ... `end`, `program drop`, `args`, `return scalar`, `return local`, `return clear`)

## Summary

- **`program [define] name [, rclass]` ... `end`:** Defines a reusable command stored in interpreter memory; errors if already defined (use `capture program drop name` first).
- **`program drop { _all | name [name ...] }`:** Removes user-defined programs.
- **Invocation:** Calling `name arg1 arg2 ...` runs `body` with isolated locals (`0` = full arg string, `1`, `2`, ... = positional args).
- **`args v1 v2 ...`:** Binds local macros `v1`, `v2`, ... to positional arguments `` `1' ``, `` `2' ``, ...
- **`return scalar name = exp` / `return local name text` / `return clear`:** Populates `r()` results returned by an `rclass` program.
