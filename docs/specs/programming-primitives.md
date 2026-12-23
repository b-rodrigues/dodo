# Spec: Programming primitives (`while`, `scalar`, `tempfile`/`tempvar`, nested & inline macros, `_b[]`/`_se[]`)

- **Manual references:**
  - <https://www.stata.com/manuals/pwhile.pdf>
  - <https://www.stata.com/manuals/pscalar.pdf>
  - <https://www.stata.com/manuals/pmacro.pdf>
  - <https://www.stata.com/manuals/ptempvar.pdf>
- **Status in Dodo:** `partial`

## Summary

- **`while exp { ... }`:** Repeats block while `exp` is truthy (with macro expansion on each iteration), supporting `break` and `continue` and guarding against infinite loops with an iteration limit.
- **`scalar [define] name = exp` / `scalar drop { _all | names }`:** Stores named scalar numeric/string values accessible in expressions (dataset columns take precedence over scalars when names collide, per `[P] scalar`).
- **`tempfile name [name ...]`:** Allocates unique temporary file paths in the OS temp directory and binds each local macro `name` to its path; cleaned up when the interpreter exits.
- **`tempvar name [name ...]`:** Allocates unique temporary variable names (`__000001`, ...) and binds each local macro `name`.
- **Nested & inline macro expansion:**
  - Nested locals (`` `spec`s'' ``) expand innermost-first.
  - Inline expression macros (`` `=exp' ``) evaluate `exp` and substitute the formatted result.
  - Extended macro function `local name : label lblname #` looks up the value label text for integer `#` (falling back to the number string if unlabeled).
- **Estimation accessors `_b[term]` / `_se[term]`:** Return the fitted OLS coefficient or standard error for `term` (including `_cons`) from the most recent `regress`.
