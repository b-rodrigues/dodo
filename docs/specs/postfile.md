# Command Specification: `postfile`, `post`, and `postclose`

- **Official manual:** `[P] postfile` — <https://www.stata.com/manuals/ppostfile.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
postfile postname newvarlist using filename [, replace]
post postname (exp) (exp) ...
postclose postname
```

## Semantics

- `postfile` opens a named output buffer with schema parsed from `newvarlist` (supporting typed specs like `str20 name`, `int year`, and grouped types like `double(a b c)`).
- `post` evaluates each parenthesized expression in scalar context and appends one observation to the named buffer.
- `postclose` writes the accumulated dataset to `filename` (`.dta`) and closes the handle.
