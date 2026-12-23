# Command Specification: `expand`

- **Official manual:** `[D] expand` — <https://www.stata.com/manuals/dexpand.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
expand [=]exp [if] [in] [, generate(newvar)]
```

## Semantics & Edge Cases

- Evaluates `exp` for each selected observation and rounds to the nearest integer `n`.
- If `n < 1` or `exp` evaluates to missing (`.` or `.a`–`.z`), `n` is treated as `1` (the observation is retained, not deleted or duplicated).
- For `n > 1`, `n - 1` duplicate copies of the observation are appended to the **end** of the dataset (preserving original row indices `1..old_N`).
- Unselected observations (excluded by `if`/`in`) are retained without duplication.
- `generate(newvar)` creates a `byte` variable equal to `0` for original observations and `1` for newly created duplicates.
- Sort order is cleared when new observations are created.
