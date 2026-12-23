# Command spec: `version` and `--stata-version`

- **Manual reference:** <https://www.stata.com/manuals/pversion.pdf>
- **Status in Dodo:** `partial` (`--stata-version` CLI flag, `version`, `version #`, `version #: command`, numeric `c(stata_version)` and `c(version)`)
- **Class:** `n-class`

## Supported Stata versions policy

- Dodo targets **Stata 19** (`--stata-version 19`, the default) as its primary
  specification baseline.
- `--stata-version` only accepts versions whose behavior is explicitly
  documented and supported in Dodo. Currently supported: **`19`**.
- Additional previous versions (e.g., `18`, `17`, `14`) should be added to the
  supported list only when specific, documented version-gated compatibility
  behaviors are implemented and tested against Stata documentation or oracles.
- Passing an unsupported `--stata-version` fails immediately with a clear error
  listing supported versions.

## Summary

| Dimension | Specification |
| --- | --- |
| CLI flag | `dodo run <script> --stata-version <version>` (default: `19`) |
| Syntax | `version` / `version #` / `version #: command` |
| Returned scalars | `c(stata_version)` (numeric runtime version from `--stata-version`); `c(version)` (numeric active interpreter version) |
| Printed output | `version` with no arguments prints `version <c(version)>` (unless `quietly`) |
| Errors | Unsupported `--stata-version`, invalid version number, or `version #` greater than `c(stata_version)` |
| Edge cases | `version 14` inside a do-file running under `--stata-version 19` sets `c(version)` to `14` while keeping `c(stata_version)` at `19`; `version #: cmd` restores the prior `c(version)` after `cmd` finishes |
