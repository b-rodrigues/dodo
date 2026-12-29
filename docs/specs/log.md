# Command spec: `log`, `cmdlog`, and session logging

- **Manual reference:** <https://www.stata.com/manuals/rlog.pdf>
- **Status in Dodo:** `implemented` (plain-text focus; full SMCL body markup deferred)
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `log [query [logname \| _all \| all]]`<br>`log using filename [, append replace [text \| smcl] name(logname) [nomsg \| msg]]`<br>`log close [logname \| _all \| all]`<br>`log {off \| on} [logname]`<br>`cmdlog [query]`<br>`cmdlog using filename [, append replace]`<br>`cmdlog {close \| off \| on}`<br>`set logtype {text \| smcl} [, permanently]`<br>`set logmsg {on \| off}`<br>`set linesize #` |
| Abbreviations | `log` (no shorter alias), `cmdlog`; subcommands `q[uery]`, `c[lose]`; options/values `t[ext]`, `s[mcl]`, `a[ppend]`, `replace`, `name()`, `nomsg`, `msg`, `perm[anently]` |
| Prefixes | `quietly`, `noisily`, `capture` |
| Inputs | Output file path, optional handle name, format/overwrite/banner options |
| Options | `replace`, `append`, `text`, `smcl`, `name(logname)`, `nomsg`, `msg` |
| Data effects | None |
| Printed output | Open/pause/resume/close metadata banners (unless suppressed by `quietly`, `nomsg`, or `set logmsg off`), status blocks on `log query`, and plain-text stream of command outputs |
| Returned results | `r(name)`, `r(filename)`, `r(status)`, `r(type)`; `log query _all\|all` stores `r(numlogs)` and `r(name#)`, `r(filename#)`, `r(status#)`, `r(type#)` |
| Errors | `r(111)` named log not found; `r(198)` invalid/conflicting options or bad name/linesize/trailing args; `r(602)` file already exists without `replace`/`append`; `r(603)` file could not be opened/written; `r(604)` log handle or target file path already open; `r(606)` no unnamed log / command log open |
| Edge cases | `quietly`/`noisily`/`capture`/`run`/`do` suppression; uncaptured errors written to open logs; crash/exit flushing; concurrent named logs; `profile.do` startup; cross-platform CLI tee |

## Detailed semantics

### Plain-text output hub and `@Results` buffer
- All Stata command output (`display`, descriptive tables, estimation tables, Mata `printf`/`display`, `ml` output, and command echoes) routes through a single cross-platform, pure-Rust output hub (`src/output.rs`).
- Every write streams immediately to `stdout` and tees synchronously (with `flush`) to each open, non-paused `log` handle, any active CLI tee log, and the in-memory `@Results` buffer (used by `translate @Results <file>`).
- Errors printed to `stderr` (fatal `dodo run` errors, interactive REPL errors, `capture noisily` block errors, and Mata `errprintf`) are also recorded in active logs and `@Results` without duplicating them to `stdout`.
- The `@Results` buffer retains up to 2 MiB of recent lines, dropping the oldest lines when the cap is exceeded.
- Body lines written to logs are plain text in this phase. Minimal `{smcl}` header/footer markers are retained when a log is opened in `smcl` mode so existing SMCL and `translate` workflows continue to work; full SMCL body formatting tags are deferred.

### Format and extension resolution (`log using`)
- Explicit `, text` selects plain text (appending `.log` if the path has no extension).
- Explicit `, smcl` selects SMCL banner mode (appending `.smcl` if the path has no extension).
- When neither option is supplied:
  - A `.smcl` extension selects SMCL mode regardless of `set logtype`.
  - A `.log` extension selects plain-text mode regardless of `set logtype`.
  - Any other path uses `set logtype` (default `smcl`, matching Stata 19), appending `.log` for `text` or `.smcl` for `smcl` when no extension is present.
- `replace` and `append` are mutually exclusive (`r(198)`). `text` and `smcl` are mutually exclusive (`r(198)`). `nomsg` and `msg` are mutually exclusive (`r(198)`).
- Opening an existing file without `replace` or `append` fails with `r(602)`. Opening an already-active handle name, or opening a file path already active in any `log`, `cmdlog`, or CLI tee handle (compared via canonical path), fails with `r(604)`. I/O errors opening or writing the log file fail with `r(603)`.
- Handle name `_all` is rejected (`r(198)`). The unnamed log handle is stored distinctly (`None`) from `name(default)` (`Some("default")`), so `name(default)` does not collide with `<unnamed>`.
- Subcommand and option abbreviations accepted: `log q[uery]`, `log c[lose]`, `cmdlog q[uery]`, `cmdlog c[lose]`, `log using ..., t[ext] s[mcl] a[ppend]`, `cmdlog using ..., a[ppend]`, and `set logtype t[ext] | s[mcl]`.
- Truncated logs (`replace` or fresh create) are truncated first and then reopened in append mode (`O_APPEND` on POSIX) using `LineWriter<File>` to prevent offset-mismatch corruption and batch intra-line `print!` fragments.

### Banners, pausing, closing, and queries
- Open/close/pause/resume metadata banners include `name:`, `log:`, `log type:`, and a real timestamp (`D Mon YYYY, HH:MM:SS` in UTC via `SystemTime`).
- Banners are shown only when `msg`/`nomsg` (falling back to `set logmsg`, default `on`) permits **and** the command is not silenced by `quietly`.
- Banners are written directly to the target log file and printed once to stdout/other active logs without duplicating lines in the target log.
- `log off [logname]` pauses recording (writing a `paused on:` banner when enabled) and `log on [logname]` resumes (writing a `resumed on:` banner when enabled).
- `log close _all` (or `log close all` if no log is literally named `all`) closes all open logs and succeeds with `r(status) = "off"` even when zero logs are open.
- `log query` on an unnamed log with none open prints `(no log file open)` and sets `r(status) = "off"`; querying a missing named log returns `r(111)`.

### Command logs (`cmdlog`)
- At most one command log may be open at a time (`r(604)` if already open); it is independent of full `log` handles.
- Command logs are always plain text, write no headers or footers, and default to `.txt` if no extension is given (explicit extensions such as `.do` are kept).
- Top-level statements (including `quietly`-prefixed commands and full compound blocks such as `foreach`, `forvalues`, `while`, `if`/`else`, `program define ... end`, `mata ... end`, `input ... end`, and `quietly { ... }`, excluding `cmdlog` control lines and commands inside nested do-files/ado-files/programs) are recorded verbatim once as parsed lines, without `. ` prompts or output tables.
- `cmdlog off` / `cmdlog on` pause and resume recording; `cmdlog close` flushes and closes; missing open command log returns `r(606)`. Trailing arguments to `cmdlog [query|close|off|on]` fail with `r(198)`.

### System settings and `c()` values
- `set logtype {text | smcl} [, permanently]` updates the default format for extensionless `log using` calls (current session; `permanently` is accepted).
- `set logmsg {on | off}` toggles default open/close/pause/resume banners.
- `set linesize #` accepts values `40..=255` (`r(198)` otherwise).
- `c(current_date)`, `c(current_time)`, `c(linesize)`, `c(logtype)`, and `c(logmsg)` reflect live runtime values (UTC date/time for `current_date`/`current_time`).

### Interactive vs. non-interactive behavior and `profile.do`
- **Interactive (`dodo` / `dodo repl`):** logging is off by default; users start/stop `log` and `cmdlog` explicitly, or from `profile.do`.
- **Non-interactive (`dodo run`):** streams output-only to `stdout` by default without creating stray `.log` files. Passing `--log` (writes `<script_stem>.log` or `dodo.log` for `-e`/`-`), `--log-file <FILE>`, `--log-append` (implies `--log` when no other tee path is configured), or setting `[runtime] log = true` / `log_file` in `dodo-config.toml` tees a plain-text transcript (header, `. <cmd>` echoes, full output, errors, footer) to disk while keeping `stdout` output-only. `--log-append` appends instead of truncating, and `--no-log` overrides config-enabled logging (and conflicts with `--log`, `--log-file`, and `--log-append`). `--log-file` enforces `--sandbox`, and opening a `log`/`cmdlog` inside the script on the same path as the active tee log fails with `r(604)`.
- **`profile.do`:** automatically executed once at startup in `dodo repl` (non-`--framed`) and `dodo run`, unless `--no-profile` or `DODO_NO_PROFILE` (non-empty and not `"0"`) is set. Search order (first match wins): `DODO_PROFILE` (sandbox-checked), `<workdir>/profile.do`, and (when not sandboxed) `<adopath>/profile.do`, `~/.dodo/profile.do`, `~/profile.do` (using `USERPROFILE` on Windows when `HOME` is unset). Framed REPL mode (`--framed`) skips `profile.do` so protocol framing stays clean.

## Returned results contract

| Command | Stored `r()` entries |
| --- | --- |
| `log using` | `r(name)`, `r(filename)`, `r(status)` (`"on"`), `r(type)` (`"text"` or `"smcl"`) |
| `log close [name]` | `r(name)`, `r(filename)`, `r(status)` (`"off"`), `r(type)` |
| `log close _all\|all` | `r(status)` (`"off"`) |
| `log off [name]` | `r(name)`, `r(filename)`, `r(status)` (`"off"`), `r(type)` |
| `log on [name]` | `r(name)`, `r(filename)`, `r(status)` (`"on"`), `r(type)` |
| `log` / `log query [name]` | Open: `r(name)`, `r(filename)`, `r(status)` (`"on"` or `"off"` when paused), `r(type)`; none open: `r(status)` (`"off"`) |
| `log query _all\|all` | Scalar `r(numlogs)` plus `r(name#)`, `r(filename#)`, `r(status#)`, `r(type#)` for `# = 1..r(numlogs)` |
| `cmdlog using\|on` | `r(filename)`, `r(status)` (`"on"`), `r(type)` (`"text"`) |
| `cmdlog off\|close` | `r(filename)`, `r(status)` (`"off"`), `r(type)` (`"text"`) |
| `cmdlog` / `cmdlog query` | Open: `r(filename)`, `r(status)` (`"on"` or `"off"` when paused), `r(type)` (`"text"`); none open: `r(status)` (`"off"`) |

## Verification test cases

1. `plain-text-capture` — `log using session.log, text replace` records header, `. <cmd>` echoes, full `summarize`/`regress`/`tabulate` tables, and footer.
2. `lifecycle-and-errors` — `append`, `r(602)` no-replace, `r(604)` duplicate handle, `r(606)`/`r(111)` missing handle, `log off`/`on`, `log query` / `log query _all`, multiple named logs, `log close _all`.
3. `banners-and-settings` — `nomsg`/`msg`, `set logmsg off|on`, `set logtype text`, `set linesize`, and live `c()` accessors.
4. `suppression-and-results` — `quietly`/`noisily`/`run` vs `do`/`capture noisily`, uncaptured errors logged, `translate @Results recovered.txt` captures table output.
5. `cmdlog` — plain commands only (no prompts/tables), `quietly` commands included, `cmdlog` controls excluded, `off`/`on`/`close`/query alongside an active `log`.
6. `cli-tee-and-repl` — `dodo run` default stdout-only (no log file), `--log`, `--log-file`, `--log-append`, `--no-log`, `--sandbox`, fatal error footer, and interactive `dodo repl` logging without prompt/chrome leakage.
7. `profile-do` — auto-load from `workdir/profile.do` and `DODO_PROFILE`, `--no-profile`, sandbox restriction, and `--framed` bypass.
