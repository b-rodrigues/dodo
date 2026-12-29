# Project Scaffolding & Configuration (`dodo init`, `dodo-config.toml`)

## CLI Commands

```sh
dodo init --project [DIR] [--name NAME] [--force]
dodo run [SCRIPT] [--config PATH] [OPTIONS]
dodo pkg list [--config PATH]
dodo pkg sync [--config PATH] [--force]
```

## Scaffolded Project Layout

`dodo init --project my-study` creates:

```text
my-study/
  dodo-config.toml
  README.md
  .gitignore
  do/
    main.do
  data/
  output/
  ado/
```

## `dodo-config.toml` Schema

- **`[project]`**: `name`, `description`, `authors`, `entrypoint` (used by `dodo run` when no script path is passed).
- **`[runtime]`**: `dodo run` runtime options (`workdir`, `stata_version`, `ignore_cd`, `username`, `quiet`, `allow_gui_noop`, `sandbox`, `max_obs`, `max_loop_iters`, `timeout_secs`, `log`, `log_file`, `no_profile`).
- **`[packages]`**:
  - `adopath = ["ado"]`: directories searched automatically for `<cmd>.ado` (both directly and under Stata's single-letter SSC subdirectory `<dir>/<first_letter>/<cmd>.ado`).
  - `[[packages.community]]`: community package declarations (`name`, `source = "ssc" | "github" | "local"`, `version`, `repo`, `path`, `enabled`).

## Precedence

1. Explicit CLI flags passed to `dodo run`
2. Values in `dodo-config.toml` (explicit `--config` or discovered upward from `--workdir` / current directory)
3. Built-in Dodo defaults
