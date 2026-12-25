mod config;
mod dataset;
mod errors;
mod expression;
mod graphics;
mod help;
mod interpreter;
mod lexer;
mod mata;
mod matrix;
mod mi;
mod pkg;
mod regression;
mod rng;

use std::env;
use std::io::{self, BufRead, BufReader, IsTerminal, Read, Write};
use std::path::PathBuf;

use clap::{Parser, Subcommand};
use rustyline::error::ReadlineError;
use rustyline::DefaultEditor;

use crate::config::{scaffold_project, DodoConfig};
use crate::interpreter::{Interpreter, RunOptions, StataVersion};
use crate::pkg::{list_packages, sync_packages};

#[derive(Parser)]
#[command(
    name = "dodo",
    version,
    disable_help_subcommand = true,
    about = "A Stata-compatible runtime written in Rust"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Scaffold a new Dodo Stata project with dodo-config.toml
    Init {
        /// Initialize a project directory (matches `t init --project`)
        #[arg(long)]
        project: bool,
        /// Target directory (defaults to current directory; creates directory if needed)
        path: Option<PathBuf>,
        /// Project name to record in dodo-config.toml (defaults to directory name)
        #[arg(long)]
        name: Option<String>,
        /// Overwrite existing dodo-config.toml and starter script
        #[arg(long)]
        force: bool,
    },
    /// Run a Stata do-file non-interactively (uses dodo-config.toml when present)
    Run {
        /// Path to the .do file (optional when [project].entrypoint is set in dodo-config.toml)
        script: Option<PathBuf>,
        /// Explicit path to a dodo-config.toml file
        #[arg(long)]
        config: Option<PathBuf>,
        /// Working directory used for relative paths (defaults to config workdir or current directory)
        #[arg(long)]
        workdir: Option<PathBuf>,
        /// Ignore cd commands so machine-specific paths do not block execution
        #[arg(long)]
        ignore_cd: bool,
        /// Value returned by c(username)
        #[arg(long)]
        username: Option<String>,
        /// Suppress command output
        #[arg(long)]
        quiet: bool,
        /// Emulated Stata version (currently supported: 19)
        #[arg(long)]
        stata_version: Option<String>,
        /// Treat GUI/plotting commands (browse, histogram, twoway, graph) as non-fatal no-ops
        #[arg(long)]
        allow_gui_noop: bool,
        /// Restrict all file/directory access strictly to --workdir
        #[arg(long)]
        sandbox: bool,
        /// Maximum number of observations allowed (default: 10000000)
        #[arg(long)]
        max_obs: Option<usize>,
        /// Maximum iterations for a while loop (default: 1000000)
        #[arg(long)]
        max_loop_iters: Option<usize>,
        /// Optional wall-clock execution timeout in seconds
        #[arg(long)]
        timeout_secs: Option<u64>,
    },
    /// Start an interactive Stata REPL session
    Repl {
        /// Working directory for relative paths (defaults to current directory)
        #[arg(long)]
        workdir: Option<PathBuf>,
        /// Emulated Stata version (currently supported: 19)
        #[arg(long)]
        stata_version: Option<String>,
        /// Treat GUI/plotting commands as non-fatal no-ops
        #[arg(long)]
        allow_gui_noop: bool,
        /// Restrict all file/directory access strictly to --workdir
        #[arg(long)]
        sandbox: bool,
        /// Use a banner-free, byte-counted line framing protocol for programmatic clients (e.g. rhea)
        #[arg(long)]
        framed: bool,
    },
    /// Manage community packages declared in dodo-config.toml
    Pkg {
        #[command(subcommand)]
        action: PkgCommands,
    },
    /// Show Dodo syntax and official Stata 19 manual URL for a command (also: `dodo --help <cmd>`)
    Help {
        /// Stata command or topic name (e.g. xtreg, regress, teffects, svy)
        topic: Option<String>,
        /// Open the official Stata manual page in the default web browser
        #[arg(long)]
        open: bool,
    },
}

#[derive(Subcommand)]
enum PkgCommands {
    /// List community packages declared in dodo-config.toml and their status
    List {
        /// Explicit path to a dodo-config.toml file
        #[arg(long)]
        config: Option<PathBuf>,
    },
    /// Download/verify enabled community packages into .dodo/packages/
    Sync {
        /// Explicit path to a dodo-config.toml file
        #[arg(long)]
        config: Option<PathBuf>,
        /// Re-download packages even if already cached
        #[arg(long)]
        force: bool,
    },
}

#[cfg(unix)]
fn reset_sigpipe() {
    extern "C" {
        fn signal(sig: i32, handler: usize) -> usize;
    }
    // SIGPIPE = 13 on Linux/macOS; SIG_DFL = 0 so piping `dodo run ... | head` exits cleanly
    unsafe {
        signal(13, 0);
    }
}

fn main() -> Result<(), String> {
    #[cfg(unix)]
    reset_sigpipe();

    // Support `dodo --help <command> [--open]` and `dodo -h <command> [--open]`
    let raw_args: Vec<String> = env::args().collect();
    if raw_args.len() >= 3
        && (raw_args[1] == "--help" || raw_args[1] == "-h")
        && !raw_args[2].starts_with('-')
    {
        let topic = &raw_args[2];
        let open_flag = raw_args.iter().skip(3).any(|a| a == "--open");
        println!("{}", crate::help::format_help(topic));
        if open_flag {
            let url = crate::help::manual_url_for(topic);
            crate::help::open_in_browser(&url)?;
        }
        return Ok(());
    }

    let cli = Cli::parse();

    match cli.command {
        Commands::Help { topic, open } => {
            if let Some(topic) = topic {
                println!("{}", crate::help::format_help(&topic));
                if open {
                    let url = crate::help::manual_url_for(&topic);
                    crate::help::open_in_browser(&url)?;
                }
            } else {
                use clap::CommandFactory;
                let _ = Cli::command().print_help();
                println!();
            }
        }
        Commands::Init {
            project: _,
            path,
            name,
            force,
        } => {
            let invocation_dir =
                env::current_dir().map_err(|err| format!("current directory: {err}"))?;
            let target_dir = match path {
                Some(p) if p.is_absolute() => p,
                Some(p) => invocation_dir.join(p),
                None => invocation_dir,
            };
            scaffold_project(&target_dir, name.as_deref(), force)?;
            println!(
                "Initialized Dodo project in {}",
                target_dir.display()
            );
            println!("  config:     {}", target_dir.join("dodo-config.toml").display());
            println!("  entrypoint: {}", target_dir.join("do/main.do").display());
            println!("Run `dodo run` inside the project directory to execute.");
        }
        Commands::Run {
            script,
            config: explicit_config,
            workdir,
            ignore_cd,
            username,
            quiet,
            stata_version,
            allow_gui_noop,
            sandbox,
            max_obs,
            max_loop_iters,
            timeout_secs,
        } => {
            let invocation_dir =
                env::current_dir().map_err(|err| format!("current directory: {err}"))?;

            // Load dodo-config.toml: explicit --config, or discover upward from script/workdir/cwd.
            let loaded_cfg: Option<(PathBuf, DodoConfig)> = if let Some(cfg_path) = explicit_config {
                let full_cfg = if cfg_path.is_absolute() {
                    cfg_path
                } else {
                    invocation_dir.join(cfg_path)
                };
                let cfg = DodoConfig::from_file(&full_cfg)?;
                let root = full_cfg
                    .parent()
                    .map(|p| p.to_path_buf())
                    .unwrap_or_else(|| invocation_dir.clone());
                Some((root, cfg))
            } else {
                let search_start = workdir
                    .as_ref()
                    .map(|w| if w.is_absolute() { w.clone() } else { invocation_dir.join(w) })
                    .unwrap_or_else(|| invocation_dir.clone());
                DodoConfig::discover(&search_start)?
            };

            let (project_root, cfg) = match loaded_cfg {
                Some((root, cfg)) => (Some(root), cfg),
                None => (None, DodoConfig::default()),
            };

            // Precedence: explicit CLI flag > dodo-config.toml > built-in default.
            let stata_version_str = stata_version
                .or(cfg.runtime.stata_version.clone())
                .unwrap_or_else(|| "19".to_string());
            let stata_version = StataVersion::parse(&stata_version_str)?;

            let eff_ignore_cd = ignore_cd || cfg.runtime.ignore_cd.unwrap_or(false);
            let eff_username = username
                .or(cfg.runtime.username.clone())
                .unwrap_or_else(|| "dodo".to_string());
            let eff_quiet = quiet || cfg.runtime.quiet.unwrap_or(false);
            let eff_allow_gui_noop = allow_gui_noop || cfg.runtime.allow_gui_noop.unwrap_or(false);
            let eff_sandbox = sandbox || cfg.runtime.sandbox.unwrap_or(false);
            let eff_max_obs = max_obs.or(cfg.runtime.max_obs).unwrap_or(10_000_000);
            let eff_max_loop_iters = max_loop_iters
                .or(cfg.runtime.max_loop_iters)
                .unwrap_or(1_000_000);
            let eff_timeout_secs = timeout_secs.or(cfg.runtime.timeout_secs);

            let resolved_workdir = match workdir {
                Some(path) if path.is_absolute() => path,
                Some(path) => invocation_dir.join(path),
                None => match (&project_root, &cfg.runtime.workdir) {
                    (Some(root), Some(rel)) => {
                        let p = PathBuf::from(rel);
                        if p.is_absolute() { p } else { root.join(p) }
                    }
                    (Some(root), None) => root.clone(),
                    (None, _) => invocation_dir.clone(),
                },
            };
            let resolved_workdir = resolved_workdir
                .canonicalize()
                .map_err(|err| format!("{}: {err}", resolved_workdir.display()))?;

            let script_path = match script {
                Some(s) if s.is_absolute() => s,
                Some(s) => invocation_dir.join(s),
                None => match (&project_root, &cfg.project.entrypoint) {
                    (Some(root), Some(entry)) => {
                        let p = PathBuf::from(entry);
                        if p.is_absolute() { p } else { root.join(p) }
                    }
                    _ => {
                        return Err(
                            "no script specified and no [project].entrypoint found in dodo-config.toml"
                                .to_string(),
                        );
                    }
                },
            };

            let adopath = project_root
                .as_ref()
                .map(|root| cfg.resolved_adopaths(root))
                .unwrap_or_default();

            let mut interpreter = Interpreter::new(RunOptions {
                workdir: resolved_workdir,
                ignore_cd: eff_ignore_cd,
                username: eff_username,
                quiet: eff_quiet,
                stata_version,
                allow_gui_noop: eff_allow_gui_noop,
                sandbox: eff_sandbox,
                max_obs: eff_max_obs,
                max_loop_iters: eff_max_loop_iters,
                timeout_secs: eff_timeout_secs,
                adopath,
            });
            interpreter.run_file(&script_path).map_err(|e| crate::errors::strip_rc(&e))?;
        }
        Commands::Repl {
            workdir,
            stata_version,
            allow_gui_noop,
            sandbox,
            framed,
        } => {
            let invocation_dir =
                env::current_dir().map_err(|err| format!("current directory: {err}"))?;
            let resolved_workdir = match workdir {
                Some(p) if p.is_absolute() => p,
                Some(p) => invocation_dir.join(p),
                None => invocation_dir,
            }
            .canonicalize()
            .map_err(|err| format!("workdir: {err}"))?;
            let sv = StataVersion::parse(stata_version.as_deref().unwrap_or("19"))?;
            let adopath = DodoConfig::discover(&resolved_workdir)?
                .map(|(root, cfg)| cfg.resolved_adopaths(&root))
                .unwrap_or_default();
            let mut interp = Interpreter::new(RunOptions {
                workdir: resolved_workdir,
                ignore_cd: false,
                username: "dodo".to_string(),
                quiet: false,
                stata_version: sv,
                allow_gui_noop,
                sandbox,
                max_obs: 10_000_000,
                max_loop_iters: 1_000_000,
                timeout_secs: None,
                adopath,
            });
            if framed {
                run_framed_repl(&mut interp)?;
                return Ok(());
            }
            println!(
                r#"  ____   ___  ____   ___
 |  _ \ / _ \|  _ \ / _ \
 | | | | | | | | | | | | |
 | |_| | |_| | |_| | |_| |
 |____/ \___/|____/ \___/   v{} (Stata {} mode)

  Open-source Stata-compatible runtime — EXPERIMENTAL
  https://github.com/b-rodrigues/dodo

  Distributed under the EUPL-1.2 license WITHOUT ANY WARRANTY.
  Not affiliated with StataCorp LLC. Verify critical results independently.
  Type `exit` or press Ctrl-D to quit.
"#,
                env!("CARGO_PKG_VERSION"),
                sv.as_f64()
            );
            let is_tty = io::stdin().is_terminal();
            let hist_path = env::var_os("HOME").map(|h| PathBuf::from(h).join(".dodo_history"));
            let mut rl_opt = if is_tty {
                let mut ed = DefaultEditor::new().ok();
                if let (Some(ref mut e), Some(ref hp)) = (&mut ed, &hist_path) {
                    let _ = e.load_history(hp);
                }
                ed
            } else {
                None
            };
            let stdin = io::stdin();
            let mut stdout = io::stdout();
            let mut buffer = String::new();
            let mut brace_depth: usize = 0;
            let mut in_program = false;
            let mut in_input = false;
            loop {
                let prompt = if buffer.is_empty() { "dodo> " } else { "....> " };
                let line_opt: Option<String> = if let Some(ref mut rl) = rl_opt {
                    match rl.readline(prompt) {
                        Ok(l) => {
                            if !l.trim().is_empty() {
                                let _ = rl.add_history_entry(l.as_str());
                            }
                            Some(format!("{l}\n"))
                        }
                        Err(ReadlineError::Interrupted) => {
                            buffer.clear();
                            brace_depth = 0;
                            in_program = false;
                            in_input = false;
                            println!("^C");
                            continue;
                        }
                        Err(ReadlineError::Eof) => None,
                        Err(err) => return Err(format!("readline error: {err}")),
                    }
                } else {
                    print!("{prompt}");
                    let _ = stdout.flush();
                    let mut line = String::new();
                    let bytes = stdin
                        .lock()
                        .read_line(&mut line)
                        .map_err(|e| format!("stdin error: {e}"))?;
                    if bytes == 0 { None } else { Some(line) }
                };
                let Some(line) = line_opt else {
                    if !buffer.trim().is_empty() {
                        if let Err(err) = interp.exec_snippet(&buffer) {
                            eprintln!("Error: {}", crate::errors::strip_rc(&err));
                        }
                    }
                    break;
                };
                let trimmed = line.trim();
                if buffer.is_empty()
                    && (trimmed.eq_ignore_ascii_case("quit") || trimmed.eq_ignore_ascii_case("exit"))
                {
                    break;
                }
                if trimmed.is_empty() && buffer.is_empty() {
                    continue;
                }
                let lower = trimmed.to_ascii_lowercase();
                if lower.starts_with("program define ") || lower.starts_with("prog def ") {
                    in_program = true;
                } else if lower.starts_with("input ") || lower == "input" {
                    in_input = true;
                } else if (in_program || in_input) && lower == "end" {
                    in_program = false;
                    in_input = false;
                }
                if !in_input {
                    for ch in trimmed.chars() {
                        if ch == '{' {
                            brace_depth += 1;
                        } else if ch == '}' {
                            brace_depth = brace_depth.saturating_sub(1);
                        }
                    }
                }
                buffer.push_str(&line);
                if brace_depth == 0 && !in_program && !in_input {
                    match interp.exec_snippet(&buffer) {
                        Ok(true) => break,
                        Ok(false) => {}
                        Err(err) => eprintln!("Error: {}", crate::errors::strip_rc(&err)),
                    }
                    buffer.clear();
                }
            }
            if let (Some(ref mut rl), Some(ref hp)) = (&mut rl_opt, &hist_path) {
                let _ = rl.save_history(hp);
            }
        }
        Commands::Pkg { action } => {
            let invocation_dir =
                env::current_dir().map_err(|err| format!("current directory: {err}"))?;
            let (config_opt, is_sync, force) = match action {
                PkgCommands::List { config } => (config, false, false),
                PkgCommands::Sync { config, force } => (config, true, force),
            };
            let (project_root, cfg) = if let Some(cfg_path) = config_opt {
                let full_cfg = if cfg_path.is_absolute() {
                    cfg_path
                } else {
                    invocation_dir.join(cfg_path)
                };
                let cfg = DodoConfig::from_file(&full_cfg)?;
                let root = full_cfg
                    .parent()
                    .map(|p| p.to_path_buf())
                    .unwrap_or_else(|| invocation_dir.clone());
                (root, cfg)
            } else {
                DodoConfig::discover(&invocation_dir)?.ok_or_else(|| {
                    "no dodo-config.toml found in current or parent directories".to_string()
                })?
            };

            if is_sync {
                if cfg.packages.community.is_empty() {
                    println!("No community packages declared in dodo-config.toml.");
                } else {
                    for line in sync_packages(&project_root, &cfg, force)? {
                        println!("{line}");
                    }
                }
            } else {
                let statuses = list_packages(&project_root, &cfg);
                if statuses.is_empty() {
                    println!("No community packages declared in dodo-config.toml.");
                } else {
                    for st in statuses {
                        let state = if !st.enabled {
                            "disabled"
                        } else if st.installed {
                            "installed"
                        } else {
                            "missing"
                        };
                        println!(
                            "{:<18} {:<8} {:<10} {}",
                            st.name,
                            st.source,
                            state,
                            st.install_dir.display()
                        );
                    }
                }
            }
        }
    }

    Ok(())
}

fn escape_frame_field(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            _ => out.push(ch),
        }
    }
    out
}

/// Banner-free, prompt-free framed REPL protocol for programmatic clients (e.g. rhea):
///
/// Startup emits:
///   `__DODO_READY__ v<version>`
///
/// Requests on stdin:
///   - `RUN <nbytes> <token>\n<nbytes UTF-8 snippet>`
///     Executes snippet directly via `exec_snippet` (handles multiline blocks,
///     unclosed braces, `///`, `exit`, `quit`, and open log files without
///     injecting a sentinel Stata command).
///     Emits `__DODO_END__ <token> ok exit=<0|1> rc=0`
///     or `__DODO_END__ <token> err exit=0 rc=<rc> msg=<escaped>`.
///   - `SNAPSHOT <token> <path>\n`
///     Writes the active dataset to `<path>` without modifying `data_changed`,
///     `S_FN`, stored results, or open logs.
///     Emits `__DODO_END__ <token> ok has_data=<0|1>`
///     or `__DODO_END__ <token> err rc=<rc> msg=<escaped>`.
///   - `QUIT <token>\n`
///     Emits `__DODO_END__ <token> ok exit=1 rc=0` and exits cleanly.
fn run_framed_repl(interp: &mut Interpreter) -> Result<(), String> {
    let stdin = io::stdin();
    let mut reader = BufReader::new(stdin.lock());
    let mut stdout = io::stdout();

    writeln!(stdout, "__DODO_READY__ v{}", env!("CARGO_PKG_VERSION"))
        .map_err(|e| format!("stdout error: {e}"))?;
    stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;

    let mut header = String::new();
    loop {
        header.clear();
        let bytes = reader
            .read_line(&mut header)
            .map_err(|e| format!("stdin error: {e}"))?;
        if bytes == 0 {
            break;
        }
        let line = header.trim_end_matches(&['\r', '\n'][..]);
        if line.is_empty() {
            continue;
        }
        let mut parts = line.splitn(3, ' ');
        let verb = parts.next().unwrap_or("");
        match verb {
            "RUN" => {
                let Some(nbytes_str) = parts.next() else {
                    writeln!(stdout, "__DODO_END__ 0 err exit=0 rc=198 msg=malformed RUN header")
                        .map_err(|e| format!("stdout error: {e}"))?;
                    stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                    continue;
                };
                let token = parts.next().unwrap_or("0");
                let Ok(nbytes) = nbytes_str.parse::<usize>() else {
                    let msg = escape_frame_field(&format!("invalid byte length: {nbytes_str}"));
                    writeln!(stdout, "__DODO_END__ {token} err exit=0 rc=198 msg={msg}")
                        .map_err(|e| format!("stdout error: {e}"))?;
                    stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                    continue;
                };
                let mut payload = vec![0u8; nbytes];
                if let Err(e) = reader.read_exact(&mut payload) {
                    let msg = escape_frame_field(&format!("failed to read RUN payload: {e}"));
                    writeln!(stdout, "__DODO_END__ {token} err exit=0 rc=198 msg={msg}")
                        .map_err(|err| format!("stdout error: {err}"))?;
                    stdout.flush().map_err(|err| format!("stdout flush error: {err}"))?;
                    break;
                }
                let snippet = match String::from_utf8(payload) {
                    Ok(s) => s,
                    Err(e) => {
                        let msg = escape_frame_field(&format!("invalid UTF-8 payload: {e}"));
                        writeln!(stdout, "__DODO_END__ {token} err exit=0 rc=198 msg={msg}")
                            .map_err(|err| format!("stdout error: {err}"))?;
                        stdout.flush().map_err(|err| format!("stdout flush error: {err}"))?;
                        continue;
                    }
                };
                let exit_flag = if snippet.trim().eq_ignore_ascii_case("quit") {
                    Ok(true)
                } else {
                    interp.exec_snippet(&snippet)
                };
                let _ = stdout.flush();
                match exit_flag {
                    Ok(should_exit) => {
                        writeln!(
                            stdout,
                            "__DODO_END__ {token} ok exit={} rc=0",
                            if should_exit { 1 } else { 0 }
                        )
                        .map_err(|e| format!("stdout error: {e}"))?;
                        stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                        if should_exit {
                            break;
                        }
                    }
                    Err(err) => {
                        let rc = crate::errors::error_to_rc(&err);
                        let msg = escape_frame_field(&crate::errors::strip_rc(&err));
                        writeln!(stdout, "__DODO_END__ {token} err exit=0 rc={rc} msg={msg}")
                            .map_err(|e| format!("stdout error: {e}"))?;
                        stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                    }
                }
            }
            "SNAPSHOT" => {
                let Some(token) = parts.next() else {
                    writeln!(stdout, "__DODO_END__ 0 err rc=198 msg=malformed SNAPSHOT header")
                        .map_err(|e| format!("stdout error: {e}"))?;
                    stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                    continue;
                };
                let Some(path) = parts.next().filter(|p| !p.is_empty()) else {
                    writeln!(stdout, "__DODO_END__ {token} err rc=198 msg=SNAPSHOT requires a path")
                        .map_err(|e| format!("stdout error: {e}"))?;
                    stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                    continue;
                };
                match interp.snapshot_dta(path) {
                    Ok(has_data) => {
                        writeln!(
                            stdout,
                            "__DODO_END__ {token} ok has_data={}",
                            if has_data { 1 } else { 0 }
                        )
                        .map_err(|e| format!("stdout error: {e}"))?;
                    }
                    Err(err) => {
                        let rc = crate::errors::error_to_rc(&err);
                        let msg = escape_frame_field(&crate::errors::strip_rc(&err));
                        writeln!(stdout, "__DODO_END__ {token} err rc={rc} msg={msg}")
                            .map_err(|e| format!("stdout error: {e}"))?;
                    }
                }
                stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
            }
            "QUIT" => {
                let token = parts.next().unwrap_or("0");
                writeln!(stdout, "__DODO_END__ {token} ok exit=1 rc=0")
                    .map_err(|e| format!("stdout error: {e}"))?;
                stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
                break;
            }
            other => {
                let token = parts.next().unwrap_or("0");
                let msg = escape_frame_field(&format!("unknown framed REPL command: {other}"));
                writeln!(stdout, "__DODO_END__ {token} err exit=0 rc=198 msg={msg}")
                    .map_err(|e| format!("stdout error: {e}"))?;
                stdout.flush().map_err(|e| format!("stdout flush error: {e}"))?;
            }
        }
    }

    Ok(())
}
