mod bayes;
mod bma;
mod choice;
mod completions;
mod config;
mod dataset;
mod distributions;
mod dsge;
mod erm;
mod errors;
mod expression;
mod fin;
mod fmm;
mod graphics;
mod gs;
mod help;
mod interpreter;
mod irt;
mod lasso;
mod lexer;
mod mata;
mod matrix;
mod me;
mod meta;
mod mi;
mod mv;
mod mv_plots;
mod output;
mod pkg;
mod pss;
mod regression;
mod repl;
mod rng;
mod sas7bdat;
mod sem;
mod st;
mod xt;
mod ts_models;

use std::env;
use std::io::{self, BufRead, BufReader, IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{CommandFactory, Parser, Subcommand};

use crate::completions::Shell;
use crate::config::{scaffold_project, DodoConfig};
use crate::interpreter::{Interpreter, RunOptions, StataVersion};
use crate::pkg::{list_packages, sync_packages};
use crate::repl::{run_repl, ReplOptions};

const CLI_EXAMPLES: &str = "\
Examples:
  dodo                            Start the interactive REPL (when attached to a TTY)
  dodo run analysis.do            Execute a Stata do-file
  dodo -e \"display 2 + 2\"         Execute an inline Stata snippet
  dodo run -e \"sysuse auto\"       Run inline snippet with full run flags
  dodo run -                      Execute Stata code from stdin
  dodo repl --timing              Start REPL with per-command timing
  dodo init --project my_study    Scaffold a new project with dodo-config.toml
  dodo help xtreg                 Show syntax and official Stata 19 manual URL
  dodo help --list                List all built-in help topics
  dodo completions zsh            Generate shell completions (bash, zsh, fish)";

#[derive(Parser)]
#[command(
    name = "dodo",
    version,
    disable_help_subcommand = true,
    about = "A Stata-compatible runtime written in Rust",
    after_help = CLI_EXAMPLES
)]
struct Cli {
    /// Execute an inline Stata snippet and exit (shorthand for `dodo run -e`)
    #[arg(short = 'e', long = "execute", global = false)]
    execute: Option<String>,
    /// Disable ANSI colors in CLI output and the interactive REPL
    #[arg(long, global = true)]
    no_color: bool,
    #[command(subcommand)]
    command: Option<Commands>,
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
    /// Run a Stata do-file, inline snippet (-e), or stdin (-) non-interactively
    Run {
        /// Path to the .do file, or `-` to read from stdin (optional when [project].entrypoint is set)
        script: Option<PathBuf>,
        /// Execute an inline Stata snippet instead of a script file
        #[arg(short = 'e', long = "execute", conflicts_with = "script")]
        execute: Option<String>,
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
        #[arg(short = 'q', long)]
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
        /// Print total elapsed execution time to stderr
        #[arg(long)]
        timing: bool,
        /// Tee a plain-text transcript (commands, output, errors) to <script>.log (or dodo.log for -e / -)
        #[arg(long, conflicts_with = "no_log")]
        log: bool,
        /// Tee a plain-text transcript to an explicit file path
        #[arg(long, value_name = "FILE", conflicts_with = "no_log")]
        log_file: Option<PathBuf>,
        /// Append to the CLI tee log instead of overwriting (implies --log when no log file is configured)
        #[arg(long, conflicts_with = "no_log")]
        log_append: bool,
        /// Disable CLI tee logging even if enabled in dodo-config.toml
        #[arg(long)]
        no_log: bool,
        /// Skip automatic profile.do startup loading
        #[arg(long)]
        no_profile: bool,
    },
    /// Start an interactive Stata REPL session
    Repl {
        /// Explicit path to a dodo-config.toml file
        #[arg(long)]
        config: Option<PathBuf>,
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
        /// Suppress the startup banner
        #[arg(long)]
        no_banner: bool,
        /// Show elapsed execution time after each command
        #[arg(long)]
        timing: bool,
        /// Execute an initial Stata snippet before entering the interactive prompt
        #[arg(short = 'e', long = "execute")]
        execute: Option<String>,
        /// Custom path for persistent REPL history (defaults to $DODO_HISTORY_FILE or ~/.dodo_history)
        #[arg(long)]
        history: Option<PathBuf>,
        /// Skip automatic profile.do startup loading
        #[arg(long)]
        no_profile: bool,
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
        /// List all built-in documented help topics
        #[arg(short = 'l', long)]
        list: bool,
        /// Search built-in help entries by keyword
        #[arg(short = 's', long)]
        search: Option<String>,
    },
    /// Generate shell completion scripts (bash, zsh, fish)
    Completions {
        /// Target shell
        #[arg(value_enum)]
        shell: Shell,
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

fn color_enabled(no_color_flag: bool, stream_is_tty: bool) -> bool {
    if no_color_flag || !stream_is_tty {
        return false;
    }
    !matches!(env::var_os("NO_COLOR"), Some(v) if !v.is_empty())
}

fn load_config(
    explicit_config: Option<PathBuf>,
    workdir: Option<&Path>,
    invocation_dir: &Path,
) -> Result<Option<(PathBuf, DodoConfig)>, String> {
    if let Some(cfg_path) = explicit_config {
        let full_cfg = if cfg_path.is_absolute() {
            cfg_path
        } else {
            invocation_dir.join(cfg_path)
        };
        let cfg = DodoConfig::from_file(&full_cfg)?;
        let root = full_cfg
            .parent()
            .map(|p| p.to_path_buf())
            .unwrap_or_else(|| invocation_dir.to_path_buf());
        Ok(Some((root, cfg)))
    } else {
        let search_start = workdir
            .map(|w| {
                if w.is_absolute() {
                    w.to_path_buf()
                } else {
                    invocation_dir.join(w)
                }
            })
            .unwrap_or_else(|| invocation_dir.to_path_buf());
        DodoConfig::discover(&search_start)
    }
}

fn print_elapsed(secs: f64, use_color: bool) {
    let text = if secs < 1.0 {
        format!("Elapsed: {:.1} ms", secs * 1000.0)
    } else {
        format!("Elapsed: {secs:.3} s")
    };
    if use_color {
        eprintln!("\x1b[2m{text}\x1b[0m");
    } else {
        eprintln!("{text}");
    }
}

struct RunArgs {
    script: Option<PathBuf>,
    execute: Option<String>,
    config: Option<PathBuf>,
    workdir: Option<PathBuf>,
    ignore_cd: bool,
    username: Option<String>,
    quiet: bool,
    stata_version: Option<String>,
    allow_gui_noop: bool,
    sandbox: bool,
    max_obs: Option<usize>,
    max_loop_iters: Option<usize>,
    timeout_secs: Option<u64>,
    timing: bool,
    log: bool,
    log_file: Option<PathBuf>,
    log_append: bool,
    no_log: bool,
    no_profile: bool,
    no_color: bool,
}

fn execute_run(args: RunArgs) -> Result<(), String> {
    let invocation_dir = env::current_dir().map_err(|err| format!("current directory: {err}"))?;
    let loaded_cfg = load_config(args.config, args.workdir.as_deref(), &invocation_dir)?;

    let (project_root, cfg) = match loaded_cfg {
        Some((root, cfg)) => (Some(root), cfg),
        None => (None, DodoConfig::default()),
    };

    // Precedence: explicit CLI flag > dodo-config.toml > built-in default.
    let stata_version_str = args
        .stata_version
        .or(cfg.runtime.stata_version.clone())
        .unwrap_or_else(|| "19".to_string());
    let stata_version = StataVersion::parse(&stata_version_str)?;

    let eff_ignore_cd = args.ignore_cd || cfg.runtime.ignore_cd.unwrap_or(false);
    let eff_username = args
        .username
        .or(cfg.runtime.username.clone())
        .unwrap_or_else(|| "dodo".to_string());
    let eff_quiet = args.quiet || cfg.runtime.quiet.unwrap_or(false);
    let eff_allow_gui_noop = args.allow_gui_noop || cfg.runtime.allow_gui_noop.unwrap_or(false);
    let eff_sandbox = args.sandbox || cfg.runtime.sandbox.unwrap_or(false);
    let eff_max_obs = args.max_obs.or(cfg.runtime.max_obs).unwrap_or(10_000_000);
    let eff_max_loop_iters = args
        .max_loop_iters
        .or(cfg.runtime.max_loop_iters)
        .unwrap_or(1_000_000);
    let eff_timeout_secs = args.timeout_secs.or(cfg.runtime.timeout_secs);
    let eff_no_profile = args.no_profile || cfg.runtime.no_profile.unwrap_or(false);

    let resolved_workdir = match args.workdir {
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
    let resolved_workdir = crate::interpreter::strip_windows_verbatim_prefix(
        resolved_workdir
            .canonicalize()
            .map_err(|err| format!("{}: {err}", resolved_workdir.display()))?,
    );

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
        no_profile: eff_no_profile,
    });

    enum RunTarget {
        Snippet(String),
        Stdin,
        Script(PathBuf),
    }
    let target = if let Some(snippet) = args.execute {
        RunTarget::Snippet(snippet)
    } else if args.script.as_deref() == Some(std::path::Path::new("-")) {
        RunTarget::Stdin
    } else {
        let script_path = match args.script {
            Some(s) if s.is_absolute() => s,
            Some(s) => invocation_dir.join(s),
            None => match (&project_root, &cfg.project.entrypoint) {
                (Some(root), Some(entry)) => {
                    let p = PathBuf::from(entry);
                    if p.is_absolute() { p } else { root.join(p) }
                }
                _ => {
                    return Err(
                        "no script specified and no [project].entrypoint found in dodo-config.toml (pass a .do file, `-e <code>`, or `-` for stdin)"
                            .to_string(),
                    );
                }
            },
        };
        RunTarget::Script(script_path)
    };

    let derive_default_log = || -> PathBuf {
        match &target {
            RunTarget::Script(p) => {
                let stem = p.file_stem().and_then(|s| s.to_str()).unwrap_or("dodo");
                PathBuf::from(format!("{stem}.log"))
            }
            RunTarget::Snippet(_) | RunTarget::Stdin => PathBuf::from("dodo.log"),
        }
    };
    let tee_target = if args.no_log {
        None
    } else if let Some(p) = args.log_file {
        Some(p)
    } else if args.log {
        Some(derive_default_log())
    } else if let Some(cfg_file) = cfg.runtime.log_file {
        Some(PathBuf::from(cfg_file))
    } else if cfg.runtime.log.unwrap_or(false) || args.log_append {
        Some(derive_default_log())
    } else {
        None
    };

    if let Some(ref tee_path) = tee_target {
        interpreter.start_tee_log(&tee_path.to_string_lossy(), args.log_append)?;
    }

    let t0 = Instant::now();
    let deadline_armed = interpreter.begin_timeout_budget();
    let res = interpreter.run_profile().and_then(|_| match target {
        RunTarget::Snippet(snippet) => interpreter.exec_snippet(&snippet).map(|_| ()),
        RunTarget::Stdin => {
            let mut buf = String::new();
            io::stdin()
                .read_to_string(&mut buf)
                .map_err(|e| format!("failed to read stdin: {e}"))?;
            interpreter.exec_snippet(&buf).map(|_| ())
        }
        RunTarget::Script(script_path) => interpreter.run_file(&script_path),
    });
    interpreter.end_timeout_budget(deadline_armed);

    if let Err(ref err) = res {
        interpreter.log_error(err);
    }
    interpreter.finish_tee_log();

    if args.timing {
        print_elapsed(
            t0.elapsed().as_secs_f64(),
            color_enabled(args.no_color, io::stderr().is_terminal()),
        );
    }

    res
}

struct ReplLaunchOptions {
    config: Option<PathBuf>,
    workdir: Option<PathBuf>,
    stata_version: Option<String>,
    allow_gui_noop: bool,
    sandbox: bool,
    framed: bool,
    no_banner: bool,
    no_color: bool,
    timing: bool,
    execute: Option<String>,
    history: Option<PathBuf>,
    no_profile: bool,
}

fn start_repl(opts: ReplLaunchOptions) -> Result<(), String> {
    let ReplLaunchOptions {
        config,
        workdir,
        stata_version,
        allow_gui_noop,
        sandbox,
        framed,
        no_banner,
        no_color,
        timing,
        execute,
        history,
        no_profile,
    } = opts;
    let invocation_dir = env::current_dir().map_err(|err| format!("current directory: {err}"))?;
    let loaded_cfg = load_config(config, workdir.as_deref(), &invocation_dir)?;
    let (project_root, cfg) = match loaded_cfg {
        Some((root, cfg)) => (Some(root), cfg),
        None => (None, DodoConfig::default()),
    };

    let resolved_workdir = crate::interpreter::strip_windows_verbatim_prefix(
        match workdir {
            Some(p) if p.is_absolute() => p,
            Some(p) => invocation_dir.join(p),
            None => match (&project_root, &cfg.runtime.workdir) {
                (Some(root), Some(rel)) => {
                    let p = PathBuf::from(rel);
                    if p.is_absolute() { p } else { root.join(p) }
                }
                (Some(root), None) => root.clone(),
                (None, _) => invocation_dir,
            },
        }
        .canonicalize()
        .map_err(|err| format!("workdir: {err}"))?,
    );

    let sv_str = stata_version
        .or(cfg.runtime.stata_version.clone())
        .unwrap_or_else(|| "19".to_string());
    let sv = StataVersion::parse(&sv_str)?;
    let adopath = project_root
        .as_ref()
        .map(|root| cfg.resolved_adopaths(root))
        .unwrap_or_default();
    let project_label = project_root.as_ref().map(|root| {
        let name = if !cfg.project.name.is_empty() {
            cfg.project.name.clone()
        } else {
            root.file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("project")
                .to_string()
        };
        if adopath.is_empty() {
            name
        } else {
            format!("{name} (adopath: {} dir{})", adopath.len(), if adopath.len() == 1 { "" } else { "s" })
        }
    });

    let mut interp = Interpreter::new(RunOptions {
        workdir: resolved_workdir,
        ignore_cd: false,
        username: cfg.runtime.username.unwrap_or_else(|| "dodo".to_string()),
        quiet: false,
        stata_version: sv,
        allow_gui_noop: allow_gui_noop || cfg.runtime.allow_gui_noop.unwrap_or(false),
        sandbox: sandbox || cfg.runtime.sandbox.unwrap_or(false),
        max_obs: cfg.runtime.max_obs.unwrap_or(10_000_000),
        max_loop_iters: cfg.runtime.max_loop_iters.unwrap_or(1_000_000),
        timeout_secs: None,
        adopath,
        no_profile: framed || no_profile || cfg.runtime.no_profile.unwrap_or(false),
    });

    if framed {
        return run_framed_repl(&mut interp);
    }

    let use_color = color_enabled(no_color, io::stdout().is_terminal() && io::stdin().is_terminal());
    run_repl(
        &mut interp,
        ReplOptions {
            no_banner,
            color: use_color,
            timing,
            history_path: history,
            initial_snippet: execute,
            project_label,
        },
    )
}

fn run_cli() -> Result<(), (String, i32)> {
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
            crate::help::open_in_browser(&url).map_err(|e| (e, 1))?;
        }
        return Ok(());
    }

    let cli = Cli::parse();
    let no_color = cli.no_color;

    if let Some(snippet) = cli.execute {
        if cli.command.is_some() {
            return Err(("cannot combine top-level -e/--execute with a subcommand".to_string(), 2));
        }
        return execute_run(RunArgs {
            script: None,
            execute: Some(snippet),
            config: None,
            workdir: None,
            ignore_cd: false,
            username: None,
            quiet: false,
            stata_version: None,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: None,
            max_loop_iters: None,
            timeout_secs: None,
            timing: false,
            log: false,
            log_file: None,
            log_append: false,
            no_log: false,
            no_profile: false,
            no_color,
        })
        .map_err(|e| (e, 1));
    }

    let Some(command) = cli.command else {
        if io::stdin().is_terminal() {
            return start_repl(ReplLaunchOptions {
                config: None,
                workdir: None,
                stata_version: None,
                allow_gui_noop: false,
                sandbox: false,
                framed: false,
                no_banner: false,
                no_color,
                timing: false,
                execute: None,
                history: None,
                no_profile: false,
            })
            .map_err(|e| (e, 1));
        }
        let _ = Cli::command().print_help();
        println!();
        return Ok(());
    };

    match command {
        Commands::Help {
            topic,
            open,
            list,
            search,
        } => {
            if list {
                println!("{}", crate::help::format_list());
            } else if let Some(query) = search {
                println!("{}", crate::help::format_search(&query));
            } else if let Some(topic) = topic {
                println!("{}", crate::help::format_help(&topic));
                if open {
                    let url = crate::help::manual_url_for(&topic);
                    crate::help::open_in_browser(&url).map_err(|e| (e, 1))?;
                }
            } else {
                let _ = Cli::command().print_help();
                println!("\nTip: run `dodo help --list` to browse built-in Stata command help.");
            }
        }
        Commands::Completions { shell } => {
            print!("{}", crate::completions::generate(shell));
        }
        Commands::Init {
            project: _,
            path,
            name,
            force,
        } => {
            let invocation_dir =
                env::current_dir().map_err(|err| (format!("current directory: {err}"), 1))?;
            let target_dir = match path {
                Some(p) if p.is_absolute() => p,
                Some(p) => invocation_dir.join(p),
                None => invocation_dir,
            };
            scaffold_project(&target_dir, name.as_deref(), force).map_err(|e| (e, 1))?;
            let use_color = color_enabled(no_color, io::stdout().is_terminal());
            if use_color {
                println!(
                    "\x1b[1;32mInitialized Dodo project\x1b[0m in {}",
                    target_dir.display()
                );
            } else {
                println!("Initialized Dodo project in {}", target_dir.display());
            }
            println!("  config:     {}", target_dir.join("dodo-config.toml").display());
            println!("  entrypoint: {}", target_dir.join("do/main.do").display());
            println!("Run `dodo run` inside the project directory to execute.");
        }
        Commands::Run {
            script,
            execute,
            config,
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
            timing,
            log,
            log_file,
            log_append,
            no_log,
            no_profile,
        } => {
            execute_run(RunArgs {
                script,
                execute,
                config,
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
                timing,
                log,
                log_file,
                log_append,
                no_log,
                no_profile,
                no_color,
            })
            .map_err(|e| (e, 1))?;
        }
        Commands::Repl {
            config,
            workdir,
            stata_version,
            allow_gui_noop,
            sandbox,
            framed,
            no_banner,
            timing,
            execute,
            history,
            no_profile,
        } => {
            start_repl(ReplLaunchOptions {
                config,
                workdir,
                stata_version,
                allow_gui_noop,
                sandbox,
                framed,
                no_banner,
                no_color,
                timing,
                execute,
                history,
                no_profile,
            })
            .map_err(|e| (e, 1))?;
        }
        Commands::Pkg { action } => {
            let invocation_dir =
                env::current_dir().map_err(|err| (format!("current directory: {err}"), 1))?;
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
                let cfg = DodoConfig::from_file(&full_cfg).map_err(|e| (e, 1))?;
                let root = full_cfg
                    .parent()
                    .map(|p| p.to_path_buf())
                    .unwrap_or_else(|| invocation_dir.clone());
                (root, cfg)
            } else {
                DodoConfig::discover(&invocation_dir)
                    .map_err(|e| (e, 1))?
                    .ok_or_else(|| {
                        (
                            "no dodo-config.toml found in current or parent directories".to_string(),
                            1,
                        )
                    })?
            };

            if is_sync {
                if cfg.packages.community.is_empty() {
                    println!("No community packages declared in dodo-config.toml.");
                } else {
                    for line in sync_packages(&project_root, &cfg, force).map_err(|e| (e, 1))? {
                        println!("{line}");
                    }
                }
            } else {
                let statuses = list_packages(&project_root, &cfg);
                if statuses.is_empty() {
                    println!("No community packages declared in dodo-config.toml.");
                } else {
                    println!("{:<18} {:<8} {:<10} PATH", "NAME", "SOURCE", "STATUS");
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

fn main() {
    let no_color_flag = env::args().any(|a| a == "--no-color");
    if let Err((err, code)) = run_cli() {
        let rc = errors::split_rc(&err).1;
        let msg = errors::strip_rc(&err);
        let use_color = color_enabled(no_color_flag, io::stderr().is_terminal());
        if let Some(rc_code) = rc {
            if use_color {
                eprintln!("\x1b[1;31mError\x1b[0m \x1b[2m(r({rc_code}))\x1b[0m: {msg}");
            } else {
                eprintln!("Error (r({rc_code})): {msg}");
            }
        } else if use_color {
            eprintln!("\x1b[1;31mError\x1b[0m: {msg}");
        } else {
            eprintln!("Error: {msg}");
        }
        std::process::exit(code);
    }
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
                        interp.log_error(&err);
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
