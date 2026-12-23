mod dataset;
mod expression;
mod interpreter;
mod regression;

use std::env;
use std::path::PathBuf;

use clap::{Parser, Subcommand};

use crate::interpreter::{Interpreter, RunOptions, StataVersion};

#[derive(Parser)]
#[command(
    name = "dodo",
    version,
    about = "A Stata-compatible runtime written in Rust"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Run a Stata do-file non-interactively
    Run {
        /// Path to the .do file
        script: PathBuf,
        /// Working directory used for relative paths (defaults to the current directory)
        #[arg(long)]
        workdir: Option<PathBuf>,
        /// Ignore cd commands so machine-specific paths do not block execution
        #[arg(long)]
        ignore_cd: bool,
        /// Value returned by c(username)
        #[arg(long, default_value = "dodo")]
        username: String,
        /// Suppress command output
        #[arg(long)]
        quiet: bool,
        /// Emulated Stata version (currently supported: 19)
        #[arg(long, default_value = "19")]
        stata_version: String,
        /// Treat GUI/plotting commands (browse, histogram, twoway, graph) as non-fatal no-ops
        #[arg(long)]
        allow_gui_noop: bool,
    },
}

fn main() -> Result<(), String> {
    let cli = Cli::parse();

    match cli.command {
        Commands::Run {
            script,
            workdir,
            ignore_cd,
            username,
            quiet,
            stata_version,
            allow_gui_noop,
        } => {
            let stata_version = StataVersion::parse(&stata_version)?;
            let invocation_dir =
                env::current_dir().map_err(|err| format!("current directory: {err}"))?;
            let script_path = if script.is_absolute() {
                script
            } else {
                invocation_dir.join(script)
            };
            let workdir = match workdir {
                Some(path) if path.is_absolute() => path,
                Some(path) => invocation_dir.join(path),
                None => invocation_dir,
            };
            let workdir = workdir
                .canonicalize()
                .map_err(|err| format!("{}: {err}", workdir.display()))?;

            let mut interpreter = Interpreter::new(RunOptions {
                workdir,
                ignore_cd,
                username,
                quiet,
                stata_version,
                allow_gui_noop,
            });
            interpreter.run_file(&script_path)?;
        }
    }

    Ok(())
}
