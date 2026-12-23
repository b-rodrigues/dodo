mod analyzer;
mod dta_info;
mod import;
mod inventory;

use std::path::PathBuf;

use clap::{Parser, Subcommand};

use crate::dta_info::inspect_dta;
use crate::import::{import_project, ImportOptions};
use crate::inventory::{inspect, print_inventory};

#[derive(Parser)]
#[command(
    name = "stata-corpus",
    version,
    about = "Discovery, collection, analysis, and benchmarking tools for the Dodo Stata corpus"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Summarize the files in a local Stata project directory
    Inventory {
        /// Directory to inspect
        path: PathBuf,
    },
    /// Import a local project into the corpus with hashes, manifests, and analysis
    Import {
        /// Local repository or project directory to import
        path: PathBuf,
        /// Corpus project identifier
        #[arg(long)]
        id: String,
        /// Corpus root directory
        #[arg(long, default_value = "corpus")]
        corpus: PathBuf,
        /// Source kind (github, dataverse, openicpsr, zenodo, local, ...)
        #[arg(long)]
        source: Option<String>,
        /// Source repository URL
        #[arg(long)]
        repository: Option<String>,
        /// Source commit SHA
        #[arg(long)]
        commit: Option<String>,
        /// License identifier
        #[arg(long)]
        license: Option<String>,
        /// Replace an existing corpus project with the same id
        #[arg(long)]
        replace: bool,
    },
    /// Read metadata from a Stata .dta dataset
    InspectDta {
        /// Path to the .dta file
        path: PathBuf,
    },
}

fn main() -> Result<(), String> {
    let cli = Cli::parse();

    match cli.command {
        Commands::Inventory { path } => {
            let inventory = inspect(&path).map_err(|err| format!("{}: {err}", path.display()))?;
            print_inventory(&path, &inventory);
        }
        Commands::Import {
            path,
            id,
            corpus,
            source,
            repository,
            commit,
            license,
            replace,
        } => {
            import_project(ImportOptions {
                path,
                id,
                corpus,
                source,
                repository,
                commit,
                license,
                replace,
            })?;
        }
        Commands::InspectDta { path } => {
            let info = inspect_dta(&path).map_err(|err| format!("{}: {err}", path.display()))?;
            println!("Dataset: {}", path.display());
            println!("Release: {}", info.release);
            println!("Observations: {}", info.observations);
            println!("Variables: {}", info.variables.len());
            if !info.dataset_label.is_empty() {
                println!("Dataset label: {}", info.dataset_label);
            }
            for variable in &info.variables {
                println!(
                    "  {} ({}) format={} label={} value_label={}",
                    variable.name,
                    variable.storage_type,
                    variable.format,
                    if variable.label.is_empty() {
                        "-"
                    } else {
                        &variable.label
                    },
                    if variable.value_label.is_empty() {
                        "-"
                    } else {
                        &variable.value_label
                    }
                );
            }
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn detects_markup_in_smcl_template() {
        let dir = std::env::temp_dir().join(format!(
            "stata-corpus-test-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&dir).unwrap();

        let markup = dir.join("template.do");
        fs::write(&markup, "This is {cmd:not} an ordinary do-file.\n").unwrap();
        let script = dir.join("script.do");
        fs::write(&script, "use data.dta, clear\n").unwrap();

        assert!(inventory::looks_like_smcl_markup(&markup));
        assert!(!inventory::looks_like_smcl_markup(&script));

        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn counts_files_and_extensions() {
        let dir = std::env::temp_dir().join(format!(
            "stata-corpus-inventory-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(dir.join("data")).unwrap();
        fs::write(dir.join("master.do"), "use data.dta, clear\n").unwrap();
        fs::write(dir.join("data/data.dta"), b"not a real dta").unwrap();

        let inventory = inspect(&dir).unwrap();
        assert_eq!(inventory.files, 2);
        assert_eq!(inventory.do_files, 1);
        assert_eq!(inventory.dta_files, 1);
        assert_eq!(inventory.markup_do_files, 0);

        fs::remove_dir_all(&dir).unwrap();
    }
}
