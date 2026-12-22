use std::collections::BTreeMap;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use clap::{Parser, Subcommand};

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
}

#[derive(Debug, Default)]
struct Inventory {
    files: usize,
    bytes: u64,
    extensions: BTreeMap<String, usize>,
    do_files: usize,
    dta_files: usize,
    smcl_files: usize,
    markup_do_files: usize,
}

fn main() -> Result<(), String> {
    let cli = Cli::parse();

    match cli.command {
        Commands::Inventory { path } => {
            let inventory = inspect(&path).map_err(|err| format!("{}: {err}", path.display()))?;
            print_inventory(&path, &inventory);
        }
    }

    Ok(())
}

fn inspect(root: &Path) -> io::Result<Inventory> {
    if !root.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "not a directory",
        ));
    }

    let mut inventory = Inventory::default();
    walk(root, &mut inventory)?;
    Ok(inventory)
}

fn walk(dir: &Path, inventory: &mut Inventory) -> io::Result<()> {
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let path = entry.path();
        let file_type = entry.file_type()?;

        if file_type.is_dir() {
            if entry.file_name() != ".git" {
                walk(&path, inventory)?;
            }
            continue;
        }

        if !file_type.is_file() {
            continue;
        }

        let metadata = entry.metadata()?;
        inventory.files += 1;
        inventory.bytes += metadata.len();

        let extension = path
            .extension()
            .and_then(|ext| ext.to_str())
            .map(|ext| ext.to_ascii_lowercase())
            .unwrap_or_else(|| "(none)".to_string());

        *inventory.extensions.entry(extension.clone()).or_insert(0) += 1;

        match extension.as_str() {
            "do" => {
                inventory.do_files += 1;
                if looks_like_smcl_markup(&path) {
                    inventory.markup_do_files += 1;
                }
            }
            "dta" => inventory.dta_files += 1,
            "smcl" => inventory.smcl_files += 1,
            _ => {}
        }
    }

    Ok(())
}

fn looks_like_smcl_markup(path: &Path) -> bool {
    let Ok(bytes) = fs::read(path) else {
        return false;
    };

    const TOKENS: &[&[u8]] = &[
        b"{USE}", b"{cmd:", b"{DATA}", b"{BR}", b"{bf:", b"{it:", b"{COL}", b"{CEND}", b"{phang}",
        b"{p_end}",
    ];

    TOKENS.iter().any(|token| {
        bytes
            .windows(token.len())
            .any(|window| window == *token)
    })
}

fn print_inventory(path: &Path, inventory: &Inventory) {
    println!("Project: {}", path.display());
    println!("Files: {}", inventory.files);
    println!("Bytes: {}", inventory.bytes);
    println!("Do-files: {}", inventory.do_files);
    println!("  SMCL-markup/template do-files: {}", inventory.markup_do_files);
    println!("DTA files: {}", inventory.dta_files);
    println!("SMCL files: {}", inventory.smcl_files);
    println!("Extensions:");
    for (extension, count) in &inventory.extensions {
        println!("  .{extension}: {count}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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

        assert!(looks_like_smcl_markup(&markup));
        assert!(!looks_like_smcl_markup(&script));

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
