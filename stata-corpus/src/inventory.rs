use std::collections::BTreeMap;
use std::fs;
use std::io;
use std::path::Path;

#[derive(Debug, Default)]
pub struct Inventory {
    pub files: usize,
    pub bytes: u64,
    pub extensions: BTreeMap<String, usize>,
    pub do_files: usize,
    pub dta_files: usize,
    pub smcl_files: usize,
    pub markup_do_files: usize,
}

pub fn inspect(root: &Path) -> io::Result<Inventory> {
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

        let extension = extension_of(&path);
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

pub fn extension_of(path: &Path) -> String {
    path.extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext.to_ascii_lowercase())
        .unwrap_or_else(|| "(none)".to_string())
}

pub fn looks_like_smcl_markup(path: &Path) -> bool {
    let Ok(bytes) = fs::read(path) else {
        return false;
    };

    looks_like_smcl_markup_bytes(&bytes)
}

pub fn looks_like_smcl_markup_bytes(bytes: &[u8]) -> bool {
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

pub fn print_inventory(path: &Path, inventory: &Inventory) {
    println!("Project: {}", path.display());
    println!("Files: {}", inventory.files);
    println!("Bytes: {}", inventory.bytes);
    println!("Do-files: {}", inventory.do_files);
    println!(
        "  SMCL-markup/template do-files: {}",
        inventory.markup_do_files
    );
    println!("DTA files: {}", inventory.dta_files);
    println!("SMCL files: {}", inventory.smcl_files);
    println!("Extensions:");
    for (extension, count) in &inventory.extensions {
        println!("  .{extension}: {count}");
    }
}
