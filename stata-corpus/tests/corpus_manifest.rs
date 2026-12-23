use std::fs;
use std::path::PathBuf;

use sha2::{Digest, Sha256};

fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut output = String::with_capacity(digest.len() * 2);
    for byte in digest {
        use std::fmt::Write as _;
        let _ = write!(&mut output, "{byte:02x}");
    }
    output
}

#[test]
fn every_corpus_manifest_matches_its_files() {
    let repo_root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .to_path_buf();
    let projects_dir = repo_root.join("corpus/projects");
    let mut manifest_count = 0usize;
    let mut file_count = 0usize;

    let mut entries: Vec<_> = fs::read_dir(&projects_dir)
        .unwrap()
        .map(|entry| entry.unwrap())
        .collect();
    entries.sort_by_key(|entry| entry.file_name());

    for project in entries {
        if !project.file_type().unwrap().is_dir() {
            continue;
        }
        let manifest_path = project.path().join("manifest.toml");
        if !manifest_path.is_file() {
            continue;
        }
        manifest_count += 1;
        let text = fs::read_to_string(&manifest_path).unwrap();
        let manifest: toml::Value = toml::from_str(&text).unwrap();
        let files_dir = project.path().join("files");
        let files = manifest
            .get("files")
            .and_then(toml::Value::as_array)
            .unwrap_or_else(|| panic!("manifest has no [[files]] table: {}", manifest_path.display()));
        let summary_count = manifest
            .get("summary")
            .and_then(|summary| summary.get("file_count"))
            .and_then(toml::Value::as_integer)
            .unwrap_or(-1);
        assert_eq!(
            summary_count,
            files.len() as i64,
            "summary file_count mismatch in {}",
            manifest_path.display()
        );

        for file in files {
            let relative = file
                .get("path")
                .and_then(toml::Value::as_str)
                .unwrap_or_else(|| panic!("file entry missing path in {}", manifest_path.display()));
            let expected_size = file
                .get("size")
                .and_then(toml::Value::as_integer)
                .unwrap_or_else(|| panic!("file entry missing size in {}", manifest_path.display()));
            let expected_hash = file
                .get("sha256")
                .and_then(toml::Value::as_str)
                .unwrap_or_else(|| panic!("file entry missing sha256 in {}", manifest_path.display()));
            let full_path = files_dir.join(relative);
            assert!(
                full_path.is_file(),
                "manifest file missing from corpus: {}",
                full_path.display()
            );
            let bytes = fs::read(&full_path).unwrap();
            assert_eq!(
                bytes.len() as i64,
                expected_size,
                "size mismatch for {}",
                full_path.display()
            );
            assert_eq!(
                sha256_hex(&bytes),
                expected_hash,
                "sha256 mismatch for {}",
                full_path.display()
            );
            file_count += 1;
        }
    }

    assert!(manifest_count > 0, "no corpus manifests found");
    assert!(file_count > 0, "no corpus files checked");
}
