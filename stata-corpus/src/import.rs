use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::analyzer::analyze_script;
use crate::dta_info::{inspect_dta, VariableInfo};
use crate::inventory::{extension_of, looks_like_smcl_markup};

pub struct ImportOptions {
    pub path: PathBuf,
    pub id: String,
    pub corpus: PathBuf,
    pub source: Option<String>,
    pub repository: Option<String>,
    pub commit: Option<String>,
    pub license: Option<String>,
    pub replace: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Manifest {
    pub project: ProjectMeta,
    pub summary: Summary,
    pub files: Vec<FileEntry>,
    pub datasets: Vec<DatasetEntry>,
    pub scripts: Vec<ScriptEntry>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProjectMeta {
    pub id: String,
    pub source: String,
    pub repository: String,
    pub commit: String,
    pub license: String,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Summary {
    pub file_count: usize,
    pub total_bytes: u64,
    pub do_files: usize,
    pub dta_files: usize,
    pub smcl_files: usize,
    pub markup_do_files: usize,
    pub executable_scripts: usize,
    pub input_output_scripts: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FileEntry {
    pub path: String,
    pub size: u64,
    pub sha256: String,
    pub kind: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DatasetEntry {
    pub path: String,
    pub sha256: String,
    pub size: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub release: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observations: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dataset_label: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub variables: Vec<VariableInfo>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScriptEntry {
    pub path: String,
    pub kind: String,
    pub sha256: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub inputs: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub outputs: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub script_refs: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub packages: Vec<String>,
}

struct PendingFile {
    relative: PathBuf,
    absolute: PathBuf,
}

struct TempDirGuard {
    path: PathBuf,
    keep: bool,
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        if !self.keep {
            let _ = fs::remove_dir_all(&self.path);
        }
    }
}

pub fn import_project(options: ImportOptions) -> Result<PathBuf, String> {
    if options.id.is_empty()
        || options.id.contains('/')
        || options.id.contains('\\')
        || options.id == "."
        || options.id == ".."
    {
        return Err(format!("invalid project id: '{}'", options.id));
    }

    let root = options
        .path
        .canonicalize()
        .map_err(|err| format!("{}: {err}", options.path.display()))?;
    if !root.is_dir() {
        return Err(format!("{} is not a directory", root.display()));
    }

    let project_dir = options.corpus.join("projects").join(&options.id);
    if project_dir.exists() && !options.replace {
        return Err(format!(
            "project '{}' already exists at {} (use --replace to overwrite)",
            options.id,
            project_dir.display()
        ));
    }

    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);
    let staging_dir = project_dir.with_file_name(format!(
        ".{}.import-{}-{stamp}",
        options.id,
        std::process::id()
    ));
    let mut guard = TempDirGuard {
        path: staging_dir.clone(),
        keep: false,
    };
    let files_dir = staging_dir.join("files");
    fs::create_dir_all(&files_dir).map_err(|err| format!("{}: {err}", files_dir.display()))?;

    let mut pending = Vec::new();
    collect_files(&root, &root, &mut pending)?;
    pending.sort_by(|left, right| left.relative.cmp(&right.relative));

    let mut summary = Summary::default();
    let mut files = Vec::new();
    let mut datasets = Vec::new();
    let mut scripts = Vec::new();

    for pending_file in pending {
        let relative = path_to_slash(&pending_file.relative)?;
        let destination = files_dir.join(&pending_file.relative);
        if let Some(parent) = destination.parent() {
            fs::create_dir_all(parent)
                .map_err(|err| format!("{}: {err}", parent.display()))?;
        }
        fs::copy(&pending_file.absolute, &destination)
            .map_err(|err| format!("{}: {err}", pending_file.absolute.display()))?;

        let bytes = fs::read(&pending_file.absolute)
            .map_err(|err| format!("{}: {err}", pending_file.absolute.display()))?;
        let sha256 = sha256_hex(&bytes);
        let extension = extension_of(&pending_file.absolute);
        let is_markup = extension == "do" && looks_like_smcl_markup(&pending_file.absolute);

        let kind = if extension == "do" {
            summary.do_files += 1;
            if is_markup {
                summary.markup_do_files += 1;
                "smcl_template"
            } else {
                summary.executable_scripts += 1;
                "script"
            }
        } else if extension == "dta" {
            summary.dta_files += 1;
            "dataset"
        } else if extension == "smcl" {
            summary.smcl_files += 1;
            "smcl"
        } else {
            "file"
        };

        files.push(FileEntry {
            path: relative.clone(),
            size: bytes.len() as u64,
            sha256: sha256.clone(),
            kind: kind.to_string(),
        });

        summary.file_count += 1;
        summary.total_bytes += bytes.len() as u64;

        if extension == "do" {
            let analysis = analyze_script(&pending_file.absolute);
            if !analysis.is_markup_template {
                let script_dir = Path::new(&relative)
                    .parent()
                    .map(|parent| root.join(parent))
                    .unwrap_or_else(|| root.clone());
                let has_input_output = analysis.outputs.iter().any(|output| !output.is_empty())
                    && analysis.inputs.iter().any(|input| {
                        root.join(input).is_file() || script_dir.join(input).is_file()
                    });
                if has_input_output {
                    summary.input_output_scripts += 1;
                }

                scripts.push(ScriptEntry {
                    path: relative.clone(),
                    kind: "script".to_string(),
                    sha256: sha256.clone(),
                    inputs: analysis.inputs,
                    outputs: analysis.outputs,
                    script_refs: analysis.script_refs,
                    packages: analysis.packages,
                });
            } else {
                scripts.push(ScriptEntry {
                    path: relative.clone(),
                    kind: "smcl_template".to_string(),
                    sha256: sha256.clone(),
                    inputs: Vec::new(),
                    outputs: Vec::new(),
                    script_refs: Vec::new(),
                    packages: Vec::new(),
                });
            }
        }

        if extension == "dta" {
            let mut entry = DatasetEntry {
                path: relative.clone(),
                sha256: sha256.clone(),
                size: bytes.len() as u64,
                release: None,
                observations: None,
                dataset_label: None,
                variables: Vec::new(),
                error: None,
            };

            match inspect_dta(&pending_file.absolute) {
                Ok(info) => {
                    entry.release = Some(info.release);
                    entry.observations = Some(info.observations);
                    if !info.dataset_label.is_empty() {
                        entry.dataset_label = Some(info.dataset_label);
                    }
                    entry.variables = info.variables;
                }
                Err(error) => entry.error = Some(error),
            }

            datasets.push(entry);
        }
    }

    let manifest = Manifest {
        project: ProjectMeta {
            id: options.id.clone(),
            source: options
                .source
                .or_else(|| infer_source(options.repository.as_deref()))
                .unwrap_or_else(|| "local".to_string()),
            repository: options
                .repository
                .or_else(|| git_output(&root, &["remote", "get-url", "origin"]))
                .unwrap_or_else(|| root.display().to_string()),
            commit: options
                .commit
                .or_else(|| git_output(&root, &["rev-parse", "HEAD"]))
                .unwrap_or_else(|| "unknown".to_string()),
            license: options
                .license
                .or_else(|| detect_license(&root))
                .unwrap_or_else(|| "NOASSERTION".to_string()),
        },
        summary,
        files,
        datasets,
        scripts,
    };

    let manifest_path = project_dir.join("manifest.toml");
    let staging_manifest_path = staging_dir.join("manifest.toml");
    let serialized = toml::to_string_pretty(&manifest)
        .map_err(|err| format!("failed to serialize manifest: {err}"))?;
    fs::write(&staging_manifest_path, serialized)
        .map_err(|err| format!("{}: {err}", staging_manifest_path.display()))?;

    if project_dir.exists() {
        fs::remove_dir_all(&project_dir)
            .map_err(|err| format!("{}: {err}", project_dir.display()))?;
    }
    fs::rename(&staging_dir, &project_dir)
        .map_err(|err| format!("{}: {err}", project_dir.display()))?;
    guard.keep = true;

    println!("Imported {} into {}", manifest.project.id, project_dir.display());
    println!(
        "Files: {} ({} bytes), do-files: {}, dta-files: {}, markup templates: {}",
        manifest.summary.file_count,
        manifest.summary.total_bytes,
        manifest.summary.do_files,
        manifest.summary.dta_files,
        manifest.summary.markup_do_files
    );
    println!(
        "Executable scripts: {}, input->output scripts: {}",
        manifest.summary.executable_scripts, manifest.summary.input_output_scripts
    );
    println!("Manifest: {}", manifest_path.display());

    Ok(manifest_path)
}

fn collect_files(root: &Path, current: &Path, pending: &mut Vec<PendingFile>) -> Result<(), String> {
    let entries = fs::read_dir(current).map_err(|err| format!("{}: {err}", current.display()))?;
    for entry in entries {
        let entry = entry.map_err(|err| format!("{}: {err}", current.display()))?;
        let file_type = entry
            .file_type()
            .map_err(|err| format!("{}: {err}", entry.path().display()))?;
        if file_type.is_dir() {
            if entry.file_name() != ".git" {
                collect_files(root, &entry.path(), pending)?;
            }
            continue;
        }
        if !file_type.is_file() {
            continue;
        }
        let absolute = entry.path();
        let relative = absolute
            .strip_prefix(root)
            .map_err(|err| format!("{}: {err}", absolute.display()))?
            .to_path_buf();
        pending.push(PendingFile { relative, absolute });
    }
    Ok(())
}

fn path_to_slash(path: &Path) -> Result<String, String> {
    let mut parts = Vec::new();
    for component in path.components() {
        let part = component
            .as_os_str()
            .to_str()
            .ok_or_else(|| format!("non-UTF-8 path: {}", path.display()))?;
        parts.push(part);
    }
    Ok(parts.join("/"))
}

fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut output = String::with_capacity(digest.len() * 2);
    for byte in digest {
        use std::fmt::Write as _;
        let _ = write!(&mut output, "{byte:02x}");
    }
    output
}

fn git_output(root: &Path, args: &[&str]) -> Option<String> {
    let output = Command::new("git")
        .arg("-C")
        .arg(root)
        .args(args)
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    let value = String::from_utf8(output.stdout).ok()?;
    let value = value.trim();
    if value.is_empty() {
        None
    } else {
        Some(value.to_string())
    }
}

fn infer_source(repository: Option<&str>) -> Option<String> {
    let repository = repository?;
    if repository.contains("github.com") {
        Some("github".to_string())
    } else if repository.contains("zenodo.org") {
        Some("zenodo".to_string())
    } else if repository.contains("dataverse") {
        Some("dataverse".to_string())
    } else if repository.contains("openicpsr") {
        Some("openicpsr".to_string())
    } else {
        Some("git".to_string())
    }
}

fn detect_license(root: &Path) -> Option<String> {
    let candidates = [
        "LICENSE",
        "LICENSE.txt",
        "LICENSE.md",
        "COPYING",
        "COPYING.txt",
    ];
    for candidate in candidates {
        let path = root.join(candidate);
        if let Ok(text) = fs::read_to_string(&path) {
            let lower = text.to_ascii_lowercase();
            if lower.contains("mit license")
                || lower.contains("permission is hereby granted, free of charge")
            {
                return Some("MIT".to_string());
            }
            if lower.contains("attribution 4.0 international")
                || lower.contains("creative commons attribution 4.0")
            {
                return Some("CC-BY-4.0".to_string());
            }
            if lower.contains("european union public licence") {
                return Some("EUPL-1.2".to_string());
            }
            if lower.contains("apache license") {
                return Some("Apache-2.0".to_string());
            }
            if lower.contains("gnu general public license") {
                return Some("GPL".to_string());
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replace_import_can_read_from_the_projects_own_files_directory() {
        let base = std::env::temp_dir().join(format!(
            "stata-corpus-reimport-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let source = base.join("source");
        let corpus = base.join("corpus");
        fs::create_dir_all(source.join("sub")).unwrap();
        fs::write(source.join("sub/a.do"), "display 1\n").unwrap();

        import_project(ImportOptions {
            path: source,
            id: "proj".to_string(),
            corpus: corpus.clone(),
            source: None,
            repository: None,
            commit: None,
            license: None,
            replace: false,
        })
        .unwrap();

        let project_files = corpus.join("projects/proj/files");
        let manifest_path = import_project(ImportOptions {
            path: project_files.clone(),
            id: "proj".to_string(),
            corpus,
            source: None,
            repository: None,
            commit: None,
            license: None,
            replace: true,
        })
        .unwrap();
        let manifest = fs::read_to_string(&manifest_path).unwrap();
        assert!(manifest.contains("file_count = 1"), "{manifest}");
        assert_eq!(
            fs::read_to_string(project_files.join("sub/a.do")).unwrap(),
            "display 1\n"
        );
        fs::remove_dir_all(&base).unwrap();
    }

    #[test]
    fn detects_license_text() {
        let dir = std::env::temp_dir().join(format!(
            "stata-corpus-license-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("LICENSE"), "MIT License\n\nCopyright (c) 2026\n").unwrap();
        assert_eq!(detect_license(&dir), Some("MIT".to_string()));
        fs::remove_dir_all(&dir).unwrap();
    }
}
