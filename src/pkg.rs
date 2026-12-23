//! Declarative community package management (`dodo pkg list` / `dodo pkg sync`).

use std::fs;
use std::path::{Component, Path, PathBuf};
use std::process::Command;

use crate::config::{CommunityPackage, DodoConfig};

pub const SSC_BASE_URL: &str = "http://fmwww.bc.edu/repec/bocode";

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PackageStatus {
    pub name: String,
    pub source: String,
    pub enabled: bool,
    pub install_dir: PathBuf,
    pub installed: bool,
}

/// Return the directory where a community package lives (or will be synced to).
pub fn package_install_dir(project_root: &Path, pkg: &CommunityPackage) -> PathBuf {
    if pkg.source.eq_ignore_ascii_case("local") {
        if let Some(ref local_path) = pkg.path {
            let p = Path::new(local_path);
            return if p.is_absolute() {
                p.to_path_buf()
            } else {
                project_root.join(p)
            };
        }
    }
    project_root.join(".dodo").join("packages").join(&pkg.name)
}

/// Check whether a community package is currently available on disk.
pub fn is_package_installed(project_root: &Path, pkg: &CommunityPackage) -> bool {
    let dir = package_install_dir(project_root, pkg);
    if !dir.is_dir() {
        return false;
    }
    if pkg.source.eq_ignore_ascii_case("local") {
        return true;
    }
    dir.join(".synced").is_file() || has_ado_file(&dir)
}

fn has_ado_file(dir: &Path) -> bool {
    let Ok(entries) = fs::read_dir(dir) else {
        return false;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_file() {
            if path.extension().and_then(|e| e.to_str()) == Some("ado") {
                return true;
            }
        } else if path.is_dir() && has_ado_file(&path) {
            return true;
        }
    }
    false
}

/// Summarize all declared community packages in `dodo-config.toml`.
pub fn list_packages(project_root: &Path, cfg: &DodoConfig) -> Vec<PackageStatus> {
    cfg.packages
        .community
        .iter()
        .map(|pkg| PackageStatus {
            name: pkg.name.clone(),
            source: pkg.source.clone(),
            enabled: pkg.enabled,
            install_dir: package_install_dir(project_root, pkg),
            installed: is_package_installed(project_root, pkg),
        })
        .collect()
}

/// An entry from an SSC `.pkg` manifest: `(download_url, local_relpath)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SscPkgEntry {
    pub url_relpath: String,
    pub local_relpath: String,
}

/// Parse a Stata `.pkg` manifest and return safe `(url_relpath, local_relpath)` entries from `f`/`F` lines.
///
/// SSC `.pkg` files live under `bocode/<first_letter>/<pkg>.pkg` and legitimately
/// reference sibling single-letter folders with a single leading `../` (for example
/// `f ../_/_eststo.ado` for `bocode/_/_eststo.ado`). Anything escaping above
/// `bocode/` or using an absolute path is rejected.
pub fn parse_ssc_pkg_manifest(pkg_name: &str, manifest: &str) -> Result<Vec<SscPkgEntry>, String> {
    let first = pkg_name
        .chars()
        .next()
        .ok_or_else(|| "package name cannot be empty".to_string())?
        .to_ascii_lowercase();
    let mut files: Vec<SscPkgEntry> = Vec::new();
    for raw_line in manifest.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(tag) = parts.next() else {
            continue;
        };
        if !tag.eq_ignore_ascii_case("f") {
            continue;
        }
        let Some(rel) = parts.next() else {
            continue;
        };
        let entry = normalize_ssc_relpath(first, rel)?;
        if !files.iter().any(|existing| existing.local_relpath == entry.local_relpath) {
            files.push(entry);
        }
    }
    Ok(files)
}

fn normalize_ssc_relpath(pkg_first_letter: char, rel: &str) -> Result<SscPkgEntry, String> {
    let p = Path::new(rel);
    if p.is_absolute() {
        return Err(format!("unsafe absolute path in package manifest: {rel}"));
    }
    // Resolve relative to virtual `bocode/<pkg_first_letter>/` (depth = 1).
    let mut stack: Vec<String> = vec![pkg_first_letter.to_string()];
    for comp in p.components() {
        match comp {
            Component::CurDir => {}
            Component::Normal(seg) => {
                let s = seg
                    .to_str()
                    .ok_or_else(|| format!("non-UTF8 path in package manifest: {rel}"))?;
                stack.push(s.to_string());
            }
            Component::ParentDir => {
                if stack.is_empty() {
                    return Err(format!("unsafe path traversal in package manifest: {rel}"));
                }
                stack.pop();
            }
            Component::RootDir | Component::Prefix(_) => {
                return Err(format!("unsafe path in package manifest: {rel}"));
            }
        }
    }
    if stack.is_empty() {
        return Err(format!("empty resolved path in package manifest: {rel}"));
    }
    let joined = stack.join("/");
    Ok(SscPkgEntry {
        url_relpath: joined.clone(),
        local_relpath: joined,
    })
}

/// Build the download URL for a normalized SSC relative path.
pub fn ssc_file_url(url_relpath: &str) -> String {
    format!("{SSC_BASE_URL}/{url_relpath}")
}

/// Build the `.pkg` manifest URL for an SSC package.
pub fn ssc_manifest_url(pkg_name: &str) -> Result<String, String> {
    let lower = pkg_name.to_ascii_lowercase();
    let first = lower
        .chars()
        .next()
        .ok_or_else(|| "package name cannot be empty".to_string())?;
    Ok(format!("{SSC_BASE_URL}/{first}/{lower}.pkg"))
}

fn curl_download_text(url: &str) -> Result<String, String> {
    let output = Command::new("curl")
        .args(["-fsSL", url])
        .output()
        .map_err(|err| format!("failed to run curl for {url}: {err}"))?;
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        return Err(format!(
            "curl failed for {url} (exit {:?}): {}",
            output.status.code(),
            stderr.trim()
        ));
    }
    Ok(String::from_utf8_lossy(&output.stdout).into_owned())
}

fn curl_download_file(url: &str, dest: &Path) -> Result<(), String> {
    if let Some(parent) = dest.parent() {
        fs::create_dir_all(parent)
            .map_err(|err| format!("failed to create {}: {err}", parent.display()))?;
    }
    let output = Command::new("curl")
        .args(["-fsSL", "-o"])
        .arg(dest)
        .arg(url)
        .output()
        .map_err(|err| format!("failed to run curl for {url}: {err}"))?;
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        return Err(format!(
            "curl failed for {url} (exit {:?}): {}",
            output.status.code(),
            stderr.trim()
        ));
    }
    Ok(())
}

/// Sync all enabled `[[packages.community]]` entries declared in `dodo-config.toml`.
pub fn sync_packages(
    project_root: &Path,
    cfg: &DodoConfig,
    force: bool,
) -> Result<Vec<String>, String> {
    let mut messages = Vec::new();
    for pkg in &cfg.packages.community {
        if !pkg.enabled {
            messages.push(format!("skip   {} (disabled)", pkg.name));
            continue;
        }
        let source = pkg.source.to_ascii_lowercase();
        match source.as_str() {
            "local" => {
                let Some(ref local_path) = pkg.path else {
                    return Err(format!(
                        "community package '{}' has source = \"local\" but no `path` configured",
                        pkg.name
                    ));
                };
                if local_path.trim().is_empty() {
                    return Err(format!(
                        "community package '{}' has source = \"local\" but `path` is empty",
                        pkg.name
                    ));
                }
                let dir = package_install_dir(project_root, pkg);
                if !dir.is_dir() {
                    return Err(format!(
                        "local community package '{}' directory not found: {}",
                        pkg.name,
                        dir.display()
                    ));
                }
                messages.push(format!("ok     {} (local: {})", pkg.name, dir.display()));
            }
            "ssc" => {
                let target_dir = package_install_dir(project_root, pkg);
                let marker = target_dir.join(".synced");
                if marker.is_file() && !force {
                    messages.push(format!(
                        "cached {} (ssc: {})",
                        pkg.name,
                        target_dir.display()
                    ));
                    continue;
                }
                let manifest_url = ssc_manifest_url(&pkg.name)?;
                let manifest = curl_download_text(&manifest_url)?;
                let files = parse_ssc_pkg_manifest(&pkg.name, &manifest)?;
                if files.is_empty() {
                    return Err(format!(
                        "SSC manifest for '{}' contained no downloadable files ({manifest_url})",
                        pkg.name
                    ));
                }
                fs::create_dir_all(&target_dir).map_err(|err| {
                    format!("failed to create {}: {err}", target_dir.display())
                })?;
                for entry in &files {
                    let file_url = ssc_file_url(&entry.url_relpath);
                    let dest = target_dir.join(&entry.local_relpath);
                    curl_download_file(&file_url, &dest)?;
                }
                fs::write(&marker, format!("source=ssc\nfiles={}\n", files.len()))
                    .map_err(|err| format!("failed to write {}: {err}", marker.display()))?;
                messages.push(format!(
                    "synced {} (ssc: {} files -> {})",
                    pkg.name,
                    files.len(),
                    target_dir.display()
                ));
            }
            "github" => {
                let repo = pkg
                    .repo
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| {
                        format!(
                            "community package '{}' has source = \"github\" but no `repo` (owner/name) configured",
                            pkg.name
                        )
                    })?;
                let target_dir = package_install_dir(project_root, pkg);
                let marker = target_dir.join(".synced");
                if marker.is_file() && !force {
                    messages.push(format!(
                        "cached {} (github: {})",
                        pkg.name,
                        target_dir.display()
                    ));
                    continue;
                }
                let git_ref = pkg
                    .version
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .unwrap_or("HEAD");
                let archive_url = format!("https://github.com/{repo}/archive/{git_ref}.tar.gz");
                fs::create_dir_all(&target_dir).map_err(|err| {
                    format!("failed to create {}: {err}", target_dir.display())
                })?;
                let tmp_tar = target_dir.join(".archive.tar.gz");
                curl_download_file(&archive_url, &tmp_tar)?;
                let tar_out = Command::new("tar")
                    .args(["-xzf"])
                    .arg(&tmp_tar)
                    .args(["--strip-components=1", "-C"])
                    .arg(&target_dir)
                    .output()
                    .map_err(|err| format!("failed to run tar for {}: {err}", pkg.name))?;
                let _ = fs::remove_file(&tmp_tar);
                if !tar_out.status.success() {
                    let stderr = String::from_utf8_lossy(&tar_out.stderr);
                    return Err(format!(
                        "tar extraction failed for '{}': {}",
                        pkg.name,
                        stderr.trim()
                    ));
                }
                fs::write(&marker, format!("source=github\nrepo={repo}\nref={git_ref}\n"))
                    .map_err(|err| format!("failed to write {}: {err}", marker.display()))?;
                messages.push(format!(
                    "synced {} (github: {repo}@{git_ref} -> {})",
                    pkg.name,
                    target_dir.display()
                ));
            }
            other => {
                return Err(format!(
                    "unsupported package source '{}' for '{}' (expected ssc, github, or local)",
                    other, pkg.name
                ));
            }
        }
    }
    Ok(messages)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_ssc_pkg_manifest_and_rejects_traversal() {
        let manifest = r#"
v 3
d ESTOUT: module to make regression tables
d Author: Ben Jann
f esttab.ado
f esttab.hlp
F ../_/_eststo.ado
f esttab.ado
* comment line
"#;
        let files = parse_ssc_pkg_manifest("estout", manifest).unwrap();
        let rels: Vec<&str> = files.iter().map(|e| e.local_relpath.as_str()).collect();
        assert_eq!(rels, vec!["e/esttab.ado", "e/esttab.hlp", "_/_eststo.ado"]);

        assert_eq!(
            ssc_manifest_url("estout").unwrap(),
            "http://fmwww.bc.edu/repec/bocode/e/estout.pkg"
        );
        assert_eq!(
            ssc_file_url("e/esttab.ado"),
            "http://fmwww.bc.edu/repec/bocode/e/esttab.ado"
        );
        assert_eq!(
            ssc_file_url("_/_eststo.ado"),
            "http://fmwww.bc.edu/repec/bocode/_/_eststo.ado"
        );

        let bad = "f ../../etc/passwd\n";
        assert!(parse_ssc_pkg_manifest("estout", bad).is_err());
        let bad_abs = "f /etc/passwd\n";
        assert!(parse_ssc_pkg_manifest("estout", bad_abs).is_err());
    }
}
