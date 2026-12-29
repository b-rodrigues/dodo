//! Project configuration (`dodo-config.toml`) and `dodo init --project` scaffolding.

use std::fs;
use std::path::{Path, PathBuf};

use serde::Deserialize;

pub const CONFIG_FILE_NAME: &str = "dodo-config.toml";

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DodoConfig {
    #[serde(default)]
    pub project: ProjectSection,
    #[serde(default)]
    pub runtime: RuntimeSection,
    #[serde(default)]
    pub packages: PackagesSection,
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct ProjectSection {
    #[serde(default)]
    pub name: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub authors: Vec<String>,
    #[serde(default)]
    pub entrypoint: Option<String>,
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RuntimeSection {
    pub workdir: Option<String>,
    pub stata_version: Option<String>,
    pub ignore_cd: Option<bool>,
    pub username: Option<String>,
    pub quiet: Option<bool>,
    pub allow_gui_noop: Option<bool>,
    pub sandbox: Option<bool>,
    pub max_obs: Option<usize>,
    pub max_loop_iters: Option<usize>,
    pub timeout_secs: Option<u64>,
    pub log: Option<bool>,
    pub log_file: Option<String>,
    pub no_profile: Option<bool>,
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PackagesSection {
    #[serde(default)]
    pub adopath: Vec<String>,
    #[serde(default)]
    pub community: Vec<CommunityPackage>,
}

#[derive(Debug, Clone, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct CommunityPackage {
    pub name: String,
    #[serde(default = "default_package_source")]
    pub source: String,
    #[serde(default)]
    pub version: Option<String>,
    #[serde(default)]
    pub repo: Option<String>,
    #[serde(default)]
    pub path: Option<String>,
    #[serde(default = "default_true")]
    pub enabled: bool,
}

fn default_package_source() -> String {
    "ssc".to_string()
}

fn default_true() -> bool {
    true
}

impl DodoConfig {
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let content = fs::read_to_string(path)
            .map_err(|err| format!("failed to read {}: {err}", path.display()))?;
        toml::from_str(&content)
            .map_err(|err| format!("invalid {}: {err}", path.display()))
    }

    /// Walk upward from `start_dir` to find `dodo-config.toml`.
    pub fn discover(start_dir: &Path) -> Result<Option<(PathBuf, Self)>, String> {
        let mut dir = start_dir.to_path_buf();
        loop {
            let candidate = dir.join(CONFIG_FILE_NAME);
            if candidate.is_file() {
                let cfg = Self::from_file(&candidate)?;
                return Ok(Some((dir, cfg)));
            }
            if !dir.pop() {
                return Ok(None);
            }
        }
    }

    /// Resolve configured `adopath` directories and enabled local community packages relative to `project_root`.
    pub fn resolved_adopaths(&self, project_root: &Path) -> Vec<PathBuf> {
        let mut paths = Vec::new();
        for entry in &self.packages.adopath {
            let p = Path::new(entry);
            let full = if p.is_absolute() {
                p.to_path_buf()
            } else {
                project_root.join(p)
            };
            if !paths.contains(&full) {
                paths.push(full);
            }
        }
        for pkg in &self.packages.community {
            if !pkg.enabled {
                continue;
            }
            let full = if pkg.source.eq_ignore_ascii_case("local") {
                match pkg.path {
                    Some(ref local_path) if !local_path.trim().is_empty() => {
                        let p = Path::new(local_path);
                        if p.is_absolute() {
                            p.to_path_buf()
                        } else {
                            project_root.join(p)
                        }
                    }
                    _ => continue,
                }
            } else {
                project_root.join(".dodo").join("packages").join(&pkg.name)
            };
            if !paths.contains(&full) {
                paths.push(full);
            }
        }
        paths
    }
}

pub fn render_default_config(project_name: &str) -> String {
    format!(
        r#"# Dodo project configuration (https://github.com/b-rodrigues/dodo)
# CLI flags passed to `dodo run` override values set here.

[project]
name = "{project_name}"
description = ""
authors = []
entrypoint = "do/main.do"

[runtime]
workdir = "."
stata_version = "19"
ignore_cd = false
username = "dodo"
quiet = false
allow_gui_noop = false
sandbox = false
max_obs = 10000000
max_loop_iters = 1000000
log = false
# log_file = "output/session.log"
no_profile = false

[packages]
# Directories searched automatically for .ado files (relative to project root)
adopath = ["ado"]

# Community packages (SSC, GitHub, or local .ado directories)
# Example:
# [[packages.community]]
# name = "estout"
# source = "ssc"        # "ssc" | "github" | "local"
# version = ""          # optional version or git ref
# repo = ""             # e.g. "sergiocorreia/reghdfe" for source = "github"
# path = ""             # local directory for source = "local"
# enabled = true
"#
    )
}

pub fn scaffold_project(target_dir: &Path, name_override: Option<&str>, force: bool) -> Result<(), String> {
    let config_path = target_dir.join(CONFIG_FILE_NAME);
    if config_path.exists() && !force {
        return Err(format!(
            "{} already exists (pass --force to overwrite)",
            config_path.display()
        ));
    }

    fs::create_dir_all(target_dir)
        .map_err(|err| format!("failed to create {}: {err}", target_dir.display()))?;
    for sub in ["do", "data", "output", "ado"] {
        let sub_dir = target_dir.join(sub);
        fs::create_dir_all(&sub_dir)
            .map_err(|err| format!("failed to create {}: {err}", sub_dir.display()))?;
    }

    let project_name = name_override
        .map(str::to_string)
        .or_else(|| {
            target_dir
                .file_name()
                .and_then(|s| s.to_str())
                .map(str::to_string)
        })
        .unwrap_or_else(|| "dodo-project".to_string());

    fs::write(&config_path, render_default_config(&project_name))
        .map_err(|err| format!("failed to write {}: {err}", config_path.display()))?;

    let main_do = target_dir.join("do/main.do");
    if !main_do.exists() || force {
        let starter = format!(
            r#"* {project_name} - main analysis script
version 19
clear all
set more off

set obs 5
generate double x = _n
generate double y = 2 * x + 1
summarize x y
regress y x
save "output/results.dta", replace
"#
        );
        fs::write(&main_do, starter)
            .map_err(|err| format!("failed to write {}: {err}", main_do.display()))?;
    }

    for keep_dir in ["data", "output", "ado"] {
        let gitkeep = target_dir.join(keep_dir).join(".gitkeep");
        if !gitkeep.exists() {
            let _ = fs::write(&gitkeep, "");
        }
    }

    let gitignore = target_dir.join(".gitignore");
    if !gitignore.exists() {
        fs::write(&gitignore, "output/*.log\noutput/*.dta\n.dodo/\n.dodo-tmp/\n")
            .map_err(|err| format!("failed to write {}: {err}", gitignore.display()))?;
    }

    let readme = target_dir.join("README.md");
    if !readme.exists() {
        let content = format!(
            "# {project_name}\n\nA Dodo Stata project.\n\n## Run\n\n```sh\ndodo run\n```\n"
        );
        fs::write(&readme, content)
            .map_err(|err| format!("failed to write {}: {err}", readme.display()))?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_default_rendered_config_and_community_packages() {
        let rendered = render_default_config("demo_study");
        let parsed: DodoConfig = toml::from_str(&rendered).unwrap();
        assert_eq!(parsed.project.name, "demo_study");
        assert_eq!(parsed.project.entrypoint.as_deref(), Some("do/main.do"));
        assert_eq!(parsed.runtime.stata_version.as_deref(), Some("19"));
        assert_eq!(parsed.runtime.max_obs, Some(10_000_000));
        assert_eq!(parsed.packages.adopath, vec!["ado"]);
        assert!(parsed.packages.community.is_empty());

        let with_pkgs = r#"
[project]
name = "replication"
entrypoint = "do/master.do"

[runtime]
ignore_cd = true
allow_gui_noop = true
sandbox = true
username = "researcher"

[packages]
adopath = ["ado", "vendor/ado"]

[[packages.community]]
name = "estout"
source = "ssc"

[[packages.community]]
name = "reghdfe"
source = "github"
repo = "sergiocorreia/reghdfe"
version = "v6.12.3"

[[packages.community]]
name = "my_local_pkg"
source = "local"
path = "third_party/my_local_pkg"
"#;
        let cfg: DodoConfig = toml::from_str(with_pkgs).unwrap();
        assert_eq!(cfg.runtime.ignore_cd, Some(true));
        assert_eq!(cfg.runtime.sandbox, Some(true));
        assert_eq!(cfg.packages.community.len(), 3);
        assert_eq!(cfg.packages.community[0].name, "estout");
        assert_eq!(cfg.packages.community[1].repo.as_deref(), Some("sergiocorreia/reghdfe"));
        let paths = cfg.resolved_adopaths(Path::new("/proj"));
        assert_eq!(
            paths,
            vec![
                PathBuf::from("/proj/ado"),
                PathBuf::from("/proj/vendor/ado"),
                PathBuf::from("/proj/.dodo/packages/estout"),
                PathBuf::from("/proj/.dodo/packages/reghdfe"),
                PathBuf::from("/proj/third_party/my_local_pkg"),
            ]
        );
    }

    #[test]
    fn rejects_unknown_config_fields() {
        let bad = "[runtime]\nnot_a_real_option = true\n";
        let err = toml::from_str::<DodoConfig>(bad).unwrap_err();
        assert!(err.to_string().contains("unknown field"), "{err}");
    }
}
