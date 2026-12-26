//! Data-management utility commands:
//! - `[D] assertnested`
//! - `[D] changeeol`
//! - `[D] checksum` (exact POSIX 1003.2 CRC-32 matching Unix `cksum`)
//! - `[D] dir` / `ls`
//! - `[D] insobs`
//! - `[D] zipfile` / `unzipfile`
//! - `[D] shell` / `!`
//! - `[D] splitsample`

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipArchive, ZipWriter};

use super::*;

/// POSIX 1003.2 CRC-32 lookup table (MSB-first, polynomial 0x04C11DB7).
const fn build_posix_crc32_table() -> [u32; 256] {
    let mut table = [0u32; 256];
    let mut i = 0usize;
    while i < 256 {
        let mut crc = (i as u32) << 24;
        let mut bit = 0;
        while bit < 8 {
            if (crc & 0x8000_0000) != 0 {
                crc = (crc << 1) ^ 0x04C1_1DB7;
            } else {
                crc <<= 1;
            }
            bit += 1;
        }
        table[i] = crc;
        i += 1;
    }
    table
}

const POSIX_CRC32_TABLE: [u32; 256] = build_posix_crc32_table();

/// Compute the exact POSIX 1003.2 `cksum` CRC-32 (matching Stata `[D] checksum`).
pub(super) fn posix_cksum(bytes: &[u8]) -> u32 {
    let mut crc: u32 = 0;
    for &b in bytes {
        let idx = (((crc >> 24) as u8) ^ b) as usize;
        crc = (crc << 8) ^ POSIX_CRC32_TABLE[idx];
    }
    let mut len = bytes.len() as u64;
    while len != 0 {
        let b = (len & 0xff) as u8;
        let idx = (((crc >> 24) as u8) ^ b) as usize;
        crc = (crc << 8) ^ POSIX_CRC32_TABLE[idx];
        len >>= 8;
    }
    !crc
}

/// Simple glob matcher supporting `*` and `?` (case-sensitive on Unix).
pub(super) fn glob_match(pattern: &str, text: &str) -> bool {
    let p: Vec<char> = pattern.chars().collect();
    let t: Vec<char> = text.chars().collect();
    let (mut pi, mut ti) = (0usize, 0usize);
    let mut star_pi: Option<usize> = None;
    let mut star_ti = 0usize;
    while ti < t.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi] == t[ti]) {
            pi += 1;
            ti += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star_pi = Some(pi);
            pi += 1;
            star_ti = ti;
        } else if let Some(sp) = star_pi {
            pi = sp + 1;
            star_ti += 1;
            ti = star_ti;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' {
        pi += 1;
    }
    pi == p.len()
}

fn collect_glob_files(root: &Path, pattern: &str) -> Vec<(String, PathBuf)> {
    let norm = pattern.replace('\\', "/");
    let parts: Vec<&str> = norm.split('/').filter(|s| !s.is_empty()).collect();
    let mut out = Vec::new();
    if parts.is_empty() {
        return out;
    }
    fn walk(dir: &Path, rel_prefix: &str, parts: &[&str], out: &mut Vec<(String, PathBuf)>) {
        let Ok(entries) = fs::read_dir(dir) else {
            return;
        };
        let pat = parts[0];
        let is_last = parts.len() == 1;
        let mut names: Vec<(String, PathBuf, bool)> = entries
            .flatten()
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().to_string();
                let path = e.path();
                let is_dir = path.is_dir();
                Some((name, path, is_dir))
            })
            .collect();
        names.sort_by(|a, b| a.0.cmp(&b.0));
        for (name, path, is_dir) in names {
            if !glob_match(pat, &name) {
                continue;
            }
            let rel = if rel_prefix.is_empty() {
                name.clone()
            } else {
                format!("{rel_prefix}/{name}")
            };
            if is_last {
                if !is_dir {
                    out.push((rel, path));
                }
            } else if is_dir {
                walk(&path, &rel, &parts[1..], out);
            }
        }
    }
    walk(root, "", &parts, &mut out);
    out
}

impl Interpreter {
    /// `[D] assertnested varlist [if] [in] [, within(withinvars) missing]`
    pub(super) fn exec_assertnested(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut within_vars: Vec<String> = Vec::new();
        let mut include_missing = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["within"]) {
                within_vars.extend(split_names(&inner));
            } else if !low.is_empty() && "missing".starts_with(&low) {
                include_missing = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let cols = expand_varlist_columns(ds, varlist_str.trim())?;
        if cols.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        if within_vars.is_empty() && cols.len() < 2 {
            return Err(rc_err(
                102,
                "assertnested requires at least 2 variables or within()",
            ));
        }
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_groups: Vec<Vec<usize>> = if let Some(ref grp) = self.active_groups {
            grp.groups.clone()
        } else {
            vec![(0..ds.row_count()).collect()]
        };

        let check_pair = |parent_col: usize, child_col: usize| -> Result<(), String> {
            let parent_name = &ds.variables[parent_col].name;
            let child_name = &ds.variables[child_col].name;
            for group in &row_groups {
                let mut map: HashMap<String, String> = HashMap::new();
                for &r in group {
                    if !mask[r] {
                        continue;
                    }
                    let pc = &ds.rows[r][parent_col];
                    let cc = &ds.rows[r][child_col];
                    if !include_missing && (pc.is_missing() || cc.is_missing()) {
                        continue;
                    }
                    let ckey = format_cell_for_display(cc);
                    let pkey = format_cell_for_display(pc);
                    if let Some(prev) = map.get(&ckey) {
                        if prev != &pkey {
                            return Err(rc_err(
                                459,
                                format!("{child_name} not nested within {parent_name}"),
                            ));
                        }
                    } else {
                        map.insert(ckey, pkey);
                    }
                }
            }
            Ok(())
        };

        for w in 0..cols.len().saturating_sub(1) {
            check_pair(cols[w], cols[w + 1])?;
        }
        for wname in &within_vars {
            let wcol = ds.column_index(wname)?;
            for &ccol in &cols {
                check_pair(wcol, ccol)?;
            }
        }
        Ok(())
    }

    /// `[D] changeeol oldfile newfile, eol(windows|dos|unix|mac|classicmac) [force]`
    pub(super) fn exec_changeeol(&self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let args = split_quoted_tokens(main.trim());
        if args.len() != 2 {
            return Err(rc_err(
                198,
                "changeeol requires source and destination filenames",
            ));
        }
        let mut eol_bytes: Option<&'static [u8]> = None;
        let mut force = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["eol"]) {
                eol_bytes = Some(match inner.trim().to_ascii_lowercase().as_str() {
                    "windows" | "dos" => b"\r\n",
                    "unix" | "mac" => b"\n",
                    "classicmac" => b"\r",
                    other => {
                        return Err(rc_err(
                            198,
                            format!("changeeol: invalid eol({other}) specification"),
                        ));
                    }
                });
            } else if low == "force" {
                force = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let target_eol = eol_bytes.ok_or_else(|| rc_err(198, "option eol() required"))?;
        let src = self.resolve_path(&args[0])?;
        let dst = self.resolve_path(&args[1])?;
        if dst.exists() && !force && src == dst {
            return Err(rc_err(602, format!("file {} already exists", dst.display())));
        }
        let data = fs::read(&src)
            .map_err(|_| rc_err(601, format!("file {} not found", args[0])))?;
        let mut out = Vec::with_capacity(data.len() + 64);
        let mut i = 0usize;
        while i < data.len() {
            if data[i] == b'\r' {
                out.extend_from_slice(target_eol);
                if i + 1 < data.len() && data[i + 1] == b'\n' {
                    i += 2;
                } else {
                    i += 1;
                }
            } else if data[i] == b'\n' {
                out.extend_from_slice(target_eol);
                i += 1;
            } else {
                out.push(data[i]);
                i += 1;
            }
        }
        fs::write(&dst, &out)
            .map_err(|e| rc_err(603, format!("could not write {}: {e}", dst.display())))?;
        Ok(())
    }

    /// `[D] checksum filename [, save replace saving(filename2 [, replace])]`
    pub(super) fn exec_checksum(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let raw = strip_quotes(main.trim());
        if raw.is_empty() {
            return Err(rc_err(198, "checksum requires a filename"));
        }
        let mut do_save = false;
        let mut replace = false;
        let mut saving_path: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "save" {
                do_save = true;
            } else if low == "replace" {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, subopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if subopts.to_ascii_lowercase().contains("replace") {
                    replace = true;
                }
                do_save = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let path = self.resolve_path(raw)?;
        let bytes = fs::read(&path)
            .map_err(|_| rc_err(601, format!("file {raw} not found")))?;
        let size = bytes.len();
        let csum = posix_cksum(&bytes);
        if !quiet {
            println!("Checksum for {raw} = {csum}, size = {size}");
        }
        self.r_results.clear();
        self.r_results
            .insert("checksum".to_string(), Cell::Number(csum as f64));
        self.r_results
            .insert("filelen".to_string(), Cell::Number(size as f64));
        if do_save {
            let sum_rel = match saving_path {
                Some(p) => p,
                None => {
                    let p = Path::new(raw);
                    let stem = p.with_extension("sum");
                    stem.to_string_lossy().to_string()
                }
            };
            let sum_path = self.resolve_path(&sum_rel)?;
            if sum_path.exists() && !replace {
                return Err(rc_err(602, format!("file {sum_rel} already exists")));
            }
            fs::write(&sum_path, format!("1 {size} {csum}\n"))
                .map_err(|e| rc_err(603, format!("could not write {sum_rel}: {e}")))?;
            if !quiet {
                println!("file {sum_rel} saved");
            }
        }
        Ok(())
    }

    /// `[D] dir [pattern] [, wide]` / `ls`
    pub(super) fn exec_dir(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut wide = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "wide" || low == "w" {
                wide = true;
            }
        }
        let pat = strip_quotes(main.trim());
        let ok_pat = if pat.is_empty() { "*" } else { pat };
        let Ok(entries) = fs::read_dir(&self.cwd) else {
            return Err(rc_err(601, format!("cannot read directory {}", self.cwd.display())));
        };
        let mut matched: Vec<(String, u64, bool)> = entries
            .flatten()
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().to_string();
                if pat.is_empty() && name.starts_with('.') {
                    return None;
                }
                if !glob_match(ok_pat, &name) {
                    return None;
                }
                let meta = e.metadata().ok()?;
                Some((name, meta.len(), meta.is_dir()))
            })
            .collect();
        matched.sort_by(|a, b| a.0.to_ascii_lowercase().cmp(&b.0.to_ascii_lowercase()));
        if !quiet {
            if wide {
                let line: Vec<String> = matched
                    .iter()
                    .map(|(n, _, d)| if *d { format!("{n}/") } else { n.clone() })
                    .collect();
                println!("{}", line.join("  "));
            } else {
                for (name, size, is_dir) in &matched {
                    if *is_dir {
                        println!("  <dir>  {name}/");
                    } else {
                        println!("{size:>7}  {name}");
                    }
                }
            }
        }
        Ok(())
    }

    /// `[D] insobs # [, before(#)|after(#)]`
    pub(super) fn exec_insobs(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let n_str = main.trim();
        let add: usize = n_str
            .parse()
            .map_err(|_| rc_err(198, format!("insobs requires a positive integer, got '{n_str}'")))?;
        if add == 0 {
            return Err(rc_err(198, "insobs requires a positive integer"));
        }
        let mut before: Option<usize> = None;
        let mut after: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["before", "b"]) {
                before = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid before({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["after", "a"]) {
                after = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid after({inner})")))?,
                );
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if before.is_some() && after.is_some() {
            return Err(rc_err(198, "options before() and after() may not be combined"));
        }
        let ds = self.dataset.get_or_insert_with(|| Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: Vec::new(),
            rows: Vec::new(),
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        let cur_n = ds.rows.len();
        if cur_n + add > self.options.max_obs {
            return Err(format!(
                "insobs {add} exceeds observation limit ({})",
                self.options.max_obs
            ));
        }
        let blank_row: Vec<Cell> = ds
            .variables
            .iter()
            .map(|v| match v.storage_type {
                VariableType::FixedString(_) | VariableType::LongString => {
                    Cell::String(String::new())
                }
                _ => Cell::Missing,
            })
            .collect();
        let insert_idx = if let Some(b) = before {
            if b < 1 || b > cur_n.max(1) {
                return Err(rc_err(198, format!("observation {b} out of range")));
            }
            b - 1
        } else if let Some(a) = after {
            if a > cur_n {
                return Err(rc_err(198, format!("observation {a} out of range")));
            }
            a
        } else {
            cur_n
        };
        let new_rows: Vec<Vec<Cell>> = (0..add).map(|_| blank_row.clone()).collect();
        ds.rows.splice(insert_idx..insert_idx, new_rows);
        ds.sort_order.clear();
        self.data_changed = true;
        if !quiet {
            let word = if add == 1 { "observation" } else { "observations" };
            println!("({add} {word} added)");
        }
        Ok(())
    }

    /// `[D] zipfile pattern [...], saving(zipfilename [, replace])`
    pub(super) fn exec_zipfile(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let patterns = split_quoted_tokens(main.trim());
        if patterns.is_empty() {
            return Err(rc_err(198, "zipfile requires at least one file pattern"));
        }
        let mut saving_name: Option<String> = None;
        let mut replace = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["saving", "s"]) {
                let (fname, subopts) = split_comma(&inner);
                saving_name = Some(strip_quotes(fname.trim()).to_string());
                if subopts.to_ascii_lowercase().contains("replace") {
                    replace = true;
                }
            } else if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let mut zname = saving_name.ok_or_else(|| rc_err(198, "option saving() required"))?;
        if !zname.to_ascii_lowercase().ends_with(".zip") {
            zname.push_str(".zip");
        }
        let zip_path = self.resolve_path(&zname)?;
        if zip_path.exists() && !replace {
            return Err(rc_err(602, format!("file {zname} already exists")));
        }

        let mut files: Vec<(String, PathBuf)> = Vec::new();
        let mut seen = HashSet::new();
        for pat in &patterns {
            for (rel, full) in collect_glob_files(&self.cwd, pat) {
                if seen.insert(rel.clone()) {
                    files.push((rel, full));
                }
            }
        }

        let zfile = fs::File::create(&zip_path)
            .map_err(|e| rc_err(603, format!("could not create {zname}: {e}")))?;
        let mut zw = ZipWriter::new(zfile);
        let opts = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
        let mut archived = 0usize;
        for (rel, full) in &files {
            let data = fs::read(full)
                .map_err(|e| rc_err(601, format!("could not read {}: {e}", full.display())))?;
            zw.start_file(rel, opts)
                .map_err(|e| rc_err(603, format!("zip error on {rel}: {e}")))?;
            zw.write_all(&data)
                .map_err(|e| rc_err(603, format!("zip write error on {rel}: {e}")))?;
            archived += 1;
        }
        zw.finish()
            .map_err(|e| rc_err(603, format!("could not finalize {zname}: {e}")))?;
        let total = files.len();
        self.r_results.clear();
        self.r_results
            .insert("archived".to_string(), Cell::Number(archived as f64));
        self.r_results
            .insert("total".to_string(), Cell::Number(total as f64));
        if !quiet {
            println!("    successfully zipped {zname}");
            println!("    totals:  {archived} of {total} files archived");
        }
        Ok(())
    }

    /// `[D] unzipfile zipfilename [, replace]`
    pub(super) fn exec_unzipfile(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut zname = strip_quotes(main.trim()).to_string();
        if zname.is_empty() {
            return Err(rc_err(198, "unzipfile requires a zip filename"));
        }
        let mut replace = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if !zname.to_ascii_lowercase().ends_with(".zip") {
            let with_zip = self.resolve_path(&format!("{zname}.zip"))?;
            if with_zip.is_file() {
                zname.push_str(".zip");
            }
        }
        let zip_path = self.resolve_path(&zname)?;
        let zfile = fs::File::open(&zip_path)
            .map_err(|_| rc_err(601, format!("file {zname} not found")))?;
        let mut archive = ZipArchive::new(zfile)
            .map_err(|e| rc_err(610, format!("invalid zip archive {zname}: {e}")))?;
        let total = archive.len();
        let mut extracted = 0usize;
        for i in 0..total {
            let mut entry = archive
                .by_index(i)
                .map_err(|e| rc_err(610, format!("zip read error: {e}")))?;
            let Some(enclosed) = entry.enclosed_name().map(|p| p.to_path_buf()) else {
                continue;
            };
            let out_path = self.cwd.join(&enclosed);
            if entry.is_dir() {
                fs::create_dir_all(&out_path)
                    .map_err(|e| rc_err(603, format!("mkdir {}: {e}", out_path.display())))?;
                continue;
            }
            if out_path.exists() && !replace {
                return Err(rc_err(
                    602,
                    format!("file {} already exists", enclosed.display()),
                ));
            }
            if let Some(parent) = out_path.parent() {
                fs::create_dir_all(parent)
                    .map_err(|e| rc_err(603, format!("mkdir {}: {e}", parent.display())))?;
            }
            let mut buf = Vec::new();
            entry
                .read_to_end(&mut buf)
                .map_err(|e| rc_err(610, format!("zip read error: {e}")))?;
            fs::write(&out_path, &buf)
                .map_err(|e| rc_err(603, format!("write {}: {e}", out_path.display())))?;
            extracted += 1;
        }
        self.r_results.clear();
        self.r_results
            .insert("extracted".to_string(), Cell::Number(extracted as f64));
        self.r_results
            .insert("total".to_string(), Cell::Number(total as f64));
        if !quiet {
            println!("    successfully unzipped {zname} to current directory");
            println!("    totals:  {extracted} of {total} files extracted");
        }
        Ok(())
    }

    /// `[D] shell` / `!`: execute a system shell command (blocked under `--sandbox`).
    pub(super) fn exec_shell(&self, rest: &str, quiet: bool) -> Result<(), String> {
        if self.options.sandbox {
            return Err(rc_err(198, "shell is disabled in --sandbox mode"));
        }
        let cmd = rest.trim();
        if cmd.is_empty() {
            return Ok(());
        }
        let output = Command::new("sh")
            .arg("-c")
            .arg(cmd)
            .current_dir(&self.cwd)
            .output()
            .map_err(|e| rc_err(198, format!("shell execution failed: {e}")))?;
        if !quiet {
            let stdout = String::from_utf8_lossy(&output.stdout);
            if !stdout.is_empty() {
                print!("{stdout}");
                if !stdout.ends_with('\n') {
                    println!();
                }
            }
            let stderr = String::from_utf8_lossy(&output.stderr);
            if !stderr.is_empty() {
                eprint!("{stderr}");
                if !stderr.ends_with('\n') {
                    eprintln!();
                }
            }
        }
        if !output.status.success() {
            return Err(rc_err(
                output.status.code().unwrap_or(1),
                format!("shell command failed: {cmd}"),
            ));
        }
        Ok(())
    }

    /// `[D] splitsample [varlist] [if] [in], generate(newvar [, replace])
    ///     [nsplit(#) | split(numlist)] [cluster(var)] [balance(varlist)]
    ///     [rround] [rseed(#)] [show]`
    pub(super) fn exec_splitsample(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main.trim())?;

        let mut gen_var: Option<String> = None;
        let mut gen_replace = false;
        let mut nsplit: Option<usize> = None;
        let mut split_weights: Vec<f64> = Vec::new();
        let mut cluster_var: Option<String> = None;
        let mut balance_vars: Vec<String> = Vec::new();
        let mut rround = false;
        let mut rseed: Option<u64> = None;
        let mut show = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(
                &opt,
                &["generate", "generat", "genera", "gener", "gene", "gen", "g"],
            ) {
                let (nm, subopts) = split_comma(&inner);
                gen_var = Some(strip_quotes(nm.trim()).to_string());
                if subopts.to_ascii_lowercase().contains("replace") {
                    gen_replace = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["nsplit", "ns"]) {
                nsplit = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid nsplit({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["split", "s"]) {
                for tok in inner.split_whitespace() {
                    let v: f64 = tok
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid split() value '{tok}'")))?;
                    if v <= 0.0 {
                        return Err(rc_err(198, "split() values must be positive"));
                    }
                    split_weights.push(v);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["balance", "bal"]) {
                balance_vars.extend(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed"]) {
                rseed = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| rc_err(198, format!("invalid rseed({inner})")))?,
                );
            } else if low == "rround" {
                rround = true;
            } else if low == "show" {
                show = true;
            } else if low == "replace" {
                gen_replace = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let target_name = gen_var.ok_or_else(|| rc_err(198, "option generate() required"))?;
        let probs: Vec<f64> = if !split_weights.is_empty() {
            let total: f64 = split_weights.iter().sum();
            split_weights.iter().map(|w| w / total).collect()
        } else {
            let k = nsplit.unwrap_or(2);
            if k < 2 {
                return Err(rc_err(198, "nsplit() must be at least 2"));
            }
            vec![1.0 / (k as f64); k]
        };
        let k = probs.len();

        // Compute integer group sizes matching Stata's rounding rule (largest-remainder + optional rround).
        let allocate_counts = |n: usize, rng: &mut crate::rng::Mt64| -> Vec<usize> {
            let exact: Vec<f64> = probs.iter().map(|p| p * (n as f64)).collect();
            let mut counts: Vec<usize> = exact.iter().map(|x| x.floor() as usize).collect();
            let mut rem = n - counts.iter().sum::<usize>();
            if rem > 0 {
                let mut order: Vec<usize> = (0..k).collect();
                if rround {
                    for i in (1..order.len()).rev() {
                        let u = (rng.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                        let j = (u * ((i + 1) as f64)) as usize;
                        order.swap(i, j.min(i));
                    }
                    order.sort_by(|&a, &b| {
                        let fa = exact[a] - exact[a].floor();
                        let fb = exact[b] - exact[b].floor();
                        fb.total_cmp(&fa)
                    });
                } else {
                    order.sort_by(|&a, &b| {
                        let fa = exact[a] - exact[a].floor();
                        let fb = exact[b] - exact[b].floor();
                        fb.total_cmp(&fa).then_with(|| a.cmp(&b))
                    });
                }
                for idx in order.into_iter().take(rem) {
                    counts[idx] += 1;
                    rem -= 1;
                    if rem == 0 {
                        break;
                    }
                }
            }
            counts
        };

        let (assignments, show_lines) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let nrows = ds.row_count();
            let mut out = vec![Cell::Missing; nrows];
            let mut rng = match rseed {
                Some(s) => crate::rng::Mt64::new(s),
                None => self.rng_state.borrow().clone(),
            };
            let mut lines: Vec<String> = Vec::new();
            let mut missing_balance_note = false;

            let shuffle_and_assign = |items: &mut [usize],
                                      counts: &[usize],
                                      rng: &mut crate::rng::Mt64,
                                      map: &mut Vec<(usize, usize)>| {
                // Fisher-Yates shuffle
                for i in (1..items.len()).rev() {
                    let u = (rng.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                    let j = (u * ((i + 1) as f64)) as usize;
                    items.swap(i, j.min(i));
                }
                let mut pos = 0usize;
                for (grp_idx, &cnt) in counts.iter().enumerate() {
                    let val = grp_idx + 1;
                    for &item in &items[pos..pos + cnt] {
                        map.push((item, val));
                    }
                    pos += cnt;
                }
            };

            if let Some(ref cvar) = cluster_var {
                let ccol = ds.column_index(cvar)?;
                let mut cmap: BTreeMap<String, Vec<usize>> = BTreeMap::new();
                for r in 0..nrows {
                    if !mask[r] || ds.rows[r][ccol].is_missing() {
                        continue;
                    }
                    let key = format_cell_for_display(&ds.rows[r][ccol]);
                    cmap.entry(key).or_default().push(r);
                }
                let keys: Vec<String> = cmap.keys().cloned().collect();
                let mut idxs: Vec<usize> = (0..keys.len()).collect();
                let counts = allocate_counts(keys.len(), &mut rng);
                let mut pairs = Vec::with_capacity(keys.len());
                shuffle_and_assign(&mut idxs, &counts, &mut rng, &mut pairs);
                let mut cluster_counts = vec![0usize; k];
                for (ki, val) in pairs {
                    cluster_counts[val - 1] += 1;
                    if let Some(rows) = cmap.get(&keys[ki]) {
                        for &r in rows {
                            out[r] = Cell::Number(val as f64);
                        }
                    }
                }
                if show {
                    let total = keys.len();
                    lines.push(format!("{target_name:>12} |      Freq.     Percent        Cum."));
                    lines.push("-------------+-----------------------------------".to_string());
                    let mut cum = 0usize;
                    for (g, &c) in cluster_counts.iter().enumerate() {
                        cum += c;
                        let pct = 100.0 * (c as f64) / (total.max(1) as f64);
                        let cpct = 100.0 * (cum as f64) / (total.max(1) as f64);
                        lines.push(format!("{:>12} | {c:>10}  {pct:>10.2}  {cpct:>10.2}", g + 1));
                    }
                    lines.push("-------------+-----------------------------------".to_string());
                    lines.push(format!("{:>12} | {total:>10}      100.00", "Total"));
                    lines.push("Total is number of clusters.".to_string());
                }
            } else if !balance_vars.is_empty() {
                let bcols: Vec<usize> = balance_vars
                    .iter()
                    .map(|v| ds.column_index(v))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut bmap: BTreeMap<Vec<String>, Vec<usize>> = BTreeMap::new();
                for r in 0..nrows {
                    if !mask[r] {
                        continue;
                    }
                    if bcols.iter().any(|&c| ds.rows[r][c].is_missing()) {
                        continue;
                    }
                    let key: Vec<String> = bcols
                        .iter()
                        .map(|&c| format_cell_for_display(&ds.rows[r][c]))
                        .collect();
                    bmap.entry(key).or_default().push(r);
                }
                let mut header = balance_vars
                    .iter()
                    .map(|v| format!("{v:>10}"))
                    .collect::<Vec<_>>()
                    .join(" ");
                for g in 1..=k {
                    header.push_str(&format!(" {:>9}", format!("{target_name} {g}")));
                }
                header.push_str(&format!(" {:>8}", "Total"));
                lines.push(header);
                for (key, mut rows) in bmap {
                    let counts = allocate_counts(rows.len(), &mut rng);
                    if counts.iter().any(|&c| c == 0) {
                        missing_balance_note = true;
                    }
                    let mut pairs = Vec::with_capacity(rows.len());
                    let n_rows = rows.len();
                    shuffle_and_assign(&mut rows, &counts, &mut rng, &mut pairs);
                    for (r, val) in pairs {
                        out[r] = Cell::Number(val as f64);
                    }
                    if show {
                        let mut line = key
                            .iter()
                            .map(|v| format!("{v:>10}"))
                            .collect::<Vec<_>>()
                            .join(" ");
                        for &c in &counts {
                            line.push_str(&format!(" {c:>9}"));
                        }
                        line.push_str(&format!(" {n_rows:>8}"));
                        lines.push(line);
                    }
                }
                if missing_balance_note && show {
                    lines.insert(
                        0,
                        "note: some groups defined by balance() do not contain every sample value."
                            .to_string(),
                    );
                }
            } else {
                let mut rows: Vec<usize> = (0..nrows).filter(|&r| mask[r]).collect();
                let total = rows.len();
                let counts = allocate_counts(total, &mut rng);
                let mut pairs = Vec::with_capacity(total);
                shuffle_and_assign(&mut rows, &counts, &mut rng, &mut pairs);
                for (r, val) in pairs {
                    out[r] = Cell::Number(val as f64);
                }
                if show {
                    lines.push(format!("{target_name:>12} |      Freq.     Percent        Cum."));
                    lines.push("-------------+-----------------------------------".to_string());
                    let mut cum = 0usize;
                    for (g, &c) in counts.iter().enumerate() {
                        cum += c;
                        let pct = 100.0 * (c as f64) / (total.max(1) as f64);
                        let cpct = 100.0 * (cum as f64) / (total.max(1) as f64);
                        lines.push(format!("{:>12} | {c:>10}  {pct:>10.2}  {cpct:>10.2}", g + 1));
                    }
                    lines.push("-------------+-----------------------------------".to_string());
                    lines.push(format!("{:>12} | {total:>10}      100.00", "Total"));
                }
            }

            if rseed.is_none() {
                *self.rng_state.borrow_mut() = rng;
            }
            (out, lines)
        };

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        if let Some(col) = ds.variable_index(&target_name) {
            if !gen_replace {
                return Err(rc_err(
                    110,
                    format!("variable {target_name} already defined"),
                ));
            }
            for (r, val) in assignments.into_iter().enumerate() {
                ds.rows[r][col] = val;
            }
        } else {
            ds.add_variable(target_name, VariableType::Byte, assignments)?;
        }
        self.data_changed = true;
        if show && !quiet {
            for line in show_lines {
                println!("{line}");
            }
        }
        Ok(())
    }
}
