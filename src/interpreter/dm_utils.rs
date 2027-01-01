//! Data-management utility commands:
//! - `[D] assertnested`
//! - `[D] changeeol`
//! - `[D] checksum` (exact POSIX 1003.2 CRC-32 matching Unix `cksum`)
//! - `[D] dir` / `ls`
//! - `[D] insobs`
//! - `[D] zipfile` / `unzipfile`
//! - `[D] shell` / `!`
//! - `[D] splitsample`

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipArchive, ZipWriter};

use super::*;
use crate::output::{print, println};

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
    if parts.is_empty() || parts.contains(&"..") {
        return out;
    }
    let Ok(root_canon) = fs::canonicalize(root) else {
        return out;
    };
    fn walk(
        dir: &Path,
        root_canon: &Path,
        rel_prefix: &str,
        parts: &[&str],
        out: &mut Vec<(String, PathBuf)>,
    ) {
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
                // Refuse to follow symbolic links during ZIP glob traversal.
                let meta = fs::symlink_metadata(&path).ok()?;
                if meta.file_type().is_symlink() {
                    return None;
                }
                let is_dir = meta.is_dir();
                Some((name, path, is_dir))
            })
            .collect();
        names.sort_by(|a, b| a.0.cmp(&b.0));
        for (name, path, is_dir) in names {
            if !glob_match(pat, &name) {
                continue;
            }
            let Ok(canon) = fs::canonicalize(&path) else {
                continue;
            };
            if !canon.starts_with(root_canon) {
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
                walk(&path, root_canon, &rel, &parts[1..], out);
            }
        }
    }
    walk(root, &root_canon, "", &parts, &mut out);
    out
}

fn validate_safe_zip_target(root: &Path, enclosed: &Path) -> Result<PathBuf, String> {
    let root_canon = fs::canonicalize(root)
        .map_err(|e| rc_err(603, format!("invalid working directory {}: {e}", root.display())))?;
    let mut cur = root.to_path_buf();
    for comp in enclosed.components() {
        cur.push(comp);
        if let Ok(meta) = fs::symlink_metadata(&cur) {
            if meta.file_type().is_symlink() {
                return Err(rc_err(
                    603,
                    format!("refusing to extract through symlink: {}", enclosed.display()),
                ));
            }
            if let Ok(canon) = fs::canonicalize(&cur) {
                if !canon.starts_with(&root_canon) {
                    return Err(rc_err(
                        603,
                        format!("refusing to extract outside working directory: {}", enclosed.display()),
                    ));
                }
            }
        }
    }
    Ok(cur)
}

fn quantile_altdef(sorted_x: &[f64], q: f64) -> f64 {
    let n = sorted_x.len();
    if n == 0 {
        return f64::NAN;
    }
    let h = ((n + 1) as f64) * q;
    if h <= 1.0 {
        sorted_x[0]
    } else if h >= n as f64 {
        sorted_x[n - 1]
    } else {
        let lo = h.floor() as usize; // 1-indexed
        let frac = h - (lo as f64);
        sorted_x[lo - 1] + frac * (sorted_x[lo] - sorted_x[lo - 1])
    }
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
                let mut map: HashMap<KeyVal, KeyVal> = HashMap::new();
                for &r in group {
                    if !mask[r] {
                        continue;
                    }
                    let pc = &ds.rows[r][parent_col];
                    let cc = &ds.rows[r][child_col];
                    if !include_missing && (pc.is_missing() || cc.is_missing()) {
                        continue;
                    }
                    let ckey = KeyVal::from_cell(cc);
                    let pkey = KeyVal::from_cell(pc);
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
        if dst.exists() && !force {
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
        let (dir_path, file_pat) = if let Some((dir_part, base_pat)) = pat.rsplit_once('/') {
            let dir_str = if dir_part.is_empty() { "/" } else { dir_part };
            (self.resolve_path(dir_str)?, base_pat)
        } else {
            (self.cwd.clone(), pat)
        };
        let ok_pat = if file_pat.is_empty() { "*" } else { file_pat };
        let Ok(entries) = fs::read_dir(&dir_path) else {
            return Err(rc_err(601, format!("cannot read directory {}", dir_path.display())));
        };
        let mut matched: Vec<(String, u64, bool)> = entries
            .flatten()
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().to_string();
                if file_pat.is_empty() && name.starts_with('.') {
                    return None;
                }
                if !glob_match(ok_pat, &name) {
                    return None;
                }
                let meta = e.metadata().ok()?;
                Some((name, meta.len(), meta.is_dir()))
            })
            .collect();
        matched.sort_by_key(|a| a.0.to_ascii_lowercase());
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
        let new_n = cur_n.checked_add(add).ok_or_else(|| {
            rc_err(
                901,
                format!(
                    "insobs {add} exceeds observation limit ({})",
                    self.options.max_obs
                ),
            )
        })?;
        if new_n > self.options.max_obs {
            return Err(rc_err(
                901,
                format!(
                    "insobs {add} exceeds observation limit ({})",
                    self.options.max_obs
                ),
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
            if b < 1 || b > cur_n {
                return Err(rc_err(198, format!("observation {b} out of range")));
            }
            b - 1
        } else if let Some(a) = after {
            if a < 1 || a > cur_n {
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

        let zip_canon = fs::canonicalize(&zip_path).ok();
        let mut files: Vec<(String, PathBuf)> = Vec::new();
        let mut seen = HashSet::new();
        for pat in &patterns {
            for (rel, full) in collect_glob_files(&self.cwd, pat) {
                if full == zip_path {
                    continue;
                }
                if let (Some(ref zc), Ok(fc)) = (&zip_canon, fs::canonicalize(&full)) {
                    if &fc == zc {
                        continue;
                    }
                }
                if seen.insert(rel.clone()) {
                    files.push((rel, full));
                }
            }
        }

        // Stream input files into a temporary archive before replacing the destination,
        // so failures never truncate an existing archive and large files are not buffered in RAM.
        let tmp_zip = {
            let parent = zip_path.parent().unwrap_or(&self.cwd);
            let stamp = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0);
            let mut candidate = None;
            for attempt in 0..1000u32 {
                let p = parent.join(format!(".dodo_zip_{}_{}_{attempt}.tmp", std::process::id(), stamp));
                if !p.exists() {
                    candidate = Some(p);
                    break;
                }
            }
            candidate.ok_or_else(|| rc_err(603, "could not create temporary zip archive"))?
        };
        let zfile = fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&tmp_zip)
            .map_err(|e| rc_err(603, format!("could not create {zname}: {e}")))?;
        let mut zw = ZipWriter::new(zfile);
        let opts = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
        let mut archived = 0usize;
        let write_res: Result<(), String> = (|| {
            for (rel, full) in &files {
                let mut src = fs::File::open(full)
                    .map_err(|e| rc_err(601, format!("could not read {}: {e}", full.display())))?;
                zw.start_file(rel, opts)
                    .map_err(|e| rc_err(603, format!("zip error on {rel}: {e}")))?;
                std::io::copy(&mut src, &mut zw)
                    .map_err(|e| rc_err(603, format!("zip write error on {rel}: {e}")))?;
                archived += 1;
            }
            zw.finish()
                .map_err(|e| rc_err(603, format!("could not finalize {zname}: {e}")))?;
            Ok(())
        })();
        if let Err(e) = write_res {
            let _ = fs::remove_file(&tmp_zip);
            return Err(e);
        }
        if let Err(e) = fs::rename(&tmp_zip, &zip_path) {
            let _ = fs::remove_file(&tmp_zip);
            return Err(rc_err(603, format!("could not finalize {zname}: {e}")));
        }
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
        const MAX_ZIP_ENTRY_BYTES: u64 = 256 * 1024 * 1024;
        const MAX_ZIP_TOTAL_BYTES: u64 = 1024 * 1024 * 1024;
        let total = archive.len();
        let mut extracted = 0usize;
        let mut total_written: u64 = 0;
        for i in 0..total {
            let mut entry = archive
                .by_index(i)
                .map_err(|e| rc_err(610, format!("zip read error: {e}")))?;
            let Some(enclosed) = entry.enclosed_name().map(|p| p.to_path_buf()) else {
                continue;
            };
            let out_path = validate_safe_zip_target(&self.cwd, &enclosed)?;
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
            let remaining = MAX_ZIP_TOTAL_BYTES.saturating_sub(total_written);
            let entry_limit = remaining.min(MAX_ZIP_ENTRY_BYTES);
            if entry.size() > entry_limit {
                return Err(rc_err(
                    610,
                    format!(
                        "zip entry {} exceeds extraction size limit",
                        enclosed.display()
                    ),
                ));
            }
            if let Some(parent) = out_path.parent() {
                fs::create_dir_all(parent)
                    .map_err(|e| rc_err(603, format!("mkdir {}: {e}", parent.display())))?;
            }
            // Extract to a unique temp file in the destination directory and rename on success
            // so a corrupt entry or size-limit error never truncates or deletes an existing file.
            let parent_dir = out_path.parent().unwrap_or(&self.cwd);
            let stamp = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0);
            let mut tmp_path = None;
            for attempt in 0..1000u32 {
                let p = parent_dir.join(format!(
                    ".dodo_unzip_{}_{}_{attempt}.tmp",
                    std::process::id(),
                    stamp
                ));
                if fs::symlink_metadata(&p).is_err() {
                    tmp_path = Some(p);
                    break;
                }
            }
            let tmp_path = tmp_path
                .ok_or_else(|| rc_err(603, "could not create temporary extraction file"))?;
            let mut out_file = fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&tmp_path)
                .map_err(|e| rc_err(603, format!("write {}: {e}", out_path.display())))?;
            let mut limited = std::io::Read::take(&mut entry, entry_limit.saturating_add(1));
            let copied = match std::io::copy(&mut limited, &mut out_file) {
                Ok(n) => n,
                Err(e) => {
                    drop(out_file);
                    let _ = fs::remove_file(&tmp_path);
                    return Err(rc_err(610, format!("zip read error: {e}")));
                }
            };
            drop(out_file);
            if copied > entry_limit {
                let _ = fs::remove_file(&tmp_path);
                return Err(rc_err(
                    610,
                    format!(
                        "zip entry {} exceeds extraction size limit",
                        enclosed.display()
                    ),
                ));
            }
            if let Ok(meta) = fs::symlink_metadata(&out_path) {
                if meta.file_type().is_symlink() {
                    let _ = fs::remove_file(&tmp_path);
                    return Err(rc_err(
                        603,
                        format!("refusing to extract through symlink: {}", enclosed.display()),
                    ));
                }
            }
            if let Err(e) = fs::rename(&tmp_path, &out_path) {
                let _ = fs::remove_file(&tmp_path);
                return Err(rc_err(603, format!("write {}: {e}", out_path.display())));
            }
            total_written = total_written.saturating_add(copied);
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
        let (varlist_str, qualifiers) = split_qualifiers(main.trim())?;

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
                    if !v.is_finite() || v <= 0.0 {
                        return Err(rc_err(198, "split() values must be finite and positive"));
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
        const MAX_SPLITSAMPLE_GROUPS: usize = 10_000;
        let probs: Vec<f64> = if !split_weights.is_empty() {
            if split_weights.len() > MAX_SPLITSAMPLE_GROUPS {
                return Err(rc_err(
                    198,
                    format!("split() exceeds maximum of {MAX_SPLITSAMPLE_GROUPS} groups"),
                ));
            }
            let total: f64 = split_weights.iter().sum();
            if !total.is_finite() || total <= 0.0 {
                return Err(rc_err(198, "split() total weight must be finite and positive"));
            }
            split_weights.iter().map(|w| w / total).collect()
        } else {
            let k = nsplit.unwrap_or(2);
            if k < 2 {
                return Err(rc_err(198, "nsplit() must be at least 2"));
            }
            if k > MAX_SPLITSAMPLE_GROUPS {
                return Err(rc_err(
                    198,
                    format!("nsplit() exceeds maximum of {MAX_SPLITSAMPLE_GROUPS} groups"),
                ));
            }
            vec![1.0 / (k as f64); k]
        };
        let k = probs.len();

        // Compute integer group sizes matching Stata's [D] splitsample cumulative-rounding rule
        // (and optional rround randomized tie-breaking).
        let allocate_counts = |n: usize, rng: &mut crate::rng::Mt64| -> Vec<usize> {
            if !rround {
                let mut counts = Vec::with_capacity(k);
                let mut cum_p = 0.0f64;
                let mut prev = 0usize;
                for (i, &p) in probs.iter().enumerate() {
                    cum_p += p;
                    let target = if i + 1 == k {
                        n
                    } else {
                        ((cum_p * (n as f64)) + 0.5).floor() as usize
                    };
                    let target = target.min(n).max(prev);
                    counts.push(target - prev);
                    prev = target;
                }
                return counts;
            }
            let exact: Vec<f64> = probs.iter().map(|p| p * (n as f64)).collect();
            let mut counts: Vec<usize> = exact.iter().map(|x| x.floor() as usize).collect();
            let mut rem = n - counts.iter().sum::<usize>();
            if rem > 0 {
                let mut order: Vec<usize> = (0..k).collect();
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
            let mut mask = self.selected_mask(ds, &qualifiers)?;
            let nrows = ds.row_count();
            if !varlist_str.trim().is_empty() {
                let vcols = expand_varlist_columns(ds, varlist_str.trim())?;
                for (r, flag) in mask.iter_mut().enumerate() {
                    if *flag && vcols.iter().any(|&c| ds.rows[r][c].is_missing()) {
                        *flag = false;
                    }
                }
            }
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
                let mut cgroups: Vec<(Cell, Vec<usize>)> = Vec::new();
                let mut key_to_idx: HashMap<KeyVal, usize> = HashMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel || ds.rows[r][ccol].is_missing() {
                        continue;
                    }
                    let kv = KeyVal::from_cell(&ds.rows[r][ccol]);
                    if let Some(&gi) = key_to_idx.get(&kv) {
                        cgroups[gi].1.push(r);
                    } else {
                        let gi = cgroups.len();
                        key_to_idx.insert(kv, gi);
                        cgroups.push((ds.rows[r][ccol].clone(), vec![r]));
                    }
                }
                cgroups.sort_by(|a, b| compare_cells(&a.0, &b.0));
                let mut idxs: Vec<usize> = (0..cgroups.len()).collect();
                let counts = allocate_counts(cgroups.len(), &mut rng);
                let mut pairs = Vec::with_capacity(cgroups.len());
                shuffle_and_assign(&mut idxs, &counts, &mut rng, &mut pairs);
                let mut cluster_counts = vec![0usize; k];
                for (ki, val) in pairs {
                    cluster_counts[val - 1] += 1;
                    for &r in &cgroups[ki].1 {
                        out[r] = Cell::Number(val as f64);
                    }
                }
                if show {
                    let total = cgroups.len();
                    lines.push(format!("{target_name:>12}        Freq.     Percent        Cum."));
                    lines.push("-------------------------------------------------".to_string());
                    let mut cum = 0usize;
                    for (g, &c) in cluster_counts.iter().enumerate() {
                        cum += c;
                        let pct = 100.0 * (c as f64) / (total.max(1) as f64);
                        let cpct = 100.0 * (cum as f64) / (total.max(1) as f64);
                        lines.push(format!("{:>12}   {c:>10}  {pct:>10.2}  {cpct:>10.2}", g + 1));
                    }
                    lines.push("-------------------------------------------------".to_string());
                    lines.push(format!("{:>12}   {total:>10}      100.00", "Total"));
                    lines.push("Total is number of clusters.".to_string());
                }
            } else if !balance_vars.is_empty() {
                let bcols: Vec<usize> = balance_vars
                    .iter()
                    .map(|v| ds.column_index(v))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut bgroups: Vec<(Vec<Cell>, Vec<usize>)> = Vec::new();
                let mut key_to_idx: HashMap<Vec<KeyVal>, usize> = HashMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if bcols.iter().any(|&c| ds.rows[r][c].is_missing()) {
                        continue;
                    }
                    let kv: Vec<KeyVal> = bcols
                        .iter()
                        .map(|&c| KeyVal::from_cell(&ds.rows[r][c]))
                        .collect();
                    if let Some(&gi) = key_to_idx.get(&kv) {
                        bgroups[gi].1.push(r);
                    } else {
                        let gi = bgroups.len();
                        key_to_idx.insert(kv, gi);
                        let cells = bcols.iter().map(|&c| ds.rows[r][c].clone()).collect();
                        bgroups.push((cells, vec![r]));
                    }
                }
                bgroups.sort_by(|a, b| {
                    for (ca, cb) in a.0.iter().zip(&b.0) {
                        let ord = compare_cells(ca, cb);
                        if ord != std::cmp::Ordering::Equal {
                            return ord;
                        }
                    }
                    std::cmp::Ordering::Equal
                });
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
                for (key_cells, mut rows) in bgroups {
                    let counts = allocate_counts(rows.len(), &mut rng);
                    if counts.contains(&0) {
                        missing_balance_note = true;
                    }
                    let mut pairs = Vec::with_capacity(rows.len());
                    let n_rows = rows.len();
                    shuffle_and_assign(&mut rows, &counts, &mut rng, &mut pairs);
                    for (r, val) in pairs {
                        out[r] = Cell::Number(val as f64);
                    }
                    if show {
                        let mut line = key_cells
                            .iter()
                            .map(|c| format!("{:>10}", format_cell_for_display(c)))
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
                    lines.push(format!("{target_name:>12}        Freq.     Percent        Cum."));
                    lines.push("-------------------------------------------------".to_string());
                    let mut cum = 0usize;
                    for (g, &c) in counts.iter().enumerate() {
                        cum += c;
                        let pct = 100.0 * (c as f64) / (total.max(1) as f64);
                        let cpct = 100.0 * (cum as f64) / (total.max(1) as f64);
                        lines.push(format!("{:>12}   {c:>10}  {pct:>10.2}  {cpct:>10.2}", g + 1));
                    }
                    lines.push("-------------------------------------------------".to_string());
                    lines.push(format!("{:>12}   {total:>10}      100.00", "Total"));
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
            if ds.sort_order.contains(&(col as u32)) {
                ds.sort_order.clear();
            }
            ds.sort_preserve_tags.clear();
        } else {
            let stype = if k <= 100 {
                VariableType::Byte
            } else if k <= 32_740 {
                VariableType::Int
            } else {
                VariableType::Long
            };
            ds.add_variable(target_name, stype, assignments)?;
        }
        self.data_changed = true;
        if show && !quiet {
            for line in show_lines {
                println!("{line}");
            }
        }
        Ok(())
    }

    /// `[D] cross using filename`: form every pairwise combination of observations
    /// between the dataset in memory and `filename` (using-outer, master-inner order).
    pub(super) fn exec_cross(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (_, using_raw) = split_using_clause(main.trim())
            .map_err(|_| rc_err(198, "cross requires 'using filename'"))?;
        let raw_path = strip_quotes(using_raw.trim());
        if raw_path.is_empty() {
            return Err(rc_err(198, "cross requires a filename after 'using'"));
        }
        let mut using_path = self.resolve_path(raw_path)?;
        if using_path.extension().is_none() {
            using_path.set_extension("dta");
        }
        let using_ds = Dataset::from_dta(&using_path)?;
        let master = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mut new_vars = master.variables.clone();
        let mut u_col_map: Vec<usize> = Vec::with_capacity(using_ds.variables.len());
        let mut keep_u_cols: Vec<usize> = Vec::new();
        for (ui, uv) in using_ds.variables.iter().enumerate() {
            if let Some(mi) = master.variable_index(&uv.name) {
                u_col_map.push(mi);
            } else {
                u_col_map.push(new_vars.len());
                keep_u_cols.push(ui);
                new_vars.push(uv.clone());
            }
        }
        let total_rows = master
            .row_count()
            .checked_mul(using_ds.row_count())
            .ok_or_else(|| rc_err(901, "cross result exceeds maximum observation limit"))?;
        if total_rows > self.options.max_obs {
            return Err(rc_err(
                901,
                format!(
                    "cross result ({total_rows} obs) exceeds max_obs ({})",
                    self.options.max_obs
                ),
            ));
        }
        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(total_rows);
        for urow in &using_ds.rows {
            for mrow in &master.rows {
                let mut combined = mrow.clone();
                for &ui in &keep_u_cols {
                    combined.push(urow[ui].clone());
                }
                new_rows.push(combined);
            }
        }
        let mut new_vlbls = master.value_labels.clone();
        for vl in using_ds.value_labels {
            if !new_vlbls.iter().any(|existing| existing.name() == vl.name()) {
                new_vlbls.push(vl);
            }
        }
        let ds = self.dataset.as_mut().unwrap();
        ds.variables = new_vars;
        ds.rows = new_rows;
        ds.value_labels = new_vlbls;
        ds.sort_order.clear();
        self.data_changed = true;
        Ok(())
    }

    /// `[D] snapshot save|list|restore|label|erase`
    pub(super) fn exec_snapshot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (raw_sub, raw_after) = split_word(rest.trim());
        let (sub, after_owned) = if let Some(stripped) = raw_sub.strip_suffix(',') {
            (stripped, format!(",{raw_after}"))
        } else {
            (raw_sub, raw_after.to_string())
        };
        let after = after_owned.as_str();
        let sub_low = sub.to_ascii_lowercase();
        let format_now = || -> String {
            // Best-effort Stata-style timestamp `DD Mon YYYY HH:MM` in UTC
            let secs = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_secs())
                .unwrap_or(0);
            let days = secs / 86_400;
            let sod = secs % 86_400;
            let hour = sod / 3_600;
            let min = (sod % 3_600) / 60;
            // Civil date from days since 1970-01-01 (Howard Hinnant algorithm)
            let z = days as i64 + 719_468;
            let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
            let doe = (z - era * 146_097) as u64;
            let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
            let y = yoe as i64 + era * 400;
            let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
            let mp = (5 * doy + 2) / 153;
            let d = doy - (153 * mp + 2) / 5 + 1;
            let m = if mp < 10 { mp + 3 } else { mp - 9 };
            let year = if m <= 2 { y + 1 } else { y };
            const MONTHS: [&str; 12] = [
                "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
            ];
            let mon = MONTHS[(m as usize).saturating_sub(1).min(11)];
            format!("{d:02} {mon} {year:04} {hour:02}:{min:02}")
        };
        match sub_low.as_str() {
            "save" => {
                let (_main, options) = split_comma(after);
                let mut label = String::new();
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["label", "lab", "l"]) {
                        label = strip_quotes(inner.trim()).to_string();
                    }
                }
                let id = self.snapshots.last().map(|s| s.0 + 1).unwrap_or(1);
                let ts = format_now();
                self.snapshots.push((
                    id,
                    label.clone(),
                    ts.clone(),
                    self.dataset.clone(),
                    self.svy_design.clone(),
                ));
                self.r_results.clear();
                self.r_results
                    .insert("snapshot".to_string(), Cell::Number(id as f64));
                if !quiet {
                    if label.is_empty() {
                        println!("snapshot {id} created at {ts}");
                    } else {
                        println!("snapshot {id} ({label}) created at {ts}");
                    }
                }
                Ok(())
            }
            "list" => {
                if !quiet {
                    if self.snapshots.is_empty() {
                        println!("(no snapshots saved)");
                    } else {
                        for (id, label, ts, _, _) in &self.snapshots {
                            if label.is_empty() {
                                println!("snapshot {id} created at {ts}");
                            } else {
                                println!("snapshot {id} ({label}) created at {ts}");
                            }
                        }
                    }
                }
                Ok(())
            }
            "restore" => {
                let id: usize = after
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, "snapshot restore requires a snapshot number"))?;
                let found = self
                    .snapshots
                    .iter()
                    .find(|s| s.0 == id)
                    .cloned()
                    .ok_or_else(|| rc_err(198, format!("snapshot {id} not found")))?;
                self.dataset = found.3;
                self.svy_design = found.4;
                if let Some(ds_ref) = self.dataset.clone() {
                    self.hydrate_mi_from_characteristics(&ds_ref);
                } else {
                    self.mi.reset();
                }
                self.data_changed = true;
                Ok(())
            }
            "label" => {
                let (id_tok, lbl_raw) = split_word(after.trim());
                let id: usize = id_tok
                    .parse()
                    .map_err(|_| rc_err(198, "snapshot label requires a snapshot number"))?;
                let new_lbl = strip_quotes(lbl_raw.trim()).to_string();
                let entry = self
                    .snapshots
                    .iter_mut()
                    .find(|s| s.0 == id)
                    .ok_or_else(|| rc_err(198, format!("snapshot {id} not found")))?;
                entry.1 = new_lbl;
                Ok(())
            }
            "erase" => {
                let arg = after.trim();
                if arg == "_all" {
                    self.snapshots.clear();
                    return Ok(());
                }
                let id: usize = arg
                    .parse()
                    .map_err(|_| rc_err(198, "snapshot erase requires a snapshot number or _all"))?;
                let before = self.snapshots.len();
                self.snapshots.retain(|s| s.0 != id);
                if self.snapshots.len() == before {
                    return Err(rc_err(198, format!("snapshot {id} not found")));
                }
                Ok(())
            }
            other => Err(subcommand_err("snapshot", other)),
        }
    }

    /// `[D] corr2data`: generate data with specified sample means and covariance/correlation.
    pub(super) fn exec_corr2data(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let var_names = split_names(main.trim());
        if var_names.is_empty() {
            return Err(rc_err(198, "corr2data requires at least one new variable name"));
        }
        let p = var_names.len();
        let mut means = vec![0.0_f64; p];
        let mut sds = vec![1.0_f64; p];
        let mut has_sds = false;
        let mut cov_mat: Option<String> = None;
        let mut corr_mat: Option<String> = None;
        let mut n_obs: Option<usize> = None;
        let mut seed_val: Option<u64> = None;
        let mut clear = false;
        let mut double_storage = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                clear = true;
            } else if low == "double" {
                double_storage = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["cov", "covariance"]) {
                cov_mat = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["corr", "correlation"]) {
                corr_mat = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["means", "mean", "m"]) {
                let inner_t = inner.trim();
                if let Some(m) = self.matrices.get(inner_t) {
                    if m.rows * m.cols != p {
                        return Err(rc_err(503, format!("means({inner_t}) must have {p} elements")));
                    }
                    means[..p].copy_from_slice(&m.data[..p]);
                } else {
                    let vals: Vec<&str> = inner_t.split_whitespace().collect();
                    if vals.len() != p {
                        return Err(rc_err(198, format!("means() requires {p} values")));
                    }
                    for (i, tok) in vals.iter().enumerate() {
                        means[i] = tok
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("corr2data invalid means(): {inner}")))?;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sds", "sd"]) {
                let inner_t = inner.trim();
                has_sds = true;
                if let Some(m) = self.matrices.get(inner_t) {
                    if m.rows * m.cols != p {
                        return Err(rc_err(503, format!("sds({inner_t}) must have {p} elements")));
                    }
                    sds[..p].copy_from_slice(&m.data[..p]);
                } else {
                    let vals: Vec<&str> = inner_t.split_whitespace().collect();
                    if vals.len() != p {
                        return Err(rc_err(198, format!("sds() requires {p} values")));
                    }
                    for (i, tok) in vals.iter().enumerate() {
                        sds[i] = tok
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("corr2data invalid sds(): {inner}")))?;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                let n = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("corr2data invalid n(): {inner}")))?;
                if n < p + 1 {
                    return Err(rc_err(198, format!("corr2data n() must be at least {}", p + 1)));
                }
                n_obs = Some(n);
            } else if let Some(inner) = parse_paren_option(&opt, &["seed"]) {
                let s = inner
                    .trim()
                    .parse::<u64>()
                    .map_err(|_| rc_err(198, format!("corr2data invalid seed(): {inner}")))?;
                seed_val = Some(s);
            } else {
                return Err(rc_err(198, format!("corr2data option is not implemented: {opt}")));
            }
        }
        for &mv in &means {
            if !mv.is_finite() {
                return Err(rc_err(198, "corr2data means() values must be finite"));
            }
        }
        for &sv in &sds {
            if !sv.is_finite() || sv < 0.0 {
                return Err(rc_err(198, "corr2data sds() values must be finite and nonnegative"));
            }
        }
        // Build target covariance matrix V (p x p)
        let mut target_v = vec![0.0_f64; p * p];
        if let Some(ref mname) = cov_mat {
            let m = self
                .matrices
                .get(mname)
                .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
            if m.rows != p || m.cols != p {
                return Err(rc_err(503, format!("cov({mname}) must be {p}x{p}")));
            }
            for i in 0..p {
                for j in 0..p {
                    let v = m.get(i, j);
                    if !v.is_finite() {
                        return Err(rc_err(506, format!("cov({mname}) contains non-finite values")));
                    }
                    let vt = m.get(j, i);
                    if (v - vt).abs() > 1e-8 * (1.0 + v.abs().max(vt.abs())) {
                        return Err(rc_err(505, format!("cov({mname}) is not symmetric")));
                    }
                    target_v[i * p + j] = v;
                }
            }
        } else if let Some(ref mname) = corr_mat {
            let m = self
                .matrices
                .get(mname)
                .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
            if m.rows != p || m.cols != p {
                return Err(rc_err(503, format!("corr({mname}) must be {p}x{p}")));
            }
            for i in 0..p {
                for j in 0..p {
                    let v = m.get(i, j);
                    if !v.is_finite() {
                        return Err(rc_err(506, format!("corr({mname}) contains non-finite values")));
                    }
                    let vt = m.get(j, i);
                    if (v - vt).abs() > 1e-8 * (1.0 + v.abs().max(vt.abs())) {
                        return Err(rc_err(505, format!("corr({mname}) is not symmetric")));
                    }
                    let scaled = v * sds[i] * sds[j];
                    if !scaled.is_finite() {
                        return Err(rc_err(506, format!("corr({mname}) scaled covariance contains non-finite values")));
                    }
                    target_v[i * p + j] = scaled;
                }
            }
        } else {
            for i in 0..p {
                target_v[i * p + i] = if has_sds { sds[i] * sds[i] } else { 1.0 };
            }
        }

        let chol = |mat: &[f64], dim: usize, label: &str| -> Result<Vec<f64>, String> {
            let mut l = vec![0.0_f64; dim * dim];
            for i in 0..dim {
                for j in 0..=i {
                    let mut sum = mat[i * dim + j];
                    for k in 0..j {
                        sum -= l[i * dim + k] * l[j * dim + k];
                    }
                    if i == j {
                        if !sum.is_finite() || sum <= 0.0 {
                            return Err(rc_err(506, format!("matrix {label} is not positive definite")));
                        }
                        l[i * dim + j] = sum.sqrt();
                    } else {
                        l[i * dim + j] = sum / l[j * dim + j];
                    }
                }
            }
            Ok(l)
        };

        let l_v = chol(&target_v, p, cov_mat.as_deref().or(corr_mat.as_deref()).unwrap_or("cov"))?;
        if clear && n_obs.is_none() {
            return Err(rc_err(198, "corr2data: option n(#) required when specifying clear"));
        }
        if let Some(s) = seed_val {
            self.rng_state.borrow_mut().reseed(s);
        }
        if clear {
            self.dataset = None;
        }
        if let Some(n) = n_obs {
            if self.dataset.is_none() || self.dataset.as_ref().is_some_and(|d| d.row_count() == 0) {
                self.exec_set(&format!("obs {n}"))?;
                if !quiet && !self.options.quiet {
                    println!("(obs {})", coef_table::fmt_int_commas(n));
                }
            }
        }
        let n = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory; specify n(#) or set obs"))?
            .row_count();
        if n <= p {
            return Err(rc_err(2000, format!("insufficient observations ({n} <= {p})")));
        }

        // 1. Draw n x p standard normal matrix Z and center columns
        let env = self.scalar_env();
        let mut z = vec![0.0_f64; n * p];
        for r in 0..n {
            for c in 0..p {
                z[r * p + c] = match evaluate("rnormal()", &env)? {
                    Cell::Number(v) => v,
                    _ => 0.0,
                };
            }
        }
        for c in 0..p {
            let mu: f64 = (0..n).map(|r| z[r * p + c]).sum::<f64>() / (n as f64);
            for r in 0..n {
                z[r * p + c] -= mu;
            }
        }
        // 2. Compute sample covariance S = Z'Z / (n - 1) and its Cholesky L_s
        let mut s_mat = vec![0.0_f64; p * p];
        let denom = (n - 1) as f64;
        for i in 0..p {
            for j in 0..=i {
                let acc: f64 = (0..n).map(|r| z[r * p + i] * z[r * p + j]).sum::<f64>() / denom;
                s_mat[i * p + j] = acc;
                s_mat[j * p + i] = acc;
            }
        }
        let l_s = chol(&s_mat, p, "sample covariance")?;
        // 3. Forward-solve L_s * u_r = z_r for each row so Cov(U) == I exactly
        //    Then x_r = L_v * u_r + means
        let mut cols_data: Vec<Vec<Cell>> = (0..p).map(|_| Vec::with_capacity(n)).collect();
        let mut u_row = vec![0.0_f64; p];
        for r in 0..n {
            for i in 0..p {
                let mut acc = z[r * p + i];
                for k in 0..i {
                    acc -= l_s[i * p + k] * u_row[k];
                }
                u_row[i] = acc / l_s[i * p + i];
            }
            for i in 0..p {
                let mut x = means[i];
                for k in 0..=i {
                    x += l_v[i * p + k] * u_row[k];
                }
                cols_data[i].push(Cell::Number(x));
            }
        }
        let stype = if double_storage || self.default_type == VariableType::Double {
            VariableType::Double
        } else {
            VariableType::Float
        };
        let ds = self.dataset.as_mut().unwrap();
        for (vname, vals) in var_names.into_iter().zip(cols_data) {
            ds.add_variable(vname, stype, vals)?;
        }
        self.data_changed = true;
        Ok(())
    }

    /// `[D] dyngen { update var = exp [, missval(#)] ... }`
    /// Evaluates coupled updates observation by observation in row order.
    pub(super) fn exec_dyngen(
        &mut self,
        body: &[Stmt],
        block_qual_str: &str,
        by_prefix: Option<&str>,
    ) -> Result<(), String> {
        let expanded_bp = by_prefix.map(|s| self.expand_macros(s));
        let prev_groups = if let Some(ref bp) = expanded_bp {
            let (first_word, after_by) = split_word(bp.trim());
            let low_first = first_word.to_ascii_lowercase();
            let mut do_sort = matches!(low_first.as_str(), "bys" | "byso" | "bysor" | "bysort");
            let (prefix, by_opts) = split_comma(after_by.trim());
            let prefix = prefix.trim();
            for opt in split_option_tokens(by_opts) {
                if matches!(opt.to_ascii_lowercase().as_str(), "s" | "so" | "sor" | "sort") {
                    do_sort = true;
                }
            }
            let (group_part, within_part) = if let Some(open) = find_top_level_char(prefix, '(') {
                let close = prefix
                    .rfind(')')
                    .ok_or_else(|| rc_err(198, format!("unclosed '(' in by prefix: {prefix}")))?;
                (&prefix[..open], &prefix[open + 1..close])
            } else {
                (prefix, "")
            };
            let group_names = split_names(group_part);
            if group_names.is_empty() {
                return Err(rc_err(198, "by/bysort requires at least one grouping variable"));
            }
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mut group_columns = Vec::new();
            let mut sort_columns = Vec::new();
            for name in group_names {
                let col = ds.column_index(&name)?;
                group_columns.push(col);
                sort_columns.push(col);
            }
            for name in split_names(within_part) {
                let col = ds.column_index(&name)?;
                sort_columns.push(col);
            }
            if do_sort {
                let keys: Vec<(usize, bool)> = sort_columns.iter().map(|&c| (c, true)).collect();
                ds.sort_rows(&keys);
            } else {
                for pair in ds.rows.windows(2) {
                    for &column in &group_columns {
                        match crate::dataset::compare_cells(&pair[0][column], &pair[1][column]) {
                            std::cmp::Ordering::Greater => {
                                return Err(rc_err(5, "not sorted"));
                            }
                            std::cmp::Ordering::Equal => {}
                            std::cmp::Ordering::Less => break,
                        }
                    }
                }
            }
            let grouping = compute_grouping(ds, &group_columns, false);
            Some(self.active_groups.replace(grouping))
        } else {
            None
        };
        let res = self.exec_dyngen_inner(body, block_qual_str);
        if let Some(prev) = prev_groups {
            self.active_groups = prev;
        }
        res
    }

    fn exec_dyngen_inner(&mut self, body: &[Stmt], block_qual_str: &str) -> Result<(), String> {
        let expanded_quals = self.expand_macros(block_qual_str);
        let (_, block_quals) = split_qualifiers(expanded_quals.trim())?;
        let mut expanded_lines: Vec<String> = Vec::with_capacity(body.len());
        for stmt in body {
            match stmt {
                Stmt::Command(line) => {
                    expanded_lines.push(self.expand_macros(line));
                }
                _ => {
                    return Err(rc_err(
                        198,
                        "dyngen block currently supports update statements",
                    ));
                }
            }
        }
        // Parse each `update var = exp [if] [in] [, missval(val)]` line
        let mut updates: Vec<(usize, String, Qualifiers, Option<String>)> = Vec::new();
        {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            for line in &expanded_lines {
                let raw_line = line.trim();
                if raw_line.is_empty() {
                    continue;
                }
                let (kw, after_kw) = split_word(raw_line);
                if !kw.eq_ignore_ascii_case("update") {
                    return Err(rc_err(
                        198,
                        format!("dyngen expected 'update', found '{kw}'"),
                    ));
                }
                let (main, opts) = split_comma(after_kw);
                let eq_pos = main
                    .find('=')
                    .ok_or_else(|| rc_err(198, "dyngen update requires '='"))?;
                let vname = main[..eq_pos].trim();
                let (expr_str_raw, line_quals) = split_qualifiers(main[eq_pos + 1..].trim())?;
                let expr_str = expr_str_raw.trim().to_string();
                let col = ds.column_index(vname)?;
                let mut missval_expr: Option<String> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["missval", "miss", "mv"]) {
                        missval_expr = Some(inner.trim().to_string());
                    } else {
                        return Err(rc_err(
                            198,
                            format!("dyngen update option is not implemented: {opt}"),
                        ));
                    }
                }
                updates.push((col, expr_str, line_quals, missval_expr));
            }
        }
        let n = self.dataset.as_ref().unwrap().row_count();
        let block_range = match &block_quals.in_range {
            Some(range) => Some(parse_in_range(range, n)?),
            None => None,
        };
        let line_ranges: Vec<Option<(usize, usize)>> = updates
            .iter()
            .map(|(_, _, lq, _)| match &lq.in_range {
                Some(range) => parse_in_range(range, n).map(Some),
                None => Ok(None),
            })
            .collect::<Result<Vec<_>, _>>()?;
        for r in 0..n {
            if let Some(ref by_rows) = self.active_by_rows {
                if !by_rows.get(r).copied().unwrap_or(false) {
                    continue;
                }
            }
            if let Some((start, end)) = block_range {
                if r < start || r > end {
                    continue;
                }
            }
            if let Some(ref cond) = block_quals.condition {
                let ds = self.dataset.as_ref().unwrap();
                let env = self.row_env(ds, r);
                if !evaluate(cond, &env)?.truthy() {
                    continue;
                }
            }
            for ((col, expr_str, line_quals, missval_expr), l_range) in
                updates.iter().zip(line_ranges.iter())
            {
                if let Some((start, end)) = *l_range {
                    if r < start || r > end {
                        continue;
                    }
                }
                if let Some(ref cond) = line_quals.condition {
                    let ds = self.dataset.as_ref().unwrap();
                    let env = self.row_env(ds, r);
                    if !evaluate(cond, &env)?.truthy() {
                        continue;
                    }
                }
                let evaluated = {
                    let ds = self.dataset.as_ref().unwrap();
                    let env = self.row_env(ds, r);
                    let mut val = evaluate(expr_str, &env)?;
                    if matches!(val, Cell::Missing | Cell::ExtendedMissing(_)) {
                        if let Some(mv_e) = missval_expr {
                            val = evaluate(mv_e, &env)?;
                        }
                    }
                    val
                };
                let ds = self.dataset.as_mut().unwrap();
                let stype = ds.variables[*col].storage_type;
                ds.rows[r][*col] = crate::dataset::coerce_cell(evaluated, stype);
                if ds.sort_order.contains(&(*col as u32)) {
                    ds.sort_order.clear();
                }
                ds.sort_preserve_tags.clear();
            }
        }
        self.data_changed = true;
        Ok(())
    }

    /// `[D] fralias add|describe`: create or inspect alias variables linked to another frame.
    pub(super) fn exec_fralias(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "add" => Err(rc_err(
                198,
                "fralias add is not implemented: live frame aliasing is not yet supported",
            )),
            "describe" | "desc" | "des" | "d" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let cols: Vec<usize> = if after.trim().is_empty() {
                    (0..ds.variables.len()).collect()
                } else {
                    expand_varlist_columns(ds, after.trim())?
                };
                if !quiet && !self.options.quiet {
                    println!(
                        "{:<16} {:<10} {:<16} {:<12} {:<12}",
                        "Variable", "Type", "Alias var", "Link var", "Frame"
                    );
                    for c in cols {
                        let vname = &ds.variables[c].name;
                        let mut af = None;
                        let mut av = None;
                        let mut al = None;
                        for ch in &ds.characteristics {
                            if matches!(ch.target(), CharacteristicTarget::Variable(vn) if vn == vname)
                            {
                                match ch.name() {
                                    "_fralias_frame" => af = Some(ch.value().trim()),
                                    "_fralias_var" => av = Some(ch.value().trim()),
                                    "_fralias_link" => al = Some(ch.value().trim()),
                                    _ => {}
                                }
                            }
                        }
                        if let (Some(f), Some(tv), Some(lv)) = (af, av, al) {
                            let lds = if f == self.current_frame {
                                Some(ds)
                            } else {
                                self.frames.get(f).and_then(|o| o.as_ref())
                            };
                            let ty = lds
                                .and_then(|d| d.variable_index(tv).map(|vi| &d.variables[vi]))
                                .map(|m| storage_type_label(m.storage_type).to_string())
                                .unwrap_or_else(|| "(unknown)".to_string());
                            println!("{vname:<16} {ty:<10} {tv:<16} {lv:<12} {f:<12}");
                        }
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("fralias", other)),
        }
    }

    /// `[D] frunalias [varlist]`: convert alias variables into regular variables.
    pub(super) fn exec_frunalias(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let target_names: Vec<String> = if rest.trim().is_empty() {
            ds.variables
                .iter()
                .filter(|v| {
                    ds.characteristics.iter().any(|c| {
                        matches!(c.target(), CharacteristicTarget::Variable(vn) if vn == &v.name)
                            && c.name() == "_fralias_frame"
                    })
                })
                .map(|v| v.name.clone())
                .collect()
        } else {
            expand_varlist_columns(ds, rest.trim())?
                .into_iter()
                .map(|c| ds.variables[c].name.clone())
                .collect()
        };
        let mut removed_any = false;
        for name in &target_names {
            let before_len = ds.characteristics.len();
            ds.characteristics.retain(|c| {
                !(matches!(c.target(), CharacteristicTarget::Variable(vn) if vn == name)
                    && c.name().starts_with("_fralias_"))
            });
            if ds.characteristics.len() != before_len {
                removed_any = true;
            }
        }
        if removed_any {
            self.data_changed = true;
        }
        if !quiet && !self.options.quiet && !target_names.is_empty() {
            let noun = if target_names.len() == 1 {
                "variable"
            } else {
                "variables"
            };
            println!("  ({} alias {noun} recast to regular)", target_names.len());
        }
        Ok(())
    }

    /// `[D] lookfor string [string ...]`: case-insensitive search over variable names and labels.
    pub(super) fn exec_lookfor(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let terms = split_quoted_tokens(rest.trim());
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        if terms.is_empty() {
            self.r_results.clear();
            self.r_results
                .insert("varlist".to_string(), Cell::String(String::new()));
            return Ok(());
        }
        let needles: Vec<String> = terms.iter().map(|t| t.to_ascii_lowercase()).collect();
        let mut matched: Vec<usize> = Vec::new();
        for (i, v) in ds.variables.iter().enumerate() {
            let name_low = v.name.to_ascii_lowercase();
            let lbl_low = v.label.to_ascii_lowercase();
            if needles
                .iter()
                .any(|n| name_low.contains(n.as_str()) || lbl_low.contains(n.as_str()))
            {
                matched.push(i);
            }
        }
        let varlist: String = matched
            .iter()
            .map(|&i| ds.variables[i].name.as_str())
            .collect::<Vec<_>>()
            .join(" ");
        self.r_results.clear();
        self.r_results
            .insert("varlist".to_string(), Cell::String(varlist));
        if !quiet && !self.options.quiet && !matched.is_empty() {
            println!(
                "{:<16} {:<8} {:<10} {:<12} Variable label",
                "Variable name", "Storage", "Display", "Value label"
            );
            for i in matched {
                let v = &ds.variables[i];
                println!(
                    "{:<16} {:<8} {:<10} {:<12} {}",
                    v.name,
                    storage_type_label(v.storage_type),
                    v.format,
                    v.value_label,
                    v.label
                );
            }
        }
        Ok(())
    }

    /// `[D] sample [#] [if] [in] [, count by(groupvars)]`
    pub(super) fn exec_sample(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        let mut use_count = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "count" || low == "cou" || low == "coun" {
                use_count = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else {
                return Err(rc_err(198, format!("sample option is not implemented: {opt}")));
            }
        }
        let (num_part, qualifiers) = split_qualifiers(main.trim())?;
        let amount: f64 = num_part
            .trim()
            .parse::<f64>()
            .map_err(|_| rc_err(198, format!("sample requires a numeric percentage or count: {num_part}")))?;
        if !amount.is_finite() || amount < 0.0 || (!use_count && amount > 100.0) {
            return Err(rc_err(198, format!("invalid sample size: {amount}")));
        }

        let (mask, groups) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut by_cols = Vec::with_capacity(by_vars.len());
            for v in &by_vars {
                by_cols.push(ds.column_index(v)?);
            }
            let mut order: Vec<Vec<KeyVal>> = Vec::new();
            let mut map: HashMap<Vec<KeyVal>, Vec<usize>> = HashMap::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let key: Vec<KeyVal> = by_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&ds.rows[r][c]))
                    .collect();
                if !map.contains_key(&key) {
                    order.push(key.clone());
                }
                map.entry(key).or_default().push(r);
            }
            let groups: Vec<Vec<usize>> = order
                .into_iter()
                .map(|k| map.remove(&k).unwrap_or_default())
                .collect();
            (mask, groups)
        };

        let n_rows = self.dataset.as_ref().unwrap().row_count();
        let mut keep = vec![false; n_rows];
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                keep[r] = true;
            }
        }
        {
            let mut rng = self.rng_state.borrow_mut();
            for mut idxs in groups {
                let gsize = idxs.len();
                let target_k = if use_count {
                    (amount.round() as usize).min(gsize)
                } else {
                    ((gsize as f64) * amount / 100.0).round() as usize
                };
                // Fisher-Yates partial shuffle for uniform sampling without replacement
                for i in 0..target_k.min(gsize) {
                    let j = i + ((rng.next_u64() as usize) % (gsize - i));
                    idxs.swap(i, j);
                    keep[idxs[i]] = true;
                }
            }
        }
        let ds = self.dataset.as_mut().unwrap();
        let before = ds.rows.len();
        let mut r = 0usize;
        ds.rows.retain(|_| {
            let k = keep[r];
            r += 1;
            k
        });
        let deleted = before - ds.rows.len();
        if deleted > 0 {
            ds.sort_preserve_tags.clear();
        }
        self.data_changed = true;
        if !quiet && !self.options.quiet {
            let noun = if deleted == 1 {
                "observation"
            } else {
                "observations"
            };
            println!(
                "({} {noun} deleted)",
                coef_table::fmt_int_commas(deleted)
            );
        }
        Ok(())
    }

    /// `[D] hexdump filename [, analyze]`
    pub(super) fn exec_hexdump(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let raw_path = strip_quotes(main.trim());
        if raw_path.is_empty() {
            return Err(rc_err(198, "hexdump requires a filename"));
        }
        let mut analyze = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "analyze" || low == "ana" || low == "a" || low == "an" || low == "anal" || low == "analy" || low == "analyz" {
                analyze = true;
            } else if low == "all" || low == "noeol" {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let path = self.resolve_path(raw_path)?;
        let bytes = std::fs::read(&path)
            .map_err(|_| rc_err(601, format!("file {raw_path} not found")))?;
        if quiet || self.options.quiet {
            return Ok(());
        }
        if analyze {
            let mut n_lf = 0usize;
            let mut n_crlf = 0usize;
            let mut n_cr = 0usize;
            let mut n_blank = 0usize;
            let mut n_tab = 0usize;
            let mut n_upper = 0usize;
            let mut n_lower = 0usize;
            let mut n_digit = 0usize;
            let mut n_special = 0usize;
            let mut n_ctrl = 0usize;
            let mut n_ext = 0usize;
            let mut i = 0usize;
            let mut line_lengths: Vec<usize> = Vec::new();
            let mut cur_len = 0usize;
            let mut seen_chars = std::collections::BTreeSet::<u8>::new();
            while i < bytes.len() {
                let b = bytes[i];
                seen_chars.insert(b);
                if b == b'\r' && i + 1 < bytes.len() && bytes[i + 1] == b'\n' {
                    n_crlf += 1;
                    line_lengths.push(cur_len);
                    cur_len = 0;
                    i += 2;
                    seen_chars.insert(b'\n');
                    continue;
                } else if b == b'\n' {
                    n_lf += 1;
                    line_lengths.push(cur_len);
                    cur_len = 0;
                    i += 1;
                    continue;
                } else if b == b'\r' {
                    n_cr += 1;
                    line_lengths.push(cur_len);
                    cur_len = 0;
                    i += 1;
                    continue;
                }
                cur_len += 1;
                match b {
                    b' ' => n_blank += 1,
                    b'\t' => n_tab += 1,
                    b'A'..=b'Z' => n_upper += 1,
                    b'a'..=b'z' => n_lower += 1,
                    b'0'..=b'9' => n_digit += 1,
                    0x21..=0x7e => n_special += 1,
                    0x00..=0x1f | 0x7f => n_ctrl += 1,
                    0x80..=0xff => n_ext += 1,
                }
                i += 1;
            }
            let eol_at_eof = bytes.last().is_some_and(|&b| b == b'\n' || b == b'\r');
            if !eol_at_eof && !bytes.is_empty() {
                line_lengths.push(cur_len);
            }
            let n_lines = line_lengths.len();
            let min_len = line_lengths.iter().copied().min().unwrap_or(0);
            let max_len = line_lengths.iter().copied().max().unwrap_or(0);
            let file_format = if n_ctrl > 0 || n_ext > 0 { "BINARY" } else { "ASCII" };
            let observed: String = seen_chars
                .iter()
                .filter(|&&b| (0x20..=0x7e).contains(&b))
                .map(|&b| b as char)
                .collect();

            println!("  Line-end characters                        Line length (tab=1)");
            println!(
                "    \\r\\n         (Windows)      {:>10}       minimum        {:>10}",
                n_crlf, min_len
            );
            println!(
                "    \\r by itself (Mac)          {:>10}       maximum        {:>10}",
                n_cr, max_len
            );
            println!("    \\n by itself (Unix)         {:>10}", n_lf);
            println!("  Space/separator characters                 Number of lines {:>10}", n_lines);
            println!(
                "    [blank]                     {:>10}       EOL at EOF?           {}",
                n_blank,
                if eol_at_eof { "yes" } else { "no" }
            );
            if n_tab > 0 {
                println!("    \\t (tab)                    {:>10}", n_tab);
            }
            println!("  Control characters");
            println!("    \\0                          {:>10}", bytes.iter().filter(|&&b| b == 0).count());
            println!("    binary 0                    {:>10}", bytes.iter().filter(|&&b| b == 0).count());
            println!("  ASCII characters");
            println!("    A-Z                         {:>10}", n_upper);
            println!("    a-z                         {:>10}", n_lower);
            println!("    0-9                         {:>10}", n_digit);
            println!("    Special (!@#$ etc.)         {:>10}", n_special);
            println!("  Extended (128-159,160-255)    {:>10}", n_ext);
            println!("                                ----------");
            println!("  Total                         {:>10}", bytes.len());
            println!();
            println!("  Observed were:");
            println!("     {observed}");
            println!();
            println!("  File format                   {file_format}");
        } else {
            println!("                hex representation                     character");
            println!("      address   0 1  2 3 4 5 6 7 8 9 a b  c d  e f   0123456789abcdef");
            for (chunk_idx, chunk) in bytes.chunks(16).enumerate() {
                let addr = chunk_idx * 16;
                let mut hex_parts = String::with_capacity(40);
                for j in 0..16 {
                    if j < chunk.len() {
                        hex_parts.push_str(&format!("{:02x}", chunk[j]));
                    } else {
                        hex_parts.push_str("  ");
                    }
                    if j % 2 == 1 {
                        hex_parts.push(' ');
                    }
                }
                let ascii: String = chunk
                    .iter()
                    .map(|&b| if (0x20..=0x7e).contains(&b) { b as char } else { '.' })
                    .collect();
                println!("   {:>10x}   {:<40} {}", addr, hex_parts, ascii);
            }
        }
        Ok(())
    }

    /// `[D] vl` suite: `set`, `dir`, `list`, `create`, `modify`, `label`, `move`, `drop`, `clear`, `substitute`, `rebuild`.
    pub(super) fn exec_vl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        const SYS_VLS: &[(&str, &str)] = &[
            ("vldummy", "0/1 variables"),
            ("vlcategorical", "categorical variables"),
            ("vlcontinuous", "continuous variables"),
            ("vluncertain", "perhaps continuous, perhaps categorical variables"),
            ("vlother", "all missing or constant variables"),
        ];
        let is_sys = |name: &str| SYS_VLS.iter().any(|(n, _)| *n == name);
        let _sys_desc = |name: &str| -> &'static str {
            SYS_VLS
                .iter()
                .find(|(n, _)| *n == name)
                .map(|(_, d)| *d)
                .unwrap_or("")
        };
        let target_ds = dta::stata::dta::characteristic::CharacteristicTarget::Dataset;

        let get_char = |ds: &Dataset, key: &str| -> Option<String> {
            ds.characteristics
                .iter()
                .find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == key)
                .map(|c| c.value().to_string())
        };
        let get_var_char = |ds: &Dataset, var: &str, key: &str| -> Option<String> {
            ds.characteristics
                .iter()
                .find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Variable(v) if v == var) && c.name() == key)
                .map(|c| c.value().to_string())
        };
        let get_vl_list = |ds: &Dataset, name: &str| -> Vec<String> {
            get_char(ds, &format!("vl_{name}"))
                .map(|s| split_names(&s))
                .unwrap_or_default()
        };
        let get_user_names = |ds: &Dataset| -> Vec<String> {
            get_char(ds, "vl_user")
                .map(|s| split_names(&s))
                .unwrap_or_default()
        };
        let has_vl = |ds: &Dataset, name: &str| -> bool {
            get_char(ds, &format!("vl_{name}")).is_some()
        };
        let set_char = |ds: &mut Dataset, key: &str, val: &str| {
            let _ = ds.set_characteristic(target_ds.clone(), key, val);
        };
        let remove_char = |ds: &mut Dataset, key: &str| {
            ds.characteristics.retain(|c| {
                !(matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset)
                    && c.name() == key)
            });
        };

        // Hydrate legacy Dodo `_dta[vl_*]` metadata from native Stata `.dta` vl characteristics once.
        if let Some(ds) = self.dataset.as_mut() {
            let has_dodo_vl = get_char(ds, "vl_sys_set").is_some() || get_char(ds, "vl_user").is_some();
            let has_stata_vl = get_char(ds, "_vl_version_1").is_some()
                || get_char(ds, "_vlsysnames").is_some()
                || get_char(ds, "_vlusernames").is_some()
                || get_char(ds, "_vlfvnames").is_some();
            if !has_dodo_vl && has_stata_vl {
                if get_char(ds, "_vlsys_has_dummy").as_deref() == Some("1") {
                    set_char(ds, "vl_has_dummy", "1");
                }
                let mut sys_map: HashMap<String, Vec<String>> = HashMap::new();
                let mut user_map: HashMap<String, Vec<String>> = HashMap::new();
                let mut user_order: Vec<String> = get_char(ds, "_vlusernames")
                    .map(|s| split_names(&s))
                    .unwrap_or_default();
                let fv_order: Vec<String> = get_char(ds, "_vlfvnames")
                    .map(|s| split_names(&s))
                    .unwrap_or_default();
                for (sname, _) in SYS_VLS {
                    sys_map.insert((*sname).to_string(), Vec::new());
                }
                let var_names: Vec<String> = ds.variables.iter().map(|v| v.name.clone()).collect();
                for vn in &var_names {
                    if let Some(sname) = get_var_char(ds, vn, "_vlsysname") {
                        let st = sname.trim();
                        if !st.is_empty() {
                            sys_map.entry(st.to_string()).or_default().push(vn.clone());
                        }
                    }
                    if let Some(unames) = get_var_char(ds, vn, "_vlusernames") {
                        for un in split_names(&unames) {
                            if !user_order.contains(&un) {
                                user_order.push(un.clone());
                            }
                            user_map.entry(un).or_default().push(vn.clone());
                        }
                    }
                }
                set_char(ds, "vl_sys_set", "1");
                for (sname, _) in SYS_VLS {
                    let list = sys_map.remove(*sname).unwrap_or_default();
                    let joined = list.join(" ");
                    if !joined.is_empty() || *sname != "vldummy" || get_char(ds, "vl_has_dummy").as_deref() == Some("1") {
                        set_char(ds, &format!("vl_{sname}"), &joined);
                        self.globals.insert((*sname).to_string(), joined);
                    } else {
                        self.globals.remove(*sname);
                    }
                }
                for un in &user_order {
                    let joined = user_map.remove(un).unwrap_or_default().join(" ");
                    set_char(ds, &format!("vl_{un}"), &joined);
                    self.globals.insert(un.clone(), joined);
                }
                for fv in &fv_order {
                    if let Some(def) = get_char(ds, &format!("_vl__{fv}")) {
                        set_char(ds, &format!("vl_def_{fv}"), &def);
                        set_char(ds, &format!("vl_label_{fv}"), "factor-variable list");
                    }
                    if !user_order.contains(fv) {
                        user_order.push(fv.clone());
                    }
                }
                if !user_order.is_empty() {
                    set_char(ds, "vl_user", &user_order.join(" "));
                }
            }
        }

        let eval_vl_expr = |ds: &Dataset, expr: &str| -> Result<Vec<String>, String> {
            let mut result: Vec<String> = Vec::new();
            let mut current_op = '+';
            let chars: Vec<char> = expr.chars().collect();
            let mut i = 0usize;
            while i < chars.len() {
                while i < chars.len() && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= chars.len() {
                    break;
                }
                if chars[i] == '+' || chars[i] == '-' {
                    current_op = chars[i];
                    i += 1;
                    continue;
                }
                let term_vars: Vec<String> = if chars[i] == '(' {
                    i += 1;
                    let start = i;
                    while i < chars.len() && chars[i] != ')' {
                        i += 1;
                    }
                    let inner: String = chars[start..i].iter().collect();
                    if i < chars.len() {
                        i += 1;
                    }
                    let cols = expand_varlist_columns(ds, inner.trim())?;
                    cols.into_iter()
                        .map(|c| ds.variables[c].name.clone())
                        .collect()
                } else {
                    let start = i;
                    while i < chars.len()
                        && !chars[i].is_whitespace()
                        && chars[i] != '+'
                        && chars[i] != '-'
                    {
                        i += 1;
                    }
                    let tok: String = chars[start..i].iter().collect();
                    if has_vl(ds, &tok) {
                        get_vl_list(ds, &tok)
                    } else {
                        let cols = expand_varlist_columns(ds, &tok)?;
                        cols.into_iter()
                            .map(|c| ds.variables[c].name.clone())
                            .collect()
                    }
                };
                if current_op == '+' {
                    for v in term_vars {
                        if !result.contains(&v) {
                            result.push(v);
                        }
                    }
                } else {
                    result.retain(|v| !term_vars.contains(v));
                }
            }
            Ok(result)
        };

        let expand_vl_sub_rhs = |ds: &Dataset, rhs: &str| -> Vec<String> {
            let expand_atom = |atom: &str, add_prefix: Option<&str>| -> Vec<String> {
                let (pfx, body) = if let Some(b) = atom.strip_prefix("i.") {
                    (Some("i."), b)
                } else if let Some(b) = atom.strip_prefix("c.") {
                    (Some("c."), b)
                } else {
                    (add_prefix, atom)
                };
                let items: Vec<String> = if body.starts_with('(') && body.ends_with(')') {
                    let inner = &body[1..body.len() - 1];
                    let mut out = Vec::new();
                    for tok in split_names(inner) {
                        if has_vl(ds, &tok) {
                            out.extend(get_vl_list(ds, &tok));
                        } else {
                            out.push(tok);
                        }
                    }
                    out
                } else if has_vl(ds, body) {
                    get_vl_list(ds, body)
                } else {
                    vec![body.to_string()]
                };
                items
                    .into_iter()
                    .map(|v| match pfx {
                        Some("i.") => format!("i.{v}"),
                        Some("c.") => format!("c.{v}"),
                        _ => v,
                    })
                    .collect()
            };
            let mut out: Vec<String> = Vec::new();
            let mut seen_keys: std::collections::HashSet<String> = std::collections::HashSet::new();
            let mut push_dedup = |term: String| {
                let key = if term.contains('#') {
                    let mut parts: Vec<String> = term.split('#').map(|s| s.to_ascii_lowercase()).collect();
                    parts.sort();
                    parts.join("#")
                } else {
                    term.to_ascii_lowercase()
                };
                if seen_keys.insert(key) {
                    out.push(term);
                }
            };
            let mut pos = 0usize;
            let bytes = rhs.as_bytes();
            let mut tokens: Vec<String> = Vec::new();
            while pos < bytes.len() {
                while pos < bytes.len() && bytes[pos].is_ascii_whitespace() {
                    pos += 1;
                }
                if pos >= bytes.len() {
                    break;
                }
                let start = pos;
                let mut depth = 0usize;
                while pos < bytes.len() {
                    let b = bytes[pos];
                    if b == b'(' {
                        depth += 1;
                    } else if b == b')' && depth > 0 {
                        depth -= 1;
                    } else if b.is_ascii_whitespace() && depth == 0 {
                        break;
                    }
                    pos += 1;
                }
                tokens.push(rhs[start..pos].to_string());
            }
            for tok in tokens {
                if let Some((lhs_raw, rhs_raw)) = tok.split_once("##") {
                    let lhs_i = expand_atom(lhs_raw, None);
                    let rhs_i = expand_atom(rhs_raw, None);
                    let rhs_plain = expand_atom(
                        rhs_raw.strip_prefix("c.").unwrap_or(rhs_raw),
                        None,
                    );
                    for a in &lhs_i {
                        push_dedup(a.clone());
                    }
                    for b in &rhs_plain {
                        push_dedup(b.clone());
                    }
                    for a in &lhs_i {
                        for b in &rhs_i {
                            push_dedup(format!("{a}#{b}"));
                        }
                    }
                } else if let Some((lhs_raw, rhs_raw)) = tok.split_once('#') {
                    let lhs_i = expand_atom(lhs_raw, None);
                    let rhs_i = expand_atom(rhs_raw, None);
                    for a in &lhs_i {
                        for b in &rhs_i {
                            push_dedup(format!("{a}#{b}"));
                        }
                    }
                } else {
                    for term in expand_atom(&tok, None) {
                        push_dedup(term);
                    }
                }
            }
            out
        };

        let print_vl_dir = |ds: &Dataset| {
            println!("-------------------------------------------------------------------------------");
            println!("                  Macro  Values  Description");
            println!("-------------------------------------------------------------------------------");
            let sys_set = get_char(ds, "vl_sys_set").is_some();
            let has_dummy = get_char(ds, "vl_has_dummy").as_deref() == Some("1") || has_vl(ds, "vldummy");
            for (sname, sdesc) in SYS_VLS {
                if *sname == "vldummy" && !has_dummy {
                    continue;
                }
                if sys_set || has_vl(ds, sname) {
                    let cnt = get_vl_list(ds, sname).len();
                    println!("{:>23}  {:>6}  {}", format!("${sname}"), cnt, sdesc);
                }
            }
            for uname in get_user_names(ds) {
                let desc = get_char(ds, &format!("vl_label_{uname}")).unwrap_or_default();
                if get_char(ds, &format!("vl_def_{uname}")).is_some() {
                    println!("{:>23}  {:>6}  {}", format!("${uname}"), "", desc);
                } else {
                    let cnt = get_vl_list(ds, &uname).len();
                    println!("{:>23}  {:>6}  {}", format!("${uname}"), cnt, desc);
                }
            }
            println!("-------------------------------------------------------------------------------");
        };

        let var_vl_info = |ds: &Dataset, col: usize| -> (String, usize, f64, f64, usize) {
            let mut n_obs = 0usize;
            let mut all_int = true;
            let mut all_nonneg = true;
            let mut only_01 = true;
            let mut min_v = f64::INFINITY;
            let mut max_v = f64::NEG_INFINITY;
            let mut uniq = std::collections::BTreeSet::<u64>::new();
            for row in &ds.rows {
                if let Cell::Number(v) = row[col] {
                    n_obs += 1;
                    if v < min_v {
                        min_v = v;
                    }
                    if v > max_v {
                        max_v = v;
                    }
                    if v.fract() != 0.0 {
                        all_int = false;
                    }
                    if v < 0.0 {
                        all_nonneg = false;
                    }
                    if v != 0.0 && v != 1.0 {
                        only_01 = false;
                    }
                    let key = if v == 0.0 { 0.0_f64.to_bits() } else { v.to_bits() };
                    uniq.insert(key);
                }
            }
            let kind = if n_obs == 0 {
                "all missing"
            } else if uniq.len() <= 1 {
                "constant"
            } else if only_01 {
                "0 and 1"
            } else if all_int && all_nonneg {
                "integers >=0"
            } else if all_int {
                "integers"
            } else {
                "noninteger"
            };
            (kind.to_string(), uniq.len(), min_v, max_v, n_obs)
        };

        let trimmed = rest.trim();
        let (raw_sub, raw_after) = split_word(trimmed);
        let (sub, after_owned) = if let Some(stripped) = raw_sub.strip_suffix(',') {
            (stripped, format!(",{raw_after}"))
        } else {
            (raw_sub, raw_after.to_string())
        };
        let after = after_owned.as_str();
        let sub_low = sub.to_ascii_lowercase();

        match sub_low.as_str() {
            "set" => {
                let (main, options) = split_comma(after);
                let mut nonotes = false;
                let mut clear_lists = false;
                let mut update_only = false;
                let mut use_dummy = false;
                let mut cat_thresh = 10usize;
                let mut unc_thresh = 100usize;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "nonotes" || low == "nonote" {
                        nonotes = true;
                    } else if low == "clear" {
                        clear_lists = true;
                    } else if low == "update" {
                        update_only = true;
                    } else if low == "dummy" {
                        use_dummy = true;
                    } else if low == "redo" {
                        // reclassifies specified (or all) variables
                    } else if let Some(inner) = parse_paren_option(&opt, &["categorical", "cat"]) {
                        if let Ok(n) = inner.trim().parse::<usize>() {
                            cat_thresh = n;
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["uncertain", "unc"]) {
                        if let Ok(n) = inner.trim().parse::<usize>() {
                            unc_thresh = n;
                        }
                    }
                }
                let has_varlist = !main.trim().is_empty();
                let (mut v_dum, mut v_cat, mut v_cont, mut v_unc, mut v_oth) =
                    if (has_varlist || update_only) && !clear_lists {
                        let ds = self
                            .dataset
                            .as_ref()
                            .ok_or_else(|| rc_err(3, "no data in memory"))?;
                        (
                            get_vl_list(ds, "vldummy"),
                            get_vl_list(ds, "vlcategorical"),
                            get_vl_list(ds, "vlcontinuous"),
                            get_vl_list(ds, "vluncertain"),
                            get_vl_list(ds, "vlother"),
                        )
                    } else {
                        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new())
                    };
                {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    let target_cols: Vec<usize> = if !has_varlist {
                        (0..ds.variables.len()).collect()
                    } else {
                        expand_varlist_columns(ds, main.trim())?
                    };
                    for c in target_cols {
                        let vm = &ds.variables[c];
                        if matches!(
                            vm.storage_type,
                            VariableType::FixedString(_) | VariableType::LongString
                        ) {
                            continue;
                        }
                        if update_only
                            && !clear_lists
                            && (v_dum.contains(&vm.name)
                                || v_cat.contains(&vm.name)
                                || v_cont.contains(&vm.name)
                                || v_unc.contains(&vm.name)
                                || v_oth.contains(&vm.name))
                        {
                            continue;
                        }
                        if has_varlist && !clear_lists {
                            v_dum.retain(|n| n != &vm.name);
                            v_cat.retain(|n| n != &vm.name);
                            v_cont.retain(|n| n != &vm.name);
                            v_unc.retain(|n| n != &vm.name);
                            v_oth.retain(|n| n != &vm.name);
                        }
                        let (kind, n_uniq, min_v, _, n_obs) = var_vl_info(ds, c);
                        if n_obs == 0 || n_uniq <= 1 {
                            v_oth.push(vm.name.clone());
                        } else if use_dummy && kind == "0 and 1" {
                            v_dum.push(vm.name.clone());
                        } else if kind == "noninteger" || min_v < 0.0 {
                            v_cont.push(vm.name.clone());
                        } else if n_uniq <= cat_thresh {
                            v_cat.push(vm.name.clone());
                        } else if n_uniq <= unc_thresh {
                            v_unc.push(vm.name.clone());
                        } else {
                            v_cont.push(vm.name.clone());
                        }
                    }
                }
                let ds = self.dataset.as_mut().unwrap();
                set_char(ds, "vl_sys_set", "1");
                if use_dummy {
                    set_char(ds, "vl_has_dummy", "1");
                    let joined = v_dum.join(" ");
                    set_char(ds, "vl_vldummy", &joined);
                    self.globals.insert("vldummy".to_string(), joined);
                } else if clear_lists {
                    remove_char(ds, "vl_has_dummy");
                    remove_char(ds, "vl_vldummy");
                    self.globals.remove("vldummy");
                }
                for (name, vals) in [
                    ("vlcategorical", &v_cat),
                    ("vlcontinuous", &v_cont),
                    ("vluncertain", &v_unc),
                    ("vlother", &v_oth),
                ] {
                    let joined = vals.join(" ");
                    set_char(ds, &format!("vl_{name}"), &joined);
                    self.globals.insert(name.to_string(), joined);
                }
                if !quiet && !self.options.quiet && !nonotes {
                    print_vl_dir(ds);
                }
                Ok(())
            }
            "dir" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                if !quiet && !self.options.quiet {
                    print_vl_dir(ds);
                }
                Ok(())
            }
            "list" => {
                let (main, options) = split_comma(after);
                let mut show_min = false;
                let mut show_max = false;
                let mut show_obs = false;
                let mut show_user = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "minimum" || low == "min" {
                        show_min = true;
                    } else if low == "maximum" || low == "max" {
                        show_max = true;
                    } else if low == "observations" || low == "obs" {
                        show_obs = true;
                    } else if low == "user" {
                        show_user = true;
                    }
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                // Verify all variables in system lists still exist
                for (sname, _) in SYS_VLS {
                    for vn in get_vl_list(ds, sname) {
                        if ds.variable_index(&vn).is_none() {
                            if !quiet {
                                println!("variable {vn} not found");
                                println!("Run vl rebuild to rebuild vl macros.");
                            }
                            return Err(rc_err(111, format!("variable {vn} not found")));
                        }
                    }
                }
                if quiet || self.options.quiet {
                    return Ok(());
                }
                let main_t = main.trim();
                let show_all = main_t == "(*)";
                let req_vars: Option<Vec<String>> = if main_t.is_empty() || show_all {
                    None
                } else if main_t.starts_with('(') && main_t.ends_with(')') {
                    let inner = &main_t[1..main_t.len() - 1];
                    let cols = expand_varlist_columns(ds, inner.trim())?;
                    Some(cols.into_iter().map(|c| ds.variables[c].name.clone()).collect())
                } else {
                    Some(get_vl_list(ds, main_t))
                };
                if show_all || req_vars.is_some() {
                    let vars_to_show: Vec<String> = match req_vars {
                        Some(v) => v,
                        None => {
                            let mut out = Vec::new();
                            for (sname, _) in SYS_VLS {
                                for v in get_vl_list(ds, sname) {
                                    if !out.contains(&v) {
                                        out.push(v);
                                    }
                                }
                            }
                            out
                        }
                    };
                    let mut hdr = format!(
                        "{:<14} {:<16} {:<14} {:>6}",
                        "Variable", "Macro", "Values", "Levels"
                    );
                    if show_min {
                        hdr.push_str(&format!(" {:>8}", "Min"));
                    }
                    if show_max {
                        hdr.push_str(&format!(" {:>8}", "Max"));
                    }
                    if show_obs {
                        hdr.push_str(&format!(" {:>8}", "Obs"));
                    }
                    println!("{hdr}");
                    for vn in &vars_to_show {
                        let Some(col) = ds.variable_index(vn) else {
                            continue;
                        };
                        let (kind, n_uniq, min_v, max_v, n_obs) = var_vl_info(ds, col);
                        let mut matched_macros: Vec<(String, bool)> = Vec::new();
                        for (sname, _) in SYS_VLS {
                            if get_vl_list(ds, sname).contains(vn) {
                                matched_macros.push((format!("${sname}"), true));
                            }
                        }
                        if show_user || show_all {
                            let mut in_user = false;
                            for uname in get_user_names(ds) {
                                if get_vl_list(ds, &uname).contains(vn) {
                                    matched_macros.push((format!("${uname}"), true));
                                    in_user = true;
                                }
                            }
                            if show_user && !in_user {
                                matched_macros.push(("not in vluser".to_string(), false));
                            }
                        }
                        for (mac, show_kind) in matched_macros {
                            let lvl_str = if kind == "noninteger" {
                                String::new()
                            } else {
                                n_uniq.to_string()
                            };
                            let kind_str = if show_kind { kind.as_str() } else { "" };
                            let mut line =
                                format!("{:<14} {:<16} {:<14} {:>6}", vn, mac, kind_str, lvl_str);
                            if show_min {
                                line.push_str(&format!(" {:>8}", coef_table::fmt_g(min_v, 7)));
                            }
                            if show_max {
                                line.push_str(&format!(" {:>8}", coef_table::fmt_g(max_v, 7)));
                            }
                            if show_obs {
                                line.push_str(&format!(" {:>8}", n_obs));
                            }
                            println!("{line}");
                        }
                    }
                } else {
                    if !show_min && !show_max && !show_obs && !show_user {
                        print_vl_dir(ds);
                    }
                    let mut hdr = format!(
                        "{:<14} {:<16} {:<14} {:>6}",
                        "Variable", "Macro", "Values", "Levels"
                    );
                    if show_min {
                        hdr.push_str(&format!(" {:>8}", "Min"));
                    }
                    if show_max {
                        hdr.push_str(&format!(" {:>8}", "Max"));
                    }
                    if show_obs {
                        hdr.push_str(&format!(" {:>8}", "Obs"));
                    }
                    println!("{hdr}");
                    let mut all_lists: Vec<(String, Vec<String>)> = Vec::new();
                    for (sname, _) in SYS_VLS {
                        all_lists.push(((*sname).to_string(), get_vl_list(ds, sname)));
                    }
                    if show_min || show_max || show_obs {
                        for uname in get_user_names(ds) {
                            all_lists.push((uname.clone(), get_vl_list(ds, &uname)));
                        }
                    }
                    for (lname, vars) in all_lists {
                        for vn in vars {
                            let Some(col) = ds.variable_index(&vn) else {
                                continue;
                            };
                            let (kind, n_uniq, min_v, max_v, n_obs) = var_vl_info(ds, col);
                            let lvl_str = if kind == "noninteger" {
                                String::new()
                            } else {
                                n_uniq.to_string()
                            };
                            let mut line = format!(
                                "{:<14} {:<16} {:<14} {:>6}",
                                vn,
                                format!("${lname}"),
                                kind,
                                lvl_str
                            );
                            if show_min {
                                line.push_str(&format!(" {:>8}", coef_table::fmt_g(min_v, 7)));
                            }
                            if show_max {
                                line.push_str(&format!(" {:>8}", coef_table::fmt_g(max_v, 7)));
                            }
                            if show_obs {
                                line.push_str(&format!(" {:>8}", n_obs));
                            }
                            println!("{line}");
                        }
                    }
                }
                Ok(())
            }
            "create" | "modify" => {
                let (name_raw, expr_raw) = after
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, format!("vl {sub_low} requires '='")))?;
                let name = name_raw.trim().to_string();
                if name.is_empty() {
                    return Err(rc_err(198, format!("vl {sub_low} requires a list name")));
                }
                let (old_vars, new_vars) = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    let old_v = get_vl_list(ds, &name);
                    let new_v = eval_vl_expr(ds, expr_raw.trim())?;
                    (old_v, new_v)
                };
                let ds = self.dataset.as_mut().unwrap();
                let joined = new_vars.join(" ");
                set_char(ds, &format!("vl_{name}"), &joined);
                self.globals.insert(name.clone(), joined);
                if !is_sys(&name) {
                    let mut users = get_user_names(ds);
                    if !users.contains(&name) {
                        users.push(name.clone());
                        set_char(ds, "vl_user", &users.join(" "));
                    }
                }
                if !quiet && !self.options.quiet {
                    if sub_low == "create" {
                        let noun = if new_vars.len() == 1 { "variable" } else { "variables" };
                        println!("note: ${name} initialized with {} {noun}.", new_vars.len());
                    } else {
                        let added = new_vars.iter().filter(|v| !old_vars.contains(v)).count();
                        let removed = old_vars.iter().filter(|v| !new_vars.contains(v)).count();
                        if added > 0 {
                            let noun = if added == 1 { "variable" } else { "variables" };
                            println!("note: {added} {noun} added to ${name}.");
                        } else if removed > 0 {
                            let noun = if removed == 1 { "variable" } else { "variables" };
                            println!("note: {removed} {noun} removed from ${name}.");
                        } else {
                            println!("note: no changes made to ${name}.");
                        }
                    }
                }
                Ok(())
            }
            "label" => {
                let (name, lbl_raw) = split_word(after.trim());
                if name.is_empty() {
                    return Err(rc_err(198, "vl label requires a list name"));
                }
                let lbl = strip_quotes(lbl_raw.trim()).to_string();
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                set_char(ds, &format!("vl_label_{name}"), &lbl);
                Ok(())
            }
            "move" => {
                let parts_t = after.trim();
                let (src_spec, tgt_name) = if parts_t.starts_with('(') {
                    let end = parts_t
                        .find(')')
                        .ok_or_else(|| rc_err(198, "unmatched '(' in vl move"))?;
                    (parts_t[..=end].trim(), parts_t[end + 1..].trim())
                } else {
                    let (a, b) = split_word(parts_t);
                    (a.trim(), b.trim())
                };
                if src_spec.is_empty() || tgt_name.is_empty() {
                    return Err(rc_err(198, "vl move requires <src> <target>"));
                }
                if !is_sys(tgt_name) {
                    return Err(rc_err(
                        198,
                        format!("invalid system variable list '{tgt_name}'"),
                    ));
                }
                let move_vars = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    eval_vl_expr(ds, src_spec)?
                };
                let ds = self.dataset.as_mut().unwrap();
                let mut moved = 0usize;
                let mut deltas: Vec<(String, isize)> = Vec::new();
                for (sname, _) in SYS_VLS {
                    if *sname == tgt_name {
                        continue;
                    }
                    let mut list = get_vl_list(ds, sname);
                    let before = list.len();
                    list.retain(|v| !move_vars.contains(v));
                    let removed = before - list.len();
                    if removed > 0 {
                        let joined = list.join(" ");
                        set_char(ds, &format!("vl_{sname}"), &joined);
                        self.globals.insert((*sname).to_string(), joined);
                        deltas.push(((*sname).to_string(), -(removed as isize)));
                    }
                }
                let mut tgt_list = get_vl_list(ds, tgt_name);
                for v in &move_vars {
                    if !tgt_list.contains(v) {
                        tgt_list.push(v.clone());
                        moved += 1;
                    }
                }
                let joined_tgt = tgt_list.join(" ");
                set_char(ds, &format!("vl_{tgt_name}"), &joined_tgt);
                self.globals.insert(tgt_name.to_string(), joined_tgt);
                if !quiet && !self.options.quiet {
                    let noun_s = if move_vars.len() == 1 { "variable" } else { "variables" };
                    let noun_m = if moved == 1 { "variable" } else { "variables" };
                    println!(
                        "note: {} {noun_s} specified and {moved} {noun_m} moved.",
                        move_vars.len()
                    );
                    println!("  ${tgt_name:<15}  {moved}");
                    for (sn, d) in deltas {
                        println!("  ${sn:<15}  {d}");
                    }
                }
                Ok(())
            }
            "drop" => {
                let (main, options) = split_comma(after);
                let sys_flag = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("system") || o.eq_ignore_ascii_case("sys"));
                let main_t = main.trim();
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                if main_t.starts_with('(') && main_t.ends_with(')') {
                    let inner = &main_t[1..main_t.len() - 1];
                    let to_rm = split_names(inner);
                    let targets: Vec<String> = if sys_flag {
                        SYS_VLS.iter().map(|(s, _)| (*s).to_string()).collect()
                    } else {
                        get_user_names(ds)
                    };
                    for tname in targets {
                        let mut list = get_vl_list(ds, &tname);
                        list.retain(|v| !to_rm.contains(v));
                        let joined = list.join(" ");
                        set_char(ds, &format!("vl_{tname}"), &joined);
                        self.globals.insert(tname, joined);
                    }
                } else {
                    for name in split_names(main_t) {
                        if is_sys(&name) {
                            set_char(ds, &format!("vl_{name}"), "");
                            self.globals.insert(name, String::new());
                        } else {
                            remove_char(ds, &format!("vl_{name}"));
                            remove_char(ds, &format!("vl_label_{name}"));
                            remove_char(ds, &format!("vl_def_{name}"));
                            let mut users = get_user_names(ds);
                            users.retain(|u| u != &name);
                            set_char(ds, "vl_user", &users.join(" "));
                            self.globals.remove(&name);
                        }
                    }
                }
                Ok(())
            }
            "clear" => {
                let (_main, options) = split_comma(after);
                let sys_only = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("system") || o.eq_ignore_ascii_case("sys"));
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                remove_char(ds, "vl_sys_set");
                for (sname, _) in SYS_VLS {
                    remove_char(ds, &format!("vl_{sname}"));
                    self.globals.remove(*sname);
                }
                if !sys_only {
                    for uname in get_user_names(ds) {
                        remove_char(ds, &format!("vl_{uname}"));
                        remove_char(ds, &format!("vl_label_{uname}"));
                        remove_char(ds, &format!("vl_def_{uname}"));
                        self.globals.remove(&uname);
                    }
                    remove_char(ds, "vl_user");
                }
                Ok(())
            }
            "substitute" | "sub" => {
                let (name_raw, rhs_raw) = after
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, "vl substitute requires '='"))?;
                let name = name_raw.trim().to_string();
                let rhs = rhs_raw.trim().to_string();
                let expanded = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    expand_vl_sub_rhs(ds, &rhs).join(" ")
                };
                let ds = self.dataset.as_mut().unwrap();
                set_char(ds, &format!("vl_{name}"), &expanded);
                set_char(ds, &format!("vl_def_{name}"), &rhs);
                if get_char(ds, &format!("vl_label_{name}")).is_none() {
                    set_char(ds, &format!("vl_label_{name}"), "factor-variable list");
                }
                self.globals.insert(name.clone(), expanded);
                let mut users = get_user_names(ds);
                if !users.contains(&name) {
                    users.push(name);
                    set_char(ds, "vl_user", &users.join(" "));
                }
                Ok(())
            }
            "rebuild" => {
                if !quiet && !self.options.quiet {
                    println!("Rebuilding vl macros ...");
                }
                let ds = self.dataset.as_mut().ok_or_else(|| rc_err(3, "no data in memory"))?;
                let existing: std::collections::HashSet<String> =
                    ds.variables.iter().map(|v| v.name.clone()).collect();
                for (sname, _) in SYS_VLS {
                    if has_vl(ds, sname) {
                        let kept: Vec<String> = get_vl_list(ds, sname)
                            .into_iter()
                            .filter(|v| existing.contains(v))
                            .collect();
                        let joined = kept.join(" ");
                        set_char(ds, &format!("vl_{sname}"), &joined);
                        self.globals.insert((*sname).to_string(), joined);
                    }
                }
                let users = get_user_names(ds);
                for uname in &users {
                    if get_char(ds, &format!("vl_def_{uname}")).is_none() {
                        let kept: Vec<String> = get_vl_list(ds, uname)
                            .into_iter()
                            .filter(|v| existing.contains(v))
                            .collect();
                        let joined = kept.join(" ");
                        set_char(ds, &format!("vl_{uname}"), &joined);
                        self.globals.insert(uname.clone(), joined);
                    }
                }
                for uname in &users {
                    if let Some(def) = get_char(ds, &format!("vl_def_{uname}")) {
                        let expanded = expand_vl_sub_rhs(ds, &def).join(" ");
                        set_char(ds, &format!("vl_{uname}"), &expanded);
                        self.globals.insert(uname.clone(), expanded);
                    }
                }
                if !quiet && !self.options.quiet {
                    print_vl_dir(ds);
                }
                Ok(())
            }
            other => Err(subcommand_err("vl", other)),
        }
    }

    /// `[D] infix` fixed-column reader (command-line specs and `.dct` dictionaries).
    pub(super) fn exec_infix(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            }
        }
        if self.dataset.is_some() && self.data_changed && !clear {
            return Err(rc_err(4, "no; data in memory would be lost"));
        }
        let (specs_part, using_part) = split_using_clause(main.trim())
            .map_err(|_| rc_err(198, "infix requires 'using filename'"))?;
        let raw_path = strip_quotes(using_part.trim());
        let specs_t = specs_part.trim();

        #[derive(Clone)]
        struct InfixField {
            name: String,
            ty: VariableType,
            line_num: usize, // 1-based within observation
            col_start: usize, // 1-based inclusive
            col_end: usize,   // 1-based inclusive
        }

        let parse_col_spec = |tok: &str| -> Result<Option<(usize, usize)>, String> {
            if let Some((a, b)) = tok.split_once('-') {
                let (Ok(s), Ok(e)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) else {
                    return Ok(None);
                };
                if s == 0 || e < s {
                    return Err(rc_err(
                        198,
                        format!("infix: invalid column range '{tok}'"),
                    ));
                }
                Ok(Some((s, e)))
            } else {
                let Ok(s) = tok.trim().parse::<usize>() else {
                    return Ok(None);
                };
                if s == 0 {
                    return Err(rc_err(198, "infix: column number must be >= 1"));
                }
                Ok(Some((s, s)))
            }
        };

        let parse_fields = |text: &str| -> Result<(Vec<InfixField>, usize, usize), String> {
            fn split_num(s: &str) -> Option<(&str, usize)> {
                let digit_bytes = s.bytes().rev().take_while(|b| b.is_ascii_digit()).count();
                if digit_bytes == 0 {
                    return None;
                }
                let pos = s.len() - digit_bytes;
                let num = s[pos..].parse::<usize>().ok()?;
                Some((&s[..pos], num))
            }
            let mut fields: Vec<InfixField> = Vec::new();
            let mut first_line = 1usize;
            let mut lines_per_obs = 1usize;
            let mut cur_line = 1usize;
            let mut cur_ty: Option<VariableType> = None;
            let mut tokens: Vec<&str> = Vec::new();
            for line in text.lines() {
                let lt = line.trim();
                if lt.is_empty() || lt.starts_with('*') || lt.starts_with("//") {
                    continue;
                }
                let words: Vec<&str> = lt.split_whitespace().collect();
                if words.len() == 2 && words[1].eq_ignore_ascii_case("first") {
                    if let Ok(n) = words[0].parse::<usize>() {
                        first_line = n.max(1);
                    }
                    continue;
                }
                if words.len() == 2 && words[1].eq_ignore_ascii_case("lines") {
                    if let Ok(n) = words[0].parse::<usize>() {
                        lines_per_obs = n.max(1);
                    }
                    continue;
                }
                for w in words {
                    if let Some(cp) = w.find(':') {
                        if cp + 1 < w.len() {
                            tokens.push(&w[..=cp]);
                            tokens.push(&w[cp + 1..]);
                            continue;
                        }
                    }
                    tokens.push(w);
                }
            }
            let mut i = 0usize;
            while i < tokens.len() {
                let tok = tokens[i];
                if let Some(num_s) = tok.strip_suffix(':') {
                    if let Ok(ln) = num_s.parse::<usize>() {
                        cur_line = ln.max(1);
                        if cur_line > lines_per_obs {
                            lines_per_obs = cur_line;
                        }
                        i += 1;
                        continue;
                    }
                }
                let low = tok.to_ascii_lowercase();
                if low == "byte" {
                    cur_ty = Some(VariableType::Byte);
                    i += 1;
                    continue;
                } else if low == "int" {
                    cur_ty = Some(VariableType::Int);
                    i += 1;
                    continue;
                } else if low == "long" {
                    cur_ty = Some(VariableType::Long);
                    i += 1;
                    continue;
                } else if low == "float" {
                    cur_ty = Some(VariableType::Float);
                    i += 1;
                    continue;
                } else if low == "double" {
                    cur_ty = Some(VariableType::Double);
                    i += 1;
                    continue;
                } else if low == "str" || low == "strl" {
                    cur_ty = Some(VariableType::FixedString(1));
                    i += 1;
                    continue;
                } else if let Some(rest_n) = low.strip_prefix("str") {
                    if let Ok(n) = rest_n.parse::<u16>() {
                        cur_ty = Some(VariableType::FixedString(n.max(1)));
                        i += 1;
                        continue;
                    }
                }
                if i + 2 < tokens.len() {
                    if let Some(num_s) = tokens[i + 1].strip_suffix(':') {
                        if let Ok(ln) = num_s.parse::<usize>() {
                            if let Some((cs, ce)) = parse_col_spec(tokens[i + 2])? {
                                let line_num = ln.max(1);
                                if line_num > lines_per_obs {
                                    lines_per_obs = line_num;
                                }
                                let base_ty = cur_ty.take();
                                if let Some((start_name, end_name)) = tok.split_once('-') {
                                    if let (Some((p1, n1)), Some((p2, n2))) =
                                        (split_num(start_name), split_num(end_name))
                                    {
                                        if p1 == p2 && n2 >= n1 {
                                            let count = n2 - n1 + 1;
                                            let total_w = ce - cs + 1;
                                            if total_w < count || total_w % count != 0 {
                                                return Err(rc_err(
                                                    198,
                                                    format!("infix: column range {cs}-{ce} is not evenly divisible by {count} variables"),
                                                ));
                                            }
                                            let w = total_w / count;
                                            for k in 0..count {
                                                let fc = cs + k * w;
                                                let fe = fc + w - 1;
                                                let ty = match base_ty {
                                                    Some(VariableType::FixedString(_)) => {
                                                        VariableType::FixedString((fe - fc + 1) as u16)
                                                    }
                                                    Some(other) => other,
                                                    None => VariableType::Float,
                                                };
                                                fields.push(InfixField {
                                                    name: format!("{p1}{}", n1 + k),
                                                    ty,
                                                    line_num,
                                                    col_start: fc,
                                                    col_end: fe,
                                                });
                                            }
                                            i += 3;
                                            continue;
                                        }
                                    }
                                }
                                let ty = match base_ty {
                                    Some(VariableType::FixedString(_)) => {
                                        VariableType::FixedString(((ce - cs + 1) as u16).max(1))
                                    }
                                    Some(other) => other,
                                    None => VariableType::Float,
                                };
                                fields.push(InfixField {
                                    name: tok.to_string(),
                                    ty,
                                    line_num,
                                    col_start: cs,
                                    col_end: ce,
                                });
                                i += 3;
                                continue;
                            }
                        }
                    }
                }
                if i + 1 < tokens.len() {
                    if let Some((cs, ce)) = parse_col_spec(tokens[i + 1])? {
                        let base_ty = cur_ty.take();
                        if let Some((start_name, end_name)) = tok.split_once('-') {
                            // Expand numbered range like `q1-q5 7-16` into equal-width fields.
                            if let (Some((p1, n1)), Some((p2, n2))) =
                                (split_num(start_name), split_num(end_name))
                            {
                                if p1 == p2 && n2 >= n1 {
                                    let count = n2 - n1 + 1;
                                    let total_w = ce - cs + 1;
                                    if total_w < count || total_w % count != 0 {
                                        return Err(rc_err(
                                            198,
                                            format!("infix: column range {cs}-{ce} is not evenly divisible by {count} variables"),
                                        ));
                                    }
                                    let w = total_w / count;
                                    for k in 0..count {
                                        let fc = cs + k * w;
                                        let fe = fc + w - 1;
                                        let ty = match base_ty {
                                            Some(VariableType::FixedString(_)) => {
                                                VariableType::FixedString((fe - fc + 1) as u16)
                                            }
                                            Some(other) => other,
                                            None => VariableType::Float,
                                        };
                                        fields.push(InfixField {
                                            name: format!("{p1}{}", n1 + k),
                                            ty,
                                            line_num: cur_line,
                                            col_start: fc,
                                            col_end: fe,
                                        });
                                    }
                                    i += 2;
                                    continue;
                                }
                            }
                        }
                        let ty = match base_ty {
                            Some(VariableType::FixedString(_)) => {
                                VariableType::FixedString(((ce - cs + 1) as u16).max(1))
                            }
                            Some(other) => other,
                            None => VariableType::Float,
                        };
                        fields.push(InfixField {
                            name: tok.to_string(),
                            ty,
                            line_num: cur_line,
                            col_start: cs,
                            col_end: ce,
                        });
                        i += 2;
                        continue;
                    }
                }
                return Err(rc_err(
                    198,
                    format!("infix: invalid or unrecognized specification token '{tok}'"),
                ));
            }
            Ok((fields, first_line, lines_per_obs))
        };

        let (fields, first_line, lines_per_obs, data_lines): (Vec<InfixField>, usize, usize, Vec<String>) =
            if specs_t.is_empty() {
                let mut dct_path = self.resolve_path(raw_path)?;
                if dct_path.extension().is_none() {
                    dct_path.set_extension("dct");
                }
                let content = std::fs::read_to_string(&dct_path)
                    .map_err(|_| rc_err(601, format!("file {} not found", dct_path.display())))?;
                let open = content
                    .find('{')
                    .ok_or_else(|| rc_err(198, "infix dictionary missing '{'"))?;
                let close = content[open + 1..]
                    .find('}')
                    .map(|p| open + 1 + p)
                    .ok_or_else(|| rc_err(198, "infix dictionary missing '}'"))?;
                let header_txt = &content[..open];
                let body_txt = &content[open + 1..close];
                let trailing_txt = {
                    let raw_after = &content[close + 1..];
                    if let Some(nl) = raw_after.find('\n') {
                        if raw_after[..nl].trim().is_empty() {
                            &raw_after[nl + 1..]
                        } else {
                            raw_after
                        }
                    } else {
                        raw_after
                    }
                };
                if !quiet && !self.options.quiet {
                    for line in content[..=close].lines() {
                        println!("{line}");
                    }
                }
                let (flds, fl, lpo) = parse_fields(body_txt)?;
                let data_src = if let Some(pos) = header_txt.to_ascii_lowercase().find("using ") {
                    let ext_raw = strip_quotes(header_txt[pos + 6..].trim());
                    let mut ext_path = self.resolve_path(ext_raw)?;
                    if ext_path.extension().is_none() {
                        ext_path.set_extension("raw");
                    }
                    std::fs::read_to_string(&ext_path).map_err(|_| {
                        rc_err(601, format!("file {} not found", ext_path.display()))
                    })?
                } else {
                    trailing_txt.to_string()
                };
                let dlines: Vec<String> = data_src.lines().map(|l| l.to_string()).collect();
                (flds, fl, lpo, dlines)
            } else {
                let mut data_path = self.resolve_path(raw_path)?;
                if data_path.extension().is_none() {
                    data_path.set_extension("raw");
                }
                let content = std::fs::read_to_string(&data_path)
                    .map_err(|_| rc_err(601, format!("file {} not found", data_path.display())))?;
                let (flds, fl, lpo) = parse_fields(specs_t)?;
                let dlines: Vec<String> = content.lines().map(|l| l.to_string()).collect();
                (flds, fl, lpo, dlines)
            };

        if fields.is_empty() {
            return Err(rc_err(198, "infix dictionary defines no variables"));
        }

        let start_idx = first_line.saturating_sub(1);
        let mut rows: Vec<Vec<Cell>> = Vec::new();
        let mut r_idx = start_idx;
        while r_idx + lines_per_obs <= data_lines.len() {
            if lines_per_obs == 1 && data_lines[r_idx].trim().is_empty() {
                r_idx += 1;
                continue;
            }
            if rows.len() >= self.options.max_obs {
                return Err(rc_err(
                    901,
                    format!(
                        "infix exceeds max_obs ({})",
                        self.options.max_obs
                    ),
                ));
            }
            let obs_lines = &data_lines[r_idx..r_idx + lines_per_obs];
            let mut row = Vec::with_capacity(fields.len());
            for f in &fields {
                let line = obs_lines
                    .get(f.line_num.saturating_sub(1))
                    .map(String::as_str)
                    .unwrap_or("");
                let chars: Vec<char> = line.chars().collect();
                let s0 = f.col_start.saturating_sub(1).min(chars.len());
                let e0 = f.col_end.min(chars.len());
                let slice: String = if s0 < e0 {
                    chars[s0..e0].iter().collect::<String>().trim().to_string()
                } else {
                    String::new()
                };
                let cell = match f.ty {
                    VariableType::FixedString(_) | VariableType::LongString => Cell::String(slice),
                    _ => {
                        if slice.is_empty() || slice == "." {
                            Cell::Missing
                        } else if let Ok(v) = slice.parse::<f64>() {
                            Cell::Number(v)
                        } else {
                            Cell::Missing
                        }
                    }
                };
                row.push(cell);
            }
            rows.push(row);
            r_idx += lines_per_obs;
        }
        let n_obs = rows.len();
        let variables: Vec<VariableMeta> = fields
            .into_iter()
            .map(|f| VariableMeta {
                name: f.name,
                storage_type: f.ty,
                format: match f.ty {
                    VariableType::FixedString(n) => format!("%{}s", n),
                    VariableType::LongString => "%9s".to_string(),
                    VariableType::Byte => "%8.0g".to_string(),
                    VariableType::Int => "%8.0g".to_string(),
                    VariableType::Long => "%12.0g".to_string(),
                    VariableType::Float => "%9.0g".to_string(),
                    VariableType::Double => "%10.0g".to_string(),
                },
                label: String::new(),
                value_label: String::new(),
            })
            .collect();
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        self.data_changed = true;
        if !quiet && !self.options.quiet {
            println!("({n_obs} observations read)");
        }
        Ok(())
    }

    /// `[D] labelbook [lblname-list] [, alpha]`
    pub(super) fn exec_labelbook(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut alpha = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("alpha") {
                alpha = true;
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let req = split_names(main.trim());
        let sets: Vec<_> = if req.is_empty() {
            ds.value_labels.iter().collect()
        } else {
            let mut out = Vec::new();
            for name in &req {
                if let Some(vl) = ds.value_labels.iter().find(|v| v.name() == name) {
                    out.push(vl);
                } else {
                    return Err(rc_err(111, format!("value label {name} not found")));
                }
            }
            out
        };
        if !quiet && !self.options.quiet {
            for vl in &sets {
                let mut entries: Vec<(i32, String)> = vl
                    .entries()
                    .iter()
                    .map(|e| (e.value(), e.label().to_string()))
                    .collect();
                if alpha {
                    entries.sort_by_key(|a| a.1.to_ascii_lowercase());
                } else {
                    entries.sort_by_key(|e| e.0);
                }
                let n = entries.len();
                let non_miss: Vec<&(i32, String)> = entries.iter().filter(|e| e.0 <= 2_147_483_620).collect();
                let n_emiss = n - non_miss.len();
                let (min_v, max_v) = if let (Some(a), Some(b)) = (
                    non_miss.iter().map(|e| e.0).min(),
                    non_miss.iter().map(|e| e.0).max(),
                ) {
                    (a, b)
                } else {
                    (0, 0)
                };
                let gaps = if non_miss.len() > 1 {
                    (max_v as i64 - min_v as i64 + 1) as usize > non_miss.len()
                } else {
                    false
                };
                let min_len = entries.iter().map(|e| e.1.len()).min().unwrap_or(0);
                let max_len = entries.iter().map(|e| e.1.len()).max().unwrap_or(0);
                let full_set: std::collections::HashSet<&str> =
                    entries.iter().map(|e| e.1.as_str()).collect();
                let uniq_full = full_set.len() == n;
                let trunc12: std::collections::HashSet<String> = entries
                    .iter()
                    .map(|e| e.1.chars().take(12).collect::<String>())
                    .collect();
                let uniq_12 = trunc12.len() == n;
                let null_str = entries.iter().any(|e| e.1.is_empty());
                let lead_trail = entries.iter().any(|e| e.1 != e.1.trim());
                let used_vars: Vec<&str> = ds
                    .variables
                    .iter()
                    .filter(|v| v.value_label == vl.name())
                    .map(|v| v.name.as_str())
                    .collect();
                println!("-------------------------------------------------------------------------------");
                println!("Value label {}", vl.name());
                println!("-------------------------------------------------------------------------------");
                println!();
                println!("      Values                                    Labels");
                println!(
                    "           Range: [{min_v},{max_v}]               String length: [{min_len},{max_len}]"
                );
                println!(
                    "               N: {n:<24} Unique at full length: {}",
                    if uniq_full { "yes" } else { "no" }
                );
                println!(
                    "            Gaps: {:<22} Unique at length 12: {}",
                    if gaps { "yes" } else { "no" },
                    if uniq_12 { "yes" } else { "no" }
                );
                println!(
                    "      Missing .*: {n_emiss:<24}           Null string: {}",
                    if null_str { "yes" } else { "no" }
                );
                if lead_trail {
                    println!("                                     Leading/trailing blanks: yes");
                }
                println!();
                println!("      Examples:");
                for (val, lbl) in &entries {
                    if *val > 2_147_483_620 {
                        let offset = (*val - 2_147_483_622) as u8;
                        let code = if *val >= 2_147_483_622 && offset < 26 {
                            format!(".{}", (b'a' + offset) as char)
                        } else {
                            ".".to_string()
                        };
                        println!("             {:>4}  {lbl}", code);
                    } else {
                        println!("             {:>4}  {lbl}", val);
                    }
                }
                println!();
                println!("      Variables: {}", used_vars.join(" "));
                println!();
            }
        }
        let names: Vec<String> = sets.iter().map(|v| v.name().to_string()).collect();
        self.r_results.clear();
        self.r_results
            .insert("names".to_string(), Cell::String(names.join(" ")));
        Ok(())
    }

    /// `[D] pctile newvar = exp [if] [in] [weight] [, nquantiles(#) genp(var) altdef]`
    pub(super) fn exec_pctile_dm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (newvar_raw, rhs_raw) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "pctile requires newvar = exp"))?;
        let newvar = newvar_raw.trim().to_string();
        if newvar.is_empty() {
            return Err(rc_err(198, "pctile requires a new variable name"));
        }
        let mut nq = 2usize;
        let mut genp: Option<String> = None;
        let mut altdef = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["nquantiles", "nquantile", "nq", "n"]) {
                nq = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid nquantiles({inner})")))?;
                if nq < 2 {
                    return Err(rc_err(198, "pctile nquantiles() must be at least 2"));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["genp", "genpercentiles"]) {
                genp = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("altdef") {
                altdef = true;
            } else {
                return Err(rc_err(198, format!("pctile option is not implemented: {opt}")));
            }
        }
        let (rhs_no_w, weight_opt) = split_weight_clause(rhs_raw)?;
        if altdef && weight_opt.is_some() {
            return Err(rc_err(101, "weights not allowed with altdef"));
        }
        let (expr_str, qualifiers) = split_qualifiers(&rhs_no_w)?;
        let (pcts, vals, n_obs, weight_assumed) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            if ds.variable_index(&newvar).is_some() {
                return Err(rc_err(110, format!("variable {newvar} already defined")));
            }
            if let Some(ref gp) = genp {
                if gp == &newvar {
                    return Err(rc_err(110, format!("variable {gp} already defined")));
                }
                if ds.variable_index(gp).is_some() {
                    return Err(rc_err(110, format!("variable {gp} already defined")));
                }
            }
            if nq.saturating_sub(1) > ds.row_count() {
                return Err(rc_err(2001, "insufficient observations"));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut w_assumed = false;
            let w_col = if let Some(ref wc) = weight_opt {
                if rhs_raw.to_ascii_lowercase().contains("[w=") || rhs_raw.to_ascii_lowercase().contains("[w ") {
                    w_assumed = true;
                }
                Some(ds.column_index(&wc.1)?)
            } else {
                None
            };
            let mut pairs: Vec<(f64, f64)> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let env = self.row_env(ds, r);
                let Some(x) = evaluate(expr_str.trim(), &env)?.as_number() else {
                    continue;
                };
                if !x.is_finite() {
                    continue;
                }
                let w = if let Some(wc) = w_col {
                    match ds.rows[r][wc].as_number() {
                        Some(wv) if wv.is_finite() && wv > 0.0 => wv,
                        _ => continue,
                    }
                } else {
                    1.0
                };
                pairs.push((x, w));
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            let total_w: f64 = pairs.iter().map(|p| p.1).sum();
            let k = nq.saturating_sub(1);
            let mut pcts = Vec::with_capacity(k);
            let mut vals = Vec::with_capacity(k);
            if altdef {
                let sorted_x: Vec<f64> = pairs.iter().map(|p| p.0).collect();
                for j in 1..=k {
                    let q = (j as f64) / (nq as f64);
                    pcts.push(100.0 * q);
                    vals.push(quantile_altdef(&sorted_x, q));
                }
            } else {
                for j in 1..=k {
                    let p = 100.0 * (j as f64) / (nq as f64);
                    pcts.push(p);
                    let mut cum = 0.0_f64;
                    let mut val = f64::NAN;
                    for (idx, &(x, w)) in pairs.iter().enumerate() {
                        cum += w;
                        let f = 100.0 * cum / total_w;
                        if f >= p - 1e-12 {
                            if (f - p).abs() < 1e-12 && idx + 1 < pairs.len() {
                                val = (x + pairs[idx + 1].0) / 2.0;
                            } else {
                                val = x;
                            }
                            break;
                        }
                    }
                    vals.push(val);
                }
            }
            (pcts, vals, ds.row_count(), w_assumed)
        };
        if weight_assumed && !quiet && !self.options.quiet {
            println!("(analytic weights assumed)");
        }
        let ds = self.dataset.as_mut().unwrap();
        let mut p_cells = vec![Cell::Missing; n_obs];
        let mut v_cells = vec![Cell::Missing; n_obs];
        for (i, (&p, &v)) in pcts.iter().zip(&vals).enumerate() {
            if i >= n_obs {
                break;
            }
            p_cells[i] = Cell::Number(p);
            v_cells[i] = if v.is_finite() {
                Cell::Number(v)
            } else {
                Cell::Missing
            };
        }
        ds.add_variable(newvar, VariableType::Float, v_cells)?;
        if let Some(gp) = genp {
            ds.add_variable(gp, VariableType::Float, p_cells)?;
        }
        self.data_changed = true;
        Ok(())
    }

    /// `[D] xtile newvar = exp [if] [in] [weight] [, nquantiles(#) cutpoints(var) altdef]`
    pub(super) fn exec_xtile_dm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (newvar_raw, rhs_raw) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "xtile requires newvar = exp"))?;
        let newvar = newvar_raw.trim().to_string();
        if newvar.is_empty() {
            return Err(rc_err(198, "xtile requires a new variable name"));
        }
        let mut nq = 2usize;
        let mut cutpoints_var: Option<String> = None;
        let mut altdef = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["nquantiles", "nquantile", "nq", "n"]) {
                nq = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid nquantiles({inner})")))?;
                if nq < 2 {
                    return Err(rc_err(198, "xtile nquantiles() must be at least 2"));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cutpoints", "cutpoint", "cut"]) {
                cutpoints_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("altdef") {
                altdef = true;
            } else {
                return Err(rc_err(198, format!("xtile option is not implemented: {opt}")));
            }
        }
        let (rhs_no_w, weight_opt) = split_weight_clause(rhs_raw)?;
        if altdef && weight_opt.is_some() {
            return Err(rc_err(101, "weights not allowed with altdef"));
        }
        let (expr_str, qualifiers) = split_qualifiers(&rhs_no_w)?;
        let (out_cells, weight_assumed) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut w_assumed = false;
            let w_col = if let Some(ref wc) = weight_opt {
                if rhs_raw.to_ascii_lowercase().contains("[w=") || rhs_raw.to_ascii_lowercase().contains("[w ") {
                    w_assumed = true;
                }
                Some(ds.column_index(&wc.1)?)
            } else {
                None
            };
            let cuts: Vec<f64> = if let Some(ref cv) = cutpoints_var {
                let c_col = ds.column_index(cv)?;
                let mut cvals: Vec<f64> = ds
                    .rows
                    .iter()
                    .filter_map(|row| row[c_col].as_number().filter(|v| v.is_finite()))
                    .collect();
                cvals.sort_by(|a, b| a.total_cmp(b));
                cvals
            } else {
                let mut pairs: Vec<(f64, f64)> = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let env = self.row_env(ds, r);
                    let Some(x) = evaluate(expr_str.trim(), &env)?.as_number() else {
                        continue;
                    };
                    if !x.is_finite() {
                        continue;
                    }
                    let w = if let Some(wc) = w_col {
                        match ds.rows[r][wc].as_number() {
                            Some(wv) if wv.is_finite() && wv > 0.0 => wv,
                            _ => continue,
                        }
                    } else {
                        1.0
                    };
                    pairs.push((x, w));
                }
                pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let total_w: f64 = pairs.iter().map(|p| p.1).sum();
                let mut cvals = Vec::new();
                if !pairs.is_empty() {
                    if altdef {
                        let sorted_x: Vec<f64> = pairs.iter().map(|p| p.0).collect();
                        for j in 1..nq {
                            cvals.push(quantile_altdef(&sorted_x, (j as f64) / (nq as f64)));
                        }
                    } else {
                        for j in 1..nq {
                            let p = 100.0 * (j as f64) / (nq as f64);
                            let mut cum = 0.0_f64;
                            for (idx, &(x, w)) in pairs.iter().enumerate() {
                                cum += w;
                                let f = 100.0 * cum / total_w;
                                if f >= p - 1e-12 {
                                    let val = if (f - p).abs() < 1e-12 && idx + 1 < pairs.len() {
                                        (x + pairs[idx + 1].0) / 2.0
                                    } else {
                                        x
                                    };
                                    cvals.push(val);
                                    break;
                                }
                            }
                        }
                    }
                }
                cvals
            };
            let mut cells = vec![Cell::Missing; ds.row_count()];
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let env = self.row_env(ds, r);
                if let Some(x) = evaluate(expr_str.trim(), &env)?.as_number() {
                    if x.is_finite() {
                        let q = 1 + cuts.iter().filter(|&&c| x > c).count();
                        cells[r] = Cell::Number(q as f64);
                    }
                }
            }
            (cells, w_assumed)
        };
        if weight_assumed && !quiet && !self.options.quiet {
            println!("(analytic weights assumed)");
        }
        let ds = self.dataset.as_mut().unwrap();
        let max_bin = out_cells
            .iter()
            .filter_map(Cell::as_number)
            .fold(0.0_f64, f64::max);
        let stype = if max_bin <= 100.0 {
            VariableType::Byte
        } else if max_bin <= 32_740.0 {
            VariableType::Int
        } else {
            VariableType::Long
        };
        ds.add_variable(newvar, stype, out_cells)?;
        self.data_changed = true;
        Ok(())
    }

    /// `[D] bcal check|dir|describe|load|create`
    pub(super) fn exec_bcal(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub, after) = split_word(trimmed);
        let sub_low = sub.to_ascii_lowercase();
        match sub_low.as_str() {
            "check" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                for v in &ds.variables {
                    if let Some(cal_name) = v
                        .format
                        .strip_prefix("%tb")
                        .or_else(|| v.format.strip_prefix("%-tb"))
                    {
                        let cname = cal_name.split(':').next().unwrap_or(cal_name).trim();
                        if !cname.is_empty() {
                            let ok = crate::expression::load_stbcal_from_dir(cname, &self.cwd).is_some();
                            if !quiet && !self.options.quiet {
                                if ok {
                                    println!("  %tb{cname}:  defined, used by variable {}", v.name);
                                } else {
                                    println!("  %tb{cname}:  NOT defined, used by variable {}", v.name);
                                }
                            }
                        }
                    }
                }
                Ok(())
            }
            "dir" => {
                let mut found: Vec<std::sync::Arc<crate::expression::BusinessCalendar>> = Vec::new();
                if let Ok(entries) = std::fs::read_dir(&self.cwd) {
                    for e in entries.flatten() {
                        let p = e.path();
                        if p.extension().and_then(|s| s.to_str()) == Some("stbcal") {
                            if let Some(stem) = p.file_stem().and_then(|s| s.to_str()) {
                                if let Some(cal) = crate::expression::load_stbcal_from_dir(stem, &self.cwd) {
                                    found.push(cal);
                                }
                            }
                        }
                    }
                }
                found.sort_by(|a, b| a.name.cmp(&b.name));
                if !quiet && !self.options.quiet {
                    for cal in &found {
                        println!("  {}:  {}", cal.name, cal.file_path);
                    }
                }
                Ok(())
            }
            "describe" | "des" => {
                let cname = after.trim();
                let cal = crate::expression::load_stbcal_from_dir(cname, &self.cwd)
                    .ok_or_else(|| rc_err(601, format!("business calendar {cname} not found")))?;
                if !quiet && !self.options.quiet {
                    let rs = crate::expression::format_with_stata_fmt(cal.range_start, "%td");
                    let re = crate::expression::format_with_stata_fmt(cal.range_end, "%td");
                    println!("  Business calendar {} (format %tb{}):", cal.name, cal.name);
                    println!("    Purpose:  {}", cal.purpose);
                    println!("      Range:  {rs}  {re}");
                    println!("    Omitted:  {} days", cal.omitted_count);
                    println!("   Included:  {} days", cal.included_days.len());
                }
                Ok(())
            }
            "load" => {
                let cname = after.trim();
                crate::expression::load_stbcal_from_dir(cname, &self.cwd)
                    .ok_or_else(|| rc_err(601, format!("business calendar {cname} not found")))?;
                Ok(())
            }
            "webcopy" => {
                if self.options.sandbox {
                    return Err(rc_err(603, "bcal webcopy is disabled in sandbox mode"));
                }
                let (main, options) = split_comma(after);
                let raw_name = strip_quotes(main.trim()).to_string();
                if raw_name.is_empty() {
                    return Err(rc_err(198, "bcal webcopy requires a calendar name"));
                }
                let stem_raw = raw_name.strip_suffix(".stbcal").unwrap_or(&raw_name);
                let base_stem = stem_raw.strip_prefix('_').unwrap_or(stem_raw);
                if !crate::expression::is_safe_bcal_name(base_stem) {
                    return Err(rc_err(198, format!("invalid business calendar name '{raw_name}'")));
                }
                let mut replace = false;
                let mut target_dir = self.cwd.clone();
                for opt in split_option_tokens(options) {
                    if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if opt.eq_ignore_ascii_case("public") {
                        // accepted
                    } else if let Some(inner) = parse_paren_option(&opt, &["dir"]) {
                        let d = strip_quotes(inner.trim());
                        if !d.is_empty() {
                            target_dir = self.resolve_path(d)?;
                        }
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed in bcal webcopy")));
                    }
                }
                let candidates: Vec<String> = if stem_raw.starts_with('_') {
                    vec![format!("{stem_raw}.stbcal"), format!("{base_stem}.stbcal")]
                } else {
                    vec![format!("_{base_stem}.stbcal"), format!("{base_stem}.stbcal")]
                };
                let base_url = "https://www.stata.com/businesscals/r19/files/";
                fs::create_dir_all(&target_dir)
                    .map_err(|e| rc_err(603, format!("could not create directory {}: {e}", target_dir.display())))?;
                let mut chosen: Option<(String, String, PathBuf)> = None;
                let mut last_err = String::new();
                for cand in candidates {
                    let url = format!("{base_url}{cand}");
                    let tmp_path = loop {
                        let candidate = target_dir.join(format!(
                            ".dodo-bcal-tmp-{}-{}.stbcal",
                            std::process::id(),
                            self.temp_counter
                        ));
                        self.temp_counter += 1;
                        match fs::OpenOptions::new()
                            .write(true)
                            .create_new(true)
                            .open(&candidate)
                        {
                            Ok(_) => break candidate,
                            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                            Err(e) => {
                                return Err(rc_err(
                                    603,
                                    format!("could not create temp file in {}: {e}", target_dir.display()),
                                ));
                            }
                        }
                    };
                    let output = std::process::Command::new("curl")
                        .args(["-fsSL", "--connect-timeout", "15", "--max-time", "60", "-o"])
                        .arg(&tmp_path)
                        .arg(&url)
                        .output()
                        .map_err(|err| {
                            let _ = fs::remove_file(&tmp_path);
                            rc_err(603, format!("bcal webcopy: failed to run curl for {url}: {err}"))
                        })?;
                    if output.status.success() {
                        chosen = Some((cand, url, tmp_path));
                        break;
                    } else {
                        let _ = fs::remove_file(&tmp_path);
                        let stderr = String::from_utf8_lossy(&output.stderr);
                        last_err = format!("failed to download {url}: {}", stderr.trim());
                    }
                }
                let Some((fname, url, tmp_path)) = chosen else {
                    return Err(rc_err(601, format!("bcal webcopy: {last_err}")));
                };
                let dest = validate_safe_zip_target(&target_dir, Path::new(&fname))?;
                if fs::symlink_metadata(&dest).is_ok() && !replace {
                    let _ = fs::remove_file(&tmp_path);
                    return Err(rc_err(602, format!("file {fname} already exists")));
                }
                let data = fs::read(&tmp_path).map_err(|e| {
                    let _ = fs::remove_file(&tmp_path);
                    rc_err(603, format!("could not read downloaded {fname}: {e}"))
                })?;
                let _ = fs::remove_file(&tmp_path);
                if let Some(parent) = dest.parent() {
                    if !parent.as_os_str().is_empty() {
                        let _ = fs::create_dir_all(parent);
                    }
                }
                fs::write(&dest, &data)
                    .map_err(|e| rc_err(603, format!("could not write {}: {e}", dest.display())))?;
                let cal_stem = fname.strip_suffix(".stbcal").unwrap_or(&fname);
                let _ = crate::expression::load_stbcal_from_dir(cal_stem, &target_dir);
                self.r_results.clear();
                self.r_results
                    .insert("webfrom".to_string(), Cell::String(url));
                self.r_results
                    .insert("webcalfile".to_string(), Cell::String(fname.clone()));
                self.r_results
                    .insert("webcalname".to_string(), Cell::String(cal_stem.to_string()));
                if !quiet && !self.options.quiet {
                    println!("(business calendar {fname} copied to working directory)");
                }
                Ok(())
            }
            "create" => {
                let (main, options) = split_comma(after);
                let cname = strip_quotes(main.trim()).to_string();
                if cname.is_empty() {
                    return Err(rc_err(198, "bcal create requires a calendar name"));
                }
                if !crate::expression::is_safe_bcal_name(&cname) {
                    return Err(rc_err(198, format!("invalid business calendar name '{cname}'")));
                }
                let mut from_var: Option<String> = None;
                let mut purpose = String::new();
                let mut gen_var: Option<String> = None;
                let mut replace = false;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["from"]) {
                        from_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["purpose", "pur"]) {
                        purpose = strip_quotes(inner.trim()).to_string();
                    } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
                        gen_var = Some(inner.trim().to_string());
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    }
                }
                let fvar = from_var.ok_or_else(|| rc_err(198, "option from() required"))?;
                let (rs, re, included_days, prebuilt_gen_cells) = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    if let Some(ref gv) = gen_var {
                        if gv.is_empty() {
                            return Err(rc_err(198, "generate() requires a variable name"));
                        }
                        if ds.variable_index(gv).is_some() {
                            return Err(rc_err(110, format!("variable {gv} already defined")));
                        }
                    }
                    let col = ds.column_index(&fvar)?;
                    let mut set = std::collections::BTreeSet::<i64>::new();
                    for row in &ds.rows {
                        if let Some(v) = row[col].as_number() {
                            if v.is_finite() {
                                set.insert(v.floor() as i64);
                            }
                        }
                    }
                    if set.is_empty() {
                        return Err(rc_err(2000, "no observations"));
                    }
                    let rs = *set.iter().next().unwrap();
                    let re = *set.iter().next_back().unwrap();
                    if re < rs || re.saturating_sub(rs) > crate::expression::MAX_BCAL_DAYS {
                        return Err(rc_err(
                            198,
                            format!(
                                "business calendar date range exceeds maximum of {} days",
                                crate::expression::MAX_BCAL_DAYS
                            ),
                        ));
                    }
                    let inc: Vec<f64> = set.into_iter().map(|d| d as f64).collect();
                    let gen_cells = if gen_var.is_some() {
                        let tmp_cal = crate::expression::BusinessCalendar {
                            name: cname.clone(),
                            purpose: purpose.clone(),
                            range_start: rs as f64,
                            range_end: re as f64,
                            center_date: inc[0],
                            included_days: inc.clone(),
                            omitted_count: ((re - rs) as usize + 1).saturating_sub(inc.len()),
                            file_path: String::new(),
                        };
                        let cells: Vec<Cell> = ds
                            .rows
                            .iter()
                            .map(|row| match row[col].as_number() {
                                Some(d) => tmp_cal.bofd(d).map(Cell::Number).unwrap_or(Cell::Missing),
                                None => Cell::Missing,
                            })
                            .collect();
                        Some(cells)
                    } else {
                        None
                    };
                    (rs as f64, re as f64, inc, gen_cells)
                };
                let omitted_count = ((re - rs) as usize + 1).saturating_sub(included_days.len());
                let rel_file = Path::new(&cname).with_extension("stbcal");
                let file_path = validate_safe_zip_target(&self.cwd, &rel_file)?;
                if fs::symlink_metadata(&file_path).is_ok() && !replace {
                    return Err(rc_err(602, format!("file {cname}.stbcal already exists")));
                }
                let inc_set: std::collections::BTreeSet<i64> =
                    included_days.iter().map(|d| d.floor() as i64).collect();
                let mut stbcal_text = String::new();
                stbcal_text.push_str("version 19.5\n");
                if !purpose.is_empty() {
                    stbcal_text.push_str(&format!("purpose \"{purpose}\"\n"));
                }
                stbcal_text.push_str("dateformat dmy\n");
                let rs_d = crate::expression::format_with_stata_fmt(rs, "%td");
                let re_d = crate::expression::format_with_stata_fmt(re, "%td");
                let cd_d = crate::expression::format_with_stata_fmt(included_days[0], "%td");
                stbcal_text.push_str(&format!("range {rs_d} {re_d}\n"));
                stbcal_text.push_str(&format!("centerdate {cd_d}\n"));
                for d in (rs.floor() as i64)..=(re.floor() as i64) {
                    if !inc_set.contains(&d) {
                        let ds_fmt = crate::expression::format_with_stata_fmt(d as f64, "%td");
                        stbcal_text.push_str(&format!("omit date {ds_fmt}\n"));
                    }
                }
                // Write atomically via a unique temp file + rename so destination symlinks
                // are never followed and partial files are never left behind.
                let stamp = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|d| d.as_nanos())
                    .unwrap_or(0);
                let mut tmp_path = None;
                for attempt in 0..1000u32 {
                    let p = self.cwd.join(format!(".dodo_bcal_{}_{}_{attempt}.tmp", std::process::id(), stamp));
                    if fs::symlink_metadata(&p).is_err() {
                        tmp_path = Some(p);
                        break;
                    }
                }
                let tmp_path = tmp_path.ok_or_else(|| {
                    rc_err(603, format!("could not create temporary file for {cname}.stbcal"))
                })?;
                let write_res: Result<(), String> = (|| {
                    let mut f = fs::OpenOptions::new()
                        .write(true)
                        .create_new(true)
                        .open(&tmp_path)
                        .map_err(|e| rc_err(603, format!("could not write {}: {e}", file_path.display())))?;
                    f.write_all(stbcal_text.as_bytes())
                        .map_err(|e| rc_err(603, format!("could not write {}: {e}", file_path.display())))?;
                    f.sync_all()
                        .map_err(|e| rc_err(603, format!("could not sync {}: {e}", file_path.display())))?;
                    Ok(())
                })();
                if let Err(e) = write_res {
                    let _ = fs::remove_file(&tmp_path);
                    return Err(e);
                }
                // Re-check destination is not a symlink before renaming over it.
                if let Ok(meta) = fs::symlink_metadata(&file_path) {
                    if meta.file_type().is_symlink() {
                        let _ = fs::remove_file(&tmp_path);
                        return Err(rc_err(
                            603,
                            format!("refusing to write through symlink: {cname}.stbcal"),
                        ));
                    }
                }
                if let Err(e) = fs::rename(&tmp_path, &file_path) {
                    let _ = fs::remove_file(&tmp_path);
                    return Err(rc_err(603, format!("could not write {}: {e}", file_path.display())));
                }
                let cal = crate::expression::BusinessCalendar {
                    name: cname.clone(),
                    purpose: purpose.clone(),
                    range_start: rs,
                    range_end: re,
                    center_date: included_days[0],
                    included_days,
                    omitted_count,
                    file_path: file_path.display().to_string(),
                };
                let canon_path = fs::canonicalize(&file_path).unwrap_or_else(|_| file_path.clone());
                let cal = std::sync::Arc::new(cal);
                crate::expression::cache_business_calendar(&canon_path, std::sync::Arc::clone(&cal));
                if let (Some(ref gv), Some(cells)) = (&gen_var, prebuilt_gen_cells) {
                    let ds = self.dataset.as_mut().unwrap();
                    let stype = if cal.included_days.len() <= 32_740 {
                        VariableType::Int
                    } else {
                        VariableType::Long
                    };
                    ds.add_variable(gv.clone(), stype, cells)?;
                    if let Some(v) = ds.variables.last_mut() {
                        v.format = format!("%tb{cname}");
                    }
                    self.data_changed = true;
                }
                if !quiet && !self.options.quiet {
                    let rs_s = crate::expression::format_with_stata_fmt(cal.range_start, "%td");
                    let re_s = crate::expression::format_with_stata_fmt(cal.range_end, "%td");
                    println!("  Business calendar {} (format %tb{}):", cal.name, cal.name);
                    println!("    Purpose:  {}", cal.purpose);
                    println!("      Range:  {rs_s}  {re_s}");
                    println!("    Omitted:  {} days", cal.omitted_count);
                    println!("   Included:  {} days", cal.included_days.len());
                    if let Some(gv) = gen_var {
                        println!("  Variable {gv} created");
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("bcal", other)),
        }
    }
}
