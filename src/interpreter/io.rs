use super::*;
use crate::output::println;

impl Interpreter {

    pub(super) fn exec_postfile(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(format!("postfile option is not implemented: {opt}"));
            }
        }
        let (before_using, using_file_raw) = split_using_clause(main.trim())?;
        let raw_path = strip_quotes(using_file_raw.trim());
        let mut path = self.resolve_path(raw_path)?;
        if path.extension().is_none() {
            path.set_extension("dta");
        }
        if path.exists() && !replace {
            return Err(format!("file already exists: {} (specify , replace)", path.display()));
        }
        let (handle_name, vars_spec) = split_word(before_using.trim());
        if handle_name.is_empty() {
            return Err("postfile requires a handle name".to_string());
        }
        let variables = parse_postfile_varlist(vars_spec.trim())?;
        self.postfiles.insert(
            handle_name.to_string(),
            PostFileHandle {
                path,
                variables,
                rows: Vec::new(),
            },
        );
        Ok(())
    }

    pub(super) fn exec_post(&mut self, rest: &str) -> Result<(), String> {
        let (handle_name, exprs_str) = split_word(rest.trim());
        let exprs = split_parenthesized_exprs(exprs_str.trim())?;
        let n_cols = self
            .postfiles
            .get(handle_name)
            .ok_or_else(|| format!("postfile handle '{handle_name}' not found"))?
            .variables
            .len();
        if exprs.len() != n_cols {
            return Err(format!(
                "post '{handle_name}': expected {n_cols} expressions, got {}",
                exprs.len()
            ));
        }
        let mut row = Vec::with_capacity(n_cols);
        for expr in &exprs {
            let cell = if let Some(ds) = self.dataset.as_ref() {
                if ds.row_count() > 0 {
                    let env = self.row_env(ds, 0);
                    evaluate(expr, &env)?
                } else {
                    let env = self.scalar_env();
                    evaluate(expr, &env)?
                }
            } else {
                let env = self.scalar_env();
                evaluate(expr, &env)?
            };
            row.push(cell);
        }
        let handle = self.postfiles.get_mut(handle_name).unwrap();
        let coerced: Vec<Cell> = row
            .into_iter()
            .zip(&handle.variables)
            .map(|(c, v)| crate::dataset::coerce_cell(c, v.storage_type))
            .collect();
        handle.rows.push(coerced);
        Ok(())
    }

    pub(super) fn exec_postclose(&mut self, rest: &str) -> Result<(), String> {
        let handle_name = rest.trim();
        let handle = self
            .postfiles
            .remove(handle_name)
            .ok_or_else(|| format!("postfile handle '{handle_name}' not found"))?;
        let ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: handle.variables,
            rows: handle.rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        let temp_path = temp_save_path(&handle.path);
        if let Err(err) = ds.to_dta(&temp_path) {
            let _ = fs::remove_file(&temp_path);
            return Err(err);
        }
        if let Ok(file) = fs::File::open(&temp_path) {
            let _ = file.sync_all();
        }
        fs::rename(&temp_path, &handle.path)
            .map_err(|err| format!("{}: {err}", handle.path.display()))?;
        Ok(())
    }

    pub(super) fn exec_outsheet(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut nonames = false;
        let mut noquote = false;
        let mut nolabel = false;
        let mut delim = "\t".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if low == "nonames" || low == "non" {
                nonames = true;
            } else if low == "noquote" || low == "noq" {
                noquote = true;
            } else if low == "nolabel" || low == "nol" {
                nolabel = true;
            } else if low == "comma" || low == "c" {
                delim = ",".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiter", "delim", "d"]) {
                delim = strip_quotes(inner.trim()).to_string();
            }
        }
        // Extract `using filename` from anywhere in `main`
        let (before_using, after_using) = main
            .split_once(" using ")
            .or_else(|| main.strip_prefix("using ").map(|r| ("", r)))
            .ok_or_else(|| "outsheet requires `using filename`".to_string())?;
        // Split filename from any trailing if/in after `using`
        let after_trim = after_using.trim();
        let (raw_fname, trailing_qual) = if let Some(rest_cq) = after_trim.strip_prefix("`\"") {
            if let Some(end_cq) = rest_cq.find("\"'") {
                (&rest_cq[..end_cq], rest_cq[end_cq + 2..].trim())
            } else {
                (strip_quotes(after_trim), "")
            }
        } else if let Some(rest_q) = after_trim.strip_prefix('"') {
            if let Some(end_q) = rest_q.find('"') {
                (&rest_q[..end_q], rest_q[end_q + 1..].trim())
            } else {
                (strip_quotes(after_trim), "")
            }
        } else {
            let (f, r) = split_word(after_trim);
            (strip_quotes(f), r.trim())
        };
        let combined_main = if trailing_qual.is_empty() {
            before_using.trim().to_string()
        } else {
            format!("{} {}", before_using.trim(), trailing_qual)
        };
        let (varlist_str, qualifiers) = split_qualifiers(&combined_main)?;
        let path = self.resolve_path(raw_fname)?;
        if path.exists() && !replace {
            return Err(format!(
                "file {} already exists; specify replace",
                path.display()
            ));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = if varlist_str.trim().is_empty() {
            (0..ds.variables.len()).collect::<Vec<_>>()
        } else {
            expand_varlist_columns(ds, &varlist_str)?
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut out = String::new();
        if !nonames {
            let hdr: Vec<&str> = cols.iter().map(|&c| ds.variables[c].name.as_str()).collect();
            out.push_str(&hdr.join(&delim));
            out.push('\n');
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let mut fields = Vec::with_capacity(cols.len());
            for &c in &cols {
                let cell = &ds.rows[r][c];
                let s = match cell {
                    Cell::String(st) => {
                        if noquote {
                            st.clone()
                        } else {
                            format!("\"{}\"", st.replace('"', "\"\""))
                        }
                    }
                    Cell::Number(v) => {
                        if !nolabel {
                            let lbl_name = &ds.variables[c].value_label;
                            if !lbl_name.is_empty() {
                                if let Some(lbl_set) =
                                    ds.value_labels.iter().find(|s| s.name() == *lbl_name)
                                {
                                    if (v - v.round()).abs() < 1e-12 {
                                        if let Some(entry) = lbl_set
                                            .entries()
                                            .iter()
                                            .find(|e| e.value() == v.round() as i32)
                                        {
                                            let txt = entry.label();
                                            fields.push(if noquote {
                                                txt.to_string()
                                            } else {
                                                format!("\"{}\"", txt.replace('"', "\"\""))
                                            });
                                            continue;
                                        }
                                    }
                                }
                            }
                        }
                        format_stata_number(*v)
                    }
                    Cell::Missing | Cell::ExtendedMissing(_) => String::new(),
                };
                fields.push(s);
            }
            out.push_str(&fields.join(&delim));
            out.push('\n');
        }
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        fs::write(&path, out).map_err(|e| format!("could not write {}: {e}", path.display()))?;
        Ok(())
    }

    pub(super) fn exec_filefilter(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut from_pat: Option<String> = None;
        let mut to_pat: Option<String> = None;
        let mut replace = false;
        let mut ebcdic2ascii = false;
        let mut ascii2ebcdic = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if low == "ebcdic2ascii" {
                ebcdic2ascii = true;
            } else if low == "ascii2ebcdic" {
                ascii2ebcdic = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["from", "f"]) {
                from_pat = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["to", "t"]) {
                to_pat = Some(strip_quotes(inner.trim()).to_string());
            } else if low == "noreplace" || low == "all" {
                // accepted
            } else {
                return Err(format!("filefilter option is not implemented: {opt}"));
            }
        }
        // Parse two file arguments (possibly quoted)
        let mut files = Vec::new();
        let mut chars = main.trim().chars().peekable();
        while let Some(&ch) = chars.peek() {
            if ch.is_whitespace() {
                chars.next();
                continue;
            }
            if ch == '"' {
                chars.next();
                let mut s = String::new();
                for c in chars.by_ref() {
                    if c == '"' {
                        break;
                    }
                    s.push(c);
                }
                files.push(s);
            } else {
                let mut s = String::new();
                while let Some(&c) = chars.peek() {
                    if c.is_whitespace() {
                        break;
                    }
                    s.push(c);
                    chars.next();
                }
                files.push(s);
            }
        }
        if files.len() < 2 {
            return Err("filefilter requires oldfile and newfile".to_string());
        }
        let src_path = self.resolve_path(&files[0])?;
        let dst_path = self.resolve_path(&files[1])?;
        if dst_path.exists() && !replace {
            return Err(format!(
                "file {} already exists; specify replace",
                dst_path.display()
            ));
        }

        let input_bytes = fs::read(&src_path)
            .map_err(|e| format!("filefilter: could not read {}: {e}", src_path.display()))?;

        let output_bytes: Vec<u8> = if ebcdic2ascii || ascii2ebcdic {
            // Standard IBM CP037 EBCDIC -> ASCII mapping table
            const CP037_TO_ASCII: [u8; 256] = [
                0x00,0x01,0x02,0x03,0x9c,0x09,0x86,0x7f,0x97,0x8d,0x8e,0x0b,0x0c,0x0d,0x0e,0x0f,
                0x10,0x11,0x12,0x13,0x9d,0x85,0x08,0x87,0x18,0x19,0x92,0x8f,0x1c,0x1d,0x1e,0x1f,
                0x80,0x81,0x82,0x83,0x84,0x0a,0x17,0x1b,0x88,0x89,0x8a,0x8b,0x8c,0x05,0x06,0x07,
                0x90,0x91,0x16,0x93,0x94,0x95,0x96,0x04,0x98,0x99,0x9a,0x9b,0x14,0x15,0x9e,0x1a,
                0x20,0xa0,0xe2,0xe4,0xe0,0xe1,0xe3,0xe5,0xe7,0xf1,0xa2,0x2e,0x3c,0x28,0x2b,0x7c,
                0x26,0xe9,0xea,0xeb,0xe8,0xed,0xee,0xef,0xec,0xdf,0x21,0x24,0x2a,0x29,0x3b,0xac,
                0x2d,0x2f,0xc2,0xc4,0xc0,0xc1,0xc3,0xc5,0xc7,0xd1,0xa6,0x2c,0x25,0x5f,0x3e,0x3f,
                0xf8,0xc9,0xca,0xcb,0xc8,0xcd,0xce,0xcf,0xcc,0x60,0x3a,0x23,0x40,0x27,0x3d,0x22,
                0xd8,0x61,0x62,0x63,0x64,0x65,0x66,0x67,0x68,0x69,0xab,0xbb,0xf0,0xfd,0xfe,0xb1,
                0xb0,0x6a,0x6b,0x6c,0x6d,0x6e,0x6f,0x70,0x71,0x72,0xaa,0xba,0xe6,0xb8,0xc6,0xa4,
                0xb5,0x7e,0x73,0x74,0x75,0x76,0x77,0x78,0x79,0x7a,0xa1,0xbf,0xd0,0xdd,0xde,0xae,
                0x5e,0xa3,0xa5,0xb7,0xa9,0xa7,0xb6,0xbc,0xbd,0xbe,0x5b,0x5d,0xaf,0xa8,0xb4,0xd7,
                0x7b,0x41,0x42,0x43,0x44,0x45,0x46,0x47,0x48,0x49,0xad,0xf4,0xf6,0xf2,0xf3,0xf5,
                0x7d,0x4a,0x4b,0x4c,0x4d,0x4e,0x4f,0x50,0x51,0x52,0xb9,0xfb,0xfc,0xf9,0xfa,0xff,
                0x5c,0xf7,0x53,0x54,0x55,0x56,0x57,0x58,0x59,0x5a,0xb2,0xd4,0xd6,0xd2,0xd3,0xd5,
                0x30,0x31,0x32,0x33,0x34,0x35,0x36,0x37,0x38,0x39,0xb3,0xdb,0xdc,0xd9,0xda,0x9f,
            ];
            if ebcdic2ascii {
                input_bytes.iter().map(|&b| CP037_TO_ASCII[b as usize]).collect()
            } else {
                let mut inv = [0u8; 256];
                for (e, &a) in CP037_TO_ASCII.iter().enumerate() {
                    inv[a as usize] = e as u8;
                }
                input_bytes.iter().map(|&b| inv[b as usize]).collect()
            }
        } else {
            let from_raw = from_pat.ok_or_else(|| "filefilter requires from()".to_string())?;
            let to_raw = to_pat.ok_or_else(|| "filefilter requires to()".to_string())?;
            let decode_ff = |raw: &str| -> Vec<u8> {
                let mut out = Vec::new();
                let bytes = raw.as_bytes();
                let mut i = 0;
                while i < bytes.len() {
                    if bytes[i] == b'\\' && i + 1 < bytes.len() {
                        let rem = &raw[i + 1..];
                        if rem.starts_with("BS") {
                            out.push(b'\\');
                            i += 3;
                            continue;
                        } else if rem.starts_with("LQ") {
                            out.push(b'`');
                            i += 3;
                            continue;
                        } else if rem.starts_with("RQ") {
                            out.push(b'\'');
                            i += 3;
                            continue;
                        } else if rem.starts_with('n') || rem.starts_with('U') {
                            out.push(b'\n');
                            i += 2;
                            continue;
                        } else if rem.starts_with('r') || rem.starts_with('M') {
                            out.push(b'\r');
                            i += 2;
                            continue;
                        } else if rem.starts_with('W') {
                            out.extend_from_slice(b"\r\n");
                            i += 2;
                            continue;
                        } else if rem.starts_with('t') {
                            out.push(b'\t');
                            i += 2;
                            continue;
                        } else if rem.starts_with('Q') {
                            out.push(b'"');
                            i += 2;
                            continue;
                        } else if rem.len() >= 3
                            && rem.as_bytes()[2] == b'h'
                            && rem.as_bytes()[..2].iter().all(|c| c.is_ascii_hexdigit())
                        {
                            if let Ok(v) = u8::from_str_radix(&rem[..2], 16) {
                                out.push(v);
                                i += 4;
                                continue;
                            }
                        } else if rem.len() >= 4
                            && rem.as_bytes()[3] == b'd'
                            && rem.as_bytes()[..3].iter().all(|c| c.is_ascii_digit())
                        {
                            if let Ok(v) = rem[..3].parse::<u8>() {
                                out.push(v);
                                i += 5;
                                continue;
                            }
                        }
                    }
                    out.push(bytes[i]);
                    i += 1;
                }
                out
            };

            let from_bytes = decode_ff(&from_raw);
            let to_bytes = decode_ff(&to_raw);
            if from_bytes.is_empty() {
                input_bytes
            } else {
                let mut out = Vec::with_capacity(input_bytes.len());
                let mut i = 0;
                while i < input_bytes.len() {
                    if i + from_bytes.len() <= input_bytes.len()
                        && input_bytes[i..i + from_bytes.len()] == from_bytes[..]
                    {
                        out.extend_from_slice(&to_bytes);
                        i += from_bytes.len();
                    } else {
                        out.push(input_bytes[i]);
                        i += 1;
                    }
                }
                out
            }
        };

        if let Some(parent) = dst_path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        fs::write(&dst_path, output_bytes)
            .map_err(|e| format!("filefilter: could not write {}: {e}", dst_path.display()))?;
        Ok(())
    }

    pub(super) fn exec_insheet(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mapped_opts: Vec<String> = vec!["bindquote(strict)".to_string()];
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                mapped_opts.push("clear".to_string());
            } else if low == "comma" || low == "c" {
                mapped_opts.push("delimiters(\",\")".to_string());
            } else if low == "tab" || low == "t" {
                mapped_opts.push("delimiters(tab)".to_string());
            } else if low == "names" || low == "n" || low == "case" || low == "double" {
                // default behavior / accepted
            } else if low == "nonames" {
                mapped_opts.push("varnames(nonames)".to_string());
            } else if parse_paren_option(&opt, &["delimiter", "delimiters", "delim"]).is_some() {
                mapped_opts.push(opt);
            } else {
                return Err(format!("insheet option is not implemented: {opt}"));
            }
        }
        let import_rest = if mapped_opts.is_empty() {
            format!("delimited {}", main.trim())
        } else {
            format!("delimited {}, {}", main.trim(), mapped_opts.join(" "))
        };
        self.exec_import(&import_rest, quiet)
    }

    /// True for `http://`, `https://` and `ftp://` locations.
    pub(super) fn is_url(s: &str) -> bool {
        let l = s.trim().to_ascii_lowercase();
        l.starts_with("http://") || l.starts_with("https://") || l.starts_with("ftp://")
    }

    /// Reserve a unique temporary file path atomically so concurrent `Interpreter` threads cannot
    /// collide on the same filename.
    fn reserve_temp_file(prefix: &str, ext: Option<&str>) -> Result<PathBuf, String> {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static TMP_COUNTER: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir();
        for _ in 0..64 {
            let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
            let name = match ext {
                Some(e) => format!("{prefix}-{}-{seq}.{e}", std::process::id()),
                None => format!("{prefix}-{}-{seq}", std::process::id()),
            };
            let path = dir.join(name);
            match fs::OpenOptions::new().write(true).create_new(true).open(&path) {
                Ok(_) => return Ok(path),
                Err(err) if err.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(err) => {
                    return Err(rc_err(
                        677,
                        format!("could not create temporary file {}: {err}", path.display()),
                    ));
                }
            }
        }
        Err(rc_err(677, "could not allocate unique temporary file"))
    }

    /// Download `url` to `dst` with `curl` via a temporary file so an existing `dst` is never
    /// clobbered if the download fails.
    pub(super) fn download_url(&self, url: &str, dst: &Path) -> Result<(), String> {
        if self.options.sandbox {
            return Err(rc_err(
                677,
                format!("network access is not allowed in sandbox mode: {url}"),
            ));
        }
        let tmp = Self::reserve_temp_file("dodo-dl", Some("tmp"))?;
        let output = std::process::Command::new("curl")
            .args([
                "-fsSLg",
                "--proto",
                "=http,https,ftp",
                "--proto-redir",
                "=http,https,ftp",
                "--max-time",
                "300",
                "-o",
            ])
            .arg(&tmp)
            .arg("--")
            .arg(url)
            .output()
            .map_err(|err| {
                let _ = fs::remove_file(&tmp);
                rc_err(677, format!("could not run curl to fetch {url}: {err}"))
            })?;
        if !output.status.success() {
            let _ = fs::remove_file(&tmp);
            let stderr = String::from_utf8_lossy(&output.stderr);
            return Err(rc_err(
                677,
                format!("could not download {url}: {}", stderr.trim()),
            ));
        }
        if fs::rename(&tmp, dst).is_err() {
            // Cross-device fallback: remove any pre-existing target (including dangling symlinks)
            // after download succeeds, then copy and clean up.
            if fs::symlink_metadata(dst).is_ok() {
                let _ = fs::remove_file(dst);
            }
            if let Err(err) = fs::copy(&tmp, dst) {
                let _ = fs::remove_file(&tmp);
                return Err(rc_err(603, format!("could not write {}: {err}", dst.display())));
            }
            let _ = fs::remove_file(&tmp);
        }
        Ok(())
    }

    /// If `text` contains a URL (quoted or bare), download it to a temporary file and return the
    /// text with the URL replaced by the local path, plus the temporary path to delete afterwards.
    pub(super) fn stage_url_in_args(
        &mut self,
        text: &str,
        default_ext: Option<&str>,
    ) -> Result<Option<(String, PathBuf)>, String> {
        let lower = text.to_ascii_lowercase();
        let Some(start) = ["http://", "https://", "ftp://"]
            .iter()
            .filter_map(|p| lower.find(p))
            .min()
        else {
            return Ok(None);
        };
        let quoted = text[..start].ends_with('"');
        let end = if quoted {
            text[start..].find('"').map_or(text.len(), |i| start + i)
        } else {
            text[start..]
                .find(|c: char| c.is_whitespace() || c == ',')
                .map_or(text.len(), |i| start + i)
        };
        let url = &text[start..end];
        let path_part = url.split(['?', '#']).next().unwrap_or(url);
        let ext = Path::new(path_part)
            .extension()
            .and_then(|e| e.to_str())
            .filter(|e| e.len() <= 5 && e.chars().all(|c| c.is_ascii_alphanumeric()))
            .or(default_ext);
        let tmp = Self::reserve_temp_file("dodo-url", ext)?;
        if let Err(err) = self.download_url(url, &tmp) {
            let _ = fs::remove_file(&tmp);
            return Err(err);
        }
        let local = tmp.to_string_lossy().to_string();
        let replaced = if quoted {
            format!("{}{}{}", &text[..start], local, &text[end..])
        } else {
            format!("{}\"{}\"{}", &text[..start], local, &text[end..])
        };
        Ok(Some((replaced, tmp)))
    }

    pub(super) fn exec_import(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        let sub_l = sub.to_ascii_lowercase();
        let is_delim = "delimited".starts_with(&sub_l) && sub_l.len() >= 3;
        let is_excel = "excel".starts_with(&sub_l) && sub_l.len() >= 3;
        let is_sas = sub_l == "sas";
        if is_delim || is_excel || is_sas {
            let (main, opts) = split_comma(after.trim());
            let target = strip_quotes(main.trim().trim_start_matches("using").trim());
            if Self::is_url(target) || main.to_ascii_lowercase().contains("://") {
                let default_ext = if is_delim {
                    Some("csv")
                } else if is_sas {
                    Some("sas7bdat")
                } else {
                    None
                };
                if let Some((new_main, tmp)) = self.stage_url_in_args(main, default_ext)? {
                    let new_rest = if opts.is_empty() {
                        format!("{sub} {new_main}")
                    } else {
                        format!("{sub} {new_main}, {opts}")
                    };
                    let result = self.exec_import_local(&new_rest, quiet);
                    let _ = fs::remove_file(&tmp);
                    return result;
                }
            }
        }
        self.exec_import_local(rest, quiet)
    }

    pub(super) fn exec_import_local(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        let sub_l = subcmd.to_ascii_lowercase();
        if "excel".starts_with(&sub_l) && sub_l.len() >= 3 {
            return self.exec_import_excel(after_sub.trim(), quiet);
        }
        if sub_l == "sas" {
            return self.exec_import_sas(after_sub.trim(), quiet);
        }
        if !("delimited".starts_with(&sub_l) && sub_l.len() >= 3) {
            return Err(format!("import {subcmd} is not implemented"));
        }
        let (main, options) = split_comma(after_sub.trim());
        let mut clear = false;
        let mut delim: Option<char> = None;
        let mut delim_collapse = false;
        let mut varnames_opt: Option<bool> = None;
        let mut stringcols_all = false;
        let mut stringcols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut numericcols_all = false;
        let mut numericcols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut rowrange: Option<(usize, Option<usize>)> = None;
        let mut colrange: Option<(usize, Option<usize>)> = None;
        let mut bindquote_strict = false;
        let mut case_preserve = false;
        let mut encoding_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiters", "delimiter", "delim"]) {
                let (delim_part, delim_opts) = split_comma(&inner);
                for dopt in delim_opts.split(|c: char| c.is_whitespace() || c == ',') {
                    if dopt.trim().eq_ignore_ascii_case("collapse") {
                        delim_collapse = true;
                    }
                }
                let d = strip_quotes(delim_part.trim());
                delim = if d.eq_ignore_ascii_case("tab") || d == "\\t" {
                    Some('\t')
                } else {
                    d.chars().next()
                };
            } else if let Some(inner) = parse_paren_option(&opt, &["varnames"]) {
                if inner.eq_ignore_ascii_case("nonames") {
                    varnames_opt = Some(false);
                } else if inner.trim() == "1" {
                    varnames_opt = Some(true);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["rowrange", "rowr"]) {
                let s = inner.trim();
                let (a, b) = if let Some((l, r)) = s.split_once(':') {
                    let start = if l.trim().is_empty() {
                        1usize
                    } else {
                        l.trim()
                            .parse::<usize>()
                            .map_err(|_| crate::errors::rc_err(198, format!("invalid rowrange({s})")))?
                    };
                    let end = if r.trim().is_empty() {
                        None
                    } else {
                        Some(
                            r.trim()
                                .parse::<usize>()
                                .map_err(|_| crate::errors::rc_err(198, format!("invalid rowrange({s})")))?,
                        )
                    };
                    (start.max(1), end)
                } else {
                    let start = s
                        .parse::<usize>()
                        .map_err(|_| crate::errors::rc_err(198, format!("invalid rowrange({s})")))?;
                    (start.max(1), None)
                };
                rowrange = Some((a, b));
            } else if let Some(inner) = parse_paren_option(&opt, &["colrange", "colr"]) {
                let s = inner.trim();
                let (a, b) = if let Some((l, r)) = s.split_once(':') {
                    let start = if l.trim().is_empty() {
                        1usize
                    } else {
                        l.trim()
                            .parse::<usize>()
                            .map_err(|_| crate::errors::rc_err(198, format!("invalid colrange({s})")))?
                    };
                    let end = if r.trim().is_empty() {
                        None
                    } else {
                        Some(
                            r.trim()
                                .parse::<usize>()
                                .map_err(|_| crate::errors::rc_err(198, format!("invalid colrange({s})")))?,
                        )
                    };
                    (start.max(1), end)
                } else {
                    let start = s
                        .parse::<usize>()
                        .map_err(|_| crate::errors::rc_err(198, format!("invalid colrange({s})")))?;
                    (start.max(1), None)
                };
                colrange = Some((a, b));
            } else if let Some(inner) = parse_paren_option(&opt, &["stringcols", "stringc"]) {
                let s = inner.trim();
                if s.eq_ignore_ascii_case("_all") {
                    stringcols_all = true;
                } else {
                    for tok in parse_numlist(s)? {
                        if let Ok(v) = tok.parse::<usize>() {
                            if v >= 1 {
                                stringcols.insert(v);
                            }
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["numericcols", "numericc"]) {
                let s = inner.trim();
                if s.eq_ignore_ascii_case("_all") {
                    numericcols_all = true;
                } else {
                    for tok in parse_numlist(s)? {
                        if let Ok(v) = tok.parse::<usize>() {
                            if v >= 1 {
                                numericcols.insert(v);
                            }
                        }
                    }
                }
            } else if let Some(inner) =
                parse_paren_option(&opt, &["bindquote", "bindquotes", "bindq"])
            {
                let v = inner.trim().to_ascii_lowercase();
                bindquote_strict = v.starts_with("strict") || v == "s";
            } else if let Some(inner) = parse_paren_option(&opt, &["case"]) {
                if inner.trim().to_ascii_lowercase().starts_with("pres") {
                    case_preserve = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["encoding", "enc"]) {
                encoding_opt = Some(strip_quotes(inner.trim()).to_ascii_lowercase());
            } else if parse_paren_option(
                &opt,
                &["stripquote", "stripquotes", "maxquotedrows", "maxq"],
            )
            .is_some()
                || opt.eq_ignore_ascii_case("asdouble")
                || opt.eq_ignore_ascii_case("asfloat")
            {
                // accepted
            } else {
                return Err(format!("import delimited option is not implemented: {opt}"));
            }
        }
        if self.dataset.is_some() && self.data_changed && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }

        let main_trimmed = main.trim();
        let (custom_vars, raw_file) =
            if let Ok((before_u, after_u)) = split_using_clause(main_trimmed) {
                let cv = split_names(before_u.trim());
                (
                    if cv.is_empty() { None } else { Some(cv) },
                    strip_quotes(after_u.trim()).to_string(),
                )
            } else if let Some(after_using) = strip_prefix_word(main_trimmed, "using") {
                (None, strip_quotes(after_using.trim()).to_string())
            } else {
                (None, strip_quotes(main_trimmed).to_string())
            };
        if raw_file.is_empty() {
            return Err("import delimited requires a filename".to_string());
        }
        let mut path = self.resolve_path(&raw_file)?;
        if !path.exists() && path.extension().is_none() {
            for ext in ["csv", "txt", "tsv", "raw"] {
                let cand = path.with_extension(ext);
                if cand.exists() {
                    path = cand;
                    break;
                }
            }
        }
        let raw_bytes = fs::read(&path)
            .map_err(|err| format!("file not found: {}: {err}", path.display()))?;
        let content = decode_delimited_bytes(&raw_bytes, encoding_opt.as_deref());
        let sep = delim.unwrap_or_else(|| {
            let ext_is_tab = path
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("tsv") || e.eq_ignore_ascii_case("tab"));
            if ext_is_tab {
                '\t'
            } else {
                let first_line = content.lines().next().unwrap_or("");
                if first_line.contains('\t') && !first_line.contains(',') {
                    '\t'
                } else {
                    ','
                }
            }
        });

        let mut parsed_rows = if bindquote_strict {
            parse_delimited_records_opts(&content, sep, delim_collapse)
        } else {
            let mut rows_loose = Vec::new();
            for line in content.lines() {
                if line.is_empty() {
                    continue;
                }
                rows_loose.extend(parse_delimited_records_opts(line, sep, delim_collapse));
            }
            rows_loose
        };
        if let Some((r_start, r_end)) = rowrange {
            let start_idx = r_start.saturating_sub(1);
            let end_idx = r_end.unwrap_or(parsed_rows.len()).min(parsed_rows.len());
            if start_idx >= parsed_rows.len() || start_idx >= end_idx {
                parsed_rows.clear();
            } else {
                parsed_rows = parsed_rows[start_idx..end_idx].to_vec();
            }
        }
        if let Some((c_start, c_end)) = colrange {
            let start_idx = c_start.saturating_sub(1);
            for row in &mut parsed_rows {
                let end_idx = c_end.unwrap_or(row.len()).min(row.len());
                if start_idx >= row.len() || start_idx >= end_idx {
                    row.clear();
                } else {
                    *row = row[start_idx..end_idx].to_vec();
                }
            }
        }
        if parsed_rows.is_empty() {
            return Err(format!("{}: empty delimited file", path.display()));
        }

        let varnames_first_row = match varnames_opt {
            Some(explicit) => explicit,
            None => {
                if custom_vars.is_some() || rowrange.is_some() {
                    false
                } else {
                    // Stata [D] import delimited auto-detection:
                    // - all-numeric first row is data
                    // - single-column space-delimited row with numeric tokens is data
                    // - explicit space-delimited (`delimiters(" ", collapse)`) row mixing spaced text & numbers is data
                    // - CSV/TSV header rows like `id,2019,2020` or `Country name,2019,2020` remain headers!
                    let first = &parsed_rows[0];
                    let has_nonempty = first.iter().any(|s| !s.trim().is_empty());
                    let all_numeric = has_nonempty
                        && first.iter().all(|s| {
                            let t = s.trim();
                            t.is_empty() || t == "." || t.parse::<f64>().is_ok_and(f64::is_finite)
                        });
                    let has_spaced_and_num = sep == ' '
                        && first.iter().any(|s| s.trim().contains(' '))
                        && first.iter().any(|s| {
                            let t = s.trim();
                            !t.is_empty() && t.parse::<f64>().is_ok_and(f64::is_finite)
                        });
                    let looks_like_space_data = first.len() == 1
                        && first[0]
                            .split_whitespace()
                            .any(|tok| tok.parse::<f64>().is_ok_and(f64::is_finite));
                    !(all_numeric || has_spaced_and_num || looks_like_space_data)
                }
            }
        };
        let max_cols = parsed_rows.iter().map(Vec::len).max().unwrap_or(0);
        let (raw_headers, data_rows): (Vec<String>, &[Vec<String>]) = if varnames_first_row {
            let mut hdrs = parsed_rows[0].clone();
            while hdrs.len() < max_cols {
                hdrs.push(format!("v{}", hdrs.len() + 1));
            }
            (hdrs, &parsed_rows[1..])
        } else {
            ((1..=max_cols).map(|i| format!("v{i}")).collect(), &parsed_rows[..])
        };
        let ncols = raw_headers.len();
        let var_names = if let Some(cv) = custom_vars {
            cv
        } else if case_preserve {
            let mut used = std::collections::HashSet::new();
            raw_headers
                .iter()
                .enumerate()
                .map(|(idx, raw)| {
                    let mut clean: String = raw
                        .trim()
                        .chars()
                        .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
                        .collect();
                    if clean.is_empty() || clean.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                        clean = format!("v{}", idx + 1);
                    }
                    if clean.len() > 32 {
                        clean.truncate(32);
                    }
                    let mut candidate = clean.clone();
                    let mut suffix = 1usize;
                    while !used.insert(candidate.clone()) {
                        suffix += 1;
                        candidate = format!("{clean}_{suffix}");
                    }
                    candidate
                })
                .collect()
        } else {
            sanitize_var_names(&raw_headers)
        };
        let mut variables: Vec<VariableMeta> = Vec::with_capacity(ncols);
        let mut columns: Vec<Vec<Cell>> = Vec::with_capacity(ncols);
        for (c, vname) in var_names.iter().enumerate() {
            let col_1based = c + 1;
            let force_string = stringcols_all || stringcols.contains(&col_1based);
            let force_numeric = numericcols_all || numericcols.contains(&col_1based);
            let mut all_numeric = !force_string;
            let mut max_str_len = 1usize;
            for r in data_rows {
                let raw = r.get(c).map(String::as_str).unwrap_or("").trim();
                max_str_len = max_str_len.max(raw.len());
                if !force_numeric
                    && !raw.is_empty()
                    && raw != "."
                    && !raw.parse::<f64>().is_ok_and(f64::is_finite)
                {
                    all_numeric = false;
                }
            }
            let col_label = if varnames_first_row {
                let raw_h = raw_headers.get(c).map(|s| s.trim()).unwrap_or("");
                if !raw_h.is_empty() && raw_h != vname.as_str() {
                    raw_h.to_string()
                } else {
                    String::new()
                }
            } else {
                String::new()
            };
            if all_numeric || force_numeric {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| {
                        let raw = r.get(c).map(String::as_str).unwrap_or("").trim();
                        if raw.is_empty() || raw == "." {
                            Cell::Missing
                        } else if let Ok(v) = raw.parse::<f64>() {
                            if v.is_finite() {
                                Cell::Number(v)
                            } else {
                                Cell::Missing
                            }
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                let infer_num_type = |vals: &[Cell]| -> VariableType {
                    let mut all_int = true;
                    let mut min_v = f64::INFINITY;
                    let mut max_v = f64::NEG_INFINITY;
                    let mut has_any = false;
                    for cell in vals {
                        if let Cell::Number(v) = *cell {
                            has_any = true;
                            if v.fract() != 0.0 {
                                all_int = false;
                                break;
                            }
                            if v < min_v {
                                min_v = v;
                            }
                            if v > max_v {
                                max_v = v;
                            }
                        }
                    }
                    if !has_any || !all_int {
                        return VariableType::Double;
                    }
                    if min_v >= -127.0 && max_v <= 100.0 {
                        VariableType::Byte
                    } else if min_v >= -32767.0 && max_v <= 32740.0 {
                        VariableType::Int
                    } else if min_v >= -2_147_483_647.0 && max_v <= 2_147_483_620.0 {
                        VariableType::Long
                    } else {
                        VariableType::Double
                    }
                };
                let stype = {
                    let inferred = infer_num_type(&vals);
                    if force_numeric && matches!(inferred, VariableType::Byte) {
                        VariableType::Int
                    } else {
                        inferred
                    }
                };
                let fmt = match stype {
                    VariableType::Byte | VariableType::Int | VariableType::Long => "%8.0g".to_string(),
                    _ => default_format(stype).to_string(),
                };
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: fmt,
                    label: col_label,
                    value_label: String::new(),
                });
                columns.push(vals);
            } else {
                let width = max_str_len.min(2045) as u16;
                let stype = VariableType::FixedString(width);
                let fmt = if width > 9 {
                    format!("%{width}s")
                } else {
                    "%9s".to_string()
                };
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| Cell::String(r.get(c).cloned().unwrap_or_default()))
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: fmt,
                    label: col_label,
                    value_label: String::new(),
                });
                columns.push(vals);
            }
        }

        let nrows = data_rows.len();
        let mut rows = Vec::with_capacity(nrows);
        for r in 0..nrows {
            let mut row = Vec::with_capacity(ncols);
            for col in &columns {
                row.push(col[r].clone());
            }
            rows.push(row);
        }

        if !quiet {
            let vw = if ncols == 1 { "var" } else { "vars" };
            println!("({ncols} {vw}, {nrows} obs)");
        }
        self.data_changed = true;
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
        Ok(())
    }

    /// `[D] infile`: read free-format ASCII/tab-delimited data either via a `.dct`
    /// dictionary (`infile using dictfile [, using(datafile) clear]`) or directly
    /// (`infile [type] varname ... using datafile [, clear]`).
    pub(super) fn exec_infile(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        let mut automatic = false;
        let mut override_data_file: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["using"]) {
                override_data_file = Some(strip_quotes(inner.trim()).to_string());
            } else if opt.eq_ignore_ascii_case("automatic") {
                automatic = true;
            } else {
                return Err(rc_err(
                    198,
                    format!("infile option is not implemented: {opt}"),
                ));
            }
        }
        let existing_empty = self
            .dataset
            .as_ref()
            .is_some_and(|ds| ds.variables.is_empty() && ds.rows.is_empty());
        if self.dataset.is_some() && self.data_changed && !clear && !existing_empty {
            return Err("data already in memory; specify , clear".to_string());
        }
        let mut value_label_maps: std::collections::BTreeMap<String, Vec<(i32, String)>> = self
            .dataset
            .as_ref()
            .map(|ds| {
                ds.value_labels
                    .iter()
                    .map(|vl| {
                        let ents = vl
                            .entries()
                            .iter()
                            .map(|e| (e.value(), e.label().to_string()))
                            .collect();
                        (vl.name().to_string(), ents)
                    })
                    .collect()
            })
            .unwrap_or_default();
        let parse_type = |tok: &str| -> Option<VariableType> {
            match tok.to_ascii_lowercase().as_str() {
                "byte" => Some(VariableType::Byte),
                "int" => Some(VariableType::Int),
                "long" => Some(VariableType::Long),
                "float" => Some(VariableType::Float),
                "double" => Some(VariableType::Double),
                "strl" => Some(VariableType::LongString),
                "str" => Some(VariableType::FixedString(1)),
                s if s.starts_with("str") => s[3..]
                    .parse::<u16>()
                    .ok()
                    .filter(|&n| n >= 1)
                    .map(VariableType::FixedString),
                _ => None,
            }
        };

        let main_trimmed = main.trim();
        let mut free_format_mode = false;
        let mut slot_plan: Vec<Option<usize>> = Vec::new();
        let mut qualifiers = Qualifiers::default();
        let (variables, data_text, first_line) = if let Some(after_using) =
            strip_prefix_word(main_trimmed, "using")
        {
            let raw_dct = strip_quotes(after_using.trim());
            let mut dct_path = self.resolve_path(raw_dct)?;
            if !dct_path.exists() && dct_path.extension().is_none() {
                dct_path.set_extension("dct");
            }
            let dct_text = fs::read_to_string(&dct_path)
                .map_err(|e| rc_err(601, format!("file {} not found: {e}", dct_path.display())))?;
            let brace_open = dct_text
                .find('{')
                .ok_or_else(|| rc_err(613, "invalid infile dictionary: missing '{'"))?;
            let brace_close = dct_text
                .rfind('}')
                .ok_or_else(|| rc_err(613, "invalid infile dictionary: missing '}'"))?;
            let header = &dct_text[..brace_open];
            let body = &dct_text[brace_open + 1..brace_close];
            let trailing_data = &dct_text[brace_close + 1..];

            let mut data_file_from_dct: Option<String> = None;
            if let Some(idx) = header.to_ascii_lowercase().find("using") {
                let after_u = header[idx + 5..].trim();
                if !after_u.is_empty() {
                    data_file_from_dct = Some(strip_quotes(after_u).to_string());
                }
            }

            let mut first_line: usize = 1;
            let mut variables: Vec<VariableMeta> = Vec::new();
            for raw_line in body.lines() {
                let line = raw_line.trim();
                if line.is_empty() || line.starts_with('*') || line.starts_with("//") {
                    continue;
                }
                let low = line.to_ascii_lowercase();
                if let Some(arg) = low
                    .strip_prefix("_first(")
                    .and_then(|s| s.strip_suffix(')'))
                {
                    if let Ok(n) = arg.trim().parse::<usize>() {
                        first_line = n.max(1);
                    }
                    continue;
                }
                let (first_tok, rest1) = split_word(line);
                let (stype, rest_after_type) = if let Some(vt) = parse_type(first_tok) {
                    (vt, rest1.trim())
                } else {
                    (VariableType::Float, line)
                };
                let (vname, rest_after_var) = split_word(rest_after_type);
                if vname.is_empty() {
                    continue;
                }
                let rest_t = rest_after_var.trim();
                if rest_t.is_empty() {
                    variables.push(VariableMeta {
                        name: vname.to_string(),
                        storage_type: stype,
                        format: default_format(stype).to_string(),
                        label: String::new(),
                        value_label: String::new(),
                    });
                } else if rest_t.starts_with('"') || rest_t.starts_with('\'') {
                    variables.push(VariableMeta {
                        name: vname.to_string(),
                        storage_type: stype,
                        format: default_format(stype).to_string(),
                        label: strip_quotes(rest_t).to_string(),
                        value_label: String::new(),
                    });
                } else {
                    // Multiple bare variable names on one line (e.g. `acc_rate spdlimit acc_pts`)
                    variables.push(VariableMeta {
                        name: vname.to_string(),
                        storage_type: stype,
                        format: default_format(stype).to_string(),
                        label: String::new(),
                        value_label: String::new(),
                    });
                    let mut cur_t = stype;
                    for tok in rest_t.split_whitespace() {
                        if let Some(vt) = parse_type(tok) {
                            cur_t = vt;
                        } else {
                            variables.push(VariableMeta {
                                name: tok.to_string(),
                                storage_type: cur_t,
                                format: default_format(cur_t).to_string(),
                                label: String::new(),
                                value_label: String::new(),
                            });
                        }
                    }
                }
            }
            if variables.is_empty() {
                return Err(rc_err(613, "infile dictionary defines no variables"));
            }

            let data_text = if let Some(data_file_raw) = override_data_file.or(data_file_from_dct) {
                let mut data_path = {
                    let p = Path::new(&data_file_raw);
                    if p.is_absolute() {
                        p.to_path_buf()
                    } else if let Some(parent) = dct_path.parent() {
                        let rel = parent.join(p);
                        if rel.exists() {
                            rel
                        } else {
                            self.resolve_path(&data_file_raw)?
                        }
                    } else {
                        self.resolve_path(&data_file_raw)?
                    }
                };
                if !data_path.exists() && data_path.extension().is_none() {
                    data_path.set_extension("raw");
                }
                if self.options.sandbox {
                    let raw_p = Path::new(&data_file_raw);
                    if raw_p.is_absolute()
                        || raw_p
                            .components()
                            .any(|c| matches!(c, std::path::Component::ParentDir))
                    {
                        return Err(rc_err(
                            603,
                            format!("sandbox: access to '{data_file_raw}' denied"),
                        ));
                    }
                    let root_canon = fs::canonicalize(&self.options.workdir)
                        .map_err(|e| rc_err(603, format!("sandbox workdir error: {e}")))?;
                    if let Ok(canon) = fs::canonicalize(&data_path) {
                        if !canon.starts_with(&root_canon) {
                            return Err(rc_err(
                                603,
                                format!("sandbox: '{data_file_raw}' escapes working directory"),
                            ));
                        }
                    }
                }
                fs::read_to_string(&data_path).map_err(|e| {
                    rc_err(601, format!("file {} not found: {e}", data_path.display()))
                })?
            } else {
                trailing_data.to_string()
            };
            if !quiet {
                println!("infile dictionary {{");
                for raw_line in body.lines() {
                    let l = raw_line.trim_end();
                    if !l.trim().is_empty() {
                        println!("{l}");
                    }
                }
                println!("}}");
            }
            (variables, data_text, first_line)
        } else {
            free_format_mode = true;
            let (before_using_raw, after_using) = split_using_clause(main_trimmed)
                .map_err(|_| rc_err(198, "infile requires 'using <filename>'"))?;
            let (before_using, parsed_q) = split_qualifiers(before_using_raw.trim())?;
            qualifiers = parsed_q;
            let raw_file = strip_quotes(after_using.trim());
            let mut data_path = self.resolve_path(raw_file)?;
            if !data_path.exists() && data_path.extension().is_none() {
                data_path.set_extension("raw");
            }
            let expand_infile_name = |raw: &str| -> Vec<String> {
                if let Some((a, b)) = raw.split_once('-') {
                    let a_t = a.trim();
                    let b_t = b.trim();
                    let pa: String = a_t.chars().take_while(|c| !c.is_ascii_digit()).collect();
                    let pb: String = b_t.chars().take_while(|c| !c.is_ascii_digit()).collect();
                    let na = a_t[pa.len()..].parse::<usize>().ok();
                    let nb = b_t[pb.len()..].parse::<usize>().ok();
                    if !pa.is_empty() && pa == pb {
                        if let (Some(sa), Some(sb)) = (na, nb) {
                            if sa <= sb {
                                return (sa..=sb).map(|i| format!("{pa}{i}")).collect();
                            }
                        }
                    }
                }
                vec![raw.to_string()]
            };
            let mut variables: Vec<VariableMeta> = Vec::new();
            let push_var = |vars: &mut Vec<VariableMeta>,
                            plan: &mut Vec<Option<usize>>,
                            raw_spec: &str,
                            vt: VariableType| {
                let (vname, vlab) = match raw_spec.split_once(':') {
                    Some((n, l)) => (n.trim(), l.trim()),
                    None => (raw_spec.trim(), ""),
                };
                if vname.is_empty() {
                    return;
                }
                let fmt = match vt {
                    VariableType::FixedString(w) => format!("%{w}s"),
                    other => default_format(other).to_string(),
                };
                let idx = vars.len();
                vars.push(VariableMeta {
                    name: vname.to_string(),
                    storage_type: vt,
                    format: fmt,
                    label: String::new(),
                    value_label: vlab.to_string(),
                });
                plan.push(Some(idx));
            };
            // Tokenize keeping `(...)` attached or separate so `double(v1-v3)` and `byte (a b c)` both work.
            let chars: Vec<char> = before_using.chars().collect();
            let mut pos = 0usize;
            let mut cur_type = VariableType::Float;
            let mut type_sticky_once = false;
            while pos < chars.len() {
                while pos < chars.len() && chars[pos].is_whitespace() {
                    pos += 1;
                }
                if pos >= chars.len() {
                    break;
                }
                let start = pos;
                while pos < chars.len()
                    && !chars[pos].is_whitespace()
                    && chars[pos] != '('
                    && chars[pos] != ')'
                {
                    pos += 1;
                }
                let tok: String = chars[start..pos].iter().collect();
                while pos < chars.len() && chars[pos].is_whitespace() {
                    pos += 1;
                }
                if pos < chars.len() && chars[pos] == '(' {
                    // Parenthesized group: `tok(inner)` or `tok (inner)`.
                    pos += 1;
                    let gstart = pos;
                    while pos < chars.len() && chars[pos] != ')' {
                        pos += 1;
                    }
                    let inner: String = chars[gstart..pos].iter().collect();
                    if pos < chars.len() && chars[pos] == ')' {
                        pos += 1;
                    }
                    if tok.eq_ignore_ascii_case("_skip") {
                        let n = inner.trim().parse::<usize>().unwrap_or(1);
                        for _ in 0..n {
                            slot_plan.push(None);
                        }
                    } else if let Some(vt) = parse_type(&tok) {
                        for item in inner.split_whitespace() {
                            for expanded in expand_infile_name(item) {
                                push_var(&mut variables, &mut slot_plan, &expanded, vt);
                            }
                        }
                        cur_type = VariableType::Float;
                        type_sticky_once = false;
                    }
                } else if tok.eq_ignore_ascii_case("_skip") {
                    slot_plan.push(None);
                } else if let Some(vt) = parse_type(&tok) {
                    cur_type = vt;
                    type_sticky_once = true;
                } else if !tok.is_empty() {
                    let vt = cur_type;
                    for expanded in expand_infile_name(&tok) {
                        push_var(&mut variables, &mut slot_plan, &expanded, vt);
                    }
                    if type_sticky_once {
                        cur_type = VariableType::Float;
                        type_sticky_once = false;
                    }
                }
            }
            if variables.is_empty() {
                return Err(rc_err(198, "infile requires a varlist"));
            }
            let data_text = fs::read_to_string(&data_path).map_err(|e| {
                rc_err(601, format!("file {} not found: {e}", data_path.display()))
            })?;
            (variables, data_text, 1usize)
        };

        let nvars = variables.len();
        let mut rows: Vec<Vec<Cell>> = Vec::new();
        let mut parse_cell = |vmeta: &VariableMeta, raw: &str| -> Cell {
            match vmeta.storage_type {
                VariableType::FixedString(_) | VariableType::LongString => {
                    Cell::String(raw.to_string())
                }
                _ => {
                    let t = raw.trim();
                    if t.is_empty() || t == "." {
                        Cell::Missing
                    } else if let Ok(v) = t.parse::<f64>() {
                        if v.is_finite() {
                            Cell::Number(v)
                        } else {
                            Cell::Missing
                        }
                    } else if !vmeta.value_label.is_empty() {
                        let lbl_name = &vmeta.value_label;
                        if let Some(ents) = value_label_maps.get(lbl_name) {
                            if let Some((code, _)) = ents.iter().find(|(_, s)| s == t) {
                                return Cell::Number(*code as f64);
                            }
                        }
                        if automatic {
                            let ents = value_label_maps.entry(lbl_name.clone()).or_default();
                            let next_code = ents.iter().map(|(c, _)| *c).max().unwrap_or(0) + 1;
                            ents.push((next_code, t.to_string()));
                            Cell::Number(next_code as f64)
                        } else {
                            Cell::Missing
                        }
                    } else {
                        Cell::Missing
                    }
                }
            }
        };

        if free_format_mode && !data_text.contains('\t') {
            // Free-format stream tokenizer: whitespace and commas separate values;
            // consecutive commas emit empty/missing fields; rows span across newlines.
            let mut tokens: Vec<String> = Vec::new();
            let chars: Vec<char> = data_text.chars().collect();
            let mut i = 0usize;
            while i < chars.len() {
                while i < chars.len() && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= chars.len() {
                    break;
                }
                if chars[i] == ',' {
                    tokens.push(String::new());
                    i += 1;
                    continue;
                }
                let val = if chars[i] == '"' || chars[i] == '\'' {
                    let quote = chars[i];
                    i += 1;
                    let mut s = String::new();
                    while i < chars.len() && chars[i] != quote {
                        s.push(chars[i]);
                        i += 1;
                    }
                    if i < chars.len() && chars[i] == quote {
                        i += 1;
                    }
                    s
                } else {
                    let mut s = String::new();
                    while i < chars.len() && !chars[i].is_whitespace() && chars[i] != ',' {
                        s.push(chars[i]);
                        i += 1;
                    }
                    s
                };
                tokens.push(val);
                while i < chars.len() && (chars[i] == ' ' || chars[i] == '\t') {
                    i += 1;
                }
                if i < chars.len() && chars[i] == ',' {
                    i += 1;
                    // Trailing comma followed by another comma means an empty field next loop.
                }
            }
            let nslots = slot_plan.len().max(1);
            let mut ti = 0usize;
            while ti < tokens.len() {
                let mut row = vec![Cell::Missing; nvars];
                for s in 0..nslots {
                    let raw = tokens.get(ti + s).map(String::as_str).unwrap_or("");
                    if let Some(Some(vidx)) = slot_plan.get(s) {
                        row[*vidx] = parse_cell(&variables[*vidx], raw);
                    }
                }
                rows.push(row);
                ti += nslots;
            }
        } else {
            for raw_line in data_text.lines().skip(first_line.saturating_sub(1)) {
                if raw_line.trim().is_empty() {
                    continue;
                }
                let fields: Vec<String> = if raw_line.contains('\t') {
                    parse_delimited_records(raw_line, '\t')
                        .into_iter()
                        .next()
                        .unwrap_or_default()
                } else {
                    let mut out = Vec::new();
                    let mut chars = raw_line.chars().peekable();
                    while let Some(&ch) = chars.peek() {
                        if ch.is_whitespace() {
                            chars.next();
                            continue;
                        }
                        if ch == '"' || ch == '\'' {
                            let quote = ch;
                            chars.next();
                            let mut s = String::new();
                            for c in chars.by_ref() {
                                if c == quote {
                                    break;
                                }
                                s.push(c);
                            }
                            out.push(s);
                        } else {
                            let mut s = String::new();
                            while let Some(&c) = chars.peek() {
                                if c.is_whitespace() {
                                    break;
                                }
                                s.push(c);
                                chars.next();
                            }
                            out.push(s);
                        }
                    }
                    out
                };
                let mut row = vec![Cell::Missing; nvars];
                if !slot_plan.is_empty() {
                    for (s, target) in slot_plan.iter().enumerate() {
                        if let Some(vidx) = target {
                            let raw = fields.get(s).map(String::as_str).unwrap_or("");
                            row[*vidx] = parse_cell(&variables[*vidx], raw);
                        }
                    }
                } else {
                    for (c, vmeta) in variables.iter().enumerate() {
                        let raw = fields.get(c).map(String::as_str).unwrap_or("");
                        row[c] = parse_cell(vmeta, raw);
                    }
                }
                rows.push(row);
            }
        }

        let mut ds = Dataset {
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
        };
        for (name, entries) in value_label_maps {
            ds.define_value_label(&name, &entries, false);
        }
        if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
            let mask = self.selected_mask(&ds, &qualifiers)?;
            ds.rows = ds
                .rows
                .into_iter()
                .zip(mask)
                .filter_map(|(r, keep)| if keep { Some(r) } else { None })
                .collect();
        }
        if !quiet {
            println!("({} observations read)", ds.rows.len());
        }
        self.dataset = Some(ds);
        self.data_changed = true;
        Ok(())
    }

    /// `[D] outfile`: write dataset to a free-format whitespace-delimited `.raw` file.
    pub(super) fn exec_outfile(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut nolabel = false;
        let mut noquote = false;
        let mut comma = false;
        let mut dict = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if low == "nolabel" || low == "nol" {
                nolabel = true;
            } else if low == "noquote" || low == "noq" {
                noquote = true;
            } else if low == "comma" || low == "c" || low == "co" || low == "com" || low == "comm" {
                comma = true;
            } else if low == "dict" || low == "di" || low == "dic" || low == "dictionary" {
                dict = true;
            } else if low == "wide" || low == "runtogether" {
                // accepted
            } else {
                return Err(rc_err(198, format!("outfile option is not implemented: {opt}")));
            }
        }
        let (before_using, after_using) = split_using_clause(main.trim())
            .map_err(|_| rc_err(198, "outfile requires 'using <filename>'"))?;
        let (varlist_str, qualifiers) = split_qualifiers(&before_using)?;
        let raw_file = strip_quotes(after_using.trim());
        let mut path = self.resolve_path(raw_file)?;
        if path.extension().is_none() {
            path.set_extension(if dict { "dct" } else { "raw" });
        }
        let display_name = path
            .file_name()
            .map(|n| n.to_string_lossy().to_string())
            .unwrap_or_else(|| raw_file.to_string());
        if path.exists() && !replace {
            return Err(rc_err(602, format!("file {display_name} already exists")));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = if varlist_str.trim().is_empty() {
            (0..ds.variables.len()).collect::<Vec<_>>()
        } else {
            expand_varlist_columns(ds, &varlist_str)?
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut out = String::new();
        if dict {
            out.push_str("dictionary {\n");
            for &c in &cols {
                let v = &ds.variables[c];
                let tname = match v.storage_type {
                    VariableType::Byte => "byte".to_string(),
                    VariableType::Int => "int".to_string(),
                    VariableType::Long => "long".to_string(),
                    VariableType::Float => "float".to_string(),
                    VariableType::Double => "double".to_string(),
                    VariableType::FixedString(n) => format!("str{n}"),
                    VariableType::LongString => "strL".to_string(),
                };
                if !v.value_label.is_empty() && !nolabel {
                    out.push_str(&format!(
                        "  {:<8} {:<12} :{:<10} \"{}\"\n",
                        tname, v.name, v.value_label, v.label
                    ));
                } else {
                    out.push_str(&format!("  {:<8} {:<12} \"{}\"\n", tname, v.name, v.label));
                }
            }
            out.push_str("}\n");
        }
        let sep = if comma { "," } else { " " };
        let quote_str = |s: &str, buf: &mut String| {
            if noquote {
                buf.push_str(s);
            } else {
                buf.push('"');
                buf.push_str(s);
                buf.push('"');
            }
        };
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            for (pos, &c) in cols.iter().enumerate() {
                if pos > 0 {
                    out.push_str(sep);
                }
                let vmeta = &ds.variables[c];
                match &ds.rows[r][c] {
                    Cell::Number(v) => {
                        let vfmt = vmeta.format.as_str();
                        if !nolabel && !vmeta.value_label.is_empty() && v.fract() == 0.0 {
                            if let Some(lbl) = ds
                                .value_labels
                                .iter()
                                .find(|vl| vl.name() == vmeta.value_label)
                                .and_then(|vl| {
                                    vl.entries()
                                        .iter()
                                        .find(|e| e.value() == *v as i32)
                                        .map(|e| e.label())
                                })
                            {
                                quote_str(lbl, &mut out);
                                continue;
                            }
                        }
                        if (vfmt.starts_with("%td")
                            || vfmt.starts_with("%tc")
                            || vfmt.starts_with("%tC")
                            || vfmt.starts_with("%tb")
                            || vfmt.starts_with("%tm")
                            || vfmt.starts_with("%tq")
                            || vfmt.starts_with("%tw")
                            || vfmt.starts_with("%th")
                            || vfmt.starts_with("%ty"))
                            && v.is_finite()
                        {
                            let s = crate::expression::format_with_stata_fmt_in_dir(
                                *v,
                                vfmt,
                                Some(&self.cwd),
                            );
                            if !s.is_empty() {
                                quote_str(&s, &mut out);
                                continue;
                            }
                        }
                        if v.fract() == 0.0 && v.abs() < 1e12 {
                            out.push_str(&format_stata_number(*v));
                        } else {
                            out.push_str(&coef_table::fmt_g(*v, 9));
                        }
                    }
                    Cell::Missing => out.push('.'),
                    Cell::ExtendedMissing(m) => out.push_str(&m.to_string()),
                    Cell::String(s) => quote_str(s, &mut out),
                }
            }
            out.push('\n');
        }
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        fs::write(&path, out).map_err(|e| format!("{}: {e}", path.display()))?;
        if !quiet {
            println!("file {} saved", display_name);
        }
        Ok(())
    }

    /// Stata `[D] webuse`: load a dataset from the configured web source
    /// (default: the Stata Press Stata 19 documentation datasets).
    pub(super) fn exec_webuse(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let main = main.trim();
        if main.is_empty() {
            return Err("webuse requires a dataset name, query, or set".to_string());
        }
        let (cmd_word, after_cmd) = split_word(main);
        if cmd_word.eq_ignore_ascii_case("query") && after_cmd.trim().is_empty() {
            if !quiet {
                println!("{}", self.webuse_url);
            }
            return Ok(());
        }
        if cmd_word.eq_ignore_ascii_case("set") {
            let raw = strip_quotes(after_cmd.trim());
            if raw.is_empty() {
                self.webuse_url = DEFAULT_WEBUSE_URL.to_string();
            } else {
                let mut url = raw.to_string();
                if !url.starts_with("http://")
                    && !url.starts_with("https://")
                    && !url.starts_with("file://")
                {
                    url = format!("https://{url}");
                }
                if !url.ends_with('/') {
                    url.push('/');
                }
                self.webuse_url = url;
            }
            return Ok(());
        }

        let mut clear = false;
        for option in options
            .split(',')
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            if option.eq_ignore_ascii_case("clear") {
                clear = true;
            } else {
                return Err(format!("webuse option is not implemented: {option}"));
            }
        }
        if self.dataset.is_some() && self.data_changed && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }

        let raw_name = strip_quotes(main);
        let is_url = raw_name.starts_with("http://")
            || raw_name.starts_with("https://")
            || raw_name.starts_with("file://");
        let file_name = if raw_name.ends_with(".dta") {
            raw_name.to_string()
        } else {
            format!("{raw_name}.dta")
        };

        let url = if is_url {
            file_name.clone()
        } else {
            format!("{}{}", self.webuse_url, file_name)
        };
        let tmp_path = std::env::temp_dir().join(format!(
            "dodo-webuse-{}-{}.dta",
            std::process::id(),
            self.temp_counter
        ));
        self.temp_counter += 1;
        let output = std::process::Command::new("curl")
            .args(["-fsSL", "-o"])
            .arg(&tmp_path)
            .arg(&url)
            .output()
            .map_err(|err| format!("webuse: failed to run curl for {url}: {err}"))?;
        if !output.status.success() {
            let _ = fs::remove_file(&tmp_path);
            let stderr = String::from_utf8_lossy(&output.stderr);
            return Err(format!(
                "webuse: failed to download {url} (exit {:?}): {}",
                output.status.code(),
                stderr.trim()
            ));
        }
        let dataset = match Dataset::from_dta(&tmp_path) {
            Ok(ds) => {
                let _ = fs::remove_file(&tmp_path);
                ds
            }
            Err(err) => {
                let _ = fs::remove_file(&tmp_path);
                return Err(err);
            }
        };
        if !quiet {
            if !dataset.dataset_label.is_empty() {
                println!("({})", dataset.dataset_label);
            }
            println!(
                "({} observations, {} variables)",
                dataset.row_count(),
                dataset.variables.len()
            );
        }
        self.hydrate_svy_from_characteristics(&dataset);
        self.hydrate_mi_from_characteristics(&dataset);
        self.dataset = Some(dataset);
        Ok(())
    }

    pub(super) fn exec_sysuse(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let raw_name = strip_quotes(main.trim());
        if raw_name.is_empty() {
            return Err(rc_err(198, "sysuse requires a dataset name"));
        }
        if raw_name.eq_ignore_ascii_case("dir") {
            let mut files: Vec<String> = Vec::new();
            let mut seen = std::collections::BTreeSet::<String>::new();
            let mut search_dirs: Vec<PathBuf> = vec![self.cwd.clone(), self.cwd.join("data")];
            search_dirs.extend(self.options.adopath.iter().cloned());
            for dir in search_dirs {
                if let Ok(entries) = std::fs::read_dir(&dir) {
                    for entry in entries.flatten() {
                        let name = entry.file_name().to_string_lossy().to_string();
                        if name.to_ascii_lowercase().ends_with(".dta")
                            && entry.path().is_file()
                            && seen.insert(name.clone())
                        {
                            files.push(name);
                        }
                    }
                }
            }
            files.sort();
            self.r_results.clear();
            self.r_results
                .insert("files".to_string(), Cell::String(files.join(" ")));
            if !quiet && !self.options.quiet {
                for f in &files {
                    println!("{f}");
                }
            }
            return Ok(());
        }
        let mut clear = false;
        for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
            if option.eq_ignore_ascii_case("clear") {
                clear = true;
            } else {
                return Err(format!("sysuse option is not implemented: {option}"));
            }
        }
        if self.dataset.is_some() && self.data_changed && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }
        let file_name = if raw_name.ends_with(".dta") {
            raw_name.to_string()
        } else {
            format!("{raw_name}.dta")
        };
        let mut search_dirs: Vec<PathBuf> = vec![self.cwd.clone(), self.cwd.join("data")];
        search_dirs.extend(self.options.adopath.iter().cloned());
        let mut found: Option<PathBuf> = None;
        for dir in search_dirs {
            let candidate = dir.join(&file_name);
            if candidate.is_file() {
                found = Some(candidate);
                break;
            }
        }
        let path = found.ok_or_else(|| {
            format!("sysuse: dataset '{file_name}' not found in working directory or adopath")
        })?;
        let dataset = Dataset::from_dta(&path)?;
        if !quiet {
            if !dataset.dataset_label.is_empty() {
                println!("({})", dataset.dataset_label);
            }
            println!(
                "({} observations, {} variables)",
                dataset.row_count(),
                dataset.variables.len()
            );
        }
        self.hydrate_svy_from_characteristics(&dataset);
        self.hydrate_mi_from_characteristics(&dataset);
        self.dataset = Some(dataset);
        Ok(())
    }

    pub(super) fn hydrate_svy_from_characteristics(&mut self, ds: &Dataset) {
        let get = |key: &str| -> Option<String> {
            let k1 = format!("_svy_{key}");
            let k2 = format!("_svy_svy_{key}");
            let k3 = format!("svy_{key}");
            ds.characteristics
                .iter()
                .find(|c| {
                    matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                    ) && (c.name() == k1 || c.name() == k2 || c.name() == k3)
                })
                .map(|c| c.value().trim().to_string())
                .filter(|s| !s.is_empty())
        };
        let get_var = |var: &str, keys: &[&str]| -> Option<f64> {
            ds.characteristics
                .iter()
                .find(|c| match c.target() {
                    dta::stata::dta::characteristic::CharacteristicTarget::Variable(v) => {
                        v == var && keys.contains(&c.name())
                    }
                    _ => false,
                })
                .and_then(|c| c.value().trim().parse::<f64>().ok())
                .filter(|v| v.is_finite())
        };
        let n_stages_opt = get("stages").and_then(|s| s.parse::<usize>().ok()).filter(|&n| n >= 1);
        let psu = get("su1");
        let strata = get("strata1");
        let pweight = get("wvar");
        let wtype = get("wtype");
        let fpc = get("fpc1");
        let vce = get("vce").unwrap_or_else(|| "linearized".to_string());
        let singleunit = get("singleunit");
        let mse = get("mse").map(|s| s.eq_ignore_ascii_case("mse") || s == "1" || s.eq_ignore_ascii_case("on")).unwrap_or(false);
        let dof = get("dof").and_then(|s| s.parse::<f64>().ok()).filter(|v| v.is_finite() && *v > 0.0);
        let dofsubpop = get("dofsubpop").map(|s| s.eq_ignore_ascii_case("dofsubpop") || s == "1" || s.eq_ignore_ascii_case("on")).unwrap_or(false);
        let brrweight_raw = get("brrweight");
        let brrweight = brrweight_raw
            .as_deref()
            .and_then(|s| super::svy_cmds::expand_svy_varlist(ds, s).ok())
            .unwrap_or_default();
        let fay = get("fay").and_then(|s| s.parse::<f64>().ok()).filter(|v| v.is_finite());
        let bsrweight_raw = get("bsrweight");
        let bsrweight = bsrweight_raw
            .as_deref()
            .and_then(|s| super::svy_cmds::expand_svy_varlist(ds, s).ok())
            .unwrap_or_default();
        let bsn = get("bsn").and_then(|s| s.parse::<usize>().ok()).filter(|&n| n >= 1);
        let jkrweight_raw = get("jkrweight");
        let jkrweight = jkrweight_raw
            .as_deref()
            .and_then(|s| super::svy_cmds::expand_svy_varlist(ds, s).ok())
            .unwrap_or_default();
        let mut jkr_meta = HashMap::new();
        for vn in &jkrweight {
            let stratum = get_var(vn, &["jk_stratum", "_svy_jk_stratum"]);
            let jfpc = get_var(vn, &["jk_fpc", "_svy_jk_fpc"]);
            let mult = get_var(vn, &["jk_multiplier", "_svy_jk_multiplier"]);
            if stratum.is_some() || jfpc.is_some() || mult.is_some() {
                jkr_meta.insert(
                    vn.clone(),
                    crate::svy::JkrVarMeta {
                        stratum,
                        fpc: jfpc,
                        multiplier: mult,
                    },
                );
            }
        }
        let sdrweight_raw = get("sdrweight");
        let sdrweight = sdrweight_raw
            .as_deref()
            .and_then(|s| super::svy_cmds::expand_svy_varlist(ds, s).ok())
            .unwrap_or_default();
        let sdrfpc = get("sdrfpc").and_then(|s| s.parse::<f64>().ok()).filter(|v| v.is_finite());
        let poststrata = get("poststrata");
        let postweight = get("postweight");

        let has_any = psu.is_some()
            || strata.is_some()
            || pweight.is_some()
            || !brrweight.is_empty()
            || !bsrweight.is_empty()
            || !jkrweight.is_empty()
            || !sdrweight.is_empty()
            || poststrata.is_some();

        if has_any {
            let k_st = n_stages_opt.unwrap_or(1);
            let mut stages = Vec::with_capacity(k_st);
            let mut has_stage_wt = false;
            for i in 1..=k_st {
                let su_i = get(&format!("su{i}")).unwrap_or_else(|| "_n".to_string());
                let st_i = get(&format!("strata{i}"));
                let fp_i = get(&format!("fpc{i}"));
                let wt_i = get(&format!("weight{i}"));
                if wt_i.is_some() {
                    has_stage_wt = true;
                }
                stages.push(SvyStage {
                    su: su_i,
                    strata: st_i,
                    fpc: fp_i,
                    weight: if i == 1 {
                        wt_i.or_else(|| pweight.clone())
                    } else {
                        wt_i
                    },
                });
            }
            self.svy_design = Some(SvyDesign {
                psu,
                strata,
                pweight,
                wtype,
                fpc,
                vce: Some(vce),
                singleunit,
                dof,
                dofsubpop,
                mse,
                stages,
                pweight_is_overall: !has_stage_wt,
                brrweight,
                brrweight_raw,
                fay,
                bsrweight,
                bsrweight_raw,
                bsn,
                jkrweight,
                jkrweight_raw,
                jkr_meta,
                sdrweight,
                sdrweight_raw,
                sdrfpc,
                poststrata,
                postweight,
                calibration: None,
            });
        } else {
            self.svy_design = None;
        }
    }

    pub(super) fn exec_import_sas(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        let mut case_mode = "preserve".to_string();
        let mut encoding_opt: Option<String> = None;
        let mut bcat_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["case"]) {
                let mode = inner.trim().to_ascii_lowercase();
                if !matches!(mode.as_str(), "lower" | "upper" | "preserve") {
                    return Err(rc_err(198, format!("invalid case({inner})")));
                }
                case_mode = mode;
            } else if let Some(inner) = parse_paren_option(&opt, &["encoding", "enc"]) {
                let e = strip_quotes(&inner).trim().to_string();
                if !e.is_empty() {
                    encoding_opt = Some(e);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["bcat"]) {
                let b = strip_quotes(&inner).trim().to_string();
                if !b.is_empty() {
                    bcat_opt = Some(b);
                }
            } else {
                return Err(rc_err(198, format!("import sas option is not implemented: {opt}")));
            }
        }

        if self.dataset.is_some() && !clear {
            return Err(rc_err(4, "no; data in memory would be lost"));
        }

        // Parse either `[namelist] [if] [in] using filename` or `[using] filename`.
        let (before_using, raw_file) = match split_optional_using(main.trim()) {
            (lhs, Some(rhs)) => (lhs.trim(), strip_quotes(rhs.trim())),
            (single, None) => ("", strip_quotes(single.trim())),
        };
        if raw_file.is_empty() {
            return Err(rc_err(198, "import sas requires a filename"));
        }
        let mut path = self.resolve_path(raw_file)?;
        if !path.exists() && path.extension().is_none() {
            let cand = path.with_extension("sas7bdat");
            if cand.exists() {
                path = cand;
            }
        }
        if !path.exists() {
            return Err(rc_err(601, format!("file {} not found", path.display())));
        }
        let bcat_path = match bcat_opt {
            Some(ref raw_bcat) => {
                let mut bp = self.resolve_path(raw_bcat)?;
                if !bp.exists() && bp.extension().is_none() {
                    let cand = bp.with_extension("sas7bcat");
                    if cand.exists() {
                        bp = cand;
                    }
                }
                if !bp.exists() {
                    return Err(rc_err(601, format!("file {} not found", bp.display())));
                }
                Some(bp)
            }
            None => None,
        };
        let mut ds = crate::sas7bdat::read_sas7bdat_file(
            &path,
            bcat_path.as_deref(),
            encoding_opt.as_deref(),
        )?;

        // Apply `case(lower|upper)` before `if`/`in`/`namelist`, disambiguating collisions
        // and keeping variable-scoped characteristics in sync.
        if case_mode == "lower" || case_mode == "upper" {
            let mut used: Vec<String> = Vec::with_capacity(ds.variables.len());
            let mut rename_map: HashMap<String, String> = HashMap::new();
            let mut extra_chars = Vec::new();
            for var in &mut ds.variables {
                let old_name = var.name.clone();
                let desired = if case_mode == "lower" {
                    old_name.to_ascii_lowercase()
                } else {
                    old_name.to_ascii_uppercase()
                };
                let new_name = if !used.iter().any(|u| u.eq_ignore_ascii_case(&desired)) {
                    desired
                } else {
                    let mut idx = 1usize;
                    let fallback = loop {
                        let cand = format!("v{idx}");
                        if !used.iter().any(|u| u.eq_ignore_ascii_case(&cand)) {
                            break cand;
                        }
                        idx += 1;
                    };
                    extra_chars.push(crate::dataset::make_characteristic(
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(
                            fallback.clone(),
                        ),
                        "sas_orig_name",
                        &old_name,
                    )?);
                    fallback
                };
                used.push(new_name.clone());
                if old_name != new_name {
                    rename_map.insert(old_name, new_name.clone());
                    var.name = new_name;
                }
            }
            if !rename_map.is_empty() {
                for ch in &mut ds.characteristics {
                    if let dta::stata::dta::characteristic::CharacteristicTarget::Variable(ref v) =
                        ch.target()
                    {
                        if let Some(new_name) = rename_map.get(v) {
                            let cname = ch.name().to_string();
                            let cval = ch.value().to_string();
                            *ch = crate::dataset::make_characteristic(
                                dta::stata::dta::characteristic::CharacteristicTarget::Variable(
                                    new_name.clone(),
                                ),
                                &cname,
                                &cval,
                            )?;
                        }
                    }
                }
            }
            ds.characteristics.extend(extra_chars);
        }

        // Apply optional `namelist`, `if`, and `in` qualifiers using post-`case()` names.
        if !before_using.is_empty() {
            let (namelist_str, qualifiers) = split_qualifiers(before_using)?;
            if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
                let mask = self.selected_mask(&ds, &qualifiers)?;
                ds.rows = ds
                    .rows
                    .into_iter()
                    .zip(mask)
                    .filter_map(|(r, keep)| if keep { Some(r) } else { None })
                    .collect();
            }
            let req_names = split_names(&namelist_str);
            if !req_names.is_empty() {
                let mut keep_cols = Vec::with_capacity(req_names.len());
                for name in &req_names {
                    let idx = ds
                        .variables
                        .iter()
                        .position(|v| v.name.eq_ignore_ascii_case(name))
                        .ok_or_else(|| rc_err(111, format!("variable {name} not found")))?;
                    if !keep_cols.contains(&idx) {
                        keep_cols.push(idx);
                    }
                }
                ds.variables = keep_cols.iter().map(|&c| ds.variables[c].clone()).collect();
                for row in &mut ds.rows {
                    *row = keep_cols.iter().map(|&c| row[c].clone()).collect();
                }
                let kept_names: Vec<String> = ds.variables.iter().map(|v| v.name.clone()).collect();
                ds.characteristics.retain(|ch| match ch.target() {
                    dta::stata::dta::characteristic::CharacteristicTarget::Variable(v) => {
                        kept_names.iter().any(|k| k == v)
                    }
                    _ => true,
                });
            }
        }

        let n_vars = ds.variables.len();
        let n_obs = ds.rows.len();
        self.dataset = Some(ds);
        self.data_changed = false;
        self.globals.insert("S_FN".to_string(), path.display().to_string());
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_results.insert("k".to_string(), Cell::Number(n_vars as f64));
        if !quiet {
            println!("({n_vars} vars, {n_obs} obs)");
        }
        Ok(())
    }

    pub(super) fn exec_import_excel(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        let mut firstrow = false;
        let mut allstring = false;
        let mut describe_only = false;
        let mut case_mode = "preserve".to_string();
        let mut sheet_name: Option<String> = None;
        let mut cellrange_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if opt.eq_ignore_ascii_case("firstrow") || opt.eq_ignore_ascii_case("first") {
                firstrow = true;
            } else if opt.eq_ignore_ascii_case("allstring") || opt.eq_ignore_ascii_case("allstr") {
                allstring = true;
            } else if opt.eq_ignore_ascii_case("describe") || opt.eq_ignore_ascii_case("desc") {
                describe_only = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["sheet", "sh"]) {
                sheet_name = Some(strip_quotes(&inner).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["case"]) {
                case_mode = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["cellrange", "cellra"]) {
                let cr = strip_quotes(&inner).trim().to_string();
                if !cr.is_empty() {
                    cellrange_opt = Some(cr);
                }
            } else {
                return Err(format!("import excel option is not implemented: {opt}"));
            }
        }
        let main_trimmed = main.trim();
        let raw_file = if let Some(after_using) = strip_prefix_word(main_trimmed, "using") {
            strip_quotes(after_using.trim())
        } else {
            strip_quotes(main_trimmed)
        };
        if raw_file.is_empty() {
            return Err("import excel requires a filename".to_string());
        }
        let mut path = self.resolve_path(raw_file)?;
        if !path.exists() && path.extension().is_none() {
            for ext in ["xlsx", "xls", "ods"] {
                let cand = path.with_extension(ext);
                if cand.exists() {
                    path = cand;
                    break;
                }
            }
        }
        let mut workbook = open_excel_workbook(&path)?;
        if describe_only {
            let names = workbook.sheet_names().to_vec();
            self.r_results.clear();
            self.r_results
                .insert("N_worksheet".to_string(), Cell::Number(names.len() as f64));
            for (idx, sname) in names.iter().enumerate() {
                let k = idx + 1;
                self.r_results
                    .insert(format!("worksheet_{k}"), Cell::String(sname.clone()));
                let rng_str = if let Ok(r) = workbook.worksheet_range(sname) {
                    if let (Some((r0, c0)), Some((r1, c1))) = (r.start(), r.end()) {
                        format!(
                            "{}{}:{}{}",
                            excel_col_letters(c0),
                            r0 + 1,
                            excel_col_letters(c1),
                            r1 + 1
                        )
                    } else {
                        String::new()
                    }
                } else {
                    String::new()
                };
                self.r_results
                    .insert(format!("range_{k}"), Cell::String(rng_str.clone()));
                if !quiet {
                    println!("{sname:>20} | {rng_str}");
                }
            }
            return Ok(());
        }
        if self.dataset.is_some() && self.data_changed && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }
        let target_sheet = match sheet_name {
            Some(s) => s,
            None => workbook
                .sheet_names()
                .first()
                .cloned()
                .ok_or_else(|| format!("{}: workbook has no sheets", path.display()))?,
        };
        let range = workbook
            .worksheet_range(&target_sheet)
            .map_err(|err| format!("import excel sheet '{target_sheet}': {err}"))?;
        let (r_start, c_start, r_end, c_end) = match (range.start(), range.end()) {
            (Some((rs, cs)), Some((re, ce))) => {
                if let Some(ref cr) = cellrange_opt {
                    let (a_str, b_str_opt) = match cr.split_once(':') {
                        Some((a, b)) => (a.trim(), Some(b.trim())),
                        None => (cr.trim(), None),
                    };
                    let (ar, ac) = if a_str.is_empty() {
                        (rs, cs)
                    } else {
                        parse_excel_cell_ref(a_str)
                            .map(|(r, c)| (r, c as u32))
                            .ok_or_else(|| rc_err(198, format!("invalid cellrange({cr})")))?
                    };
                    let (br, bc) = match b_str_opt {
                        Some(bs) if !bs.is_empty() => parse_excel_cell_ref(bs)
                            .map(|(r, c)| (r, c as u32))
                            .ok_or_else(|| rc_err(198, format!("invalid cellrange({cr})")))?,
                        _ => (re, ce),
                    };
                    if ar > br || ac > bc {
                        return Err(rc_err(198, format!("invalid cellrange({cr})")));
                    }
                    (ar, ac, br, bc)
                } else {
                    (rs, cs, re, ce)
                }
            }
            _ => {
                // Empty worksheet: Stata loads 0 vars, 0 obs (or errors if cellrange invalid)
                if cellrange_opt.is_some() {
                    return Err(rc_err(198, format!("worksheet '{target_sheet}' is empty")));
                }
                self.data_changed = true;
                self.dataset = Some(Dataset {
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
                self.data_changed = false;
                return Ok(());
            }
        };
        let nrows_span = (r_end - r_start + 1) as usize;
        let ncols = (c_end - c_start + 1) as usize;
        let mut all_rows: Vec<Vec<Data>> = Vec::with_capacity(nrows_span);
        for rr in r_start..=r_end {
            let mut row_cells = Vec::with_capacity(ncols);
            for cc in c_start..=c_end {
                let cell = range
                    .get_value((rr, cc))
                    .cloned()
                    .unwrap_or(Data::Empty);
                row_cells.push(cell);
            }
            all_rows.push(row_cells);
        }
        let (raw_headers, data_rows): (Vec<String>, &[Vec<Data>]) = if firstrow {
            let hdrs = (0..ncols)
                .map(|c| {
                    all_rows[0]
                        .get(c)
                        .map(|d| d.to_string())
                        .unwrap_or_default()
                })
                .collect();
            (hdrs, &all_rows[1..])
        } else {
            let hdrs = (0..ncols)
                .map(|c| excel_col_letters(c_start + c as u32))
                .collect();
            (hdrs, &all_rows[..])
        };
        let var_names: Vec<String> = if case_mode.starts_with("low") {
            sanitize_var_names(&raw_headers)
        } else {
            let to_upper = case_mode.starts_with("up");
            let mut used = std::collections::HashSet::new();
            raw_headers
                .iter()
                .enumerate()
                .map(|(idx, raw)| {
                    let mut clean: String = raw
                        .trim()
                        .chars()
                        .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
                        .map(|c| if to_upper { c.to_ascii_uppercase() } else { c })
                        .collect();
                    if clean.is_empty() || clean.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                        clean = format!("v{}", idx + 1);
                    }
                    if clean.len() > 32 {
                        clean.truncate(32);
                    }
                    let mut candidate = clean.clone();
                    let mut suffix = 1usize;
                    while !used.insert(candidate.clone()) {
                        suffix += 1;
                        candidate = format!("{clean}_{suffix}");
                    }
                    candidate
                })
                .collect()
        };
        let sheet_idx = workbook
            .sheet_names()
            .iter()
            .position(|n| n == &target_sheet)
            .unwrap_or(0);
        let excel_col_fmts = read_xlsx_col_formats(
            &path,
            sheet_idx,
            r_start + if firstrow { 1 } else { 0 },
            c_start,
            ncols,
        );
        let mut variables: Vec<VariableMeta> = Vec::with_capacity(ncols);
        let mut columns: Vec<Vec<Cell>> = Vec::with_capacity(ncols);
        let parse_iso_ymd = |s: &str| -> Option<f64> {
            let trimmed = s.trim();
            let date_part = trimmed.split(['T', ' ']).next()?;
            let mut it = date_part.split('-');
            let y: i32 = it.next()?.parse().ok()?;
            let m: i32 = it.next()?.parse().ok()?;
            let d: i32 = it.next()?.parse().ok()?;
            if it.next().is_some() {
                return None;
            }
            crate::expression::stata_mdy(m, d, y)
        };
        for (c, vname) in var_names.iter().enumerate() {
            let mut all_numeric = !allstring;
            let mut has_excel_date = false;
            let mut has_excel_time = false;
            let mut max_str_len = 1usize;
            for r in data_rows {
                match r.get(c) {
                    None | Some(Data::Empty) => {}
                    Some(Data::Int(_)) | Some(Data::Float(_)) | Some(Data::Bool(_)) => {}
                    Some(Data::DateTime(dt)) => {
                        has_excel_date = true;
                        let serial = dt.as_f64();
                        if serial.is_finite() && (serial - serial.floor()).abs() > 1e-9 {
                            has_excel_time = true;
                        }
                    }
                    Some(Data::DateTimeIso(s)) if parse_iso_ymd(s).is_some() => {
                        has_excel_date = true;
                    }
                    Some(other) => {
                        let s = other.to_string();
                        let t = s.trim();
                        max_str_len = max_str_len.max(s.len());
                        if !t.is_empty() && t != "." && !t.parse::<f64>().is_ok_and(f64::is_finite) {
                            all_numeric = false;
                        }
                    }
                }
            }
            if all_numeric {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| match r.get(c) {
                        None | Some(Data::Empty) => Cell::Missing,
                        Some(Data::Int(v)) => Cell::Number(*v as f64),
                        Some(Data::Float(v)) => {
                            if v.is_finite() {
                                Cell::Number(*v)
                            } else {
                                Cell::Missing
                            }
                        }
                        Some(Data::Bool(b)) => Cell::Number(if *b { 1.0 } else { 0.0 }),
                        Some(Data::DateTime(dt)) => {
                            let serial = dt.as_f64();
                            if !serial.is_finite() {
                                Cell::Missing
                            } else if has_excel_time {
                                // Excel 1900 epoch: serial 21916 = 01jan1960 00:00:00
                                Cell::Number((serial - 21916.0) * 86_400_000.0)
                            } else {
                                Cell::Number(serial.floor() - 21916.0)
                            }
                        }
                        Some(Data::DateTimeIso(s)) => match parse_iso_ymd(s) {
                            Some(days) => Cell::Number(if has_excel_time {
                                days * 86_400_000.0
                            } else {
                                days
                            }),
                            None => Cell::Missing,
                        },
                        Some(other) => {
                            let s = other.to_string();
                            let t = s.trim();
                            if t.is_empty() || t == "." {
                                Cell::Missing
                            } else {
                                t.parse::<f64>()
                                    .ok()
                                    .filter(|v| v.is_finite())
                                    .map_or(Cell::Missing, Cell::Number)
                            }
                        }
                    })
                    .collect();
                let var_label = if firstrow {
                    let mut l = raw_headers[c].trim().to_string();
                    if l.len() > 80 {
                        let mut end = 80;
                        while end > 0 && !l.is_char_boundary(end) {
                            end -= 1;
                        }
                        l.truncate(end);
                    }
                    l
                } else {
                    String::new()
                };
                let col_fmt = if has_excel_date {
                    if has_excel_time {
                        "%tc".to_string()
                    } else {
                        "%td".to_string()
                    }
                } else if let Some(Some(nf)) = excel_col_fmts.get(c) {
                    nf.clone()
                } else {
                    default_format(VariableType::Double).to_string()
                };
                let stype = if has_excel_date {
                    VariableType::Double
                } else {
                    let mut all_int = true;
                    let mut min_v = f64::INFINITY;
                    let mut max_v = f64::NEG_INFINITY;
                    let mut has_any = false;
                    for cell in &vals {
                        if let Cell::Number(v) = *cell {
                            has_any = true;
                            if v.fract() != 0.0 {
                                all_int = false;
                                break;
                            }
                            if v < min_v {
                                min_v = v;
                            }
                            if v > max_v {
                                max_v = v;
                            }
                        }
                    }
                    if !has_any || !all_int {
                        VariableType::Double
                    } else if min_v >= -127.0 && max_v <= 100.0 {
                        VariableType::Byte
                    } else if min_v >= -32767.0 && max_v <= 32740.0 {
                        VariableType::Int
                    } else if min_v >= -2_147_483_647.0 && max_v <= 2_147_483_620.0 {
                        VariableType::Long
                    } else {
                        VariableType::Double
                    }
                };
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: col_fmt,
                    label: var_label,
                    value_label: String::new(),
                });
                columns.push(vals);
            } else {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| match r.get(c) {
                        None | Some(Data::Empty) => Cell::String(String::new()),
                        Some(other) => Cell::String(other.to_string()),
                    })
                    .collect();
                for cell in &vals {
                    if let Cell::String(s) = cell {
                        max_str_len = max_str_len.max(s.len());
                    }
                }
                let width = max_str_len.clamp(1, 2045) as u16;
                let stype = VariableType::FixedString(width);
                let var_label = if firstrow {
                    let mut l = raw_headers[c].trim().to_string();
                    if l.len() > 80 {
                        let mut end = 80;
                        while end > 0 && !l.is_char_boundary(end) {
                            end -= 1;
                        }
                        l.truncate(end);
                    }
                    l
                } else {
                    String::new()
                };
                let fmt = if width > 9 {
                    format!("%{width}s")
                } else {
                    "%9s".to_string()
                };
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: fmt,
                    label: var_label,
                    value_label: String::new(),
                });
                columns.push(vals);
            }
        }
        let nrows = data_rows.len();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(nrows);
        for r in 0..nrows {
            let mut row = Vec::with_capacity(ncols);
            for col in &columns {
                row.push(col[r].clone());
            }
            rows.push(row);
        }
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
        if !quiet {
            let vw = if ncols == 1 { "var" } else { "vars" };
            println!("({ncols} {vw}, {nrows} obs)");
        }
        Ok(())
    }

    pub(super) fn exec_export(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        if subcmd.eq_ignore_ascii_case("excel") {
            return self.exec_export_excel(after_sub.trim(), quiet);
        }
        if !subcmd.eq_ignore_ascii_case("delimited") {
            return Err(format!("export {subcmd} is not implemented"));
        }
        let (main, options) = split_comma(after_sub.trim());
        let mut replace = false;
        let mut novarnames = false;
        let mut nolabel = false;
        let mut sep = ',';
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("novarnames") {
                novarnames = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiter", "delimiters", "delim"]) {
                let d = strip_quotes(&inner);
                if d.eq_ignore_ascii_case("tab") || d == "\\t" {
                    sep = '\t';
                } else if let Some(ch) = d.chars().next() {
                    sep = ch;
                }
            } else if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if opt.eq_ignore_ascii_case("quote") {
                // accepted
            } else {
                return Err(format!("export delimited option is not implemented: {opt}"));
            }
        }

        let (before_using, file_part) = split_using_clause(main.trim())
            .unwrap_or_else(|_| (String::new(), main.trim().to_string()));
        let (var_part, qualifiers) = split_qualifiers(before_using.trim())?;
        let raw_file = strip_quotes(file_part.trim());
        if raw_file.is_empty() {
            return Err("export delimited requires a filename after 'using'".to_string());
        }
        let mut path = self.resolve_path(raw_file)?;
        if path.extension().is_none() {
            path.set_extension("csv");
        }
        if path.exists() && !replace {
            return Err(format!("file already exists: {} (specify , replace)", path.display()));
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let names = split_names(&var_part);
        let indices: Vec<usize> = if names.is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            let mut out = Vec::new();
            for name in &names {
                out.push(dataset.column_index(name)?);
            }
            out
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;

        let mut out = String::new();
        if !novarnames {
            let header: Vec<String> = indices
                .iter()
                .map(|&c| escape_delimited(&dataset.variables[c].name, sep))
                .collect();
            out.push_str(&header.join(&sep.to_string()));
            out.push('\n');
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let fields: Vec<String> = indices
                .iter()
                .map(|&c| {
                    let raw = match &dataset.rows[r][c] {
                        Cell::Missing | Cell::ExtendedMissing(_) => String::new(),
                        Cell::Number(n) => {
                            if !nolabel {
                                let vlab = &dataset.variables[c].value_label;
                                if !vlab.is_empty() && n.fract() == 0.0 && *n >= i32::MIN as f64 && *n <= i32::MAX as f64 {
                                    let code_s = format!("{}", *n as i32);
                                    if let Some(txt) = super::coef_table::lookup_value_label(
                                        Some(dataset),
                                        &dataset.variables[c].name,
                                        &code_s,
                                    ) {
                                        txt
                                    } else {
                                        format_stata_number(*n)
                                    }
                                } else {
                                    format_stata_number(*n)
                                }
                            } else {
                                format_stata_number(*n)
                            }
                        }
                        Cell::String(s) => s.clone(),
                    };
                    escape_delimited(&raw, sep)
                })
                .collect();
            out.push_str(&fields.join(&sep.to_string()));
            out.push('\n');
        }
        fs::write(&path, out).map_err(|err| format!("{}: {err}", path.display()))?;
        if !quiet {
            let disp = path
                .file_name()
                .map(|n| n.to_string_lossy().to_string())
                .unwrap_or_else(|| path.display().to_string());
            println!("file {disp} saved");
        }
        Ok(())
    }

    pub(super) fn exec_export_excel(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut sheet_replace = false;
        let mut sheet_modify = false;
        let mut firstrow_vars = false;
        let mut firstrow_labels = false;
        let mut sheet_name: Option<String> = None;
        let mut start_cell: Option<(u32, u16)> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if low == "sheetreplace" {
                sheet_replace = true;
            } else if low == "sheetmodify" {
                sheet_modify = true;
            } else if low == "nolabel" || low == "keepcellfmt" || low == "missing" {
                // accepted
            } else if let Some(inner) = parse_paren_option(&opt, &["firstrow", "first"]) {
                let ilow = inner.trim().to_ascii_lowercase();
                if ilow.starts_with("varl") {
                    firstrow_labels = true;
                } else {
                    firstrow_vars = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sheet"]) {
                let (sname, sopt) = split_comma(&inner);
                sheet_name = Some(strip_quotes(sname.trim()).to_string());
                for so in split_option_tokens(sopt) {
                    if so.eq_ignore_ascii_case("replace") {
                        sheet_replace = true;
                    } else if so.eq_ignore_ascii_case("modify") {
                        sheet_modify = true;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cell"]) {
                start_cell = parse_excel_cell_ref(strip_quotes(inner.trim()));
            }
        }
        let (before_using, after_using) = main
            .split_once(" using ")
            .or_else(|| main.strip_prefix("using ").map(|r| ("", r)))
            .unwrap_or(("", main.trim()));
        let after_trim = after_using.trim();
        let (raw_fname, trailing_qual) = if let Some(rest_cq) = after_trim.strip_prefix("`\"") {
            if let Some(end_cq) = rest_cq.find("\"'") {
                (&rest_cq[..end_cq], rest_cq[end_cq + 2..].trim())
            } else {
                (strip_quotes(after_trim), "")
            }
        } else if let Some(rest_q) = after_trim.strip_prefix('"') {
            if let Some(end_q) = rest_q.find('"') {
                (&rest_q[..end_q], rest_q[end_q + 1..].trim())
            } else {
                (strip_quotes(after_trim), "")
            }
        } else {
            let (f, r) = split_word(after_trim);
            (strip_quotes(f), r.trim())
        };
        let combined_main = if trailing_qual.is_empty() {
            before_using.trim().to_string()
        } else {
            format!("{} {}", before_using.trim(), trailing_qual)
        };
        let (varlist_str, qualifiers) = split_qualifiers(&combined_main)?;
        let mut path = self.resolve_path(raw_fname)?;
        if path.extension().is_none() {
            path.set_extension("xlsx");
        }
        let modify_existing = (sheet_replace || sheet_modify) && path.exists() && !replace;
        if path.exists() && !replace && !sheet_replace && !sheet_modify {
            return Err(format!(
                "file {} already exists; specify replace",
                path.display()
            ));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = if varlist_str.trim().is_empty() {
            (0..ds.variables.len()).collect::<Vec<_>>()
        } else {
            expand_varlist_columns(ds, &varlist_str)?
        };
        let mask = self.selected_mask(ds, &qualifiers)?;

        let target_sheet = sheet_name.unwrap_or_else(|| "Sheet1".to_string());
        let mut sheets: ExcelSheetList = if modify_existing {
            load_xlsx_sheets(&path)?
        } else {
            Vec::new()
        };
        let sheet_cells = if let Some((_, existing)) =
            sheets.iter_mut().find(|(n, _)| n == &target_sheet)
        {
            if sheet_replace {
                existing.clear();
            }
            existing
        } else {
            sheets.push((target_sheet, std::collections::BTreeMap::new()));
            &mut sheets.last_mut().unwrap().1
        };

        let (start_r, start_c) = start_cell.unwrap_or((0, 0));
        let mut row_out: u32 = start_r;
        if firstrow_vars || firstrow_labels {
            for (c_out, &c) in cols.iter().enumerate() {
                let hdr = if firstrow_labels && !ds.variables[c].label.is_empty() {
                    ds.variables[c].label.clone()
                } else {
                    ds.variables[c].name.clone()
                };
                sheet_cells.insert(
                    (row_out, start_c + c_out as u16),
                    ExcelCell {
                        val: ExcelVal::Str(hdr),
                        bold: false,
                        italic: false,
                        num_fmt: None,
                    },
                );
            }
            row_out += 1;
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            for (c_out, &c) in cols.iter().enumerate() {
                match &ds.rows[r][c] {
                    Cell::Number(v) if v.is_finite() => {
                        let vlab = &ds.variables[c].value_label;
                        let labeled = if !vlab.is_empty()
                            && v.fract() == 0.0
                            && *v >= i32::MIN as f64
                            && *v <= i32::MAX as f64
                        {
                            let code_s = format!("{}", *v as i32);
                            super::coef_table::lookup_value_label(
                                Some(ds),
                                &ds.variables[c].name,
                                &code_s,
                            )
                        } else {
                            None
                        };
                        let val = match labeled {
                            Some(s) => ExcelVal::Str(s),
                            None => ExcelVal::Num(*v),
                        };
                        let nf = if matches!(val, ExcelVal::Num(_)) {
                            stata_fmt_to_excel(&ds.variables[c].format)
                        } else {
                            None
                        };
                        sheet_cells.insert(
                            (row_out, start_c + c_out as u16),
                            ExcelCell {
                                val,
                                bold: false,
                                italic: false,
                                num_fmt: nf,
                            },
                        );
                    }
                    Cell::String(s) => {
                        sheet_cells.insert(
                            (row_out, start_c + c_out as u16),
                            ExcelCell {
                                val: ExcelVal::Str(s.clone()),
                                bold: false,
                                italic: false,
                                num_fmt: None,
                            },
                        );
                    }
                    _ => {}
                }
            }
            row_out += 1;
        }
        save_xlsx_sheets(&path, &sheets)?;
        if !quiet {
            let disp = path
                .file_name()
                .map(|n| n.to_string_lossy().to_string())
                .unwrap_or_else(|| path.display().to_string());
            println!("file {disp} saved");
        }
        Ok(())
    }

    /// `[D] type` / `cat`: display contents of a text file.
    pub(super) fn exec_type(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let raw = strip_quotes(main.trim());
        if raw.is_empty() {
            return Err(rc_err(198, "type requires a filename"));
        }
        let mut max_lines: Option<usize> = None;
        let mut showtabs = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "showtabs" {
                showtabs = true;
            } else if low == "asis" || low == "starbang" || low == "smcl" {
                // accepted
            } else if let Some(inner) = parse_paren_option(&opt, &["lines"]) {
                if let Ok(n) = inner.trim().parse::<usize>() {
                    max_lines = Some(n);
                }
            }
        }
        let path = self.resolve_path(raw)?;
        let bytes = fs::read(&path)
            .map_err(|err| rc_err(601, format!("file {} not found: {err}", path.display())))?;
        let text = String::from_utf8_lossy(&bytes);
        if !quiet {
            let render = |line: &str| {
                if showtabs {
                    line.replace('\t', "<T>")
                } else {
                    line.to_string()
                }
            };
            if let Some(limit) = max_lines {
                for line in text.lines().take(limit) {
                    println!("{}", render(line));
                }
            } else {
                for line in text.lines() {
                    println!("{}", render(line));
                }
            }
        }
        Ok(())
    }

    /// `[RPT] putexcel`: write cells and formatting to an Excel `.xlsx` workbook.
    pub(super) fn exec_putexcel(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first_tok, after_first) = split_word(trimmed);
        match first_tok.to_ascii_lowercase().as_str() {
            "set" => {
                let (file_part, options) = split_comma(after_first.trim());
                let raw = strip_quotes(file_part.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "putexcel set requires a filename"));
                }
                let mut path = self.resolve_path(raw)?;
                if path.extension().is_none() {
                    path.set_extension("xlsx");
                }
                let mut replace = false;
                let mut modify = false;
                let mut open = false;
                let mut sheet_name = "Sheet1".to_string();
                let mut sheet_replace = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "replace" {
                        replace = true;
                    } else if low == "modify" {
                        modify = true;
                    } else if low == "open" {
                        open = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["sheet", "sh"]) {
                        let (sname, sopt) = split_comma(&inner);
                        let cleaned = strip_quotes(sname.trim());
                        if !cleaned.is_empty() {
                            sheet_name = cleaned.to_string();
                        }
                        for so in split_option_tokens(sopt) {
                            if so.eq_ignore_ascii_case("replace") {
                                sheet_replace = true;
                            }
                        }
                    }
                }
                if path.exists() && !replace && !modify {
                    return Err(rc_err(
                        602,
                        format!("file {} already exists", path.display()),
                    ));
                }
                let mut sheets = if modify && path.exists() && !replace {
                    load_xlsx_sheets(&path).unwrap_or_default()
                } else {
                    Vec::new()
                };
                if let Some((_, existing)) = sheets.iter_mut().find(|(n, _)| n == &sheet_name) {
                    if sheet_replace {
                        existing.clear();
                    }
                } else {
                    sheets.push((sheet_name.clone(), std::collections::BTreeMap::new()));
                }
                self.putexcel_state = Some(PutExcelState {
                    path: path.clone(),
                    current_sheet: sheet_name,
                    open,
                    sheets,
                });
                if !open {
                    if let Some(ref st) = self.putexcel_state {
                        save_xlsx_sheets(&st.path, &st.sheets)?;
                    }
                }
                if !quiet {
                    println!("Note: file will be saved to {}", path.display());
                }
                Ok(())
            }
            "save" | "close" => {
                if let Some(st) = self.putexcel_state.take() {
                    save_xlsx_sheets(&st.path, &st.sheets)?;
                    if !quiet {
                        println!("file {} saved", st.path.display());
                    }
                } else if first_tok.eq_ignore_ascii_case("save") {
                    return Err(rc_err(198, "putexcel file not set"));
                }
                Ok(())
            }
            "clear" => {
                self.putexcel_state = None;
                Ok(())
            }
            "describe" => {
                if !quiet {
                    if let Some(ref st) = self.putexcel_state {
                        println!(
                            "file: {}  sheet: {}",
                            st.path.display(),
                            st.current_sheet
                        );
                    } else {
                        println!("putexcel file not set");
                    }
                }
                Ok(())
            }
            _ => {
                // Cell assignment(s): e.g. `putexcel A1 = "text", bold` or `putexcel A1 = "Region" B1 = 2020 F1 = 2021`
                let (main, options) = split_comma(trimmed);
                let mut bold = false;
                let mut italic = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "bold" {
                        bold = true;
                    } else if low == "italic" {
                        italic = true;
                    }
                }
                let assignments = parse_putexcel_assignments(main)?;
                if assignments.is_empty() {
                    // Formatting-only call: e.g. `putexcel A1, bold` (no `=` value assignment).
                    let cell_tokens = split_names(main);
                    if !cell_tokens.is_empty()
                        && cell_tokens.iter().all(|t| parse_excel_cell_ref(t).is_some())
                    {
                        let st = self.putexcel_state.as_mut().ok_or_else(|| {
                            rc_err(198, "putexcel file not set; run putexcel set first")
                        })?;
                        let sheet_name = st.current_sheet.clone();
                        if let Some((_, cells)) =
                            st.sheets.iter_mut().find(|(n, _)| n == &sheet_name)
                        {
                            for tok in cell_tokens {
                                if let Some((r, c)) = parse_excel_cell_ref(&tok) {
                                    if let Some(existing) = cells.get_mut(&(r, c)) {
                                        if bold {
                                            existing.bold = true;
                                        }
                                        if italic {
                                            existing.italic = true;
                                        }
                                    }
                                }
                            }
                        }
                        if !st.open {
                            save_xlsx_sheets(&st.path, &st.sheets)?;
                        }
                        return Ok(());
                    }
                    return Err(rc_err(198, format!("invalid putexcel syntax: {trimmed}")));
                }
                let mut parsed_cells: Vec<(u32, u16, ExcelVal)> = Vec::with_capacity(assignments.len());
                for (lhs, rhs) in assignments {
                    let (cell_r, cell_c) = parse_excel_cell_ref(&lhs)
                        .ok_or_else(|| rc_err(198, format!("invalid Excel cell reference: {lhs}")))?;
                    let rhs_t = rhs.trim();
                    if let Some(mat_inner) = parse_paren_option(rhs_t, &["matrix", "mat"]) {
                        let mat_name = strip_quotes(mat_inner.trim());
                        let mat = resolve_matrix(
                            mat_name,
                            &self.matrices,
                            &self.r_matrices,
                            &self.e_matrices,
                            self.last_regression.as_ref(),
                        )
                        .ok_or_else(|| rc_err(111, format!("matrix '{mat_name}' not found")))?;
                        for mr in 0..mat.rows {
                            for mc in 0..mat.cols {
                                let v = mat.data[mr * mat.cols + mc];
                                let ev = if v.is_finite() {
                                    ExcelVal::Num(v)
                                } else {
                                    ExcelVal::Str(String::new())
                                };
                                parsed_cells.push((cell_r + mr as u32, cell_c + mc as u16, ev));
                            }
                        }
                        continue;
                    }
                    let cell_val = if (rhs_t.starts_with("`\"") && rhs_t.ends_with("\"'"))
                        || (rhs_t.starts_with('"') && rhs_t.ends_with('"'))
                    {
                        ExcelVal::Str(strip_quotes(rhs_t).to_string())
                    } else {
                        let env = self.scalar_env();
                        match evaluate(rhs_t, &env) {
                            Ok(Cell::Number(v)) if v.is_finite() => ExcelVal::Num(v),
                            Ok(Cell::String(s)) => ExcelVal::Str(s),
                            Ok(_) => ExcelVal::Str(String::new()),
                            Err(_) => ExcelVal::Str(strip_quotes(rhs_t).to_string()),
                        }
                    };
                    parsed_cells.push((cell_r, cell_c, cell_val));
                }
                let st = self
                    .putexcel_state
                    .as_mut()
                    .ok_or_else(|| rc_err(198, "putexcel file not set; run putexcel set first"))?;
                let sheet_name = st.current_sheet.clone();
                let sheet_cells =
                    if let Some((_, cells)) = st.sheets.iter_mut().find(|(n, _)| n == &sheet_name) {
                        cells
                    } else {
                        st.sheets
                            .push((sheet_name, std::collections::BTreeMap::new()));
                        &mut st.sheets.last_mut().unwrap().1
                    };
                for (cell_r, cell_c, cell_val) in parsed_cells {
                    sheet_cells.insert(
                        (cell_r, cell_c),
                        ExcelCell {
                            val: cell_val,
                            bold,
                            italic,
                            num_fmt: None,
                        },
                    );
                }
                if !st.open {
                    save_xlsx_sheets(&st.path, &st.sheets)?;
                }
                Ok(())
            }
        }
    }
}

#[derive(Clone, Debug)]
pub(super) enum ExcelVal {
    Num(f64),
    Str(String),
}

#[derive(Clone, Debug)]
pub(super) struct ExcelCell {
    pub(super) val: ExcelVal,
    pub(super) bold: bool,
    pub(super) italic: bool,
    pub(super) num_fmt: Option<String>,
}

pub(super) type ExcelSheetMap = std::collections::BTreeMap<(u32, u16), ExcelCell>;
pub(super) type ExcelSheetList = Vec<(String, ExcelSheetMap)>;

#[derive(Clone, Debug)]
pub(super) struct PutExcelState {
    pub(super) path: PathBuf,
    pub(super) current_sheet: String,
    pub(super) open: bool,
    pub(super) sheets: ExcelSheetList,
}

fn parse_excel_cell_ref(s: &str) -> Option<(u32, u16)> {
    let s = s.trim();
    let split_idx = s.find(|c: char| c.is_ascii_digit())?;
    let col_part = &s[..split_idx];
    let row_part = &s[split_idx..];
    if col_part.is_empty()
        || !col_part.chars().all(|c| c.is_ascii_alphabetic())
        || !row_part.chars().all(|c| c.is_ascii_digit())
    {
        return None;
    }
    let mut col: u32 = 0;
    for ch in col_part.chars() {
        let d = (ch.to_ascii_uppercase() as u32) - ('A' as u32) + 1;
        col = col * 26 + d;
    }
    let row: u32 = row_part.parse().ok()?;
    if row == 0 || col == 0 || col > u16::MAX as u32 {
        return None;
    }
    Some((row - 1, (col - 1) as u16))
}

fn decode_delimited_bytes(bytes: &[u8], enc: Option<&str>) -> String {
    // Strip UTF-8 BOM if present
    let bytes = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes);
    match enc.unwrap_or("") {
        "latin1" | "iso-8859-1" | "iso8859-1" | "iso_8859_1" => {
            bytes.iter().map(|&b| char::from(b)).collect()
        }
        "windows-1252" | "win1252" | "cp1252" | "ansi" => bytes
            .iter()
            .map(|&b| match b {
                0x80 => '\u{20AC}',
                0x82 => '\u{201A}',
                0x83 => '\u{0192}',
                0x84 => '\u{201E}',
                0x85 => '\u{2026}',
                0x86 => '\u{2020}',
                0x87 => '\u{2021}',
                0x88 => '\u{02C6}',
                0x89 => '\u{2030}',
                0x8A => '\u{0160}',
                0x8B => '\u{2039}',
                0x8C => '\u{0152}',
                0x8E => '\u{017D}',
                0x91 => '\u{2018}',
                0x92 => '\u{2019}',
                0x93 => '\u{201C}',
                0x94 => '\u{201D}',
                0x95 => '\u{2022}',
                0x96 => '\u{2013}',
                0x97 => '\u{2014}',
                0x98 => '\u{02DC}',
                0x99 => '\u{2122}',
                0x9A => '\u{0161}',
                0x9B => '\u{203A}',
                0x9C => '\u{0153}',
                0x9E => '\u{017E}',
                0x9F => '\u{0178}',
                _ => char::from(b),
            })
            .collect(),
        _ => match std::str::from_utf8(bytes) {
            Ok(s) => s.to_string(),
            Err(_) => {
                // Drop invalid UTF-8 byte sequences (Stata default import delimited utf-8 behavior)
                let mut out = String::new();
                let mut rem = bytes;
                while !rem.is_empty() {
                    match std::str::from_utf8(rem) {
                        Ok(valid) => {
                            out.push_str(valid);
                            break;
                        }
                        Err(e) => {
                            let valid_up_to = e.valid_up_to();
                            out.push_str(std::str::from_utf8(&rem[..valid_up_to]).unwrap_or(""));
                            let skip = e.error_len().unwrap_or(1);
                            rem = &rem[(valid_up_to + skip).min(rem.len())..];
                        }
                    }
                }
                out
            }
        },
    }
}

fn open_excel_workbook(
    path: &Path,
) -> Result<calamine::Sheets<std::io::BufReader<fs::File>>, String> {
    match open_workbook_auto(path) {
        Ok(wb) => Ok(wb),
        Err(orig_err) => {
            if let Ok(xlsx) = calamine::open_workbook::<calamine::Xlsx<_>, _>(path) {
                Ok(calamine::Sheets::Xlsx(xlsx))
            } else if let Ok(xls) = calamine::open_workbook::<calamine::Xls<_>, _>(path) {
                Ok(calamine::Sheets::Xls(xls))
            } else if let Ok(ods) = calamine::open_workbook::<calamine::Ods<_>, _>(path) {
                Ok(calamine::Sheets::Ods(ods))
            } else {
                Err(format!(
                    "import excel failed to open {}: {orig_err}",
                    path.display()
                ))
            }
        }
    }
}

fn excel_col_letters(col_0: u32) -> String {
    let mut n = col_0;
    let mut out = String::new();
    loop {
        out.insert(0, (b'A' + (n % 26) as u8) as char);
        if n < 26 {
            break;
        }
        n = n / 26 - 1;
    }
    out
}

fn load_xlsx_sheets(path: &Path) -> Result<ExcelSheetList, String> {
    let mut wb = open_excel_workbook(path)?;
    let names = wb.sheet_names().to_vec();
    let mut out = Vec::with_capacity(names.len());
    for name in names {
        let mut cells = std::collections::BTreeMap::new();
        if let Ok(range) = wb.worksheet_range(&name) {
            let (r0, c0) = range.start().unwrap_or((0, 0));
            for (r, row) in range.rows().enumerate() {
                for (c, cell) in row.iter().enumerate() {
                    let val = match cell {
                        Data::Int(i) => Some(ExcelVal::Num(*i as f64)),
                        Data::Float(f) if f.is_finite() => Some(ExcelVal::Num(*f)),
                        Data::String(s) => Some(ExcelVal::Str(s.clone())),
                        Data::Bool(b) => Some(ExcelVal::Num(if *b { 1.0 } else { 0.0 })),
                        Data::DateTime(dt) => Some(ExcelVal::Num(dt.as_f64())),
                        Data::DateTimeIso(s) | Data::DurationIso(s) => Some(ExcelVal::Str(s.clone())),
                        _ => None,
                    };
                    if let Some(val) = val {
                        cells.insert(
                            (r0 + r as u32, (c0 + c as u32) as u16),
                            ExcelCell {
                                val,
                                bold: false,
                                italic: false,
                                num_fmt: None,
                            },
                        );
                    }
                }
            }
        }
        out.push((name, cells));
    }
    Ok(out)
}

fn stata_fmt_to_excel(fmt: &str) -> Option<String> {
    let f = fmt.trim().trim_start_matches('%').trim_start_matches('-');
    if f.is_empty() || f.starts_with('t') || f.ends_with('s') {
        return None;
    }
    let has_comma = f.ends_with('c');
    let body = f.trim_end_matches('c');
    let kind = body.chars().last()?;
    if kind != 'f' && kind != 'g' {
        return None;
    }
    let num_part = &body[..body.len() - 1];
    let dec = num_part
        .split_once('.')
        .and_then(|(_, d)| d.parse::<usize>().ok())
        .unwrap_or(0);
    if has_comma {
        if dec > 0 {
            Some(format!("#,##0.{}", "0".repeat(dec)))
        } else {
            Some("#,##0".to_string())
        }
    } else if kind == 'f' && dec > 0 {
        Some(format!("0.{}", "0".repeat(dec)))
    } else {
        None
    }
}

fn excel_num_fmt_to_stata(nf: &str) -> Option<String> {
    let s = nf.trim();
    if s.is_empty() || s.eq_ignore_ascii_case("General") {
        return None;
    }
    let has_comma = s.contains(',');
    let dec = s
        .split_once('.')
        .map(|(_, frac)| frac.chars().take_while(|c| *c == '0' || *c == '#').count())
        .unwrap_or(0);
    if has_comma && dec == 0 {
        Some("%10.0gc".to_string())
    } else if has_comma && dec > 0 {
        Some(format!("%14.{dec}fc"))
    } else if dec >= 2 {
        Some(format!("%14.{dec}f"))
    } else {
        None
    }
}

fn read_xlsx_col_formats(
    path: &Path,
    sheet_idx: usize,
    data_row_0based: u32,
    c_start: u32,
    ncols: usize,
) -> Vec<Option<String>> {
    use std::io::Read;
    let Ok(file) = fs::File::open(path) else {
        return vec![None; ncols];
    };
    let Ok(mut archive) = zip::ZipArchive::new(file) else {
        return vec![None; ncols];
    };
    const MAX_STYLES_BYTES: u64 = 16 * 1024 * 1024;
    const MAX_SHEET_BYTES: usize = 16 * 1024 * 1024;
    const CHUNK_BYTES: usize = 64 * 1024;
    let target_r = data_row_0based + 1;
    let mut styles_xml = String::new();
    if let Ok(entry) = archive.by_name("xl/styles.xml") {
        let _ = entry.take(MAX_STYLES_BYTES).read_to_string(&mut styles_xml);
    }
    let sheet_xml_name = format!("xl/worksheets/sheet{}.xml", sheet_idx + 1);
    let mut sheet_xml = String::new();
    if let Ok(mut entry) = archive.by_name(&sheet_xml_name) {
        let mut raw = Vec::new();
        let mut buf = [0u8; CHUNK_BYTES];
        let mut scanned_up_to = 0usize;
        while raw.len() < MAX_SHEET_BYTES {
            let max_read = (MAX_SHEET_BYTES - raw.len()).min(buf.len());
            let Ok(n) = entry.read(&mut buf[..max_read]) else {
                break;
            };
            if n == 0 {
                break;
            }
            raw.extend_from_slice(&buf[..n]);
            let window_start = scanned_up_to.saturating_sub(256);
            let text = String::from_utf8_lossy(&raw[window_start..]);
            if text.contains("</sheetData>") {
                break;
            }
            let mut saw_past_target = false;
            let mut scan = 0usize;
            while let Some(idx) = text[scan..].find("<row ") {
                let abs = scan + idx;
                let Some(end_rel) = text[abs..].find('>') else {
                    break;
                };
                let tag = &text[abs..abs + end_rel];
                if let Some(rn) = extract_xml_attr(tag, "r").and_then(|v| v.parse::<u32>().ok()) {
                    if rn > target_r {
                        saw_past_target = true;
                        break;
                    }
                }
                scan = abs + end_rel + 1;
            }
            if saw_past_target {
                break;
            }
            scanned_up_to = raw.len();
        }
        sheet_xml = String::from_utf8_lossy(&raw).into_owned();
    }
    if styles_xml.is_empty() || sheet_xml.is_empty() {
        return vec![None; ncols];
    }
    // Parse custom numFmts: numFmtId -> formatCode
    let mut custom_fmts: std::collections::HashMap<u32, String> = std::collections::HashMap::new();
    let mut pos = 0usize;
    while let Some(idx) = styles_xml[pos..].find("<numFmt ") {
        let abs = pos + idx;
        let end = styles_xml[abs..].find('>').map(|e| abs + e).unwrap_or(styles_xml.len());
        let tag = &styles_xml[abs..end];
        let id = extract_xml_attr(tag, "numFmtId").and_then(|v| v.parse::<u32>().ok());
        let code = extract_xml_attr(tag, "formatCode");
        if let (Some(id), Some(code)) = (id, code) {
            custom_fmts.insert(id, code);
        }
        pos = end.saturating_add(1);
    }
    // Parse cellXfs numFmtId list
    let mut xf_num_fmts: Vec<u32> = Vec::new();
    if let Some(xf_start) = styles_xml.find("<cellXfs") {
        let xf_end = styles_xml[xf_start..]
            .find("</cellXfs>")
            .map(|e| xf_start + e)
            .unwrap_or(styles_xml.len());
        let xfs = &styles_xml[xf_start..xf_end];
        let mut p = 0usize;
        while let Some(idx) = xfs[p..].find("<xf") {
            let abs = p + idx;
            let after_xf = xfs.as_bytes().get(abs + 3).copied();
            if !matches!(after_xf, Some(b' ' | b'>' | b'/' | b'\t' | b'\r' | b'\n')) {
                p = abs + 3;
                continue;
            }
            let end = xfs[abs..].find('>').map(|e| abs + e).unwrap_or(xfs.len());
            let tag = &xfs[abs..end];
            let id = extract_xml_attr(tag, "numFmtId")
                .and_then(|v| v.parse::<u32>().ok())
                .unwrap_or(0);
            xf_num_fmts.push(id);
            p = end.saturating_add(1);
        }
    }
    // Scan target 1-based row in sheet XML for cell `r="A2"` and `s="idx"`
    let mut out = vec![None; ncols];
    let mut p = 0usize;
    while let Some(idx) = sheet_xml[p..].find("<c ") {
        let abs = p + idx;
        let end = sheet_xml[abs..].find('>').map(|e| abs + e).unwrap_or(sheet_xml.len());
        let tag = &sheet_xml[abs..end];
        if let Some(cell_ref) = extract_xml_attr(tag, "r") {
            let letters: String = cell_ref.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
            let row_num = cell_ref[letters.len()..].parse::<u32>().unwrap_or(0);
            if row_num > target_r {
                break;
            }
            if row_num == target_r {
                let mut col_idx = 0u32;
                for ch in letters.bytes() {
                    col_idx = col_idx * 26 + ((ch.to_ascii_uppercase() - b'A') as u32 + 1);
                }
                let col_0 = col_idx.saturating_sub(1);
                if col_0 >= c_start && ((col_0 - c_start) as usize) < ncols {
                    if let Some(s_idx) = extract_xml_attr(tag, "s").and_then(|v| v.parse::<usize>().ok()) {
                        if let Some(&nf_id) = xf_num_fmts.get(s_idx) {
                            let code = match nf_id {
                                3 => Some("#,##0"),
                                4 => Some("#,##0.00"),
                                2 => Some("0.00"),
                                _ => custom_fmts.get(&nf_id).map(String::as_str),
                            };
                            if let Some(cstr) = code {
                                out[(col_0 - c_start) as usize] = excel_num_fmt_to_stata(cstr);
                            }
                        }
                    }
                }
            }
        }
        p = end.saturating_add(1);
    }
    out
}

fn extract_xml_attr(tag: &str, attr: &str) -> Option<String> {
    let needle = format!("{attr}=\"");
    let start = tag.find(&needle)? + needle.len();
    let end = tag[start..].find('"')?;
    Some(tag[start..start + end].to_string())
}

fn save_xlsx_sheets(path: &Path, sheets: &[(String, ExcelSheetMap)]) -> Result<(), String> {
    let mut wb = rust_xlsxwriter::Workbook::new();
    let mut fmt_cache: std::collections::HashMap<(bool, bool, Option<String>), rust_xlsxwriter::Format> =
        std::collections::HashMap::new();
    for (name, cells) in sheets {
        let ws = wb.add_worksheet();
        let _ = ws.set_name(name);
        for (&(r, c), cell) in cells {
            let needs_fmt = cell.bold || cell.italic || cell.num_fmt.is_some();
            let fmt = if needs_fmt {
                let key = (cell.bold, cell.italic, cell.num_fmt.clone());
                Some(fmt_cache.entry(key).or_insert_with(|| {
                    let mut f = rust_xlsxwriter::Format::new();
                    if cell.bold {
                        f = f.set_bold();
                    }
                    if cell.italic {
                        f = f.set_italic();
                    }
                    if let Some(ref nf) = cell.num_fmt {
                        f = f.set_num_format(nf);
                    }
                    f
                }))
            } else {
                None
            };
            match (&cell.val, fmt) {
                (ExcelVal::Num(v), Some(f)) => {
                    ws.write_number_with_format(r, c, *v, f)
                        .map_err(|e| e.to_string())?;
                }
                (ExcelVal::Num(v), None) => {
                    ws.write_number(r, c, *v).map_err(|e| e.to_string())?;
                }
                (ExcelVal::Str(s), Some(f)) => {
                    ws.write_string_with_format(r, c, s, f)
                        .map_err(|e| e.to_string())?;
                }
                (ExcelVal::Str(s), None) => {
                    ws.write_string(r, c, s).map_err(|e| e.to_string())?;
                }
            }
        }
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            let _ = fs::create_dir_all(parent);
        }
    }
    wb.save(path)
        .map_err(|e| format!("could not write {}: {e}", path.display()))?;
    Ok(())
}

/// Split `A1 = "Region" B1 = 2020 F1 = 2021` into `(cell_ref, rhs)` pairs.
fn parse_putexcel_assignments(main: &str) -> Result<Vec<(String, String)>, String> {
    let bytes = main.as_bytes();
    let mut eq_positions: Vec<(usize, usize, usize)> = Vec::new(); // (lhs_start, lhs_end, eq_idx)
    let mut i = 0usize;
    let mut in_quote = false;
    let mut compound_depth = 0usize;
    let mut paren_depth = 0usize;
    while i < bytes.len() {
        if !in_quote && i + 1 < bytes.len() && bytes[i] == b'`' && bytes[i + 1] == b'"' {
            compound_depth += 1;
            i += 2;
            continue;
        }
        if compound_depth > 0 && i + 1 < bytes.len() && bytes[i] == b'"' && bytes[i + 1] == b'\'' {
            compound_depth -= 1;
            i += 2;
            continue;
        }
        if compound_depth == 0 && bytes[i] == b'"' {
            in_quote = !in_quote;
            i += 1;
            continue;
        }
        if !in_quote && compound_depth == 0 {
            if bytes[i] == b'(' {
                paren_depth += 1;
            } else if bytes[i] == b')' {
                paren_depth = paren_depth.saturating_sub(1);
            } else if paren_depth == 0
                && bytes[i] == b'='
                && (i == 0 || !matches!(bytes[i - 1], b'=' | b'!' | b'<' | b'>'))
                && (i + 1 >= bytes.len() || bytes[i + 1] != b'=')
            {
                // Walk backward over whitespace then the cell ref token
                let mut end = i;
                while end > 0 && bytes[end - 1].is_ascii_whitespace() {
                    end -= 1;
                }
                let mut start = end;
                while start > 0 && !bytes[start - 1].is_ascii_whitespace() {
                    start -= 1;
                }
                let tok = &main[start..end];
                if parse_excel_cell_ref(tok).is_some() {
                    eq_positions.push((start, end, i));
                }
            }
        }
        i += 1;
    }
    let mut out = Vec::with_capacity(eq_positions.len());
    for idx in 0..eq_positions.len() {
        let (ls, le, eq_i) = eq_positions[idx];
        let rhs_end = if idx + 1 < eq_positions.len() {
            eq_positions[idx + 1].0
        } else {
            main.len()
        };
        let lhs = main[ls..le].trim().to_string();
        let rhs = main[eq_i + 1..rhs_end].trim().to_string();
        out.push((lhs, rhs));
    }
    Ok(out)
}
