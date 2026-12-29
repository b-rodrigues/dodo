//! Cross-platform, pure-Rust output hub for streaming stdout and teeing to plain-text logs.

use std::cell::RefCell;
use std::collections::VecDeque;
use std::env;
use std::fmt;
use std::fs::{File, OpenOptions};
use std::io::{self, LineWriter, Write};
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::time::{SystemTime, UNIX_EPOCH};

const RESULTS_BUFFER_MAX_BYTES: usize = 2 * 1024 * 1024;
const MONTHS: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];

/// Break Unix seconds into `(year, month_1_12, day_1_31, hour, minute, second)` in UTC
/// using Howard Hinnant's civil-from-days algorithm.
fn utc_parts_from_secs(secs: u64) -> (i64, u32, u32, u32, u32, u32) {
    let days = secs / 86_400;
    let sod = secs % 86_400;
    let hour = (sod / 3_600) as u32;
    let min = ((sod % 3_600) / 60) as u32;
    let sec = (sod % 60) as u32;
    let z = days as i64 + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = (if mp < 10 { mp + 3 } else { mp - 9 }) as u32;
    let year = if m <= 2 { y + 1 } else { y };
    (year, m, d, hour, min, sec)
}

fn unix_secs_now() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

fn format_date_stata(secs: u64) -> String {
    let (year, m, d, _, _, _) = utc_parts_from_secs(secs);
    let mon = MONTHS[(m as usize).saturating_sub(1).min(11)];
    format!("{d:>2} {mon} {year:04}")
}

fn format_time_stata(secs: u64) -> String {
    let (_, _, _, hour, min, sec) = utc_parts_from_secs(secs);
    format!("{hour:02}:{min:02}:{sec:02}")
}

fn format_log_timestamp(secs: u64) -> String {
    let (year, m, d, hour, min, sec) = utc_parts_from_secs(secs);
    let mon = MONTHS[(m as usize).saturating_sub(1).min(11)];
    format!("{d} {mon} {year:04}, {hour:02}:{min:02}:{sec:02}")
}

/// Current UTC date formatted for Stata `c(current_date)` (e.g. `"29 Dec 2026"` or `" 5 Jan 2026"`).
pub fn current_date_stata() -> String {
    format_date_stata(unix_secs_now())
}

/// Current UTC time formatted for Stata `c(current_time)` (`"HH:MM:SS"`).
pub fn current_time_stata() -> String {
    format_time_stata(unix_secs_now())
}

/// Current UTC timestamp formatted for Stata log banners (e.g. `"29 Dec 2026, 18:46:25"`).
pub fn current_log_timestamp() -> String {
    format_log_timestamp(unix_secs_now())
}

/// Cross-platform user home directory lookup (`HOME` on Unix/macOS, `USERPROFILE` on Windows).
pub fn home_dir() -> Option<PathBuf> {
    env::var_os("HOME")
        .filter(|v| !v.is_empty())
        .or_else(|| env::var_os("USERPROFILE").filter(|v| !v.is_empty()))
        .map(PathBuf::from)
}

/// Canonical target path for collision detection across open log handles.
/// Resolves existing files directly via `canonicalize()`, or canonicalizes the parent
/// directory and appends `file_name()` when the file does not yet exist.
pub fn canonical_target_path(path: &Path) -> PathBuf {
    if let Ok(canon) = path.canonicalize() {
        return canon;
    }
    if let (Some(parent), Some(fname)) = (path.parent(), path.file_name()) {
        let base = if parent.as_os_str().is_empty() {
            Path::new(".")
        } else {
            parent
        };
        if let Ok(canon_parent) = base.canonicalize() {
            return canon_parent.join(fname);
        }
    }
    path.to_path_buf()
}

/// Open a log file wrapped in a `LineWriter` so intra-line `print!` fragments batch in user
/// space while every `\n` flushes promptly. When `!append`, truncates first and reopens in
/// append mode (`O_APPEND` on POSIX) so descriptors never write past EOF or create NUL holes.
pub fn open_log_file(path: &Path, append: bool) -> io::Result<LineWriter<File>> {
    if !append {
        File::create(path)?;
    }
    let file = OpenOptions::new().create(true).append(true).open(path)?;
    Ok(LineWriter::new(file))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LogFormat {
    Text,
    Smcl,
}

impl LogFormat {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Text => "text",
            Self::Smcl => "smcl",
        }
    }
}

pub struct OpenLog {
    pub key: Option<String>,
    pub display_name: String,
    pub path: PathBuf,
    pub canon_path: PathBuf,
    pub file: LineWriter<File>,
    pub format: LogFormat,
    pub paused: bool,
    pub show_msg: Option<bool>,
}

pub struct TeeLog {
    pub path: PathBuf,
    pub canon_path: PathBuf,
    pub file: LineWriter<File>,
}

pub struct OutputHub {
    pub open_logs: Vec<OpenLog>,
    pub tee_log: Option<TeeLog>,
    results_buffer: VecDeque<String>,
    results_bytes: usize,
    partial_line: String,
}

impl Default for OutputHub {
    fn default() -> Self {
        Self::new()
    }
}

impl OutputHub {
    pub fn new() -> Self {
        Self {
            open_logs: Vec::new(),
            tee_log: None,
            results_buffer: VecDeque::new(),
            results_bytes: 0,
            partial_line: String::new(),
        }
    }

    fn write_to_files(&mut self, text: &str) {
        let bytes = text.as_bytes();
        for log in &mut self.open_logs {
            if !log.paused {
                let _ = log.file.write_all(bytes);
            }
        }
        if let Some(ref mut tee) = self.tee_log {
            let _ = tee.file.write_all(bytes);
        }
    }

    fn push_results_line(&mut self, mut line: String) {
        if line.ends_with('\r') {
            line.pop();
        }
        let added = line.len() + 1;
        self.results_buffer.push_back(line);
        self.results_bytes += added;
        while self.results_bytes > RESULTS_BUFFER_MAX_BYTES {
            if let Some(oldest) = self.results_buffer.pop_front() {
                self.results_bytes = self.results_bytes.saturating_sub(oldest.len() + 1);
            } else {
                self.results_bytes = 0;
                break;
            }
        }
    }

    fn append_results_text(&mut self, text: &str) {
        if text.is_empty() {
            return;
        }
        if !text.contains('\n') {
            self.partial_line.push_str(text);
            if self.partial_line.len() > RESULTS_BUFFER_MAX_BYTES {
                let overflow = std::mem::take(&mut self.partial_line);
                self.push_results_line(overflow);
            }
            return;
        }
        let mut parts = text.split('\n');
        let first = parts.next().unwrap_or("");
        let mut combined = std::mem::take(&mut self.partial_line);
        combined.push_str(first);
        self.push_results_line(combined);

        let mut pending = parts.next();
        for next in parts {
            if let Some(line) = pending.replace(next) {
                self.push_results_line(line.to_string());
            }
        }
        if let Some(tail) = pending {
            if tail.len() > RESULTS_BUFFER_MAX_BYTES {
                self.push_results_line(tail.to_string());
            } else {
                self.partial_line.push_str(tail);
            }
        }
    }

    /// Record output already emitted to stdout into all active logs, tee log, and `@Results`.
    pub fn record_output(&mut self, text: &str) {
        if text.is_empty() {
            return;
        }
        self.write_to_files(text);
        self.append_results_text(text);
    }

    /// Echo a command line (`. <cmd>`) into active logs, tee log, and `@Results` (not stdout).
    pub fn record_command_echo(&mut self, cmd_line: &str) {
        let trimmed = cmd_line.trim();
        if trimmed.is_empty() {
            return;
        }
        let line = format!(". {trimmed}\n");
        self.write_to_files(&line);
        if !self.partial_line.is_empty() {
            let partial = std::mem::take(&mut self.partial_line);
            self.push_results_line(partial);
        }
        self.push_results_line(format!(". {trimmed}"));
    }

    /// Record text (typically stderr error messages) into active logs, tee log, and `@Results`
    /// without writing to stdout.
    pub fn record_logs_only(&mut self, text: &str) {
        if text.is_empty() {
            return;
        }
        self.write_to_files(text);
        self.append_results_text(text);
    }

    /// Full text of the in-memory `@Results` buffer (for `translate @Results ...`).
    pub fn results_text(&self) -> String {
        let mut out = String::new();
        for (i, line) in self.results_buffer.iter().enumerate() {
            if i > 0 {
                out.push('\n');
            }
            out.push_str(line);
        }
        if !self.partial_line.is_empty() {
            if !self.results_buffer.is_empty() {
                out.push('\n');
            }
            out.push_str(&self.partial_line);
        }
        out
    }

    pub fn flush_all(&mut self) {
        for log in &mut self.open_logs {
            let _ = log.file.flush();
        }
        if let Some(ref mut tee) = self.tee_log {
            let _ = tee.file.flush();
        }
    }
}

thread_local! {
    static ACTIVE_HUB: RefCell<Option<Rc<RefCell<OutputHub>>>> = const { RefCell::new(None) };
}

pub struct OutputGuard {
    prev: Option<Rc<RefCell<OutputHub>>>,
}

impl Drop for OutputGuard {
    fn drop(&mut self) {
        ACTIVE_HUB.with(|slot| {
            *slot.borrow_mut() = self.prev.take();
        });
    }
}

/// Activate `hub` for the current thread until the returned guard is dropped.
pub fn activate(hub: Rc<RefCell<OutputHub>>) -> OutputGuard {
    let prev = ACTIVE_HUB.with(|slot| slot.borrow_mut().replace(hub));
    OutputGuard { prev }
}

/// Write `text` to stdout and record it in the currently active `OutputHub`, if any.
pub fn emit_str(text: &str) {
    let mut out = io::stdout().lock();
    let _ = out.write_all(text.as_bytes());
    if text.contains('\n') {
        let _ = out.flush();
    }
    drop(out);
    ACTIVE_HUB.with(|slot| {
        if let Some(ref hub) = *slot.borrow() {
            hub.borrow_mut().record_output(text);
        }
    });
}

/// Record `text` in active logs, tee log, and `@Results` without writing to stdout.
pub fn record_to_logs_only(text: &str) {
    ACTIVE_HUB.with(|slot| {
        if let Some(ref hub) = *slot.borrow() {
            hub.borrow_mut().record_logs_only(text);
        }
    });
}

pub fn write_fmt(args: fmt::Arguments<'_>) {
    let text = args.to_string();
    emit_str(&text);
}

pub fn write_line(args: fmt::Arguments<'_>) {
    let mut text = args.to_string();
    text.push('\n');
    emit_str(&text);
}

pub fn write_newline() {
    emit_str("\n");
}

#[macro_export]
macro_rules! dodo_println {
    () => {
        $crate::output::write_newline()
    };
    ($($arg:tt)*) => {
        $crate::output::write_line(format_args!($($arg)*))
    };
}

#[macro_export]
macro_rules! dodo_print {
    ($($arg:tt)*) => {
        $crate::output::write_fmt(format_args!($($arg)*))
    };
}

pub(crate) use crate::dodo_print as print;
pub(crate) use crate::dodo_println as println;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_utc_dates_and_log_timestamps() {
        // 2026-01-05 09:04:01 UTC -> days since 1970-01-01: 20458
        let secs = 20_458 * 86_400 + 9 * 3_600 + 4 * 60 + 1;
        assert_eq!(format_date_stata(secs), " 5 Jan 2026");
        assert_eq!(format_time_stata(secs), "09:04:01");
        assert_eq!(format_log_timestamp(secs), "5 Jan 2026, 09:04:01");

        // 1970-01-01 00:00:00 UTC
        assert_eq!(format_date_stata(0), " 1 Jan 1970");
        assert_eq!(format_time_stata(0), "00:00:00");
        assert_eq!(format_log_timestamp(0), "1 Jan 1970, 00:00:00");
    }

    #[test]
    fn output_hub_tracks_partial_lines_and_caps_results_buffer() {
        let mut hub = OutputHub::new();
        hub.record_output("hello ");
        hub.record_output("world\r\n");
        hub.record_command_echo("display 1");
        hub.record_output("1");
        assert_eq!(hub.results_text(), "hello world\n. display 1\n1");

        // Push more than 2 MiB and verify oldest entries are evicted.
        let chunk = format!("{}\n", "x".repeat(4095));
        for _ in 0..600 {
            hub.record_output(&chunk);
        }
        let text = hub.results_text();
        assert!(text.len() <= RESULTS_BUFFER_MAX_BYTES + 4096);
        assert!(!text.starts_with("hello world"));
    }

    #[test]
    fn active_hub_guard_restores_previous_and_isolates_threads() {
        let hub1 = Rc::new(RefCell::new(OutputHub::new()));
        let hub2 = Rc::new(RefCell::new(OutputHub::new()));
        let _g1 = activate(Rc::clone(&hub1));
        record_to_logs_only("outer1\n");
        {
            let _g2 = activate(Rc::clone(&hub2));
            record_to_logs_only("inner2\n");
        }
        record_to_logs_only("outer2\n");

        let join_res = std::thread::spawn(|| {
            let t_hub = Rc::new(RefCell::new(OutputHub::new()));
            let _gt = activate(Rc::clone(&t_hub));
            record_to_logs_only("thread_msg\n");
            let res = t_hub.borrow().results_text();
            res
        })
        .join()
        .unwrap();

        assert_eq!(hub1.borrow().results_text(), "outer1\nouter2");
        assert_eq!(hub2.borrow().results_text(), "inner2");
        assert_eq!(join_res, "thread_msg");
    }

    #[test]
    fn append_results_text_linear_multiline_and_open_log_file_truncate_append() {
        let mut hub = OutputHub::new();
        hub.record_output("lead ");
        let mut big = String::new();
        for i in 0..10_000 {
            big.push_str(&format!("line_{i}\r\n"));
        }
        big.push_str("tail");
        hub.record_output(&big);
        let res = hub.results_text();
        assert!(res.starts_with("lead line_0\nline_1\n"));
        assert!(res.ends_with("line_9999\ntail"));

        let tmp = std::env::temp_dir().join(format!(
            "dodo-output-trunc-test-{}-{}.log",
            std::process::id(),
            unix_secs_now()
        ));
        {
            let mut f = open_log_file(&tmp, false).unwrap();
            f.write_all(b"first-longer-content\n").unwrap();
            f.flush().unwrap();
        }
        {
            let mut f = open_log_file(&tmp, false).unwrap();
            f.write_all(b"short\n").unwrap();
            f.flush().unwrap();
        }
        let body = std::fs::read_to_string(&tmp).unwrap();
        assert_eq!(body, "short\n");
        let canon1 = canonical_target_path(&tmp);
        let non_exist = std::env::temp_dir().join("dodo-definitely-missing-log-987654.log");
        let canon2 = canonical_target_path(&non_exist);
        assert!(canon1.is_absolute());
        assert!(canon2.is_absolute());
        let _ = std::fs::remove_file(&tmp);
    }

    #[test]
    fn results_text_preserves_leading_blank_line_before_partial_line() {
        let mut hub = OutputHub::new();
        hub.record_output("\n");
        hub.record_output("foo");
        assert_eq!(hub.results_text(), "\nfoo");
    }
}
