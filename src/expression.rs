use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::HashMap;

thread_local! {
    static LAST_REGEX_CAPS: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    static LAST_REGEX_NAMED_CAPS: RefCell<HashMap<String, String>> = RefCell::new(HashMap::new());
}
use std::path::Path;

use dta::stata::missing_value::MissingValue;

use crate::dataset::{compare_cells, Cell, Dataset};
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::regression::FittedRegression;

#[derive(Clone)]
pub struct EvalEnv<'a> {
    pub dataset: Option<&'a Dataset>,
    pub row: Option<usize>,
    pub username: &'a str,
    pub cwd: &'a Path,
    pub workdir: &'a Path,
    pub sandbox: bool,
    pub allow_file_io: bool,
    pub group_rows: Option<&'a [usize]>,
    pub group_position: Option<usize>,
    pub group_size: Option<usize>,
    pub r_results: Option<&'a HashMap<String, Cell>>,
    pub e_results: Option<&'a HashMap<String, Cell>>,
    pub s_results: Option<&'a HashMap<String, Cell>>,
    pub staged_return: Option<&'a HashMap<String, Cell>>,
    pub staged_ereturn: Option<&'a HashMap<String, Cell>>,
    pub staged_sreturn: Option<&'a HashMap<String, Cell>>,
    pub e_sample: Option<&'a [bool]>,
    pub scalars: Option<&'a HashMap<String, Cell>>,
    pub b_coefs: Option<&'a HashMap<String, f64>>,
    pub se_coefs: Option<&'a HashMap<String, f64>>,
    pub rng_state: Option<&'a RefCell<crate::rng::Mt64>>,
    pub last_rc: i32,
    pub stata_version: f64,
    pub active_version: f64,
    pub caller_version: f64,
    pub matrices: Option<&'a HashMap<String, StataMatrix>>,
    pub r_matrices: Option<&'a HashMap<String, StataMatrix>>,
    pub e_matrices: Option<&'a HashMap<String, StataMatrix>>,
    pub last_regression: Option<&'a FittedRegression>,
    pub panel_var: Option<&'a str>,
    pub time_var: Option<&'a str>,
    /// `replay()` inside an ado program: true when the program was called with no
    /// arguments or only options (`'0'` is empty or starts with a comma).
    pub replay: bool,
    /// `_by()` inside a `byable` program: true when invoked under a `by:` prefix.
    pub in_by: bool,
    /// Current active Stata frame name (`c(frame)`).
    pub current_frame: &'a str,
    /// Whether output is currently unquiet (`c(noisily)`).
    pub noisily: bool,
    /// Whether the dataset in memory has unsaved modifications (`c(changed)`).
    pub data_changed: bool,
    /// Active `adopath` directories (`c(adopath)`).
    pub adopath: &'a [std::path::PathBuf],
    /// Currently loaded dataset filename (`c(filename)`).
    pub filename: &'a str,
    /// Default confidence level set by `set level` (`c(level)`).
    pub level: f64,
    /// Default Bayesian credible level set by `set clevel` (`c(clevel)`).
    pub clevel: f64,
    pub rng_kind: &'a str,
    pub rngstream: u32,
    pub rngseed_mt64s: &'a str,
    /// Inactive frames map for `frval()` lookups.
    pub frames: Option<&'a HashMap<String, Option<Dataset>>>,
    /// Interpreter-scoped `collect` settings for `c(collect_*)` / `c(*_style)`.
    pub collect_settings: Option<&'a crate::interpreter::table_collect::CollectSettings>,
    /// Current screen/log line width (`c(linesize)`).
    pub linesize: usize,
    /// Current default log format (`c(logtype)`): `"text"` or `"smcl"`.
    pub logtype: &'a str,
    /// Whether default log open/close banners are shown (`c(logmsg)`).
    pub logmsg: bool,
    /// Current trace depth set by `set tracedepth` (`c(tracedepth)`).
    pub tracedepth: usize,
}

impl<'a> EvalEnv<'a> {
    pub fn scalar(username: &'a str, cwd: &'a Path) -> Self {
        Self {
            dataset: None,
            row: None,
            username,
            cwd,
            workdir: cwd,
            sandbox: true,
            allow_file_io: false,
            group_rows: None,
            group_position: None,
            group_size: None,
            r_results: None,
            e_results: None,
            s_results: None,
            staged_return: None,
            staged_ereturn: None,
            staged_sreturn: None,
            e_sample: None,
            scalars: None,
            b_coefs: None,
            se_coefs: None,
            rng_state: None,
            rng_kind: "mt64",
            rngstream: 1,
            rngseed_mt64s: "",
            frames: None,
            collect_settings: None,
            last_rc: 0,
            stata_version: 19.0,
            active_version: 19.0,
            caller_version: 19.0,
            matrices: None,
            r_matrices: None,
            e_matrices: None,
            last_regression: None,
            panel_var: None,
            time_var: None,
            replay: false,
            in_by: false,
            current_frame: "default",
            noisily: true,
            data_changed: false,
            adopath: &[],
            filename: "",
            level: 95.0,
            clevel: 95.0,
            linesize: 80,
            logtype: "smcl",
            logmsg: true,
            tracedepth: 32000,
        }
    }

    pub fn row(dataset: &'a Dataset, row: usize, username: &'a str, cwd: &'a Path) -> Self {
        Self {
            dataset: Some(dataset),
            row: Some(row),
            username,
            cwd,
            workdir: cwd,
            sandbox: true,
            allow_file_io: false,
            group_rows: None,
            group_position: None,
            group_size: None,
            r_results: None,
            e_results: None,
            s_results: None,
            staged_return: None,
            staged_ereturn: None,
            staged_sreturn: None,
            e_sample: None,
            scalars: None,
            b_coefs: None,
            se_coefs: None,
            rng_state: None,
            rng_kind: "mt64",
            rngstream: 1,
            rngseed_mt64s: "",
            frames: None,
            collect_settings: None,
            last_rc: 0,
            stata_version: 19.0,
            active_version: 19.0,
            caller_version: 19.0,
            matrices: None,
            r_matrices: None,
            e_matrices: None,
            last_regression: None,
            panel_var: None,
            time_var: None,
            replay: false,
            in_by: false,
            current_frame: "default",
            noisily: true,
            data_changed: false,
            adopath: &[],
            filename: "",
            level: 95.0,
            clevel: 95.0,
            linesize: 80,
            logtype: "smcl",
            logmsg: true,
            tracedepth: 32000,
        }
    }

    pub fn row_grouped(
        dataset: &'a Dataset,
        row: usize,
        username: &'a str,
        cwd: &'a Path,
        group_rows: Option<&'a [usize]>,
        group_position: Option<usize>,
        group_size: Option<usize>,
    ) -> Self {
        Self {
            dataset: Some(dataset),
            row: Some(row),
            username,
            cwd,
            workdir: cwd,
            sandbox: true,
            allow_file_io: false,
            group_rows,
            group_position,
            group_size,
            r_results: None,
            e_results: None,
            s_results: None,
            staged_return: None,
            staged_ereturn: None,
            staged_sreturn: None,
            e_sample: None,
            scalars: None,
            b_coefs: None,
            se_coefs: None,
            rng_state: None,
            rng_kind: "mt64",
            rngstream: 1,
            rngseed_mt64s: "",
            frames: None,
            collect_settings: None,
            last_rc: 0,
            stata_version: 19.0,
            active_version: 19.0,
            caller_version: 19.0,
            matrices: None,
            r_matrices: None,
            e_matrices: None,
            last_regression: None,
            panel_var: None,
            time_var: None,
            replay: false,
            in_by: false,
            current_frame: "default",
            noisily: true,
            data_changed: false,
            adopath: &[],
            filename: "",
            level: 95.0,
            clevel: 95.0,
            linesize: 80,
            logtype: "smcl",
            logmsg: true,
            tracedepth: 32000,
        }
    }

    pub fn with_r_results(mut self, r_results: &'a HashMap<String, Cell>) -> Self {
        self.r_results = Some(r_results);
        self
    }

    pub fn with_e_results(
        mut self,
        e_results: &'a HashMap<String, Cell>,
        e_sample: Option<&'a [bool]>,
    ) -> Self {
        self.e_results = Some(e_results);
        self.e_sample = e_sample;
        self
    }

    pub fn with_s_results(mut self, s_results: &'a HashMap<String, Cell>) -> Self {
        self.s_results = Some(s_results);
        self
    }

    pub fn with_scalars(mut self, scalars: &'a HashMap<String, Cell>) -> Self {
        self.scalars = Some(scalars);
        self
    }

    pub fn with_est_coefs(
        mut self,
        b_coefs: Option<&'a HashMap<String, f64>>,
        se_coefs: Option<&'a HashMap<String, f64>>,
    ) -> Self {
        self.b_coefs = b_coefs;
        self.se_coefs = se_coefs;
        self
    }

    pub fn with_rng(mut self, rng_state: &'a RefCell<crate::rng::Mt64>) -> Self {
        self.rng_state = Some(rng_state);
        self
    }

    pub fn with_rc(mut self, last_rc: i32) -> Self {
        self.last_rc = last_rc;
        self
    }

    pub fn with_versions(mut self, stata_version: f64, active_version: f64) -> Self {
        self.stata_version = stata_version;
        self.active_version = active_version;
        self
    }

    pub fn effective_panel_var(&self) -> Option<&'a str> {
        if let Some(p) = self.panel_var {
            return Some(p);
        }
        let ds = self.dataset?;
        ds.characteristics
            .iter()
            .find(|c| {
                matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(c.name(), "_TSpanel" | "iis")
            })
            .map(|c| c.value().trim())
            .filter(|s| !s.is_empty())
    }

    pub fn effective_time_var(&self) -> Option<&'a str> {
        if let Some(t) = self.time_var {
            return Some(t);
        }
        let ds = self.dataset?;
        ds.characteristics
            .iter()
            .find(|c| {
                matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(c.name(), "_TStvar" | "tis")
            })
            .map(|c| c.value().trim())
            .filter(|s| !s.is_empty())
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Token {
    Number(f64),
    String(String),
    Ident(String),
    Dot,
    Hash,
    At,
    Apostrophe,
    ExtendedMissing(MissingValue),
    LParen,
    RParen,
    LBracket,
    RBracket,
    Comma,
    Colon,
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    Bang,
    Amp,
    Pipe,
    Eq,
    NotEq,
    Less,
    LessEq,
    Greater,
    GreaterEq,
}

#[derive(Debug, Clone)]
enum Expr {
    Number(f64),
    Missing,
    MissingValue(MissingValue),
    String(String),
    ValueLabelLookup(String, String),
    Variable(String),
    TimeSeriesOp {
        ops: Vec<(char, usize)>,
        var: String,
    },
    Subscript {
        name: String,
        index: Box<Expr>,
    },
    MatrixIndex {
        name: String,
        row: Box<Expr>,
        col: Box<Expr>,
    },
    Characteristic(String),
    StoredResult {
        class: char,
        name: String,
    },
    EstCoef {
        is_se: bool,
        term: String,
    },
    Unary {
        op: String,
        expr: Box<Expr>,
    },
    Binary {
        op: String,
        left: Box<Expr>,
        right: Box<Expr>,
    },
    Call {
        name: String,
        args: Vec<Expr>,
    },
}

const UTC_LEAP_SECOND_DAYS: &[f64] = &[
    4564.0, 4748.0, 5113.0, 5478.0, 5843.0, 6209.0, 6574.0, 6939.0, 7304.0, 7851.0,
    8216.0, 8581.0, 9312.0, 10226.0, 10957.0, 11322.0, 11869.0, 12234.0, 12599.0,
    13148.0, 13695.0, 14244.0, 16801.0, 17897.0, 19174.0, 20269.0, 20819.0,
];

#[derive(Clone, Debug)]
pub struct BusinessCalendar {
    pub name: String,
    pub purpose: String,
    pub range_start: f64,
    pub range_end: f64,
    pub center_date: f64,
    pub included_days: Vec<f64>, // sorted Stata daily dates
    pub omitted_count: usize,
    pub file_path: String,
}

impl BusinessCalendar {
    fn find_day_idx(&self, day: f64) -> Option<usize> {
        let d = day.floor();
        let d = if d == 0.0 { 0.0 } else { d };
        self.included_days
            .binary_search_by(|x| x.total_cmp(&d))
            .ok()
    }
    pub fn bofd(&self, td: f64) -> Option<f64> {
        let center_idx = self.find_day_idx(self.center_date)?;
        let idx = self.find_day_idx(td)?;
        Some((idx as i64 - center_idx as i64) as f64)
    }
    pub fn dofb(&self, bday: f64) -> Option<f64> {
        let center_idx = self.find_day_idx(self.center_date)? as i64;
        let idx = center_idx + bday.floor() as i64;
        if idx >= 0 && (idx as usize) < self.included_days.len() {
            Some(self.included_days[idx as usize])
        } else {
            None
        }
    }
}

type BizCalMap = std::collections::HashMap<String, std::sync::Arc<BusinessCalendar>>;
type BizCalMetaMap = std::collections::HashMap<String, (u64, Option<std::time::SystemTime>)>;

static BIZ_CALS: std::sync::OnceLock<std::sync::Mutex<BizCalMap>> = std::sync::OnceLock::new();

static BIZ_CAL_META: std::sync::OnceLock<std::sync::Mutex<BizCalMetaMap>> = std::sync::OnceLock::new();

pub fn biz_cal_map() -> &'static std::sync::Mutex<BizCalMap> {
    BIZ_CALS.get_or_init(|| std::sync::Mutex::new(std::collections::HashMap::new()))
}

fn biz_cal_meta_map() -> &'static std::sync::Mutex<BizCalMetaMap> {
    BIZ_CAL_META.get_or_init(|| std::sync::Mutex::new(std::collections::HashMap::new()))
}

pub fn cache_business_calendar(path_canon: &Path, cal: std::sync::Arc<BusinessCalendar>) {
    let key = path_canon.display().to_string();
    let stamp = std::fs::metadata(path_canon)
        .ok()
        .map(|meta| (meta.len(), meta.modified().ok()));
    if let Ok(mut m) = biz_cal_map().lock() {
        m.insert(key.clone(), cal);
    }
    if let Some(s) = stamp {
        if let Ok(mut mm) = biz_cal_meta_map().lock() {
            mm.insert(key, s);
        }
    }
}

pub fn is_safe_bcal_name(name: &str) -> bool {
    !name.is_empty()
        && !name.contains('/')
        && !name.contains('\\')
        && !name.contains("..")
        && !name.starts_with('.')
        && !Path::new(name).is_absolute()
}

pub fn load_stbcal_from_dir(name: &str, dir: &Path) -> Option<std::sync::Arc<BusinessCalendar>> {
    if !is_safe_bcal_name(name) {
        return None;
    }
    let path = dir.join(format!("{name}.stbcal"));
    let dir_canon = std::fs::canonicalize(dir).ok()?;
    let path_canon = std::fs::canonicalize(&path).ok()?;
    if !path_canon.starts_with(&dir_canon) {
        return None;
    }
    let meta = std::fs::metadata(&path_canon).ok()?;
    let stamp = (meta.len(), meta.modified().ok());
    let key = path_canon.display().to_string();
    if let (Ok(mm), Ok(m)) = (biz_cal_meta_map().lock(), biz_cal_map().lock()) {
        if mm.get(&key) == Some(&stamp) {
            if let Some(cal) = m.get(&key) {
                return Some(std::sync::Arc::clone(cal));
            }
        }
    }
    let text = std::fs::read_to_string(&path_canon).ok()?;
    let cal = std::sync::Arc::new(parse_stbcal(name, &text, &path.display().to_string())?);
    if let Ok(mut m) = biz_cal_map().lock() {
        m.insert(key.clone(), std::sync::Arc::clone(&cal));
    }
    if let Ok(mut mm) = biz_cal_meta_map().lock() {
        mm.insert(key, stamp);
    }
    Some(cal)
}

/// Maximum span (in days) allowed when creating or loading a business calendar.
pub const MAX_BCAL_DAYS: i64 = 200_000;

pub fn parse_stbcal(name: &str, text: &str, file_path: &str) -> Option<BusinessCalendar> {
    let mut purpose = String::new();
    let mut range_start: Option<f64> = None;
    let mut range_end: Option<f64> = None;
    let mut center_date: Option<f64> = None;
    let mut omit_dows: Vec<i64> = Vec::new();
    let mut omit_dates: std::collections::BTreeSet<i64> = std::collections::BTreeSet::new();
    type OmitDateRule = (i32, i32, Option<i32>, Vec<(i64, Vec<i64>)>);
    let mut omit_date_rules: Vec<OmitDateRule> = Vec::new();
    let mut omit_dow_in_month: Vec<(i32, i64, i32)> = Vec::new();

    let parse_dow = |tok: &str| -> Option<i64> {
        match tok.trim().to_ascii_lowercase().as_str() {
            "su" | "sun" | "sunday" => Some(0),
            "mo" | "mon" | "monday" => Some(1),
            "tu" | "tue" | "tuesday" => Some(2),
            "we" | "wed" | "wednesday" => Some(3),
            "th" | "thu" | "thursday" => Some(4),
            "fr" | "fri" | "friday" => Some(5),
            "sa" | "sat" | "saturday" => Some(6),
            _ => None,
        }
    };
    let parse_month = |tok: &str| -> Option<i32> {
        match tok.trim().to_ascii_lowercase().as_str() {
            "jan" | "january" => Some(1),
            "feb" | "february" => Some(2),
            "mar" | "march" => Some(3),
            "apr" | "april" => Some(4),
            "may" => Some(5),
            "jun" | "june" => Some(6),
            "jul" | "july" => Some(7),
            "aug" | "august" => Some(8),
            "sep" | "sept" | "september" => Some(9),
            "oct" | "october" => Some(10),
            "nov" | "november" => Some(11),
            "dec" | "december" => Some(12),
            _ => None,
        }
    };
    let parse_dmy_or_wild = |spec: &str| -> Option<(i32, i32, Option<i32>)> {
        let sl = spec.trim().to_ascii_lowercase();
        let alpha_start = sl.find(|c: char| c.is_ascii_alphabetic())?;
        let alpha_end = sl[alpha_start..]
            .find(|c: char| !c.is_ascii_alphabetic())
            .map(|off| alpha_start + off)
            .unwrap_or(sl.len());
        let d: i32 = sl[..alpha_start].trim().parse().ok()?;
        let mnum = parse_month(&sl[alpha_start..alpha_end])?;
        let ypart = sl[alpha_end..].trim();
        let y = if ypart == "*" {
            None
        } else {
            Some(ypart.parse::<i32>().ok()?)
        };
        Some((mnum, d, y))
    };

    for raw_line in text.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let low = line.to_ascii_lowercase();
        if let Some(rest) = low.strip_prefix("purpose ") {
            let off = line.len() - rest.len();
            let raw_p = line[off..].trim();
            purpose = raw_p.trim_matches('"').to_string();
        } else if let Some(rest) = low.strip_prefix("range ") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 2 {
                range_start = parse_stata_td(toks[0]);
                range_end = parse_stata_td(toks[1]);
            }
        } else if let Some(rest) = low.strip_prefix("centerdate ") {
            center_date = parse_stata_td(rest.trim());
        } else if let Some(rest) = low.strip_prefix("omit dayofweek") {
            let inner = rest.trim().trim_start_matches('(').trim_end_matches(')');
            for tok in inner.split_whitespace() {
                if let Some(dw) = parse_dow(tok) {
                    omit_dows.push(dw);
                }
            }
        } else if let Some(rest) = low.strip_prefix("omit date ") {
            let rest_t = rest.trim();
            let mut parts = rest_t.split(" and ");
            let date_part = parts.next()?.trim();
            let mut shift_rules = Vec::new();
            for ap in parts {
                let ap_t = ap.trim();
                let (off_part, cond_part) = ap_t.split_once(" if ")?;
                let off_s = off_part.trim().trim_start_matches('(').trim_end_matches(')').trim();
                let offset: i64 = off_s.parse().ok()?;
                let cond_t = cond_part.trim();
                let after_dow = cond_t.strip_prefix("dow")?.trim();
                let inner = after_dow
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))?;
                let mut dows = Vec::new();
                for tok in inner
                    .split(|c: char| c.is_ascii_whitespace() || c == ',')
                    .filter(|s| !s.is_empty())
                {
                    dows.push(parse_dow(tok)?);
                }
                if dows.is_empty() {
                    return None;
                }
                shift_rules.push((offset, dows));
            }
            let (m, d, y) = parse_dmy_or_wild(date_part)?;
            omit_date_rules.push((m, d, y, shift_rules));
        } else if let Some(rest) = low.strip_prefix("omit dowinmonth ") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() != 4 || toks[2] != "of" {
                return None;
            }
            let nth: i32 = toks[0].parse().ok()?;
            let dw = parse_dow(toks[1])?;
            let mon = parse_month(toks[3])?;
            if nth == 0 {
                return None;
            }
            omit_dow_in_month.push((nth, dw, mon));
        } else if low.starts_with("version ") {
            // accepted metadata line
        } else {
            let rest = low.strip_prefix("dateformat ")?;
            if !rest.trim().eq_ignore_ascii_case("dmy") {
                return None;
            }
        }
    }
    let rs = range_start?.floor() as i64;
    let re = range_end?.floor() as i64;
    if re < rs || re.saturating_sub(rs) > MAX_BCAL_DAYS {
        return None;
    }
    let (y_start, _, _) = stata_days_to_ymd(rs);
    let (y_end, _, _) = stata_days_to_ymd(re);
    let y_lo = y_start - 1;
    let y_hi = y_end + 1;

    for (m, d, y_opt, shift_rules) in omit_date_rules {
        let years: Vec<i32> = match y_opt {
            Some(y) => vec![y],
            None => (y_lo..=y_hi).collect(),
        };
        for y in years {
            if let Some(df) = stata_mdy(m, d, y) {
                let day = df.floor() as i64;
                omit_dates.insert(day);
                let dow = (day + 5).rem_euclid(7);
                for (offset, req_dows) in &shift_rules {
                    if req_dows.contains(&dow) {
                        omit_dates.insert(day + offset);
                    }
                }
            }
        }
    }
    for (nth, req_dow, mon) in omit_dow_in_month {
        for y in y_lo..=y_hi {
            let mut matches = Vec::new();
            for d in 1..=31 {
                let Some(df) = stata_mdy(mon, d, y) else {
                    break;
                };
                let day = df.floor() as i64;
                if (day + 5).rem_euclid(7) == req_dow {
                    matches.push(day);
                }
            }
            let picked = if nth > 0 {
                matches.get((nth - 1) as usize).copied()
            } else {
                let from_end = (-nth) as usize;
                matches.len().checked_sub(from_end).and_then(|i| matches.get(i).copied())
            };
            if let Some(day) = picked {
                omit_dates.insert(day);
            }
        }
    }
    let mut included_days = Vec::new();
    let mut omitted_count = 0usize;
    for d in rs..=re {
        let dow = (d + 5).rem_euclid(7);
        if omit_dows.contains(&dow) || omit_dates.contains(&d) {
            omitted_count += 1;
        } else {
            included_days.push(d as f64);
        }
    }
    let cd = center_date.unwrap_or_else(|| included_days.first().copied().unwrap_or(rs as f64));
    Some(BusinessCalendar {
        name: name.to_string(),
        purpose,
        range_start: rs as f64,
        range_end: re as f64,
        center_date: cd,
        included_days,
        omitted_count,
        file_path: file_path.to_string(),
    })
}

pub fn evaluate(text: &str, env: &EvalEnv<'_>) -> Result<Cell, String> {
    let normalized = quote_stata_date_pseudofns(text);
    let tokens = tokenize(&normalized)?;
    let mut parser = Parser { tokens, pos: 0 };
    let expr = parser.parse_expr(0).map_err(|e| format!("{e}: {text}"))?;
    if parser.pos != parser.tokens.len() {
        return Err(format!("unexpected token in expression: {text}"));
    }
    eval_expr(&expr, env)
}

/// Convert unquoted Stata date pseudofunctions `td(1jan1960)`, `tm(1960m1)`, `tq(1978q4)`
/// into quoted string calls so the expression tokenizer parses them cleanly.
fn quote_stata_date_pseudofns(text: &str) -> String {
    if !text.contains("td(")
        && !text.contains("tm(")
        && !text.contains("tq(")
        && !text.contains("tc(")
        && !text.contains("tC(")
    {
        return text.to_string();
    }
    let chars: Vec<char> = text.chars().collect();
    let mut out = String::with_capacity(text.len() + 8);
    let mut in_str = false;
    let mut i = 0;
    while i < chars.len() {
        let ch = chars[i];
        if ch == '"' {
            in_str = !in_str;
            out.push(ch);
            i += 1;
            continue;
        }
        if !in_str
            && ch == 't'
            && i + 2 < chars.len()
            && matches!(chars[i + 1], 'd' | 'm' | 'q' | 'c' | 'C')
            && chars[i + 2] == '('
            && (i == 0 || (!chars[i - 1].is_ascii_alphanumeric() && chars[i - 1] != '_'))
        {
            let mut scan = i + 3;
            while scan < chars.len() && chars[scan].is_whitespace() {
                scan += 1;
            }
            if chars.get(scan).is_some_and(|c| c.is_ascii_digit()) {
                let rel_close_opt = chars[i + 3..]
                    .iter()
                    .take_while(|&&c| c != '(' && c != '"')
                    .position(|&c| c == ')');
                if let Some(rel_close) = rel_close_opt {
                    let inner: String = chars[i + 3..i + 3 + rel_close].iter().collect();
                    let trimmed = inner.trim();
                    out.push('t');
                    out.push(chars[i + 1]);
                    out.push('(');
                    out.push('"');
                    out.push_str(trimmed);
                    out.push('"');
                    out.push(')');
                    i += 3 + rel_close + 1;
                    continue;
                }
            }
        }
        out.push(ch);
        i += 1;
    }
    out
}

fn tokenize(text: &str) -> Result<Vec<Token>, String> {
    let chars: Vec<char> = text.chars().collect();
    let mut tokens = Vec::new();
    let mut index = 0usize;

    while index < chars.len() {
        let ch = chars[index];
        if ch.is_whitespace() {
            index += 1;
            continue;
        }

        if ch == '`' && chars.get(index + 1) == Some(&'"') {
            index += 2;
            let mut value = String::new();
            let mut depth = 1usize;
            while index < chars.len() {
                if chars[index] == '`' && chars.get(index + 1) == Some(&'"') {
                    depth += 1;
                    value.push('`');
                    value.push('"');
                    index += 2;
                    continue;
                }
                if chars[index] == '"' && chars.get(index + 1) == Some(&'\'') {
                    depth -= 1;
                    index += 2;
                    if depth == 0 {
                        break;
                    }
                    value.push('"');
                    value.push('\'');
                    continue;
                }
                value.push(chars[index]);
                index += 1;
            }
            tokens.push(Token::String(value));
            continue;
        }

        if ch == '"' {
            index += 1;
            let mut value = String::new();
            while index < chars.len() {
                if chars[index] == '"' {
                    index += 1;
                    break;
                }
                value.push(chars[index]);
                index += 1;
            }
            // Stata tolerates a stray closing compound-quote `'` right after `"..."`
            // (e.g. `if "`subcmd'"'=="q"` in Ben Jann's robreg.ado).
            if chars.get(index) == Some(&'\'') {
                index += 1;
            }
            tokens.push(Token::String(value));
            continue;
        }

        if ch == '.'
            && !matches!(tokens.last(), Some(Token::Ident(_)) | Some(Token::Number(_)))
            && index + 1 < chars.len()
            && chars[index + 1].is_ascii_lowercase()
            && !chars
                .get(index + 2)
                .is_some_and(|c| c.is_ascii_alphanumeric() || *c == '_')
        {
            let offset = chars[index + 1] as u8 - b'a' + 1;
            let value = MissingValue::try_from(0x65u8 + offset)
                .map_err(|_| "invalid missing value".to_string())?;
            tokens.push(Token::ExtendedMissing(value));
            index += 2;
            continue;
        }

        if (ch == '0' || ch == '1') && index + 2 < chars.len() && chars[index + 1] == '.' {
            // Check for Stata IEEE-754 hex float literal: 1.<hex>X[+-]<hex>
            let mut j = index + 2;
            while j < chars.len() && chars[j].is_ascii_hexdigit() {
                j += 1;
            }
            if j > index + 2 && j < chars.len() && (chars[j] == 'X' || chars[j] == 'x') {
                let mut k = j + 1;
                if k < chars.len() && (chars[k] == '+' || chars[k] == '-') {
                    k += 1;
                }
                let exp_start = k;
                while k < chars.len() && chars[k].is_ascii_hexdigit() {
                    k += 1;
                }
                if k > exp_start {
                    let raw: String = chars[index..k].iter().collect();
                    if let Some(val) = crate::interpreter::parse_stata_hex_float(&raw) {
                        tokens.push(Token::Number(val));
                        index = k;
                        continue;
                    }
                }
            }
        }

        if ch.is_ascii_digit() || (ch == '.' && index + 1 < chars.len() && chars[index + 1].is_ascii_digit()) {
            let start = index;
            let mut seen_dot = false;
            while index < chars.len() {
                let current = chars[index];
                if current.is_ascii_digit() {
                    index += 1;
                } else if current == '.'
                    && !seen_dot
                    && !chars
                        .get(index + 1)
                        .is_some_and(|c| c.is_ascii_alphabetic() || *c == '_')
                {
                    seen_dot = true;
                    index += 1;
                } else if (current == 'e' || current == 'E')
                    && (chars.get(index + 1).is_some_and(|c| c.is_ascii_digit())
                        || (chars.get(index + 1).is_some_and(|c| *c == '+' || *c == '-')
                            && chars.get(index + 2).is_some_and(|c| c.is_ascii_digit())))
                {
                    index += 1;
                    if matches!(chars.get(index), Some('+') | Some('-')) {
                        index += 1;
                    }
                } else {
                    break;
                }
            }
            let raw: String = chars[start..index].iter().collect();
            let value = raw
                .parse::<f64>()
                .map_err(|_| format!("invalid number '{raw}'"))?;
            tokens.push(Token::Number(value));
            continue;
        }

        if ch.is_alphabetic() || ch == '_' {
            let start = index;
            index += 1;
            while index < chars.len()
                && (chars[index].is_alphanumeric() || chars[index] == '_')
            {
                index += 1;
            }
            let raw: String = chars[start..index].iter().collect();
            // Stata time-range pseudo-functions: tin(2018m8, 2018m10), twithin(01jan2020, 31dec2020), tin(, 2019)
            if matches!(raw.as_str(), "tin" | "twithin") && chars.get(index) == Some(&'(') {
                let mut depth = 1usize;
                let mut close_pos = None;
                let mut comma_pos = None;
                let mut k = index + 1;
                while k < chars.len() {
                    match chars[k] {
                        '(' => depth += 1,
                        ')' => {
                            depth -= 1;
                            if depth == 0 {
                                close_pos = Some(k);
                                break;
                            }
                        }
                        ',' if depth == 1 && comma_pos.is_none() => {
                            comma_pos = Some(k);
                        }
                        _ => {}
                    }
                    k += 1;
                }
                if let (Some(cp), Some(ep)) = (comma_pos, close_pos) {
                    let lhs: String = chars[index + 1..cp].iter().collect();
                    let rhs: String = chars[cp + 1..ep].iter().collect();
                    tokens.push(Token::Ident(raw));
                    tokens.push(Token::LParen);
                    for (arg_idx, part) in [lhs.trim(), rhs.trim()].iter().enumerate() {
                        if arg_idx == 1 {
                            tokens.push(Token::Comma);
                        }
                        if part.is_empty() {
                            tokens.push(Token::Dot);
                        } else if part.chars().next().is_some_and(|c| c.is_ascii_digit())
                            && part.chars().any(|c| c.is_ascii_alphabetic())
                        {
                            let low = part.to_ascii_lowercase();
                            let fn_name = if low.contains('m') && !low.contains("mar") && !low.contains("may") {
                                "tm"
                            } else if low.contains('q') {
                                "tq"
                            } else if low.contains('w') {
                                "tw"
                            } else if low.contains('h') {
                                "th"
                            } else {
                                "td"
                            };
                            tokens.push(Token::Ident(fn_name.to_string()));
                            tokens.push(Token::LParen);
                            tokens.push(Token::String((*part).to_string()));
                            tokens.push(Token::RParen);
                        } else {
                            let sub = tokenize(part)?;
                            tokens.extend(sub);
                        }
                    }
                    tokens.push(Token::RParen);
                    index = ep + 1;
                    continue;
                }
            }
            // Stata date pseudo-function literals: d(13jul2021), m(2005m1), q(2020q1), td(...), tm(2020m1), tq(2020q1), etc.
            if matches!(
                raw.as_str(),
                "d" | "m" | "q" | "w" | "h" | "td" | "tm" | "tq" | "tw" | "th"
            ) && chars.get(index) == Some(&'(')
            {
                let mut scan = index + 1;
                while scan < chars.len() && chars[scan].is_whitespace() {
                    scan += 1;
                }
                if chars.get(scan).is_some_and(|c| c.is_ascii_digit()) {
                    let rel_close_opt = chars[index + 1..]
                        .iter()
                        .take_while(|&&c| c != '(' && c != '"')
                        .position(|&c| c == ')');
                    if let Some(rel_close) = rel_close_opt {
                        let inner: String = chars[index + 1..index + 1 + rel_close]
                            .iter()
                            .collect();
                        let trimmed = inner.trim();
                        let allow = match raw.as_str() {
                            "m" | "q" | "w" | "h" => {
                                let sep = raw.as_bytes()[0] as char;
                                let low = trimmed.to_ascii_lowercase();
                                low.split_once(sep).is_some_and(|(lhs, rhs)| {
                                    let l = lhs.trim();
                                    let r = rhs.trim();
                                    !l.is_empty()
                                        && !r.is_empty()
                                        && l.bytes().all(|b| b.is_ascii_digit())
                                        && r.bytes().all(|b| b.is_ascii_digit())
                                })
                            }
                            _ => true,
                        };
                        if allow {
                            tokens.push(Token::Ident(raw));
                            tokens.push(Token::LParen);
                            tokens.push(Token::String(trimmed.to_string()));
                            tokens.push(Token::RParen);
                            index = index + 2 + rel_close;
                            continue;
                        }
                    }
                }
            }
            tokens.push(Token::Ident(raw));
            continue;
        }

        let next = chars.get(index + 1).copied();
        match (ch, next) {
            ('=', Some('=')) => {
                tokens.push(Token::Eq);
                index += 2;
            }
            ('!', Some('=')) | ('~', Some('=')) => {
                tokens.push(Token::NotEq);
                if chars.get(index + 2) == Some(&'=') {
                    index += 3;
                } else {
                    index += 2;
                }
            }
            ('<', Some('=')) => {
                tokens.push(Token::LessEq);
                index += 2;
            }
            ('>', Some('=')) => {
                tokens.push(Token::GreaterEq);
                index += 2;
            }
            ('<', _) => {
                tokens.push(Token::Less);
                index += 1;
            }
            ('>', _) => {
                tokens.push(Token::Greater);
                index += 1;
            }
            ('!', _) | ('~', _) => {
                tokens.push(Token::Bang);
                index += 1;
            }
            ('&', Some('&')) => {
                tokens.push(Token::Amp);
                index += 2;
            }
            ('&', _) => {
                tokens.push(Token::Amp);
                index += 1;
            }
            ('|', Some('|')) => {
                tokens.push(Token::Pipe);
                index += 2;
            }
            ('|', _) => {
                tokens.push(Token::Pipe);
                index += 1;
            }
            ('+', _) => {
                tokens.push(Token::Plus);
                index += 1;
            }
            ('-', _) => {
                tokens.push(Token::Minus);
                index += 1;
            }
            ('*', _) => {
                tokens.push(Token::Star);
                index += 1;
            }
            ('/', _) => {
                tokens.push(Token::Slash);
                index += 1;
            }
            (':', _) => {
                tokens.push(Token::Colon);
                index += 1;
            }
            ('^', _) => {
                tokens.push(Token::Caret);
                index += 1;
            }
            ('(', _) => {
                tokens.push(Token::LParen);
                index += 1;
            }
            (')', _) => {
                tokens.push(Token::RParen);
                index += 1;
            }
            ('[', _) => {
                tokens.push(Token::LBracket);
                index += 1;
            }
            (']', _) => {
                tokens.push(Token::RBracket);
                index += 1;
            }
            (',', _) => {
                tokens.push(Token::Comma);
                index += 1;
            }
            ('.', _) => {
                tokens.push(Token::Dot);
                index += 1;
            }
            ('#', _) => {
                tokens.push(Token::Hash);
                index += 1;
            }
            ('@', _) => {
                tokens.push(Token::At);
                index += 1;
            }
            ('\'', _) => {
                tokens.push(Token::Apostrophe);
                index += 1;
            }
            _ => return Err(format!("unexpected character '{ch}' in expression: {text}")),
        }
    }

    Ok(tokens)
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn next(&mut self) -> Option<Token> {
        let token = self.tokens.get(self.pos).cloned();
        if token.is_some() {
            self.pos += 1;
        }
        token
    }

    fn parse_expr(&mut self, min_precedence: u8) -> Result<Expr, String> {
        let mut left = self.parse_prefix()?;

        while let Some((op, precedence)) = self.peek_binary_op() {
            if precedence < min_precedence {
                break;
            }
            self.next();
            let right = self.parse_expr(precedence + 1)?;
            left = Expr::Binary {
                op,
                left: Box::new(left),
                right: Box::new(right),
            };
        }

        Ok(left)
    }

    fn peek_binary_op(&self) -> Option<(String, u8)> {
        let (op, precedence) = match self.peek()? {
            Token::Pipe => ("|", 1),
            Token::Amp => ("&", 2),
            Token::Eq => ("==", 3),
            Token::NotEq => ("!=", 3),
            Token::Less => ("<", 3),
            Token::LessEq => ("<=", 3),
            Token::Greater => (">", 3),
            Token::GreaterEq => (">=", 3),
            Token::Plus => ("+", 4),
            Token::Minus => ("-", 4),
            Token::Star => ("*", 5),
            Token::Slash => ("/", 5),
            Token::Caret => ("^", 7),
            _ => return None,
        };
        Some((op.to_string(), precedence))
    }

    fn parse_prefix(&mut self) -> Result<Expr, String> {
        let Some(token) = self.next() else {
            return Err("unexpected end of expression".to_string());
        };

        match token {
            Token::Number(value) => Ok(Expr::Number(value)),
            Token::Dot => Ok(Expr::Missing),
            Token::ExtendedMissing(value) => Ok(Expr::MissingValue(value)),
            Token::String(value) => {
                if matches!(self.peek(), Some(Token::Colon)) {
                    self.next();
                    if let Some(Token::Ident(lblname)) = self.next() {
                        return Ok(Expr::ValueLabelLookup(value, lblname));
                    }
                    return Err("expected value label name after ':'".to_string());
                }
                Ok(Expr::String(value))
            }
            Token::Ident(name) => {
                if matches!(self.peek(), Some(Token::LBracket)) {
                    self.next();
                    if name == "_b" || name == "_se" || name == "_coef" {
                        let is_se = name == "_se";
                        let mut term_parts = String::new();
                        let mut b_depth = 1usize;
                        let mut coefficient_missing = None;
                        while let Some(tok) = self.next() {
                            match tok {
                                Token::LBracket => {
                                    b_depth += 1;
                                    term_parts.push('[');
                                }
                                Token::RBracket => {
                                    b_depth -= 1;
                                    if b_depth == 0 {
                                        break;
                                    }
                                    term_parts.push(']');
                                }
                                Token::Greater => term_parts.push('>'),
                                Token::Ident(s) => term_parts.push_str(&s),
                                Token::Dot => term_parts.push('.'),
                                Token::Hash => term_parts.push('#'),
                                Token::At => term_parts.push('@'),
                                // In coefficient names such as c.y@1.g, the lexer reads .g
                                // as an extended missing value.
                                Token::ExtendedMissing(value) => {
                                    if coefficient_missing.is_none() {
                                        coefficient_missing = Some(value);
                                    }
                                    term_parts.push_str(&value.to_string());
                                }
                                Token::Slash => term_parts.push('/'),
                                Token::Colon => term_parts.push(':'),
                                Token::Minus => term_parts.push('-'),
                                Token::Plus => term_parts.push('+'),
                                Token::LParen => term_parts.push('('),
                                Token::RParen => term_parts.push(')'),
                                Token::Comma => term_parts.push(','),
                                Token::Number(n) => {
                                    if n.fract() == 0.0 && n.abs() < 1e15 {
                                        term_parts.push_str(&format!("{n:.0}"));
                                    } else {
                                        term_parts.push_str(&format!("{n}"));
                                    }
                                }
                                other => {
                                    return Err(format!("unexpected token {other:?} inside {name}[...]"));
                                }
                            }
                        }
                        if b_depth != 0 {
                            return Err(format!("expected ']' after {name}[..."));
                        }
                        if let Some(value) = coefficient_missing {
                            if !term_parts.contains('@') {
                                return Err(format!(
                                    "unexpected token {:?} inside {name}[...]",
                                    Token::ExtendedMissing(value)
                                ));
                            }
                        }
                        return Ok(Expr::EstCoef {
                            is_se,
                            term: term_parts,
                        });
                    }
                    let index = self.parse_expr(0)?;
                    if matches!(self.peek(), Some(Token::Comma)) {
                        self.next();
                        let col = self.parse_expr(0)?;
                        if !matches!(self.next(), Some(Token::RBracket)) {
                            return Err(format!("expected ']' after {name}[...,..."));
                        }
                        return Ok(Expr::MatrixIndex {
                            name,
                            row: Box::new(index),
                            col: Box::new(col),
                        });
                    }
                    if !matches!(self.next(), Some(Token::RBracket)) {
                        return Err(format!("expected ']' after {name}[..."));
                    }
                    return Ok(Expr::Subscript {
                        name,
                        index: Box::new(index),
                    });
                }
                if matches!(self.peek(), Some(Token::LParen)) {
                    if name == "c" {
                        self.next();
                        let Some(Token::Ident(characteristic)) = self.next() else {
                            return Err("expected c(name)".to_string());
                        };
                        if !matches!(self.next(), Some(Token::RParen)) {
                            return Err("expected ')' after c(name".to_string());
                        }
                        return Ok(Expr::Characteristic(characteristic));
                    }
                    if matches!(
                        name.as_str(),
                        "r" | "e" | "s" | "return" | "ereturn" | "sreturn"
                    ) {
                        let class = match name.as_str() {
                            "r" => 'r',
                            "e" => 'e',
                            "s" => 's',
                            "return" => 'R',
                            "ereturn" => 'E',
                            _ => 'S',
                        };
                        self.next();
                        let result_name = match self.next() {
                            Some(Token::Ident(s)) => s,
                            Some(Token::Number(n)) if n.is_finite() && n.fract() == 0.0 => {
                                let prefix = format!("{}", n as i64);
                                if let Some(Token::Ident(suffix)) = self.peek().cloned() {
                                    self.next();
                                    format!("{prefix}{suffix}")
                                } else {
                                    prefix
                                }
                            }
                            _ => return Err(format!("expected {name}(name)")),
                        };
                        if !matches!(self.next(), Some(Token::RParen)) {
                            return Err(format!("expected ')' after {name}(name"));
                        }
                        if (class == 'e' || class == 'r')
                            && matches!(self.peek(), Some(Token::LBracket))
                        {
                            self.next();
                            let row = self.parse_expr(0)?;
                            if !matches!(self.next(), Some(Token::Comma)) {
                                return Err(format!("expected ',' in {class}({result_name})[r, c]"));
                            }
                            let col = self.parse_expr(0)?;
                            if !matches!(self.next(), Some(Token::RBracket)) {
                                return Err(format!("expected ']' in {class}({result_name})[r, c]"));
                            }
                            return Ok(Expr::MatrixIndex {
                                name: format!("{class}({result_name})"),
                                row: Box::new(row),
                                col: Box::new(col),
                            });
                        }
                        return Ok(Expr::StoredResult {
                            class,
                            name: result_name,
                        });
                    }

                    self.next();
                    let mut args = Vec::new();
                    if !matches!(self.peek(), Some(Token::RParen)) {
                        loop {
                            args.push(self.parse_expr(0)?);
                            if matches!(self.peek(), Some(Token::Comma)) {
                                self.next();
                            } else {
                                break;
                            }
                        }
                    }
                    if !matches!(self.next(), Some(Token::RParen)) {
                        return Err(format!("expected ')' after {name}(...)"));
                    }
                    Ok(Expr::Call { name, args })
                } else if matches!(self.peek(), Some(Token::Dot)) {
                    if let Some(ops) = parse_ts_prefix_ops(&name) {
                        self.next(); // consume '.'
                        let Some(Token::Ident(var)) = self.next() else {
                            return Err(format!("expected variable name after '{name}.'"));
                        };
                        Ok(Expr::TimeSeriesOp { ops, var })
                    } else {
                        Ok(Expr::Variable(name))
                    }
                } else if matches!(self.peek(), Some(Token::Apostrophe)) {
                    self.next();
                    Ok(Expr::Variable(format!("{name}'")))
                } else {
                    Ok(Expr::Variable(name))
                }
            }
            Token::Minus => Ok(Expr::Unary {
                op: "-".to_string(),
                // [U] 13.2.5: ^ has higher precedence than unary negation, so
                // -2^2 evaluates as -(2^2) = -4.
                expr: Box::new(self.parse_expr(6)?),
            }),
            Token::Plus => Ok(Expr::Unary {
                op: "+".to_string(),
                expr: Box::new(self.parse_expr(6)?),
            }),
            Token::Bang => Ok(Expr::Unary {
                op: "!".to_string(),
                // [U] 13.2.5: ! (and ~) has highest precedence (above ^).
                expr: Box::new(self.parse_expr(8)?),
            }),
            Token::LParen => {
                let expr = self.parse_expr(0)?;
                if !matches!(self.next(), Some(Token::RParen)) {
                    return Err("expected ')'".to_string());
                }
                Ok(expr)
            }
            Token::LBracket => {
                // Support Stata equation-prefixed coefficient syntax:
                // `[eq]_b[var]`, `[eq]_se[var]`, and `[eq]_cons`.
                let save = self.pos;
                let mut eq_parts = Vec::new();
                let mut depth = 1usize;
                let mut closed = false;
                while let Some(tok) = self.next() {
                    match tok {
                        Token::LBracket => depth += 1,
                        Token::RBracket => {
                            depth -= 1;
                            if depth == 0 {
                                closed = true;
                                break;
                            }
                        }
                        Token::Ident(s) => eq_parts.push(s.clone()),
                        Token::Number(n) => {
                            if n.fract() == 0.0 && n.abs() < 1e15 {
                                eq_parts.push(format!("{n:.0}"));
                            } else {
                                eq_parts.push(format!("{n}"));
                            }
                        }
                        Token::Dot => eq_parts.push(".".to_string()),
                        Token::Hash => eq_parts.push("#".to_string()),
                        Token::Colon => eq_parts.push(":".to_string()),
                        Token::Minus => eq_parts.push("-".to_string()),
                        Token::Slash => eq_parts.push("/".to_string()),
                        Token::Plus => eq_parts.push("+".to_string()),
                        _ => break,
                    }
                }
                if closed && !eq_parts.is_empty() {
                    let eq_name = eq_parts.join("");
                    if let Some(Token::Ident(ref next_id)) = self.peek().cloned() {
                        if (next_id == "_b" || next_id == "_se" || next_id == "_coef")
                            && matches!(self.tokens.get(self.pos + 1), Some(Token::LBracket))
                        {
                            let is_se = next_id == "_se";
                            self.next(); // _b or _se
                            self.next(); // [
                            let mut var_parts = Vec::new();
                            let mut v_depth = 1usize;
                            while let Some(t) = self.next() {
                                match t {
                                    Token::LBracket => {
                                        v_depth += 1;
                                        var_parts.push("[".to_string());
                                    }
                                    Token::RBracket => {
                                        v_depth -= 1;
                                        if v_depth == 0 {
                                            break;
                                        }
                                        var_parts.push("]".to_string());
                                    }
                                    Token::Ident(s) => var_parts.push(s.clone()),
                                    Token::Number(n) => {
                                        if n.fract() == 0.0 && n.abs() < 1e15 {
                                            var_parts.push(format!("{n:.0}"));
                                        } else {
                                            var_parts.push(format!("{n}"));
                                        }
                                    }
                                    Token::Dot => var_parts.push(".".to_string()),
                                    Token::Hash => var_parts.push("#".to_string()),
                                    Token::At => var_parts.push("@".to_string()),
                                    Token::Colon => var_parts.push(":".to_string()),
                                    Token::Minus => var_parts.push("-".to_string()),
                                    Token::Plus => var_parts.push("+".to_string()),
                                    Token::Slash => var_parts.push("/".to_string()),
                                    Token::LParen => var_parts.push("(".to_string()),
                                    Token::RParen => var_parts.push(")".to_string()),
                                    Token::Comma => var_parts.push(",".to_string()),
                                    _ => {}
                                }
                            }
                            let var_name = var_parts.join("");
                            return Ok(Expr::EstCoef {
                                is_se,
                                term: format!("{eq_name}:{var_name}"),
                            });
                        } else if next_id == "_cons" {
                            self.next();
                            return Ok(Expr::EstCoef {
                                is_se: false,
                                term: format!("{eq_name}:_cons"),
                            });
                        }
                    }
                }
                self.pos = save;
                let expr = self.parse_expr(0)?;
                if !matches!(self.next(), Some(Token::RBracket)) {
                    return Err("expected ']'".to_string());
                }
                Ok(expr)
            }
            _ => Err("unexpected token in expression".to_string()),
        }
    }
}

fn parse_ts_prefix_ops(prefix: &str) -> Option<Vec<(char, usize)>> {
    if prefix.is_empty() {
        return None;
    }
    let bytes = prefix.as_bytes();
    let mut i = 0usize;
    let mut ops = Vec::new();
    while i < bytes.len() {
        let op = (bytes[i] as char).to_ascii_uppercase();
        if !matches!(op, 'L' | 'F' | 'D' | 'S') {
            return None;
        }
        i += 1;
        let d_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let order = if i == d_start {
            1usize
        } else {
            prefix[d_start..i].parse::<usize>().ok()?
        };
        ops.push((op, order));
    }
    (!ops.is_empty()).then_some(ops)
}

fn eval_compound_ts_ops(
    dataset: &Dataset,
    row: usize,
    panel_var: Option<&str>,
    time_var: Option<&str>,
    col: usize,
    ops: &[(char, usize)],
) -> Result<Cell, String> {
    if ops.len() == 1 && ops[0].1 > 0 {
        return crate::dataset::eval_ts_op(
            dataset, row, panel_var, time_var, col, ops[0].0, ops[0].1,
        );
    }
    let tvar = time_var.ok_or_else(|| "time variable not set".to_string())?;
    let tcol = dataset.column_index(tvar)?;
    if dataset.rows[row][tcol].as_number().is_none() {
        return Ok(Cell::Missing);
    }
    if let Some(pv) = panel_var {
        let pcol = dataset.column_index(pv)?;
        if dataset.rows[row][pcol].is_missing() {
            return Ok(Cell::Missing);
        }
    }

    let mut poly: std::collections::BTreeMap<isize, f64> = std::collections::BTreeMap::new();
    poly.insert(0, 1.0);
    for &(op, order) in ops {
        match op {
            'L' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k + m, w)).collect();
            }
            'F' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k - m, w)).collect();
            }
            'D' => {
                for _ in 0..order {
                    let mut next = std::collections::BTreeMap::new();
                    for (k, w) in poly {
                        *next.entry(k).or_insert(0.0) += w;
                        *next.entry(k + 1).or_insert(0.0) -= w;
                    }
                    poly = next;
                }
            }
            'S' => {
                if order == 0 {
                    return Ok(Cell::Number(0.0));
                }
                let m = order as isize;
                let mut next = std::collections::BTreeMap::new();
                for (k, w) in poly {
                    *next.entry(k).or_insert(0.0) += w;
                    *next.entry(k + m).or_insert(0.0) -= w;
                }
                poly = next;
            }
            _ => return Err(format!("unsupported time-series operator '{op}'")),
        }
    }

    let mut acc = 0.0_f64;
    for (shift, weight) in poly {
        if weight == 0.0 {
            continue;
        }
        let cell = if shift > 0 {
            crate::dataset::eval_ts_op(dataset, row, panel_var, time_var, col, 'L', shift as usize)?
        } else if shift < 0 {
            crate::dataset::eval_ts_op(
                dataset,
                row,
                panel_var,
                time_var,
                col,
                'F',
                (-shift) as usize,
            )?
        } else {
            dataset.get_value(row, col).cloned().unwrap_or(Cell::Missing)
        };
        let Some(v) = cell.as_number() else {
            return Ok(Cell::Missing);
        };
        acc += weight * v;
    }
    Ok(if acc.is_finite() {
        Cell::Number(acc)
    } else {
        Cell::Missing
    })
}

fn eval_expr(expr: &Expr, env: &EvalEnv<'_>) -> Result<Cell, String> {
    match expr {
        Expr::Number(value) => Ok(Cell::Number(*value)),
        Expr::TimeSeriesOp { ops, var } => {
            let dataset = env
                .dataset
                .ok_or_else(|| "time-series operator requires a dataset in memory".to_string())?;
            let row = env
                .row
                .ok_or_else(|| "time-series operator requires a row context".to_string())?;
            let col = dataset.column_index(var)?;
            eval_compound_ts_ops(
                dataset,
                row,
                env.effective_panel_var(),
                env.effective_time_var(),
                col,
                ops,
            )
        }
        Expr::Missing => Ok(Cell::Missing),
        Expr::MissingValue(value) => Ok(Cell::from_missing_value(*value)),
        Expr::String(value) => Ok(Cell::String(value.clone())),
        Expr::ValueLabelLookup(label_text, lblname) => {
            if let Some(ds) = env.dataset {
                if let Some(code) = ds
                    .value_labels
                    .iter()
                    .find(|s| s.name() == lblname)
                    .and_then(|s| {
                        s.entries()
                            .iter()
                            .find(|e| e.label() == label_text)
                            .map(|e| e.value())
                    })
                {
                    return Ok(Cell::Number(code as f64));
                }
            }
            Ok(Cell::Missing)
        }
        Expr::Characteristic(name) => {
            if name == "ALPHA" {
                return Ok(Cell::String(
                    "A B C D E F G H I J K L M N O P Q R S T U V W X Y Z".to_string(),
                ));
            }
            let lower = name.to_ascii_lowercase();
            match lower.as_str() {
                "username" => Ok(Cell::String(env.username.to_string())),
                "pwd" => Ok(Cell::String(env.cwd.display().to_string())),
                "frame" => Ok(Cell::String(env.current_frame.to_string())),
                "noisily" => Ok(Cell::Number(if env.noisily { 1.0 } else { 0.0 })),
                "tmpdir" => {
                    let dir = std::env::var("STATATMP")
                        .ok()
                        .filter(|s| !s.is_empty())
                        .or_else(|| std::env::var("TMPDIR").ok().filter(|s| !s.is_empty()))
                        .unwrap_or_else(|| std::env::temp_dir().display().to_string());
                    Ok(Cell::String(dir))
                }
                "rngstate" | "rngstate_mt64" | "rngstate_mt64s" => Ok(Cell::String(
                    env.rng_state
                        .map(|r| r.borrow().to_state_string())
                        .unwrap_or_default(),
                )),
                "rng" | "rng_current" => Ok(Cell::String(env.rng_kind.to_string())),
                "rngstream" => Ok(Cell::Number(env.rngstream as f64)),
                "rngseed_mt64s" => Ok(Cell::String(env.rngseed_mt64s.to_string())),
                "stata_version" => Ok(Cell::Number(env.stata_version)),
                "version" => Ok(Cell::Number(env.active_version)),
                "os" => Ok(Cell::String("Unix".to_string())),
                "level" => Ok(Cell::Number(env.level)),
                "clevel" => Ok(Cell::Number(env.clevel)),
                "SE" | "se" => Ok(Cell::Number(1.0)),
                "MP" | "mp" => Ok(Cell::Number(0.0)),
                "flavor" => Ok(Cell::String("SE".to_string())),
                "maxvar" => Ok(Cell::Number(5000.0)),
                "max_k_theory" => Ok(Cell::Number(120000.0)),
                "macrolen" => Ok(Cell::Number(1081511.0)),
                "matsize" => Ok(Cell::Number(400.0)),
                "max_matsize" => Ok(Cell::Number(11000.0)),
                "maxiter" => Ok(Cell::Number(300.0)),
                "born_date" => Ok(Cell::String("15 Apr 2025".to_string())),
                "bit" => Ok(Cell::Number(64.0)),
                "rc" => Ok(Cell::Number(env.last_rc as f64)),
                "current_date" => Ok(Cell::String(crate::output::current_date_stata())),
                "current_time" => Ok(Cell::String(crate::output::current_time_stata())),
                "changed" => Ok(Cell::Number(if env.data_changed { 1.0 } else { 0.0 })),
                "adopath" => {
                    let s = env
                        .adopath
                        .iter()
                        .map(|p| p.display().to_string())
                        .collect::<Vec<_>>()
                        .join(";");
                    Ok(Cell::String(s))
                }
                "filename" => Ok(Cell::String(env.filename.to_string())),
                "filedate" | "sysdir_plus" | "sysdir_personal"
                | "sysdir_base" | "sysdir_stata" | "sysdir_site" => Ok(Cell::String(String::new())),
                "linesize" => Ok(Cell::Number(env.linesize as f64)),
                "logtype" => Ok(Cell::String(env.logtype.to_string())),
                "logmsg" => Ok(Cell::String(if env.logmsg { "on" } else { "off" }.to_string())),
                "tracedepth" => Ok(Cell::Number(env.tracedepth as f64)),
                "processors" | "processors_max" | "processors_lic" | "processors_mach" => {
                    Ok(Cell::Number(1.0))
                }
                "varabbrev" => Ok(Cell::String(
                    if crate::dataset::varabbrev_enabled() {
                        "on"
                    } else {
                        "off"
                    }
                    .to_string(),
                )),
                "more" => Ok(Cell::String("off".to_string())),
                "collect_double" | "collect_warn" | "collect_label" | "collect_style"
                | "dtable_style" | "etable_style" | "table_style" | "tabulate_style"
                | "tabulate_comps" | "svy_tab_comps" => Ok(Cell::String(
                    env.collect_settings
                        .and_then(|s| s.get(&lower))
                        .map(str::to_string)
                        .unwrap_or_else(|| {
                            crate::interpreter::table_collect::CollectSettings::default()
                                .get(&lower)
                                .unwrap_or("")
                                .to_string()
                        }),
                )),
                "type" => Ok(Cell::String("float".to_string())),
                "alpha" => Ok(Cell::String(
                    "a b c d e f g h i j k l m n o p q r s t u v w x y z".to_string(),
                )),
                "dp" => Ok(Cell::String("period".to_string())),
                "dirsep" => Ok(Cell::String("/".to_string())),
                "max_macrolen" => Ok(Cell::Number(165200.0)),
                "maxstrvarlen" => Ok(Cell::Number(2045.0)),
                "maxstrlvarlen" => Ok(Cell::Number(2_000_000_000.0)),
                "epsdouble" => Ok(Cell::Number(f64::EPSILON)),
                "epsfloat" => Ok(Cell::Number(f32::EPSILON as f64)),
                "maxdouble" => Ok(Cell::Number(8.988465674311579e307)),
                "mindouble" => Ok(Cell::Number(-f64::MAX)),
                "smallestdouble" => Ok(Cell::Number(f64::MIN_POSITIVE)),
                "pi" => Ok(Cell::Number(std::f64::consts::PI)),
                "byteorder" => Ok(Cell::Number(if cfg!(target_endian = "little") {
                    2.0
                } else {
                    1.0
                })),
                "maxfloat" => Ok(Cell::Number(1.7014117331926443e38)),
                "minfloat" => Ok(Cell::Number(-1.7014117331926443e38)),
                "maxlong" => Ok(Cell::Number(2147483620.0)),
                "minlong" => Ok(Cell::Number(-2147483647.0)),
                "maxint" => Ok(Cell::Number(32740.0)),
                "minint" => Ok(Cell::Number(-32767.0)),
                "maxbyte" => Ok(Cell::Number(100.0)),
                "minbyte" => Ok(Cell::Number(-127.0)),
                "n" => Ok(Cell::Number(env.dataset.map_or(0, |d| d.row_count()) as f64)),
                "k" => Ok(Cell::Number(env.dataset.map_or(0, |d| d.variables.len()) as f64)),
                "width" => {
                    let w: usize = env.dataset.map_or(0, |d| {
                        d.variables
                            .iter()
                            .map(|v| match v.storage_type {
                                dta::stata::dta::variable_type::VariableType::Byte => 1,
                                dta::stata::dta::variable_type::VariableType::Int => 2,
                                dta::stata::dta::variable_type::VariableType::Long
                                | dta::stata::dta::variable_type::VariableType::Float => 4,
                                dta::stata::dta::variable_type::VariableType::Double
                                | dta::stata::dta::variable_type::VariableType::LongString => 8,
                                dta::stata::dta::variable_type::VariableType::FixedString(n) => {
                                    usize::from(n)
                                }
                            })
                            .sum()
                    });
                    Ok(Cell::Number(w as f64))
                }
                other => Err(format!("characteristic c({other}) is not supported")),
            }
        }
        Expr::StoredResult { class, name } => match class {
            'r' => Ok(env
                .r_results
                .and_then(|map| map.get(name))
                .cloned()
                .unwrap_or(Cell::Missing)),
            'e' => {
                if name == "sample" {
                    let in_sample = env
                        .row
                        .and_then(|r| env.e_sample.and_then(|mask| mask.get(r).copied()))
                        .unwrap_or(false);
                    Ok(Cell::Number(if in_sample { 1.0 } else { 0.0 }))
                } else {
                    Ok(env
                        .e_results
                        .and_then(|map| map.get(name))
                        .cloned()
                        .unwrap_or(Cell::Missing))
                }
            }
            'R' => Ok(env
                .staged_return
                .and_then(|map| map.get(name))
                .or_else(|| env.r_results.and_then(|map| map.get(name)))
                .cloned()
                .unwrap_or(Cell::Missing)),
            'E' => Ok(env
                .staged_ereturn
                .and_then(|map| map.get(name))
                .or_else(|| env.e_results.and_then(|map| map.get(name)))
                .cloned()
                .unwrap_or(Cell::Missing)),
            'S' => Ok(env
                .staged_sreturn
                .and_then(|map| map.get(name))
                .or_else(|| env.s_results.and_then(|map| map.get(name)))
                .cloned()
                .unwrap_or(Cell::Missing)),
            's' => Ok(env
                .s_results
                .and_then(|map| map.get(name))
                .cloned()
                .unwrap_or(Cell::Missing)),
            other => Err(format!("stored result class {other}({name}) is not supported")),
        },
        Expr::EstCoef { is_se, term } => match resolve_est_coef(*is_se, term, env) {
            Some(v) => Ok(Cell::Number(v)),
            None => Err(format!("coefficient [{term}] not found")),
        },
        Expr::Variable(name) => {
            if name == "_cons" {
                return Ok(Cell::Number(1.0));
            }
            if name == "_pi" {
                return Ok(Cell::Number(std::f64::consts::PI));
            }
            if name == "_rc" {
                return Ok(Cell::Number(f64::from(env.last_rc)));
            }
            if name == "_N" {
                if let Some(size) = env.group_size {
                    return Ok(Cell::Number(size as f64));
                }
                let count = env.dataset.map(Dataset::row_count).unwrap_or(0);
                return Ok(Cell::Number(count as f64));
            }
            if name == "_n" {
                if let Some(position) = env.group_position {
                    return Ok(Cell::Number((position + 1) as f64));
                }
                let row = env
                    .row
                    .ok_or_else(|| "_n is not available outside a data row".to_string())?;
                return Ok(Cell::Number((row + 1) as f64));
            }

            if let (Some(dataset), Some(row)) = (env.dataset, env.row) {
                if let Some(column) = dataset.variable_index(name) {
                    return Ok(dataset
                        .get_value(row, column)
                        .cloned()
                        .unwrap_or(Cell::Missing));
                }
            }
            if let Some(scalar_val) = env.scalars.and_then(|s| s.get(name)) {
                return Ok(scalar_val.clone());
            }

            let dataset = env
                .dataset
                .ok_or_else(|| format!("variable '{name}' used without data in memory"))?;
            // unique abbreviation of a variable name
            let column = dataset.column_index(name)?;
            // In Stata `[U] 13.7`, referencing a dataset variable in a scalar context
            // (e.g. `local x = missing(v)` or `display v`) evaluates `v[1]`.
            let row = env.row.unwrap_or(0);
            Ok(dataset.get_value(row, column).cloned().unwrap_or(Cell::Missing))
        }
        Expr::MatrixIndex { name, row, col } => {
            let empty_map = HashMap::new();
            let mat = resolve_matrix(
                name,
                env.matrices.unwrap_or(&empty_map),
                env.r_matrices.unwrap_or(&empty_map),
                env.e_matrices.unwrap_or(&empty_map),
                env.last_regression,
            )
            .ok_or_else(|| format!("matrix '{name}' not found"))?;
            let r_cell = eval_expr(row, env)?;
            let c_cell = eval_expr(col, env)?;
            let r_idx = match r_cell {
                Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.rows => (n as usize) - 1,
                Cell::String(s) => mat
                    .rownumb(&s)
                    .ok_or_else(|| format!("row '{s}' not found in matrix '{name}'"))?,
                _ => return Ok(Cell::Missing),
            };
            let c_idx = match c_cell {
                Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.cols => (n as usize) - 1,
                Cell::String(s) => mat
                    .colnumb(&s)
                    .ok_or_else(|| format!("column '{s}' not found in matrix '{name}'"))?,
                _ => return Ok(Cell::Missing),
            };
            let v = mat.get(r_idx, c_idx);
            Ok(crate::matrix::mat_f64_to_cell(v))
        }
        Expr::Subscript { name, index } => {
            let dataset = env
                .dataset
                .ok_or_else(|| format!("variable '{name}' used without data in memory"))?;
            let column = dataset.column_index(name)?;
            let is_str = matches!(
                dataset.variables[column].storage_type,
                dta::stata::dta::variable_type::VariableType::FixedString(_)
                    | dta::stata::dta::variable_type::VariableType::LongString
            );
            let out_of_range = || {
                if is_str {
                    Cell::String(String::new())
                } else {
                    Cell::Missing
                }
            };
            let index_value = eval_expr(index, env)?;
            let Some(index_value) = index_value.as_number() else {
                return Ok(out_of_range());
            };
            if !index_value.is_finite() {
                return Ok(out_of_range());
            }
            let index_value = index_value.trunc() as i64;
            if index_value == 0 {
                return Ok(out_of_range());
            }
            let row = if let Some(group_rows) = env.group_rows {
                let length = group_rows.len() as i64;
                let local = if index_value > 0 {
                    index_value - 1
                } else {
                    length + index_value
                };
                if local < 0 || local >= length {
                    return Ok(out_of_range());
                }
                group_rows[local as usize]
            } else {
                let length = dataset.row_count() as i64;
                let local = if index_value > 0 {
                    index_value - 1
                } else {
                    length + index_value
                };
                if local < 0 || local >= length {
                    return Ok(out_of_range());
                }
                local as usize
            };
            Ok(dataset
                .get_value(row, column)
                .cloned()
                .unwrap_or_else(out_of_range))
        }
        Expr::Unary { op, expr } => {
            let value = eval_expr(expr, env)?;
            match op.as_str() {
                "-" => match value {
                    Cell::Missing | Cell::ExtendedMissing(_) => Ok(Cell::Missing),
                    Cell::Number(number) => Ok(Cell::Number(-number)),
                    Cell::String(_) => Err("cannot negate a string".to_string()),
                },
                "+" => Ok(value),
                "!" => Ok(Cell::Number(if value.truthy() { 0.0 } else { 1.0 })),
                _ => Err(format!("unsupported unary operator '{op}'")),
            }
        }
        Expr::Binary { op, left, right } => {
            let left_value = eval_expr(left, env)?;
            let right_value = eval_expr(right, env)?;
            match op.as_str() {
                "+" | "-" | "*" | "/" | "^" => eval_arithmetic(op, left_value, right_value),
                "==" | "!=" | "<" | "<=" | ">" | ">=" => {
                    eval_comparison(op, &left_value, &right_value)
                }
                "&" => Ok(Cell::Number(if left_value.truthy() && right_value.truthy() {
                    1.0
                } else {
                    0.0
                })),
                "|" => Ok(Cell::Number(if left_value.truthy() || right_value.truthy() {
                    1.0
                } else {
                    0.0
                })),
                _ => Err(format!("unsupported operator '{op}'")),
            }
        }
        Expr::Call { name, args } => eval_call(name, args, env),
    }
}

fn eval_arithmetic(op: &str, left: Cell, right: Cell) -> Result<Cell, String> {
    if op == "*" {
        // [U] 13.2.2: string * n (or n * string) duplicates the string n times.
        match (&left, &right) {
            (Cell::String(text), Cell::Number(n)) | (Cell::Number(n), Cell::String(text)) => {
                let count = n.trunc();
                if count <= 0.0 {
                    return Ok(Cell::String(String::new()));
                }
                return Ok(Cell::String(text.repeat(count as usize)));
            }
            (Cell::String(_), Cell::Missing | Cell::ExtendedMissing(_))
            | (Cell::Missing | Cell::ExtendedMissing(_), Cell::String(_)) => {
                return Ok(Cell::String(String::new()));
            }
            (Cell::String(_), Cell::String(_)) => {
                return Err("type mismatch: cannot multiply two strings".to_string());
            }
            _ => {}
        }
    }
    if left.is_missing() || right.is_missing() {
        return Ok(Cell::Missing);
    }
    if let (Cell::String(left), Cell::String(right)) = (&left, &right) {
        if op == "+" {
            return Ok(Cell::String(format!("{left}{right}")));
        }
        return Err("string arithmetic is only supported for +".to_string());
    }
    let left = left
        .as_number()
        .ok_or_else(|| "expected numeric operand".to_string())?;
    let right = right
        .as_number()
        .ok_or_else(|| "expected numeric operand".to_string())?;
    let value = match op {
        "+" => left + right,
        "-" => left - right,
        "*" => left * right,
        "/" => {
            if right == 0.0 {
                return Ok(Cell::Missing);
            }
            left / right
        }
        "^" => left.powf(right),
        _ => return Err(format!("unsupported operator '{op}'")),
    };
    if !value.is_finite() || value.abs() >= crate::mata::MISSING {
        return Ok(Cell::Missing);
    }
    Ok(Cell::Number(value))
}

fn eval_comparison(op: &str, left: &Cell, right: &Cell) -> Result<Cell, String> {
    if matches!(
        (left, right),
        (Cell::String(_), Cell::Number(_))
            | (Cell::Number(_), Cell::String(_))
            | (Cell::String(_), Cell::Missing)
            | (Cell::Missing, Cell::String(_))
            | (Cell::String(_), Cell::ExtendedMissing(_))
            | (Cell::ExtendedMissing(_), Cell::String(_))
    ) {
        return Err("type mismatch in comparison".to_string());
    }
    let ordering = compare_cells(left, right);
    let result = match op {
        "==" => ordering == Ordering::Equal,
        "!=" => ordering != Ordering::Equal,
        "<" => ordering == Ordering::Less,
        "<=" => ordering != Ordering::Greater,
        ">" => ordering == Ordering::Greater,
        ">=" => ordering != Ordering::Less,
        _ => return Err(format!("unsupported comparison '{op}'")),
    };
    Ok(Cell::Number(if result { 1.0 } else { 0.0 }))
}

fn eval_call(name: &str, args: &[Expr], env: &EvalEnv<'_>) -> Result<Cell, String> {
    let lower = name.to_ascii_lowercase();

    if lower == "monthly" || lower == "quarterly" || lower == "halfyearly" || lower == "weekly" || lower == "yearly" {
        if args.len() != 2 {
            return Err(format!("{lower}() expects 2 arguments"));
        }
        let s = match eval_expr(&args[0], env)? {
            Cell::String(v) => v,
            _ => return Ok(Cell::Missing),
        };
        let mask = match eval_expr(&args[1], env)? {
            Cell::String(v) => v,
            _ => return Ok(Cell::Missing),
        };
        let nums: Vec<i64> = s
            .split(|c: char| !c.is_ascii_digit())
            .filter(|t| !t.is_empty())
            .filter_map(|t| t.parse::<i64>().ok())
            .collect();
        let ml = mask.to_ascii_lowercase();
        let century: Option<i64> = {
            let mut c = None;
            let bytes = ml.as_bytes();
            let mut k = 0;
            while k + 2 < bytes.len() {
                if bytes[k].is_ascii_digit()
                    && bytes[k + 1].is_ascii_digit()
                    && bytes[k + 2] == b'y'
                {
                    if let Ok(cc) = ml[k..k + 2].parse::<i64>() {
                        c = Some(cc * 100);
                    }
                    break;
                }
                k += 1;
            }
            c
        };
        let apply_century = |y: i64| -> i64 {
            if y < 100 {
                if let Some(cc) = century {
                    cc + y
                } else {
                    y
                }
            } else {
                y
            }
        };
        let parse_month_name = |tok: &str| -> Option<i64> {
            match tok.to_ascii_lowercase().as_str() {
                "jan" | "january" => Some(1),
                "feb" | "february" => Some(2),
                "mar" | "march" => Some(3),
                "apr" | "april" => Some(4),
                "may" => Some(5),
                "jun" | "june" => Some(6),
                "jul" | "july" => Some(7),
                "aug" | "august" => Some(8),
                "sep" | "sept" | "september" => Some(9),
                "oct" | "october" => Some(10),
                "nov" | "november" => Some(11),
                "dec" | "december" => Some(12),
                _ => None,
            }
        };
        if lower == "monthly" {
            let (y, m) = if ml.starts_with('m') && nums.len() >= 2 {
                (apply_century(nums[1]), nums[0])
            } else if nums.len() >= 2 {
                (apply_century(nums[0]), nums[1])
            } else if nums.len() == 1 {
                let mname = s
                    .split(|c: char| !c.is_ascii_alphabetic())
                    .filter(|t| !t.is_empty())
                    .find_map(parse_month_name);
                match mname {
                    Some(mn) => (apply_century(nums[0]), mn),
                    None => return Ok(Cell::Missing),
                }
            } else {
                return Ok(Cell::Missing);
            };
            if !(1..=12).contains(&m) {
                return Ok(Cell::Missing);
            }
            return Ok(Cell::Number(((y - 1960) * 12 + (m - 1)) as f64));
        }
        if lower == "quarterly" {
            let (y, q) = if ml.starts_with('q') && nums.len() >= 2 {
                (apply_century(nums[1]), nums[0])
            } else if nums.len() >= 2 {
                (apply_century(nums[0]), nums[1])
            } else {
                return Ok(Cell::Missing);
            };
            if !(1..=4).contains(&q) {
                return Ok(Cell::Missing);
            }
            return Ok(Cell::Number(((y - 1960) * 4 + (q - 1)) as f64));
        }
        if lower == "halfyearly" {
            let (y, h) = if ml.starts_with('h') && nums.len() >= 2 {
                (apply_century(nums[1]), nums[0])
            } else if nums.len() >= 2 {
                (apply_century(nums[0]), nums[1])
            } else {
                return Ok(Cell::Missing);
            };
            if !(1..=2).contains(&h) {
                return Ok(Cell::Missing);
            }
            return Ok(Cell::Number(((y - 1960) * 2 + (h - 1)) as f64));
        }
        if lower == "weekly" {
            let (y, w) = if ml.starts_with('w') && nums.len() >= 2 {
                (apply_century(nums[1]), nums[0])
            } else if nums.len() >= 2 {
                (apply_century(nums[0]), nums[1])
            } else {
                return Ok(Cell::Missing);
            };
            if !(1..=52).contains(&w) {
                return Ok(Cell::Missing);
            }
            return Ok(Cell::Number(((y - 1960) * 52 + (w - 1)) as f64));
        }
        if lower == "yearly" {
            return Ok(match nums.first() {
                Some(&y) => Cell::Number(apply_century(y) as f64),
                None => Cell::Missing,
            });
        }
    }

    if lower == "clip" {
        if args.len() != 3 {
            return Err("clip() expects 3 arguments".to_string());
        }
        let x = eval_expr(&args[0], env)?;
        let a = eval_expr(&args[1], env)?;
        let b = eval_expr(&args[2], env)?;
        if matches!(x, Cell::String(_))
            || matches!(a, Cell::String(_))
            || matches!(b, Cell::String(_))
        {
            return Err(crate::errors::rc_err(109, "type mismatch"));
        }
        if matches!(x, Cell::Missing | Cell::ExtendedMissing(_)) {
            return Ok(Cell::Missing);
        }
        let (Some(xv), Some(av), Some(bv)) = (x.as_number(), a.as_number(), b.as_number()) else {
            return Ok(Cell::Missing);
        };
        if !xv.is_finite() || !av.is_finite() || !bv.is_finite() || av > bv {
            return Ok(Cell::Missing);
        }
        return Ok(Cell::Number(xv.max(av).min(bv)));
    }

    if lower == "age" || lower == "age_frac" {
        if args.len() != 2 && args.len() != 3 {
            return Err(format!("{lower}() expects 2 or 3 arguments"));
        }
        let dob_opt = eval_expr(&args[0], env)?.as_number();
        let end_opt = eval_expr(&args[1], env)?.as_number();
        let (Some(dob), Some(end)) = (dob_opt, end_opt) else {
            return Ok(Cell::Missing);
        };
        if !dob.is_finite() || !end.is_finite() {
            return Ok(Cell::Missing);
        }
        let days_from_civil = |y: i64, m: u32, d: u32| -> i64 {
            let y = y - if m <= 2 { 1 } else { 0 };
            let era = if y >= 0 { y } else { y - 399 } / 400;
            let yoe = (y - era * 400) as u64;
            let mp = if m > 2 { m - 3 } else { m + 9 } as u64;
            let doy = (153 * mp + 2) / 5 + (d as u64) - 1;
            let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
            era * 146_097 + (doe as i64) - 719_468 + 3653
        };
        let civil_from_stata = |td: i64| -> (i64, u32, u32) {
            let z = td - 3653 + 719_468;
            let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
            let doe = (z - era * 146_097) as u64;
            let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
            let y = (yoe as i64) + era * 400;
            let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
            let mp = (5 * doy + 2) / 153;
            let d = doy - (153 * mp + 2) / 5 + 1;
            let m = if mp < 10 { mp + 3 } else { mp - 9 };
            let year = y + if m <= 2 { 1 } else { 0 };
            (year, m as u32, d as u32)
        };
        let is_leap = |y: i64| (y % 4 == 0 && y % 100 != 0) || (y % 400 == 0);
        // Optional 3rd arg: leap-day convention for Feb 29 in non-leap years.
        // Stata default is "01mar" (1 March), matching birthday().
        // Passing "28feb"/"feb28" (case-insensitive) uses 28 February.
        let use_mar1 = if args.len() == 3 {
            match eval_expr(&args[2], env)? {
                Cell::String(s) => {
                    let t = s.trim().to_ascii_lowercase();
                    !(t == "28feb" || t == "feb28" || t == "feb 28" || t == "28 feb")
                }
                Cell::Number(v) if v.is_finite() => v != 0.0,
                _ => true,
            }
        } else {
            true
        };
        let bday_in_year = |y: i64, bm: u32, bd: u32| -> i64 {
            if bm == 2 && bd == 29 && !is_leap(y) {
                if use_mar1 {
                    days_from_civil(y, 3, 1)
                } else {
                    days_from_civil(y, 2, 28)
                }
            } else {
                days_from_civil(y, bm, bd)
            }
        };
        let dob_i = dob.floor() as i64;
        let end_i = end.floor() as i64;
        let (by, bm, bd) = civil_from_stata(dob_i);
        let (ey, _, _) = civil_from_stata(end_i);
        let mut years = ey - by;
        if end_i < bday_in_year(ey, bm, bd) {
            years -= 1;
        }
        if lower == "age" {
            return Ok(Cell::Number(years as f64));
        }
        let prev_bd = bday_in_year(by + years, bm, bd);
        let next_bd = bday_in_year(by + years + 1, bm, bd);
        let frac = if end_i == prev_bd || next_bd <= prev_bd {
            0.0
        } else {
            ((end_i - prev_bd) as f64) / ((next_bd - prev_bd) as f64)
        };
        return Ok(Cell::Number((years as f64) + frac));
    }

    if lower == "frval" || lower == "_frval" {
        if lower == "_frval" {
            if args.len() != 3 {
                return Err("_frval() expects 3 arguments".to_string());
            }
            let frame_name = match &args[0] {
                Expr::Variable(n) => n.as_str(),
                other => {
                    return Err(format!(
                        "_frval(): first argument must be a frame name, got {other:?}"
                    ))
                }
            };
            let target_var = match &args[1] {
                Expr::Variable(n) => n.as_str(),
                _ => return Err("_frval(): second argument must be a variable name".to_string()),
            };
            let target_ds = if frame_name == env.current_frame {
                env.dataset
            } else {
                env.frames
                    .and_then(|fm| fm.get(frame_name))
                    .and_then(|o| o.as_ref())
            }
            .ok_or_else(|| format!("frame {frame_name} not found"))?;
            let target_col = target_ds.column_index(target_var)?;
            let is_str = matches!(
                target_ds.variables[target_col].storage_type,
                dta::stata::dta::variable_type::VariableType::FixedString(_)
                    | dta::stata::dta::variable_type::VariableType::LongString
            );
            let obs_num = eval_expr(&args[2], env)?.as_number();
            return Ok(match obs_num {
                Some(pos)
                    if pos.is_finite()
                        && pos >= 1.0
                        && (pos as usize) <= target_ds.row_count() =>
                {
                    target_ds.rows[(pos as usize) - 1][target_col].clone()
                }
                _ if is_str => Cell::String(String::new()),
                _ => Cell::Missing,
            });
        }
        if args.len() != 2 && args.len() != 3 {
            return Err("frval() expects 2 or 3 arguments".to_string());
        }
        let first_name = match &args[0] {
            Expr::Variable(n) => n.as_str(),
            _ => {
                return Err(
                    "frval(): first argument must be a link variable or frame name".to_string(),
                )
            }
        };
        let target_var = match &args[1] {
            Expr::Variable(n) => n.as_str(),
            _ => return Err("frval(): second argument must be a variable name".to_string()),
        };
        // Form 1: `frval(linkvar, var [, unmatched_val])` when `first_name` is a link var in `ds`
        if let Some(ds) = env.dataset {
            let link_col_opt = ds.column_index(first_name).ok().filter(|&col| {
                let canonical_link = &ds.variables[col].name;
                let is_link_var = ds.characteristics.iter().any(|c| {
                    matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(v)
                            if v == canonical_link
                    ) && c.name() == "_frlink_frame"
                });
                is_link_var || args.len() == 2
            });
            if let Some(link_col) = link_col_opt {
                let row = env.row.unwrap_or(0);
                let canonical_link = &ds.variables[link_col].name;
                let frame_name = ds
                    .characteristics
                    .iter()
                    .find(|c| {
                        matches!(
                            c.target(),
                            dta::stata::dta::characteristic::CharacteristicTarget::Variable(v)
                                if v == canonical_link
                        ) && c.name() == "_frlink_frame"
                    })
                    .map(|c| c.value().trim())
                    .filter(|s| !s.is_empty())
                    .unwrap_or(canonical_link.as_str());
                let target_ds = env
                    .frames
                    .and_then(|fm| fm.get(frame_name))
                    .and_then(|opt| opt.as_ref())
                    .ok_or_else(|| format!("frame {frame_name} not found"))?;
                let target_col = target_ds.column_index(target_var)?;
                let is_str = matches!(
                    target_ds.variables[target_col].storage_type,
                    dta::stata::dta::variable_type::VariableType::FixedString(_)
                        | dta::stata::dta::variable_type::VariableType::LongString
                );
                let obs_num = ds
                    .rows
                    .get(row)
                    .and_then(|r| r[link_col].as_number());
                return Ok(match obs_num {
                    Some(pos)
                        if pos.is_finite()
                            && pos >= 1.0
                            && (pos as usize) <= target_ds.row_count() =>
                    {
                        target_ds.rows[(pos as usize) - 1][target_col].clone()
                    }
                    _ if args.len() == 3 => eval_expr(&args[2], env)?,
                    _ if is_str => Cell::String(String::new()),
                    _ => Cell::Missing,
                });
            }
        }
        // Form 2: `frval(framename, var, obs_index)`
        if args.len() == 3 {
            let target_ds_opt = if first_name == env.current_frame {
                env.dataset
            } else {
                env.frames
                    .and_then(|fm| fm.get(first_name))
                    .and_then(|o| o.as_ref())
            };
            if let Some(target_ds) = target_ds_opt {
                let target_col = target_ds.column_index(target_var)?;
                let is_str = matches!(
                    target_ds.variables[target_col].storage_type,
                    dta::stata::dta::variable_type::VariableType::FixedString(_)
                        | dta::stata::dta::variable_type::VariableType::LongString
                );
                let obs_num = eval_expr(&args[2], env)?.as_number();
                return Ok(match obs_num {
                    Some(pos)
                        if pos.is_finite()
                            && pos >= 1.0
                            && (pos as usize) <= target_ds.row_count() =>
                    {
                        target_ds.rows[(pos as usize) - 1][target_col].clone()
                    }
                    _ if is_str => Cell::String(String::new()),
                    _ => Cell::Missing,
                });
            }
        }
        return Err(format!("link variable or frame '{first_name}' not found"));
    }

    if lower == "scalar" {
        if args.len() != 1 {
            return Err("scalar() expects 1 argument".to_string());
        }
        match &args[0] {
            Expr::Variable(n) => {
                return Ok(env
                    .scalars
                    .and_then(|map| map.get(n))
                    .cloned()
                    .unwrap_or(Cell::Missing));
            }
            other => match eval_expr(other, env)? {
                Cell::String(s) => {
                    return Ok(env
                        .scalars
                        .and_then(|map| map.get(&s))
                        .cloned()
                        .unwrap_or(Cell::Missing));
                }
                val => return Ok(val),
            },
        }
    }

    if lower == "matrix" {
        if args.len() != 1 {
            return Err("matrix() expects 1 argument".to_string());
        }
        let mut menv = env.clone();
        menv.dataset = None;
        return eval_expr(&args[0], &menv);
    }

    if lower == "cond" {
        if args.len() != 3 {
            return Err("cond() expects 3 arguments".to_string());
        }
        let condition = eval_expr(&args[0], env)?;
        return if condition.truthy() {
            eval_expr(&args[1], env)
        } else {
            eval_expr(&args[2], env)
        };
    }

    if matches!(
        lower.as_str(),
        "colsof"
            | "rowsof"
            | "diag0cnt"
            | "matmissing"
            | "rownumb"
            | "colnumb"
            | "coleqnumb"
            | "roweqnumb"
            | "colnfreeparms"
            | "rownfreeparms"
            | "issymmetric"
            | "lnmvnormalden"
            | "lnwishartden"
            | "lniwishartden"
            | "el"
            | "mreldif"
            | "det"
            | "trace"
    ) {
        let empty_map = HashMap::new();
        let resolve_arg_matrix = |arg: &Expr| -> Result<StataMatrix, String> {
            let mname = match arg {
                Expr::Variable(n) => n.clone(),
                Expr::StoredResult { class, name } => format!("{class}({name})"),
                other => match eval_expr(other, env)? {
                    Cell::String(s) => s,
                    _ => return Err(format!("{lower}() expects a matrix name")),
                },
            };
            let (base_name, transpose) = match mname.strip_suffix('\'') {
                Some(b) => (b, true),
                None => (mname.as_str(), false),
            };
            let mut mat = resolve_matrix(
                base_name,
                env.matrices.unwrap_or(&empty_map),
                env.r_matrices.unwrap_or(&empty_map),
                env.e_matrices.unwrap_or(&empty_map),
                env.last_regression,
            )
            .ok_or_else(|| format!("matrix '{mname}' not found"))?;
            if transpose {
                mat = mat.transpose();
            }
            Ok(mat)
        };
        match lower.as_str() {
            "colsof" => {
                if args.len() != 1 {
                    return Err("colsof() expects 1 argument".to_string());
                }
                let mat = resolve_arg_matrix(&args[0])?;
                return Ok(Cell::Number(mat.cols as f64));
            }
            "mreldif" => {
                if args.len() != 2 {
                    return Err("mreldif() expects 2 arguments".to_string());
                }
                let a = resolve_arg_matrix(&args[0])?;
                let b = resolve_arg_matrix(&args[1])?;
                if a.rows != b.rows || a.cols != b.cols {
                    return Err("mreldif(): conformability error".to_string());
                }
                let mut best = 0.0_f64;
                for (x, y) in a.data.iter().zip(b.data.iter()) {
                    let d = (x - y).abs() / (y.abs() + 1.0);
                    if d > best {
                        best = d;
                    }
                }
                return Ok(Cell::Number(best));
            }
            "det" => {
                if args.len() != 1 {
                    return Err("det() expects 1 argument".to_string());
                }
                let m = resolve_arg_matrix(&args[0])?;
                if m.rows != m.cols {
                    return Err("det() requires a square matrix".to_string());
                }
                let n = m.rows;
                let mut a = m.data.clone();
                let mut sign = 1.0f64;
                for i in 0..n {
                    let mut piv = i;
                    let mut max_v = a[i * n + i].abs();
                    for r in (i + 1)..n {
                        let v = a[r * n + i].abs();
                        if v > max_v {
                            max_v = v;
                            piv = r;
                        }
                    }
                    if !max_v.is_finite() || max_v == 0.0 {
                        return Ok(Cell::Number(0.0));
                    }
                    if piv != i {
                        for c in 0..n {
                            a.swap(i * n + c, piv * n + c);
                        }
                        sign = -sign;
                    }
                    let diag = a[i * n + i];
                    for r in (i + 1)..n {
                        let factor = a[r * n + i] / diag;
                        for c in (i + 1)..n {
                            a[r * n + c] -= factor * a[i * n + c];
                        }
                    }
                }
                let mut det = sign;
                for i in 0..n {
                    det *= a[i * n + i];
                }
                return Ok(Cell::Number(det));
            }
            "trace" => {
                if args.len() != 1 {
                    return Err("trace() expects 1 argument".to_string());
                }
                let m = resolve_arg_matrix(&args[0])?;
                if m.rows != m.cols {
                    return Err("trace() requires a square matrix".to_string());
                }
                let tr: f64 = (0..m.rows).map(|i| m.data[i * m.cols + i]).sum();
                return Ok(Cell::Number(tr));
            }
            "rowsof" => {
                if args.len() != 1 {
                    return Err("rowsof() expects 1 argument".to_string());
                }
                let mat = resolve_arg_matrix(&args[0])?;
                return Ok(Cell::Number(mat.rows as f64));
            }
            "diag0cnt" => {
                if args.len() != 1 {
                    return Err("diag0cnt() expects 1 argument".to_string());
                }
                let mat = resolve_arg_matrix(&args[0])?;
                return Ok(Cell::Number(mat.diag0cnt() as f64));
            }
            "matmissing" => {
                if args.len() != 1 {
                    return Err("matmissing() expects 1 argument".to_string());
                }
                let mat = resolve_arg_matrix(&args[0])?;
                let has_miss = mat.data.iter().any(|&v| crate::matrix::is_mat_missing(v));
                return Ok(Cell::Number(if has_miss { 1.0 } else { 0.0 }));
            }
            "rownumb" | "colnumb" => {
                if args.len() != 2 {
                    return Err(format!("{lower}() expects 2 arguments"));
                }
                let mat = resolve_arg_matrix(&args[0])?;
                let target = match eval_expr(&args[1], env)? {
                    Cell::String(s) => s,
                    _ => return Err(format!("{lower}() expects a string name")),
                };
                let found = if lower == "rownumb" {
                    mat.rownumb(&target)
                } else {
                    mat.colnumb(&target)
                };
                return Ok(match found {
                    Some(idx) => Cell::Number((idx + 1) as f64),
                    None => Cell::Missing,
                });
            }
            "coleqnumb" | "roweqnumb" => {
                if args.len() != 2 {
                    return Err(format!("{lower}() expects 2 arguments"));
                }
                let mat = resolve_arg_matrix(&args[0])?;
                let raw = match eval_expr(&args[1], env)? {
                    Cell::String(s) => s,
                    _ => return Err(format!("{lower}() expects a string equation name")),
                };
                let stripped = raw.trim().trim_end_matches(':');
                let target = if stripped.is_empty() { "_" } else { stripped };
                let eqs = if lower == "roweqnumb" {
                    &mat.row_eqs
                } else {
                    &mat.col_eqs
                };
                let mut eq_num = 0usize;
                let mut prev: Option<&str> = None;
                for eq in eqs {
                    let norm = if eq.is_empty() { "_" } else { eq.as_str() };
                    if prev != Some(norm) {
                        eq_num += 1;
                        prev = Some(norm);
                    }
                    if norm == target {
                        return Ok(Cell::Number(eq_num as f64));
                    }
                }
                return Ok(Cell::Missing);
            }
            "colnfreeparms" | "rownfreeparms" => {
                if args.len() != 1 {
                    return Err(format!("{lower}() expects 1 argument"));
                }
                let mat = resolve_arg_matrix(&args[0])?;
                let (names, eqs) = if lower == "rownfreeparms" {
                    (&mat.row_names, &mat.row_eqs)
                } else {
                    (&mat.col_names, &mat.col_eqs)
                };
                let count = names
                    .iter()
                    .zip(eqs.iter())
                    .filter(|(nm, eq)| nm.starts_with('/') || eq.starts_with('/'))
                    .count();
                return Ok(Cell::Number(count as f64));
            }
            "issymmetric" => {
                if args.len() != 1 {
                    return Err("issymmetric() expects 1 argument".to_string());
                }
                let mat = resolve_arg_matrix(&args[0])?;
                if mat.rows != mat.cols {
                    return Ok(Cell::Number(0.0));
                }
                let n = mat.rows;
                let mut sym = true;
                'outer: for i in 0..n {
                    for j in (i + 1)..n {
                        let a = mat.get(i, j);
                        let b = mat.get(j, i);
                        let both_miss =
                            crate::matrix::is_mat_missing(a) && crate::matrix::is_mat_missing(b);
                        if !both_miss && a != b {
                            sym = false;
                            break 'outer;
                        }
                    }
                }
                return Ok(Cell::Number(if sym { 1.0 } else { 0.0 }));
            }
            "lnmvnormalden" => {
                if args.len() != 3 {
                    return Err("lnmvnormalden() expects 3 arguments".to_string());
                }
                let m = resolve_arg_matrix(&args[0])?;
                let v = resolve_arg_matrix(&args[1])?;
                let x = resolve_arg_matrix(&args[2])?;
                let k = v.rows;
                if k == 0 || v.cols != k || m.data.len() != k || x.data.len() != k {
                    return Err("lnmvnormalden(): conformability error".to_string());
                }
                let Some(l) = cholesky_lower(&v) else {
                    return Ok(Cell::Missing);
                };
                let log_det_v: f64 = 2.0 * (0..k).map(|i| l[i * k + i].ln()).sum::<f64>();
                let diff: Vec<f64> = x
                    .data
                    .iter()
                    .zip(m.data.iter())
                    .map(|(xi, mi)| xi - mi)
                    .collect();
                let y = solve_lower(&l, k, &diff);
                let quad: f64 = y.iter().map(|yi| yi * yi).sum();
                let out = -0.5 * ((k as f64) * (2.0 * std::f64::consts::PI).ln() + log_det_v + quad);
                return Ok(if out.is_finite() {
                    Cell::Number(out)
                } else {
                    Cell::Missing
                });
            }
            "lnwishartden" | "lniwishartden" => {
                if args.len() != 3 {
                    return Err(format!("{lower}() expects 3 arguments"));
                }
                let Some(df) = eval_expr(&args[0], env)?.as_number() else {
                    return Ok(Cell::Missing);
                };
                let v = resolve_arg_matrix(&args[1])?;
                let x = resolve_arg_matrix(&args[2])?;
                let p = v.rows;
                if p == 0 || v.cols != p || x.rows != p || x.cols != p {
                    return Err(format!("{lower}(): conformability error"));
                }
                if !df.is_finite() || df <= (p - 1) as f64 {
                    return Ok(Cell::Missing);
                }
                let (Some(lv), Some(lx)) = (cholesky_lower(&v), cholesky_lower(&x)) else {
                    return Ok(Cell::Missing);
                };
                let log_det_v: f64 = 2.0 * (0..p).map(|i| lv[i * p + i].ln()).sum::<f64>();
                let log_det_x: f64 = 2.0 * (0..p).map(|i| lx[i * p + i].ln()).sum::<f64>();
                let pf = p as f64;
                let log_c = 0.5 * df * pf * 2.0_f64.ln() + ln_mv_gamma(p, 0.5 * df);
                let out = if lower == "lnwishartden" {
                    // tr(V^-1 X) = ||Lv^-1 Lx||_F^2
                    let mut tr = 0.0_f64;
                    let mut col_rhs = vec![0.0_f64; p];
                    for j in 0..p {
                        for i in 0..p {
                            col_rhs[i] = lx[i * p + j];
                        }
                        let y = solve_lower(&lv, p, &col_rhs);
                        tr += y.iter().map(|yi| yi * yi).sum::<f64>();
                    }
                    0.5 * (df - pf - 1.0) * log_det_x - 0.5 * tr - 0.5 * df * log_det_v - log_c
                } else {
                    // tr(V X^-1) = ||Lx^-1 Lv||_F^2
                    let mut tr = 0.0_f64;
                    let mut col_rhs = vec![0.0_f64; p];
                    for j in 0..p {
                        for i in 0..p {
                            col_rhs[i] = lv[i * p + j];
                        }
                        let y = solve_lower(&lx, p, &col_rhs);
                        tr += y.iter().map(|yi| yi * yi).sum::<f64>();
                    }
                    -0.5 * (df + pf + 1.0) * log_det_x - 0.5 * tr + 0.5 * df * log_det_v - log_c
                };
                return Ok(if out.is_finite() {
                    Cell::Number(out)
                } else {
                    Cell::Missing
                });
            }
            "el" => {
                if args.len() != 3 {
                    return Err("el() expects 3 arguments".to_string());
                }
                let mat = resolve_arg_matrix(&args[0])?;
                let r_cell = eval_expr(&args[1], env)?;
                let c_cell = eval_expr(&args[2], env)?;
                let r_idx = match r_cell {
                    Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.rows => (n as usize) - 1,
                    Cell::String(s) => match mat.rownumb(&s) {
                        Some(i) => i,
                        None => return Ok(Cell::Missing),
                    },
                    _ => return Ok(Cell::Missing),
                };
                let c_idx = match c_cell {
                    Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.cols => (n as usize) - 1,
                    Cell::String(s) => match mat.colnumb(&s) {
                        Some(i) => i,
                        None => return Ok(Cell::Missing),
                    },
                    _ => return Ok(Cell::Missing),
                };
                let v = mat.get(r_idx, c_idx);
                return Ok(crate::matrix::mat_f64_to_cell(v));
            }
            _ => unreachable!(),
        }
    }

    let values: Vec<Cell> = args
        .iter()
        .map(|arg| eval_expr(arg, env))
        .collect::<Result<_, _>>()?;

    match lower.as_str() {
        "missing" | "mi" => {
            if values.is_empty() {
                return Err("missing() expects at least 1 argument".to_string());
            }
            let any_missing = values.iter().any(|v| match v {
                Cell::Missing | Cell::ExtendedMissing(_) => true,
                Cell::String(s) => s.is_empty(),
                Cell::Number(_) => false,
            });
            Ok(Cell::Number(if any_missing { 1.0 } else { 0.0 }))
        }
        "normal" | "norm" | "normprob" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(z) => Ok(Cell::Number(crate::regression::normal_cdf(z))),
        },
        "normalden" => {
            let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
            match values.len() {
                1 => match numeric_arg(&values, 0)? {
                    None => Ok(Cell::Missing),
                    Some(z) => Ok(Cell::Number(inv_sqrt_2pi * (-0.5 * z * z).exp())),
                },
                2 => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                    (Some(x), Some(s)) if s > 0.0 => {
                        let z = x / s;
                        Ok(Cell::Number((inv_sqrt_2pi / s) * (-0.5 * z * z).exp()))
                    }
                    _ => Ok(Cell::Missing),
                },
                3 => match (
                    numeric_arg(&values, 0)?,
                    numeric_arg(&values, 1)?,
                    numeric_arg(&values, 2)?,
                ) {
                    (Some(x), Some(m), Some(s)) if s > 0.0 => {
                        let z = (x - m) / s;
                        Ok(Cell::Number((inv_sqrt_2pi / s) * (-0.5 * z * z).exp()))
                    }
                    _ => Ok(Cell::Missing),
                },
                _ => Err("normalden() takes 1, 2, or 3 arguments".to_string()),
            }
        }
        "invnormal" | "invnorm" => match numeric_arg(&values, 0)? {
            Some(p) if p > 0.0 && p < 1.0 => {
                Ok(Cell::Number(crate::regression::normal_inv_cdf(p)))
            }
            _ => Ok(Cell::Missing),
        },
        "t" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(t)) if df > 0.0 => {
                let p_two = crate::regression::t_two_sided_p(t.abs(), df);
                let cdf = if t >= 0.0 { 1.0 - 0.5 * p_two } else { 0.5 * p_two };
                Ok(Cell::Number(cdf))
            }
            _ => Ok(Cell::Missing),
        },
        "tprob" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(t)) if df > 0.0 => Ok(Cell::Number(crate::regression::t_two_sided_p(t.abs(), df))),
            _ => Ok(Cell::Missing),
        },
        "ttail" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(t)) if df > 0.0 => {
                let p_two = crate::regression::t_two_sided_p(t.abs(), df);
                let upper = if t >= 0.0 { 0.5 * p_two } else { 1.0 - 0.5 * p_two };
                Ok(Cell::Number(upper))
            }
            _ => Ok(Cell::Missing),
        },
        "invttail" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(p)) if df > 0.0 && p > 0.0 && p < 1.0 => {
                let t = if (p - 0.5).abs() < 1e-15 {
                    0.0
                } else if p < 0.5 {
                    crate::regression::t_inv_two_sided(2.0 * p, df)
                } else {
                    -crate::regression::t_inv_two_sided(2.0 * (1.0 - p), df)
                };
                Ok(Cell::Number(t))
            }
            _ => Ok(Cell::Missing),
        },
        "invt" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(p)) if df > 0.0 && p > 0.0 && p < 1.0 => {
                let q = 1.0 - p;
                let t = if (q - 0.5).abs() < 1e-15 {
                    0.0
                } else if q < 0.5 {
                    crate::regression::t_inv_two_sided(2.0 * q, df)
                } else {
                    -crate::regression::t_inv_two_sided(2.0 * (1.0 - q), df)
                };
                Ok(Cell::Number(t))
            }
            _ => Ok(Cell::Missing),
        },
        "reldif" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(x), Some(y)) => Ok(Cell::Number((x - y).abs() / (y.abs() + 1.0))),
            _ => Ok(Cell::Missing),
        },
        "ln" | "log" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) if value <= 0.0 => Ok(Cell::Missing),
            Some(value) => Ok(Cell::Number(value.ln())),
        },
        "exp" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) => {
                let v = value.exp();
                Ok(if v.is_finite() && v.abs() < crate::mata::MISSING {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
        },
        "invlogit" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => {
                let v = if x >= 0.0 {
                    1.0 / (1.0 + (-x).exp())
                } else {
                    let e = x.exp();
                    e / (1.0 + e)
                };
                Ok(Cell::Number(v))
            }
        },
        "logit" => match numeric_arg(&values, 0)? {
            Some(p) if p > 0.0 && p < 1.0 => Ok(Cell::Number((p / (1.0 - p)).ln())),
            _ => Ok(Cell::Missing),
        },
        "cloglog" => match numeric_arg(&values, 0)? {
            Some(p) if p > 0.0 && p < 1.0 => Ok(Cell::Number((-(1.0 - p).ln()).ln())),
            _ => Ok(Cell::Missing),
        },
        "invcloglog" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(1.0 - (-x.exp()).exp())),
        },
        "sin" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(x.sin())),
        },
        "cos" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(x.cos())),
        },
        "tan" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(x.tan())),
        },
        "asin" => match numeric_arg(&values, 0)? {
            Some(x) if (-1.0..=1.0).contains(&x) => Ok(Cell::Number(x.asin())),
            _ => Ok(Cell::Missing),
        },
        "acos" => match numeric_arg(&values, 0)? {
            Some(x) if (-1.0..=1.0).contains(&x) => Ok(Cell::Number(x.acos())),
            _ => Ok(Cell::Missing),
        },
        "atan" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(x.atan())),
        },
        "atan2" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(y), Some(x)) => Ok(Cell::Number(y.atan2(x))),
            _ => Ok(Cell::Missing),
        },
        "sinh" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => {
                let v = x.sinh();
                Ok(if v.is_finite() && v.abs() < crate::mata::MISSING {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
        },
        "cosh" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => {
                let v = x.cosh();
                Ok(if v.is_finite() && v.abs() < crate::mata::MISSING {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
        },
        "tanh" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(x.tanh())),
        },
        "asinh" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(x) => Ok(Cell::Number(x.asinh())),
        },
        "acosh" => match numeric_arg(&values, 0)? {
            Some(x) if x >= 1.0 => Ok(Cell::Number(x.acosh())),
            _ => Ok(Cell::Missing),
        },
        "atanh" => match numeric_arg(&values, 0)? {
            Some(x) if x > -1.0 && x < 1.0 => Ok(Cell::Number(x.atanh())),
            _ => Ok(Cell::Missing),
        },
        "sqrt" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) if value < 0.0 => Ok(Cell::Missing),
            Some(value) => Ok(Cell::Number(value.sqrt())),
        },
        "abs" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) => Ok(Cell::Number(value.abs())),
        },
        "floor" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) => Ok(Cell::Number(value.floor())),
        },
        "ceil" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) => Ok(Cell::Number(value.ceil())),
        },
        "round" => {
            let Some(value) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let unit = if values.len() > 1 {
                match numeric_arg(&values, 1)? {
                    Some(unit) => unit,
                    None => return Ok(Cell::Missing),
                }
            } else {
                1.0
            };
            if unit == 0.0 {
                return Ok(Cell::Number(value));
            }
            let out = (value / unit).round() * unit;
            Ok(if out.is_finite() && out.abs() < crate::mata::MISSING {
                Cell::Number(out)
            } else {
                Cell::Missing
            })
        }
        "int" | "trunc" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(value) => Ok(Cell::Number(value.trunc())),
        },
        "lngamma" => match numeric_arg(&values, 0)? {
            Some(x) if x > 0.0 => Ok(Cell::Number(ln_gamma_scalar(x))),
            _ => Ok(Cell::Missing),
        },
        "betaden" => {
            if values.len() != 3 {
                return Err("betaden() requires 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(a), Some(b), Some(x)) if a > 0.0 && b > 0.0 => {
                    if !(0.0..=1.0).contains(&x) {
                        Ok(Cell::Number(0.0))
                    } else if x == 0.0 {
                        if a > 1.0 {
                            Ok(Cell::Number(0.0))
                        } else if (a - 1.0).abs() == 0.0 {
                            Ok(Cell::Number(b))
                        } else {
                            Ok(Cell::Missing)
                        }
                    } else if x == 1.0 {
                        if b > 1.0 {
                            Ok(Cell::Number(0.0))
                        } else if (b - 1.0).abs() == 0.0 {
                            Ok(Cell::Number(a))
                        } else {
                            Ok(Cell::Missing)
                        }
                    } else {
                        let log_b = ln_gamma_scalar(a) + ln_gamma_scalar(b) - ln_gamma_scalar(a + b);
                        let v = ((a - 1.0) * x.ln() + (b - 1.0) * (1.0 - x).ln() - log_b).exp();
                        Ok(if v.is_finite() { Cell::Number(v) } else { Cell::Missing })
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "binormal" => {
            if values.len() != 3 {
                return Err("binormal() requires 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(h), Some(k), Some(r)) if (-1.0..=1.0).contains(&r) => {
                    let v = crate::mata::bivariate_normal_cdf(h, k, r);
                    Ok(if v.is_finite() { Cell::Number(v) } else { Cell::Missing })
                }
                _ => Ok(Cell::Missing),
            }
        }
        "lnfactorial" => match numeric_arg(&values, 0)? {
            Some(x) if x >= 0.0 && x.fract() == 0.0 => Ok(Cell::Number(ln_gamma_scalar(x + 1.0))),
            _ => Ok(Cell::Missing),
        },
        "factorial" => match numeric_arg(&values, 0)? {
            Some(x) if x >= 0.0 && x.fract() == 0.0 && x <= 170.0 => {
                if x <= 20.0 {
                    let mut p = 1.0_f64;
                    for k in 2..=(x as u64) {
                        p *= k as f64;
                    }
                    Ok(Cell::Number(p))
                } else {
                    Ok(Cell::Number(ln_gamma_scalar(x + 1.0).exp()))
                }
            }
            _ => Ok(Cell::Missing),
        },
        "comb" => {
            let Some(n) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let Some(k) = numeric_arg(&values, 1)? else {
                return Ok(Cell::Missing);
            };
            Ok(comb_fn(n, k).map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "tukeyprob" => {
            let Some(k) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let df = numeric_arg(&values, 1)?;
            let Some(q) = numeric_arg(&values, 2)? else {
                return Ok(Cell::Missing);
            };
            Ok(crate::regression::tukeyprob(k, df, q)
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "invtukeyprob" => {
            let Some(k) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let df = numeric_arg(&values, 1)?;
            let Some(p) = numeric_arg(&values, 2)? else {
                return Ok(Cell::Missing);
            };
            Ok(crate::regression::invtukeyprob(k, df, p)
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "fmtwidth" => {
            let s = string_arg(&values, 0)?.trim();
            let body = s.strip_prefix('%').unwrap_or(s);
            let body = body.trim_start_matches(['-', '~', '0']);
            let digits: String = body.chars().take_while(|c| c.is_ascii_digit()).collect();
            if let Ok(w) = digits.parse::<f64>() {
                Ok(Cell::Number(w))
            } else {
                Ok(Cell::Missing)
            }
        }
        "ustrcompare" => {
            let s1 = string_arg(&values, 0)?;
            let s2 = string_arg(&values, 1)?;
            let loc = values
                .get(2)
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("");
            let ord = ustr_compare_ex(s1, s2, loc, 3, -1, -1, -1);
            let val = match ord {
                Ordering::Less => -1.0,
                Ordering::Equal => 0.0,
                Ordering::Greater => 1.0,
            };
            Ok(Cell::Number(val))
        }
        "ustrcompareex" => {
            let s1 = string_arg(&values, 0)?;
            let s2 = string_arg(&values, 1)?;
            let loc = values
                .get(2)
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("");
            let st_raw = numeric_arg(&values, 3).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1);
            let st = if st_raw <= 0 { 3 } else { st_raw };
            let case_opt = numeric_arg(&values, 4).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1);
            let alt_opt = numeric_arg(&values, 8).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1);
            let fr_opt = numeric_arg(&values, 9).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1);
            let ord = ustr_compare_ex(s1, s2, loc, st, case_opt, alt_opt, fr_opt);
            let val = match ord {
                Ordering::Less => -1.0,
                Ordering::Equal => 0.0,
                Ordering::Greater => 1.0,
            };
            Ok(Cell::Number(val))
        }
        "min" | "max" => {
            // In Stata ([FN] Mathematical functions), min() and max() ignore
            // missing arguments and return missing only if ALL arguments are missing.
            let mut result: Option<f64> = None;
            for index in 0..values.len() {
                let Some(value) = numeric_arg(&values, index)? else {
                    continue;
                };
                result = Some(match result {
                    None => value,
                    Some(current) if lower == "min" => current.min(value),
                    Some(current) => current.max(value),
                });
            }
            Ok(result.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "log10" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(v) if v <= 0.0 => Ok(Cell::Missing),
            Some(v) => Ok(Cell::Number(v.log10())),
        },
        "mod" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(x), Some(y)) if y != 0.0 => Ok(Cell::Number(x - y * (x / y).floor())),
            _ => Ok(Cell::Missing),
        },
        "sign" => match numeric_arg(&values, 0)? {
            None => Ok(Cell::Missing),
            Some(v) if v > 0.0 => Ok(Cell::Number(1.0)),
            Some(v) if v < 0.0 => Ok(Cell::Number(-1.0)),
            Some(_) => Ok(Cell::Number(0.0)),
        },
        "inlist" => {
            if values.len() < 2 {
                return Err("inlist() requires at least 2 arguments".to_string());
            }
            let target = &values[0];
            let matched = values[1..]
                .iter()
                .any(|cand| compare_cells(target, cand) == Ordering::Equal);
            Ok(Cell::Number(if matched { 1.0 } else { 0.0 }))
        }
        "irecode" => {
            if values.len() < 2 {
                return Err("irecode() requires at least 2 arguments".to_string());
            }
            let Some(x) = values[0].as_number() else {
                return Ok(Cell::Missing);
            };
            let mut idx = 0usize;
            for cut_cell in &values[1..] {
                let Some(cut) = cut_cell.as_number() else {
                    return Ok(Cell::Missing);
                };
                if x <= cut {
                    return Ok(Cell::Number(idx as f64));
                }
                idx += 1;
            }
            Ok(Cell::Number(idx as f64))
        }
        "recode" => {
            if values.len() < 2 {
                return Err("recode() requires at least 2 arguments".to_string());
            }
            let Some(x) = values[0].as_number() else {
                return Ok(Cell::Missing);
            };
            let mut last = f64::NAN;
            for cut_cell in &values[1..] {
                let Some(cut) = cut_cell.as_number() else {
                    return Ok(Cell::Missing);
                };
                last = cut;
                if x <= cut {
                    return Ok(Cell::Number(cut));
                }
            }
            Ok(if last.is_finite() { Cell::Number(last) } else { Cell::Missing })
        }
        "autocode" => {
            if values.len() != 4 {
                return Err("autocode() requires 4 arguments".to_string());
            }
            let (Some(x), Some(n_raw), Some(x0), Some(x1)) = (
                values[0].as_number(),
                values[1].as_number(),
                values[2].as_number(),
                values[3].as_number(),
            ) else {
                return Ok(Cell::Missing);
            };
            let n = n_raw.floor() as i64;
            if n <= 0 || x1 <= x0 {
                return Ok(Cell::Missing);
            }
            let step = (x1 - x0) / (n as f64);
            let mut k = ((x - x0) / step).ceil() as i64;
            if k < 1 { k = 1; }
            if k > n { k = n; }
            Ok(Cell::Number(x0 + (k as f64) * step))
        }
        "inrange" => {
            if values.len() != 3 {
                return Err("inrange() requires 3 arguments".to_string());
            }
            let z = &values[0];
            let a = &values[1];
            let b = &values[2];
            if z.is_missing() {
                return Ok(Cell::Number(0.0));
            }
            let ge_a = if a.is_missing() {
                true
            } else {
                compare_cells(z, a) != Ordering::Less
            };
            let le_b = if b.is_missing() {
                true
            } else {
                compare_cells(z, b) != Ordering::Greater
            };
            Ok(Cell::Number(if ge_a && le_b { 1.0 } else { 0.0 }))
        }
        "mdy" => match (
            numeric_arg(&values, 0)?,
            numeric_arg(&values, 1)?,
            numeric_arg(&values, 2)?,
        ) {
            (Some(m), Some(d), Some(y)) => {
                Ok(stata_mdy(m as i32, d as i32, y as i32).map(Cell::Number).unwrap_or(Cell::Missing))
            }
            _ => Ok(Cell::Missing),
        },
        "ym" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(y), Some(m)) if (1.0..=12.0).contains(&m) => {
                Ok(Cell::Number((((y as i64) - 1960) * 12 + ((m as i64) - 1)) as f64))
            }
            _ => Ok(Cell::Missing),
        },
        "yq" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(y), Some(q)) if (1.0..=4.0).contains(&q) => {
                Ok(Cell::Number((((y as i64) - 1960) * 4 + ((q as i64) - 1)) as f64))
            }
            _ => Ok(Cell::Missing),
        },
        "year" => match numeric_arg(&values, 0)? {
            Some(d) => Ok(Cell::Number(stata_days_to_ymd(d.floor() as i64).0 as f64)),
            None => Ok(Cell::Missing),
        },
        "month" => match numeric_arg(&values, 0)? {
            Some(d) => Ok(Cell::Number(stata_days_to_ymd(d.floor() as i64).1 as f64)),
            None => Ok(Cell::Missing),
        },
        "day" => match numeric_arg(&values, 0)? {
            Some(d) => Ok(Cell::Number(stata_days_to_ymd(d.floor() as i64).2 as f64)),
            None => Ok(Cell::Missing),
        },
        "quarter" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let m = stata_days_to_ymd(d.floor() as i64).1;
                Ok(Cell::Number((((m - 1) / 3) + 1) as f64))
            }
            None => Ok(Cell::Missing),
        },
        "dow" => match numeric_arg(&values, 0)? {
            // 01jan1960 was a Friday (dow = 5; 0 = Sunday .. 6 = Saturday)
            Some(d) => Ok(Cell::Number((d.floor() as i64 + 5).rem_euclid(7) as f64)),
            None => Ok(Cell::Missing),
        },
        "q" | "tq" => {
            let s = string_arg(&values, 0)?.trim().to_ascii_lowercase();
            if let Some((ys, qs)) = s.split_once('q') {
                if let (Ok(y), Ok(q)) = (ys.trim().parse::<i64>(), qs.trim().parse::<i64>()) {
                    if (1..=4).contains(&q) {
                        return Ok(Cell::Number(((y - 1960) * 4 + (q - 1)) as f64));
                    }
                }
            }
            Ok(Cell::Missing)
        }
        "m" | "tm" => {
            let s = string_arg(&values, 0)?.trim().to_ascii_lowercase();
            if let Some((ys, ms)) = s.split_once('m') {
                if let (Ok(y), Ok(m)) = (ys.trim().parse::<i64>(), ms.trim().parse::<i64>()) {
                    if (1..=12).contains(&m) {
                        return Ok(Cell::Number(((y - 1960) * 12 + (m - 1)) as f64));
                    }
                }
            }
            Ok(Cell::Missing)
        }
        "ftail" => {
            if values.len() != 3 {
                return Err("Ftail() requires 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(d1), Some(d2), Some(f)) if d1 > 0.0 && d2 > 0.0 => {
                    Ok(Cell::Number(crate::regression::f_sf(f, d1, d2)))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "plural" => {
            if values.len() < 2 {
                return Err("plural() requires 2 or 3 arguments".to_string());
            }
            let n = numeric_arg(&values, 0)?;
            let is_singular = n.is_some_and(|v| v == 1.0 || v == -1.0);
            let s1 = string_arg(&values, 1)?;
            if values.len() >= 3 {
                let s2 = string_arg(&values, 2)?;
                let out = if is_singular {
                    s1.to_string()
                } else if let Some(suffix) = s2.strip_prefix('+') {
                    format!("{s1}{suffix}")
                } else if let Some(strip) = s2.strip_prefix('-') {
                    s1.strip_suffix(strip).unwrap_or(s1).to_string()
                } else {
                    s2.to_string()
                };
                Ok(Cell::String(out))
            } else {
                Ok(Cell::String(if is_singular {
                    s1.to_string()
                } else {
                    format!("{s1}s")
                }))
            }
        }
        "d" | "td" => {
            let s = string_arg(&values, 0)?.trim().to_ascii_lowercase();
            Ok(parse_stata_td(&s).map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "tc" => {
            let is_leap_tc = name == "tC";
            let s = string_arg(&values, 0)?.trim().to_string();
            let val = parse_stata_clock_mask(&s, "DMYhms", None, is_leap_tc)
                .or_else(|| parse_stata_clock_mask(&s, "DMYhm", None, is_leap_tc))
                .or_else(|| parse_stata_clock_mask(&s, "DMYh", None, is_leap_tc))
                .or_else(|| {
                    parse_stata_td(&s.to_ascii_lowercase()).map(|d| (d * 86_400_000.0, false))
                });
            let out = val.map(|(ms, was_leap_sec)| {
                if is_leap_tc {
                    // Add cumulative UTC leap seconds (1972-06-30 .. 2016-12-31)
                    let mut adj = ms;
                    let mut n_prior = 0.0_f64;
                    for &ls_day in UTC_LEAP_SECOND_DAYS {
                        let ls_ms = (ls_day + 1.0) * 86_400_000.0;
                        if ms >= ls_ms {
                            n_prior += 1000.0;
                        }
                    }
                    if was_leap_sec {
                        adj += n_prior - 1000.0;
                    } else {
                        adj += n_prior;
                    }
                    adj
                } else {
                    ms
                }
            });
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "mdyhms" => {
            if values.len() < 6 {
                return Err("mdyhms() requires 6 arguments".to_string());
            }
            let (Some(m), Some(d), Some(y), Some(h), Some(min), Some(sec)) = (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
                numeric_arg(&values, 4)?,
                numeric_arg(&values, 5)?,
            ) else {
                return Ok(Cell::Missing);
            };
            Ok(stata_mdy(m as i32, d as i32, y as i32)
                .map(|days| {
                    Cell::Number(days * 86_400_000.0 + (h * 3600.0 + min * 60.0 + sec) * 1000.0)
                })
                .unwrap_or(Cell::Missing))
        }
        "date" | "daily" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires at least 2 arguments"));
            }
            let s = string_arg(&values, 0)?;
            let mask = string_arg(&values, 1)?;
            let topyear = if values.len() >= 3 {
                numeric_arg(&values, 2)?.map(|v| v as i32)
            } else {
                None
            };
            Ok(parse_stata_date_mask(s, mask, topyear)
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "clock" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires at least 2 arguments"));
            }
            let is_leap_tc = name == "Clock";
            let s = string_arg(&values, 0)?;
            let mask = string_arg(&values, 1)?;
            let topyear = if values.len() >= 3 {
                numeric_arg(&values, 2)?.map(|v| v as i32)
            } else {
                None
            };
            let val = parse_stata_clock_mask(s, mask, topyear, is_leap_tc);
            let out = val.map(|(ms, was_leap_sec)| {
                if is_leap_tc {
                    let mut adj = ms;
                    let mut n_prior = 0.0_f64;
                    for &ls_day in UTC_LEAP_SECOND_DAYS {
                        let ls_ms = (ls_day + 1.0) * 86_400_000.0;
                        if ms >= ls_ms {
                            n_prior += 1000.0;
                        }
                    }
                    if was_leap_sec {
                        adj += n_prior - 1000.0;
                    } else {
                        adj += n_prior;
                    }
                    adj
                } else {
                    ms
                }
            });
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "mofd" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let (y, m, _) = stata_days_to_ymd(d.floor() as i64);
                Ok(Cell::Number(((y - 1960) * 12 + (m - 1)) as f64))
            }
            None => Ok(Cell::Missing),
        },
        "dofm" => match numeric_arg(&values, 0)? {
            Some(m) => {
                let mi = m.floor() as i64;
                let y = 1960 + mi.div_euclid(12);
                let mo = mi.rem_euclid(12) + 1;
                Ok(stata_mdy(mo as i32, 1, y as i32)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "dofc" => match numeric_arg(&values, 0)? {
            Some(tc) if name == "dofC" => Ok(Cell::Number(tc_leap_to_dhms(tc).0)),
            Some(tc) => Ok(Cell::Number((tc / 86_400_000.0).floor())),
            None => Ok(Cell::Missing),
        },
        "cofd" => match numeric_arg(&values, 0)? {
            Some(td) if name == "Cofd" => Ok(Cell::Number(tc_to_tc_leap_ms(td.floor() * 86_400_000.0))),
            Some(td) => Ok(Cell::Number(td.floor() * 86_400_000.0)),
            None => Ok(Cell::Missing),
        },
        "cofc" => {
            if name != "Cofc" && name != "cofC" {
                return Err(crate::errors::rc_err(
                    133,
                    format!("unknown function {name}()"),
                ));
            }
            match numeric_arg(&values, 0)? {
                Some(tc_unadj) if name == "Cofc" => {
                    let mut offset = 0.0_f64;
                    for &ls_day in UTC_LEAP_SECOND_DAYS {
                        let ls_ms = (ls_day + 1.0) * 86_400_000.0;
                        if tc_unadj >= ls_ms {
                            offset += 1000.0;
                        }
                    }
                    Ok(Cell::Number(tc_unadj + offset))
                }
                Some(tc) => {
                    let mut offset = 0.0_f64;
                    for (i, &ls_day) in UTC_LEAP_SECOND_DAYS.iter().enumerate() {
                        let start = (ls_day + 1.0) * 86_400_000.0 + (i as f64) * 1000.0;
                        let end = start + 1000.0;
                        if tc >= end {
                            offset += 1000.0;
                        } else if tc >= start {
                            return Ok(Cell::Number((ls_day + 1.0) * 86_400_000.0));
                        }
                    }
                    Ok(Cell::Number(tc - offset))
                }
                None => Ok(Cell::Missing),
            }
        }
        "isleapyear" => match numeric_arg(&values, 0)? {
            Some(y) => {
                let yi = y.floor() as i64;
                let ly = (yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0);
                Ok(Cell::Number(if ly { 1.0 } else { 0.0 }))
            }
            None => Ok(Cell::Missing),
        },
        "previousleapyear" => match numeric_arg(&values, 0)? {
            Some(y) => {
                let mut yi = y.floor() as i64 - 1;
                while !((yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0)) {
                    yi -= 1;
                }
                Ok(Cell::Number(yi as f64))
            }
            None => Ok(Cell::Missing),
        },
        "nextleapyear" => match numeric_arg(&values, 0)? {
            Some(y) => {
                let mut yi = y.floor() as i64 + 1;
                while !((yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0)) {
                    yi += 1;
                }
                Ok(Cell::Number(yi as f64))
            }
            None => Ok(Cell::Missing),
        },
        "daysinmonth" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let (y, m, _) = stata_days_to_ymd(d.floor() as i64);
                let ly = (y % 4 == 0 && y % 100 != 0) || (y % 400 == 0);
                let dim = match m {
                    1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
                    4 | 6 | 9 | 11 => 30,
                    2 => if ly { 29 } else { 28 },
                    _ => return Ok(Cell::Missing),
                };
                Ok(Cell::Number(dim as f64))
            }
            None => Ok(Cell::Missing),
        },
        "firstdayofmonth" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let (y, m, _) = stata_days_to_ymd(d.floor() as i64);
                Ok(stata_mdy(m, 1, y)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "lastdayofmonth" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let (y, m, _) = stata_days_to_ymd(d.floor() as i64);
                let ly = (y % 4 == 0 && y % 100 != 0) || (y % 400 == 0);
                let dim = match m {
                    1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
                    4 | 6 | 9 | 11 => 30,
                    2 => if ly { 29 } else { 28 },
                    _ => return Ok(Cell::Missing),
                };
                Ok(stata_mdy(m, dim, y)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "birthday" => {
            if values.len() < 2 {
                return Err("birthday() requires at least 2 arguments".to_string());
            }
            let (Some(dob), Some(yr)) = (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) else {
                return Ok(Cell::Missing);
            };
            let use_28feb = values
                .get(2)
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .map(|s| s.to_ascii_lowercase().contains("28"))
                .unwrap_or(false);
            let (_, m, d) = stata_days_to_ymd(dob.floor() as i64);
            let yi = yr.floor() as i32;
            let ly = (yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0);
            let (bm, bd) = if m == 2 && d == 29 && !ly {
                if use_28feb { (2, 28) } else { (3, 1) }
            } else {
                (m, d)
            };
            Ok(stata_mdy(bm, bd, yi)
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "nextbirthday" => {
            if values.len() < 2 {
                return Err("nextbirthday() requires at least 2 arguments".to_string());
            }
            let (Some(dob), Some(ref_d)) = (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) else {
                return Ok(Cell::Missing);
            };
            let use_28feb = values
                .get(2)
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .map(|s| s.to_ascii_lowercase().contains("28"))
                .unwrap_or(false);
            let (_, m, d) = stata_days_to_ymd(dob.floor() as i64);
            let (ref_y, _, _) = stata_days_to_ymd(ref_d.floor() as i64);
            let bday_in = |yi: i32| -> Option<f64> {
                let ly = (yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0);
                let (bm, bd) = if m == 2 && d == 29 && !ly {
                    if use_28feb { (2, 28) } else { (3, 1) }
                } else {
                    (m, d)
                };
                stata_mdy(bm, bd, yi)
            };
            let ref_floor = ref_d.floor();
            let cand1 = bday_in(ref_y);
            let ans = if let Some(c) = cand1 {
                if c > ref_floor {
                    Some(c)
                } else {
                    bday_in(ref_y + 1)
                }
            } else {
                bday_in(ref_y + 1)
            };
            Ok(ans.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "firstweekdayofmonth" => {
            if values.len() < 3 {
                return Err("firstweekdayofmonth() requires 3 arguments".to_string());
            }
            let (Some(m), Some(y)) = (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) else {
                return Ok(Cell::Missing);
            };
            let dow_str = string_arg(&values, 2)?.trim().to_ascii_lowercase();
            let target_dow = match dow_str.as_str() {
                "su" | "sun" | "sunday" => 0,
                "mo" | "mon" | "monday" => 1,
                "tu" | "tue" | "tuesday" => 2,
                "we" | "wed" | "wednesday" => 3,
                "th" | "thu" | "thursday" => 4,
                "fr" | "fri" | "friday" => 5,
                "sa" | "sat" | "saturday" => 6,
                _ => return Ok(Cell::Missing),
            };
            let Some(first) = stata_mdy(m.floor() as i32, 1, y.floor() as i32) else {
                return Ok(Cell::Missing);
            };
            // 01jan1960 (day 0) was Friday (dow 5)
            let first_dow = (first.floor() as i64 + 5).rem_euclid(7);
            let diff = (target_dow - first_dow).rem_euclid(7);
            Ok(Cell::Number(first + diff as f64))
        }
        "isleapsecond" => match numeric_arg(&values, 0)? {
            Some(tc) => {
                let mut is_ls = false;
                for (i, &ls_day) in UTC_LEAP_SECOND_DAYS.iter().enumerate() {
                    let start = (ls_day + 1.0) * 86_400_000.0 + (i as f64) * 1000.0;
                    let end = start + 1000.0;
                    if tc >= start && tc < end {
                        is_ls = true;
                        break;
                    }
                }
                Ok(Cell::Number(if is_ls { 1.0 } else { 0.0 }))
            }
            None => Ok(Cell::Missing),
        },
        "bofd" => {
            if values.len() < 2 {
                return Err("bofd() requires 2 arguments".to_string());
            }
            let cname = string_arg(&values, 0)?.trim().to_string();
            let Some(td) = numeric_arg(&values, 1)? else {
                return Ok(Cell::Missing);
            };
            let cal = load_stbcal_from_dir(&cname, env.cwd);
            Ok(cal
                .and_then(|c| c.bofd(td))
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "dofb" => {
            if values.len() < 2 {
                return Err("dofb() requires 2 arguments".to_string());
            }
            let Some(bd) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let cname = string_arg(&values, 1)?.trim().to_string();
            let cal = load_stbcal_from_dir(&cname, env.cwd);
            Ok(cal
                .and_then(|c| c.dofb(bd))
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "hours" => match numeric_arg(&values, 0)? {
            Some(ms) => Ok(Cell::Number(ms / 3_600_000.0)),
            None => Ok(Cell::Missing),
        },
        "minutes" => match numeric_arg(&values, 0)? {
            Some(ms) => Ok(Cell::Number(ms / 60_000.0)),
            None => Ok(Cell::Missing),
        },
        "seconds" => match numeric_arg(&values, 0)? {
            Some(ms) => Ok(Cell::Number(ms / 1_000.0)),
            None => Ok(Cell::Missing),
        },
        "msofhours" => match numeric_arg(&values, 0)? {
            Some(h) => Ok(Cell::Number(h * 3_600_000.0)),
            None => Ok(Cell::Missing),
        },
        "msofminutes" => match numeric_arg(&values, 0)? {
            Some(m) => Ok(Cell::Number(m * 60_000.0)),
            None => Ok(Cell::Missing),
        },
        "msofseconds" => match numeric_arg(&values, 0)? {
            Some(s) => Ok(Cell::Number(s * 1_000.0)),
            None => Ok(Cell::Missing),
        },
        "hh" => match numeric_arg(&values, 0)? {
            Some(tc) => {
                let day_ms = tc.rem_euclid(86_400_000.0);
                Ok(Cell::Number((day_ms / 3_600_000.0).floor()))
            }
            None => Ok(Cell::Missing),
        },
        "mm" => match numeric_arg(&values, 0)? {
            Some(tc) => {
                let hour_ms = tc.rem_euclid(3_600_000.0);
                Ok(Cell::Number((hour_ms / 60_000.0).floor()))
            }
            None => Ok(Cell::Missing),
        },
        "ss" => match numeric_arg(&values, 0)? {
            Some(tc) => {
                let min_ms = tc.rem_euclid(60_000.0);
                Ok(Cell::Number(min_ms / 1_000.0))
            }
            None => Ok(Cell::Missing),
        },
        "qofd" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let (y, m, _) = stata_days_to_ymd(d.floor() as i64);
                let q = (m - 1) / 3;
                Ok(Cell::Number(((y - 1960) * 4 + q) as f64))
            }
            None => Ok(Cell::Missing),
        },
        "dofq" => match numeric_arg(&values, 0)? {
            Some(q) => {
                let qi = q.floor() as i64;
                let y = 1960 + qi.div_euclid(4);
                let mo = qi.rem_euclid(4) * 3 + 1;
                Ok(stata_mdy(mo as i32, 1, y as i32)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "yofd" => match numeric_arg(&values, 0)? {
            Some(d) => Ok(Cell::Number(stata_days_to_ymd(d.floor() as i64).0 as f64)),
            None => Ok(Cell::Missing),
        },
        "tin" | "twithin" => {
            if values.len() != 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let tvar = env
                .time_var
                .ok_or_else(|| format!("{name}(): time variable not set (run tsset)"))?;
            let ds = env
                .dataset
                .ok_or_else(|| format!("{name}(): no dataset in memory"))?;
            let row = env
                .row
                .ok_or_else(|| format!("{name}(): requires observation context"))?;
            let col = ds.column_index(tvar)?;
            let z = &ds.rows[row][col];
            if z.is_missing() {
                return Ok(Cell::Number(0.0));
            }
            let a = &values[0];
            let b = &values[1];
            let is_strict = name == "twithin";
            let ok_a = if a.is_missing() {
                true
            } else if is_strict {
                compare_cells(z, a) == Ordering::Greater
            } else {
                compare_cells(z, a) != Ordering::Less
            };
            let ok_b = if b.is_missing() {
                true
            } else if is_strict {
                compare_cells(z, b) == Ordering::Less
            } else {
                compare_cells(z, b) != Ordering::Greater
            };
            Ok(Cell::Number(if ok_a && ok_b { 1.0 } else { 0.0 }))
        }
        "strlen" | "length" => {
            let s = string_arg(&values, 0)?;
            // Stata strlen() counts bytes (PUA U+E080..=U+E0FF sentinels represent 1 raw byte)
            let bytes: usize = s
                .chars()
                .map(|c| {
                    if (0xE080..=0xE0FF).contains(&(c as u32)) {
                        1
                    } else {
                        c.len_utf8()
                    }
                })
                .sum();
            Ok(Cell::Number(bytes as f64))
        }
        "ustrlen" => {
            let s = string_arg(&values, 0)?;
            // ustrlen() counts Unicode code points ("é" has length 1)
            Ok(Cell::Number(s.chars().count() as f64))
        }
        "udstrlen" => {
            let s = string_arg(&values, 0)?;
            let width: usize = s.chars().map(char_display_width).sum();
            Ok(Cell::Number(width as f64))
        }
        "ustrinvalidcnt" => {
            let s = string_arg(&values, 0)?;
            let count = s
                .chars()
                .filter(|&c| {
                    let cp = c as u32;
                    c == '\u{FFFD}' || (0xE080..=0xE0FF).contains(&cp)
                })
                .count();
            Ok(Cell::Number(count as f64))
        }
        "maxbyte" => Ok(Cell::Number(100.0)),
        "minbyte" => Ok(Cell::Number(-127.0)),
        "maxint" => Ok(Cell::Number(32740.0)),
        "minint" => Ok(Cell::Number(-32767.0)),
        "maxlong" => Ok(Cell::Number(2147483620.0)),
        "minlong" => Ok(Cell::Number(-2147483647.0)),
        "maxfloat" => Ok(Cell::Number(1.7014117331926443e38)),
        "minfloat" => Ok(Cell::Number(-1.7014117331926443e38)),
        "maxdouble" => Ok(Cell::Number(8.988465674311579e307)),
        "mindouble" => Ok(Cell::Number(-f64::MAX)),
        "float" => match numeric_arg(&values, 0)? {
            Some(v) => Ok(Cell::Number(f64::from(v as f32))),
            None => Ok(Cell::Missing),
        },
        "chi2" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(x)) if df > 0.0 => {
                if x <= 0.0 {
                    Ok(Cell::Number(0.0))
                } else {
                    Ok(Cell::Number(1.0 - crate::regression::chi2_sf(x, df)))
                }
            }
            _ => Ok(Cell::Missing),
        },
        "chi2tail" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(x)) if df > 0.0 => {
                Ok(Cell::Number(crate::regression::chi2_sf(x.max(0.0), df)))
            }
            _ => Ok(Cell::Missing),
        },
        "nchi2" | "nchi2tail" => match (
            numeric_arg(&values, 0)?,
            numeric_arg(&values, 1)?,
            numeric_arg(&values, 2)?,
        ) {
            (Some(df), Some(np), Some(x)) if df > 0.0 && np >= 0.0 => {
                let v = if lower == "nchi2" {
                    crate::regression::nchi2_cdf(df, np, x)
                } else {
                    crate::regression::nchi2_sf(df, np, x)
                };
                if v.is_finite() {
                    Ok(Cell::Number(v))
                } else {
                    Ok(Cell::Missing)
                }
            }
            _ => Ok(Cell::Missing),
        },
        "invnchi2" | "invnchi2tail" => match (
            numeric_arg(&values, 0)?,
            numeric_arg(&values, 1)?,
            numeric_arg(&values, 2)?,
        ) {
            (Some(df), Some(np), Some(p)) if df > 0.0 && np >= 0.0 && (0.0..=1.0).contains(&p) => {
                let target_p = if lower == "invnchi2tail" { 1.0 - p } else { p };
                let v = crate::regression::invnchi2(df, np, target_p);
                if v.is_finite() {
                    Ok(Cell::Number(v))
                } else {
                    Ok(Cell::Missing)
                }
            }
            _ => Ok(Cell::Missing),
        },
        "invchi2" | "invchi2tail" => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
            (Some(df), Some(p)) if df > 0.0 && (0.0..=1.0).contains(&p) => {
                let cdf_target = if lower == "invchi2tail" { 1.0 - p } else { p };
                if cdf_target <= 0.0 {
                    Ok(Cell::Number(0.0))
                } else if cdf_target >= 1.0 {
                    Ok(Cell::Missing)
                } else {
                    let a = 0.5 * df;
                    let mut lo = 0.0_f64;
                    let mut hi = (a + 10.0 * a.sqrt()).max(10.0);
                    while reg_lower_gamma(a, hi) < cdf_target && hi < 1e150 {
                        hi *= 2.0;
                    }
                    for _ in 0..100 {
                        let mid = 0.5 * (lo + hi);
                        if reg_lower_gamma(a, mid) < cdf_target {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    Ok(Cell::Number(lo + hi))
                }
            }
            _ => Ok(Cell::Missing),
        },
        "word" => {
            let s = string_arg(&values, 0)?;
            let words: Vec<&str> = s.split_whitespace().collect();
            let n = numeric_arg(&values, 1)?.map(|v| v as i64).unwrap_or(0);
            let idx = if n > 0 {
                Some((n - 1) as usize)
            } else if n < 0 {
                words.len().checked_sub((-n) as usize)
            } else {
                None
            };
            Ok(Cell::String(
                idx.and_then(|i| words.get(i).copied()).unwrap_or("").to_string(),
            ))
        }
        "wordcount" => {
            let s = string_arg(&values, 0)?;
            Ok(Cell::Number(s.split_whitespace().count() as f64))
        }
        "proper" | "strproper" | "ustrtitle" => {
            let s = string_arg(&values, 0)?;
            let mut out = String::with_capacity(s.len());
            let mut start_of_word = true;
            for ch in s.chars() {
                if ch.is_alphabetic() {
                    if start_of_word {
                        out.extend(ch.to_uppercase());
                    } else {
                        out.extend(ch.to_lowercase());
                    }
                    start_of_word = false;
                } else {
                    out.push(ch);
                    start_of_word = true;
                }
            }
            Ok(Cell::String(out))
        }
        "ustrnormalize" => {
            if values.len() != 2 {
                return Err("ustrnormalize() requires 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let form = string_arg(&values, 1)?.trim().to_ascii_lowercase();
            Ok(Cell::String(stata_ustrnormalize(s, &form)?))
        }
        "strlower" | "lower" | "ustrlower" => Ok(Cell::String(string_arg(&values, 0)?.to_lowercase())),
        "strupper" | "upper" | "ustrupper" => Ok(Cell::String(string_arg(&values, 0)?.to_uppercase())),
        "strreverse" | "reverse" | "ustrreverse" => {
            Ok(Cell::String(string_arg(&values, 0)?.chars().rev().collect()))
        }
        "strtrim" | "trim" | "ustrtrim" => Ok(Cell::String(string_arg(&values, 0)?.trim().to_string())),
        "strltrim" | "ltrim" | "ustrltrim" => Ok(Cell::String(string_arg(&values, 0)?.trim_start().to_string())),
        "strrtrim" | "rtrim" | "ustrrtrim" => Ok(Cell::String(string_arg(&values, 0)?.trim_end().to_string())),
        "stritrim" | "itrim" | "ustritrim" => {
            let s = string_arg(&values, 0)?;
            let collapsed = s.split_whitespace().collect::<Vec<_>>().join(" ");
            Ok(Cell::String(collapsed))
        }
        "strtoname" | "ustrtoname" => {
            let s = string_arg(&values, 0)?;
            let p = if values.len() > 1 {
                numeric_arg(&values, 1)?.unwrap_or(1.0)
            } else {
                1.0
            };
            let is_uni = name == "ustrtoname";
            let mut out = String::new();
            for ch in s.chars() {
                let ok = if is_uni {
                    ch.is_alphanumeric() || ch == '_'
                } else {
                    ch.is_ascii_alphanumeric() || ch == '_'
                };
                if ok {
                    out.push(ch);
                } else {
                    out.push('_');
                }
            }
            if p != 0.0 && out.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                out.insert(0, '_');
            }
            // Truncate to at most 32 bytes on a UTF-8 char boundary (Stata name limit).
            if out.len() > 32 {
                let mut end = 32;
                while end > 0 && !out.is_char_boundary(end) {
                    end -= 1;
                }
                out.truncate(end);
            }
            Ok(Cell::String(out))
        }
        "char" | "uchar" => {
            let Some(code_f) = numeric_arg(&values, 0)? else {
                return Ok(Cell::String(String::new()));
            };
            let code = code_f.trunc() as i64;
            if code <= 0 {
                return Ok(Cell::String(String::new()));
            }
            let ch = if name.eq_ignore_ascii_case("char") {
                if code <= 127 {
                    Some((code as u8) as char)
                } else if code <= 255 {
                    char::from_u32(0xE000 + code as u32)
                } else {
                    None
                }
            } else {
                u32::try_from(code).ok().and_then(char::from_u32)
            };
            Ok(Cell::String(ch.map(|c| c.to_string()).unwrap_or_default()))
        }
        "fileexists" => {
            let raw = string_arg(&values, 0)?;
            match resolve_expr_path(raw, env, false) {
                Ok(resolved) => Ok(Cell::Number(if resolved.is_file() { 1.0 } else { 0.0 })),
                Err(_) => Ok(Cell::Number(0.0)),
            }
        }
        "substr" => {
            // Stata substr() operates on raw bytes (with PUA U+E080..=U+E0FF sentinels for 0x80..=0xFF).
            let s = string_arg(&values, 0)?;
            let bytes = str_to_stata_bytes(s);
            let len = bytes.len() as i64;
            let Some(n1_f) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(String::new()));
            };
            let n1 = n1_f.trunc() as i64;
            let start = if n1 > 0 {
                (n1 - 1).clamp(0, len) as usize
            } else if n1 < 0 {
                (len + n1).clamp(0, len) as usize
            } else {
                0
            };
            let count = if values.len() > 2 {
                match numeric_arg(&values, 2)? {
                    Some(n2_f) => (n2_f.trunc().max(0.0)) as usize,
                    None => bytes.len().saturating_sub(start),
                }
            } else {
                bytes.len().saturating_sub(start)
            };
            let end = (start + count).min(bytes.len());
            Ok(Cell::String(stata_bytes_to_str(&bytes[start..end])))
        }
        "usubstr" => {
            let s = string_arg(&values, 0)?;
            let chars: Vec<char> = s.chars().collect();
            let len = chars.len() as i64;
            let Some(n1_f) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(String::new()));
            };
            let n1 = n1_f.trunc() as i64;
            let start = if n1 > 0 {
                (n1 - 1).clamp(0, len) as usize
            } else if n1 < 0 {
                (len + n1).clamp(0, len) as usize
            } else {
                0
            };
            let count = if values.len() > 2 {
                match numeric_arg(&values, 2)? {
                    Some(n2_f) => (n2_f.trunc().max(0.0)) as usize,
                    None => chars.len().saturating_sub(start),
                }
            } else {
                chars.len().saturating_sub(start)
            };
            let end = (start + count).min(chars.len());
            Ok(Cell::String(chars[start..end].iter().collect()))
        }
        "udsubstr" => {
            let s = string_arg(&values, 0)?;
            let chars: Vec<char> = s.chars().collect();
            let len = chars.len() as i64;
            let Some(n1_f) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(String::new()));
            };
            let n1 = n1_f.trunc() as i64;
            let start = if n1 > 0 {
                if n1 > len {
                    return Ok(Cell::String(String::new()));
                }
                (n1 - 1) as usize
            } else if n1 < 0 {
                if len + n1 < 0 {
                    return Ok(Cell::String(String::new()));
                }
                (len + n1) as usize
            } else {
                return Ok(Cell::String(String::new()));
            };
            let max_cols = if values.len() > 2 {
                match numeric_arg(&values, 2)? {
                    Some(n2_f) if n2_f >= 0.0 => Some(n2_f.trunc() as usize),
                    Some(_) => return Ok(Cell::String(String::new())),
                    None => None,
                }
            } else {
                None
            };
            let mut out = String::new();
            let mut cols = 0usize;
            for &ch in &chars[start..] {
                let w = char_display_width(ch);
                if let Some(lim) = max_cols {
                    if cols + w > lim {
                        break;
                    }
                }
                out.push(ch);
                cols += w;
            }
            Ok(Cell::String(out))
        }
        "_caller" => {
            if !args.is_empty() {
                return Err("_caller() takes 0 arguments".to_string());
            }
            Ok(Cell::Number(env.caller_version))
        }
        "match" | "strmatch" => {
            let s = string_arg(&values, 0)?;
            let pat = string_arg(&values, 1)?;
            Ok(Cell::Number(if stata_wildcard_match(s, pat) {
                1.0
            } else {
                0.0
            }))
        }
        "abbrev" => {
            let s = string_arg(&values, 0)?;
            let Some(n_val) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(s.to_string()));
            };
            let mut max_len = n_val.trunc() as isize;
            if s.contains('.') && max_len < 8 {
                max_len = 8;
            } else if max_len < 5 {
                max_len = 5;
            }
            let max_len = max_len as usize;
            let chars: Vec<char> = s.chars().collect();
            if chars.len() <= max_len {
                Ok(Cell::String(s.to_string()))
            } else {
                let mut res: String = chars[..max_len - 2].iter().collect();
                res.push('~');
                res.push(chars[chars.len() - 1]);
                Ok(Cell::String(res))
            }
        }
        "strpos" | "index" => {
            if values.len() != 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let haystack = str_to_stata_bytes(string_arg(&values, 0)?);
            let needle = str_to_stata_bytes(string_arg(&values, 1)?);
            let pos = if needle.is_empty() || needle.len() > haystack.len() {
                0
            } else {
                haystack
                    .windows(needle.len())
                    .position(|w| w == needle.as_slice())
                    .map(|idx| idx + 1)
                    .unwrap_or(0)
            };
            Ok(Cell::Number(pos as f64))
        }
        "strrpos" => {
            if values.len() != 2 {
                return Err("strrpos() requires 2 arguments".to_string());
            }
            let haystack = str_to_stata_bytes(string_arg(&values, 0)?);
            let needle = str_to_stata_bytes(string_arg(&values, 1)?);
            let pos = if needle.is_empty() || needle.len() > haystack.len() {
                0
            } else {
                haystack
                    .windows(needle.len())
                    .rposition(|w| w == needle.as_slice())
                    .map(|idx| idx + 1)
                    .unwrap_or(0)
            };
            Ok(Cell::Number(pos as f64))
        }
        "ustrrpos" => {
            if values.len() < 2 || values.len() > 3 {
                return Err("ustrrpos() requires 2 or 3 arguments".to_string());
            }
            let haystack = string_arg(&values, 0)?;
            let needle = string_arg(&values, 1)?;
            if needle.is_empty() {
                return Ok(Cell::Number(0.0));
            }
            let max_char: Option<usize> = if values.len() == 3 {
                match numeric_arg(&values, 2)? {
                    Some(v) if v >= 1.0 => Some(v.trunc() as usize),
                    Some(_) => None,
                    None => return Ok(Cell::Number(0.0)),
                }
            } else {
                None
            };
            let mut best = 0usize;
            for (byte_idx, _) in haystack.match_indices(needle) {
                let char_pos = haystack[..byte_idx].chars().count() + 1;
                if max_char.is_none_or(|lim| char_pos <= lim) {
                    best = char_pos;
                } else {
                    break;
                }
            }
            Ok(Cell::Number(best as f64))
        }
        "subinword" | "usubinword" => {
            if values.len() < 4 {
                return Err("subinword() requires 4 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let from = string_arg(&values, 1)?;
            let to = string_arg(&values, 2)?;
            if from.is_empty() {
                return Ok(Cell::String(s.to_string()));
            }
            let max_repl = numeric_arg(&values, 3)?.map(|n| n.trunc().max(0.0) as usize);
            let mut out = String::with_capacity(s.len());
            let mut replaced = 0usize;
            let bytes = s.as_bytes();
            let mut i = 0usize;
            while i < bytes.len() {
                if bytes[i].is_ascii_whitespace() {
                    let start = i;
                    while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                        i += 1;
                    }
                    out.push_str(&s[start..i]);
                } else {
                    let start = i;
                    while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                        i += 1;
                    }
                    let word = &s[start..i];
                    if word == from && max_repl.is_none_or(|m| replaced < m) {
                        out.push_str(to);
                        replaced += 1;
                    } else {
                        out.push_str(word);
                    }
                }
            }
            Ok(Cell::String(out))
        }
        "subinstr" | "usubinstr" => {
            if values.len() < 4 {
                return Err(format!("{name}() requires 4 arguments"));
            }
            let s = string_arg(&values, 0)?;
            let from = string_arg(&values, 1)?;
            let to = string_arg(&values, 2)?;
            let result = match numeric_arg(&values, 3)? {
                None => s.replace(from, to),
                Some(n) => {
                    let count = n.trunc().max(0.0) as usize;
                    s.replacen(from, to, count)
                }
            };
            Ok(Cell::String(result))
        }
        "real" => {
            let s = string_arg(&values, 0)?.trim();
            if s.is_empty() || s == "." {
                Ok(Cell::Missing)
            } else {
                Ok(s.parse::<f64>().map(Cell::Number).unwrap_or(Cell::Missing))
            }
        }
        "string" | "strofreal" => match values.first() {
            None => Err("string() requires at least 1 argument".to_string()),
            Some(Cell::Missing) => Ok(Cell::String(".".to_string())),
            Some(Cell::ExtendedMissing(m)) => Ok(Cell::String(m.to_string())),
            Some(Cell::Number(n)) => {
                if let Some(Cell::String(fmt)) = values.get(1) {
                    Ok(Cell::String(format_with_stata_fmt_in_dir(*n, fmt, Some(env.cwd))))
                } else if n.fract() == 0.0 {
                    Ok(Cell::String(format!("{n:.0}")))
                } else {
                    Ok(Cell::String(format!("{n}")))
                }
            }
            Some(Cell::String(s)) => Ok(Cell::String(s.clone())),
        },
        "regexm" | "ustrregexm" | "regexmatch" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let s = string_arg(&values, 0)?;
            let pat = string_arg(&values, 1)?;
            let noc = values.get(2).and_then(|c| c.as_number()).is_some_and(|n| n != 0.0);
            match regex_match_with_lookaround_named(s, pat, noc) {
                Ok(Some((captured, named))) => {
                    LAST_REGEX_CAPS.with(|c| *c.borrow_mut() = captured);
                    LAST_REGEX_NAMED_CAPS.with(|m| *m.borrow_mut() = named);
                    Ok(Cell::Number(1.0))
                }
                Ok(None) => {
                    LAST_REGEX_CAPS.with(|c| c.borrow_mut().clear());
                    LAST_REGEX_NAMED_CAPS.with(|m| m.borrow_mut().clear());
                    Ok(Cell::Number(0.0))
                }
                Err(e) => Err(format!("{name}(): invalid regular expression '{pat}': {e}")),
            }
        }
        "regexs" | "ustrregexs" | "regexcapture" => {
            let idx = numeric_arg(&values, 0)?.unwrap_or(0.0) as usize;
            let val = LAST_REGEX_CAPS.with(|c| c.borrow().get(idx).cloned().unwrap_or_default());
            Ok(Cell::String(val))
        }
        "regexcapturenamed" => {
            if values.len() != 1 {
                return Err("regexcapturenamed() requires 1 argument".to_string());
            }
            let grp = string_arg(&values, 0)?;
            let val = LAST_REGEX_NAMED_CAPS
                .with(|m| m.borrow().get(grp).cloned().unwrap_or_default());
            Ok(Cell::String(val))
        }
        "regexr" | "ustrregexrf" | "regexreplace" => {
            if values.len() < 3 {
                return Err(format!("{name}() requires 3 arguments"));
            }
            let s = string_arg(&values, 0)?;
            let pat = string_arg(&values, 1)?;
            let rep = string_arg(&values, 2)?;
            let noc = values.get(3).and_then(|c| c.as_number()).is_some_and(|n| n != 0.0);
            let out = regex_replace_with_lookaround(s, pat, rep, false, noc)
                .map_err(|e| format!("{name}(): invalid regular expression '{pat}': {e}"))?;
            Ok(Cell::String(out))
        }
        "ustrregexra" | "regexreplaceall" => {
            if values.len() < 3 {
                return Err(format!("{name}() requires 3 arguments"));
            }
            let s = string_arg(&values, 0)?;
            let pat = string_arg(&values, 1)?;
            let rep = string_arg(&values, 2)?;
            let noc = values.get(3).and_then(|c| c.as_number()).is_some_and(|n| n != 0.0);
            let out = regex_replace_with_lookaround(s, pat, rep, true, noc)
                .map_err(|e| format!("{name}(): invalid regular expression '{pat}': {e}"))?;
            Ok(Cell::String(out))
        }
        "replay" => Ok(Cell::Number(if env.replay { 1.0 } else { 0.0 })),
        "_by" => Ok(Cell::Number(if env.in_by { 1.0 } else { 0.0 })),
        "_bylastcall" | "_byindex" => Ok(Cell::Number(1.0)),
        "runiform" | "uniform" | "runiform_mt64" => {
            let u = next_uniform(env.rng_state);
            if values.is_empty() {
                Ok(Cell::Number(u))
            } else if values.len() == 2 {
                match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                    (Some(a), Some(b)) => Ok(Cell::Number(a + (b - a) * u)),
                    _ => Ok(Cell::Missing),
                }
            } else {
                Err("runiform() expects 0 or 2 arguments".to_string())
            }
        }
        "rlogistic" | "rlogistic_mt64" => {
            let u = next_uniform(env.rng_state).clamp(1e-300, 1.0 - 1e-16);
            let z = (u / (1.0 - u)).ln();
            match values.len() {
                0 => Ok(Cell::Number(z)),
                1 => match numeric_arg(&values, 0)? {
                    Some(s) if s > 0.0 => Ok(Cell::Number(s * z)),
                    _ => Ok(Cell::Missing),
                },
                2 => match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                    (Some(m), Some(s)) if s > 0.0 => Ok(Cell::Number(m + s * z)),
                    _ => Ok(Cell::Missing),
                },
                _ => Err("rlogistic() expects 0, 1, or 2 arguments".to_string()),
            }
        }
        "runiformint" => {
            if values.len() != 2 {
                return Err("runiformint() expects 2 arguments".to_string());
            }
            const MAX_INT53: f64 = 9_007_199_254_740_992.0;
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(b))
                    if (-MAX_INT53..=MAX_INT53).contains(&a)
                        && (-MAX_INT53..=MAX_INT53).contains(&b) =>
                {
                    let lo = a.floor() as i64;
                    let hi = b.floor() as i64;
                    if hi < lo {
                        Ok(Cell::Missing)
                    } else if let Some(cell) = env.rng_state {
                        Ok(cell
                            .borrow_mut()
                            .uniform_int(lo, hi)
                            .map(Cell::Number)
                            .unwrap_or(Cell::Missing))
                    } else {
                        let span = (hi as i128 - lo as i128 + 1) as f64;
                        let u = next_uniform(None);
                        let v = (lo as f64 + (u * span).floor()).min(hi as f64);
                        Ok(Cell::Number(v))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rgamma" => {
            if values.len() != 2 {
                return Err("rgamma() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(b)) if a > 0.0 && b > 0.0 => {
                    Ok(Cell::Number(sample_gamma(env.rng_state, a) * b))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rchi2" => {
            if values.len() != 1 {
                return Err("rchi2() expects 1 argument".to_string());
            }
            match numeric_arg(&values, 0)? {
                Some(df) if df > 0.0 => {
                    Ok(Cell::Number(sample_gamma(env.rng_state, 0.5 * df) * 2.0))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rbeta" => {
            if values.len() != 2 {
                return Err("rbeta() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(b)) if a > 0.0 && b > 0.0 => {
                    let g1 = sample_gamma(env.rng_state, a);
                    let g2 = sample_gamma(env.rng_state, b);
                    let s = g1 + g2;
                    if s > 0.0 {
                        Ok(Cell::Number(g1 / s))
                    } else {
                        Ok(Cell::Missing)
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rpoisson" => {
            if values.len() != 1 {
                return Err("rpoisson() expects 1 argument".to_string());
            }
            match numeric_arg(&values, 0)? {
                Some(m) if m > 0.0 && m.is_finite() => {
                    Ok(Cell::Number(sample_poisson(env.rng_state, m) as f64))
                }
                Some(0.0) => Ok(Cell::Number(0.0)),
                _ => Ok(Cell::Missing),
            }
        }
        "ibeta" => {
            if values.len() != 3 {
                return Err("ibeta() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(a), Some(b), Some(x)) if a > 0.0 && b > 0.0 => {
                    if x <= 0.0 {
                        Ok(Cell::Number(0.0))
                    } else if x >= 1.0 {
                        Ok(Cell::Number(1.0))
                    } else {
                        Ok(Cell::Number(crate::regression::reg_incomplete_beta(x, a, b)))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "binomial" => {
            if values.len() != 3 {
                return Err("binomial() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(n), Some(k), Some(p)) if n >= 0.0 && (0.0..=1.0).contains(&p) => {
                    let nf = n.floor();
                    let kf = k.floor();
                    if kf < 0.0 || (p == 1.0 && kf < nf) {
                        Ok(Cell::Number(0.0))
                    } else if kf >= nf || p == 0.0 {
                        Ok(Cell::Number(1.0))
                    } else {
                        Ok(Cell::Number(crate::regression::reg_incomplete_beta(
                            1.0 - p,
                            nf - kf,
                            kf + 1.0,
                        )))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "binomialtail" => {
            if values.len() != 3 {
                return Err("binomialtail() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(n), Some(k), Some(p)) if n >= 0.0 && (0.0..=1.0).contains(&p) => {
                    let nf = n.floor();
                    let kf = k.floor();
                    if kf <= 0.0 || (p == 1.0 && kf <= nf) {
                        Ok(Cell::Number(1.0))
                    } else if kf > nf || p == 0.0 {
                        Ok(Cell::Number(0.0))
                    } else {
                        Ok(Cell::Number(crate::regression::reg_incomplete_beta(
                            p,
                            kf,
                            nf - kf + 1.0,
                        )))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "binomialp" => {
            if values.len() != 3 {
                return Err("binomialp() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(n), Some(k), Some(p)) if n >= 0.0 && (0.0..=1.0).contains(&p) => {
                    let nf = n.floor();
                    let kf = k.floor();
                    if kf < 0.0 || kf > nf {
                        Ok(Cell::Number(0.0))
                    } else if p == 0.0 {
                        Ok(Cell::Number(if kf == 0.0 { 1.0 } else { 0.0 }))
                    } else if p == 1.0 {
                        Ok(Cell::Number(if kf == nf { 1.0 } else { 0.0 }))
                    } else {
                        let lg = crate::regression::ln_gamma;
                        let lp = lg(nf + 1.0) - lg(kf + 1.0) - lg(nf - kf + 1.0)
                            + kf * p.ln()
                            + (nf - kf) * (1.0 - p).ln();
                        Ok(Cell::Number(lp.exp()))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "invibeta" => {
            if values.len() != 3 {
                return Err("invibeta() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(a), Some(b), Some(p)) if a > 0.0 && b > 0.0 && (0.0..=1.0).contains(&p) => {
                    if p == 0.0 {
                        Ok(Cell::Number(0.0))
                    } else if p == 1.0 {
                        Ok(Cell::Number(1.0))
                    } else {
                        let mut lo = 0.0_f64;
                        let mut hi = 1.0_f64;
                        for _ in 0..80 {
                            let mid = 0.5 * (lo + hi);
                            if crate::regression::reg_incomplete_beta(mid, a, b) < p {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        Ok(Cell::Number(0.5 * (lo + hi)))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "gammap" => {
            if values.len() != 2 {
                return Err("gammap() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(x)) if a > 0.0 => {
                    if x <= 0.0 {
                        Ok(Cell::Number(0.0))
                    } else {
                        Ok(Cell::Number(reg_lower_gamma(a, x)))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "invgammap" => {
            if values.len() != 2 {
                return Err("invgammap() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(p)) if a > 0.0 && (0.0..=1.0).contains(&p) => {
                    if p == 0.0 {
                        Ok(Cell::Number(0.0))
                    } else if p == 1.0 {
                        Ok(Cell::Missing)
                    } else {
                        let mut lo = 0.0_f64;
                        let mut hi = (a + 10.0 * a.sqrt()).max(10.0);
                        while reg_lower_gamma(a, hi) < p && hi < 1e150 {
                            hi *= 2.0;
                        }
                        for _ in 0..100 {
                            let mid = 0.5 * (lo + hi);
                            if reg_lower_gamma(a, mid) < p {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        Ok(Cell::Number(0.5 * (lo + hi)))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rnormal" => {
            let u1 = next_uniform(env.rng_state).max(1e-15);
            let u2 = next_uniform(env.rng_state);
            let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
            let mean = if !values.is_empty() {
                match numeric_arg(&values, 0)? {
                    Some(m) => m,
                    None => return Ok(Cell::Missing),
                }
            } else {
                0.0
            };
            let sd = if values.len() > 1 {
                match numeric_arg(&values, 1)? {
                    Some(s) if s >= 0.0 => s,
                    _ => return Ok(Cell::Missing),
                }
            } else {
                1.0
            };
            Ok(Cell::Number(mean + sd * z))
        }
        "rbinomial" => {
            if values.len() != 2 {
                return Err("rbinomial() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(n_f), Some(p))
                    if n_f.is_finite()
                        && (1.0..=1e11).contains(&n_f)
                        && n_f.fract() == 0.0
                        && (0.0..=1.0).contains(&p) =>
                {
                    Ok(Cell::Number(sample_binomial(env.rng_state, n_f as u64, p) as f64))
                }
                _ => Ok(Cell::Missing),
            }
        }
        // --- Batch 2: Math & Numeric Precision ---
        "chop" => {
            if values.len() != 2 {
                return Err("chop() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(x), Some(eps)) => {
                    let r = x.round();
                    if eps > 0.0 && (x - r).abs() < eps {
                        Ok(Cell::Number(r))
                    } else {
                        Ok(Cell::Number(x))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "digamma" => match numeric_arg(&values, 0)? {
            Some(x) => {
                let v = stata_digamma(x);
                Ok(if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
            None => Ok(Cell::Missing),
        },
        "trigamma" => match numeric_arg(&values, 0)? {
            Some(x) => {
                let v = stata_trigamma(x);
                Ok(if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
            None => Ok(Cell::Missing),
        },
        "expm1" => match numeric_arg(&values, 0)? {
            Some(x) => {
                let v = x.exp_m1();
                Ok(if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
            None => Ok(Cell::Missing),
        },
        "ln1p" | "log1p" => match numeric_arg(&values, 0)? {
            Some(x) if x > -1.0 => {
                let v = x.ln_1p();
                Ok(if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
            _ => Ok(Cell::Missing),
        },
        "ln1m" | "log1m" => match numeric_arg(&values, 0)? {
            Some(x) if x < 1.0 => {
                let v = (-x).ln_1p();
                Ok(if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                })
            }
            _ => Ok(Cell::Missing),
        },
        "epsdouble" => Ok(Cell::Number(f64::EPSILON)),
        "epsfloat" => Ok(Cell::Number(f32::EPSILON as f64)),
        "smallestdouble" => Ok(Cell::Number(f64::MIN_POSITIVE)),

        // --- Batch 2: Programming, System & Sandbox-Safe File I/O ---
        "byteorder" => Ok(Cell::Number(if cfg!(target_endian = "little") {
            2.0
        } else {
            1.0
        })),
        "caller" => {
            if !args.is_empty() {
                return Err("caller() takes 0 arguments".to_string());
            }
            Ok(Cell::Number(env.caller_version))
        }
        "has_eprop" => {
            if values.len() != 1 {
                return Err("has_eprop() expects 1 argument".to_string());
            }
            let prop = string_arg(&values, 0)?.trim();
            let found = env
                .e_results
                .and_then(|m| m.get("properties"))
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.split_whitespace().any(|w| w == prop)),
                    _ => None,
                })
                .unwrap_or(false);
            Ok(Cell::Number(if found { 1.0 } else { 0.0 }))
        }
        "fileread" => {
            if values.len() != 1 {
                return Err("fileread() expects 1 argument".to_string());
            }
            let raw = string_arg(&values, 0)?;
            let path = match resolve_expr_path(raw, env, false) {
                Ok(p) => p,
                Err(rc) => return Ok(Cell::String(format!("{FILEREAD_ERR_PREFIX}{rc}"))),
            };
            match std::fs::read(&path) {
                Ok(bytes) => Ok(Cell::String(stata_bytes_to_str(&bytes))),
                Err(e) => {
                    let rc = match e.kind() {
                        std::io::ErrorKind::NotFound => 601,
                        std::io::ErrorKind::PermissionDenied => 603,
                        _ => 603,
                    };
                    Ok(Cell::String(format!("{FILEREAD_ERR_PREFIX}{rc}")))
                }
            }
        }
        "filereaderror" => {
            if values.len() != 1 {
                return Err("filereaderror() expects 1 argument".to_string());
            }
            let s = string_arg(&values, 0)?;
            if let Some(rest) = s.strip_prefix(FILEREAD_ERR_PREFIX) {
                if let Ok(rc) = rest.parse::<f64>() {
                    return Ok(Cell::Number(rc));
                }
            }
            Ok(Cell::Number(0.0))
        }
        "filewrite" => {
            if values.len() != 2 && values.len() != 3 {
                return Err("filewrite() expects 2 or 3 arguments".to_string());
            }
            let raw = string_arg(&values, 0)?;
            let content = string_arg(&values, 1)?;
            let mode = if values.len() == 3 {
                match numeric_arg(&values, 2)? {
                    Some(v) if v.is_finite() && v.fract() == 0.0 && (0.0..=2.0).contains(&v) => {
                        v as i32
                    }
                    _ => {
                        return Err(crate::errors::rc_err(
                            198,
                            "filewrite(): replace argument must be 0, 1, or 2",
                        ))
                    }
                }
            } else {
                0
            };
            let path = resolve_expr_path(raw, env, true)
                .map_err(|rc| crate::errors::rc_err(rc, "filewrite(): access denied"))?;
            let exists = std::fs::symlink_metadata(&path).is_ok();
            if exists && mode == 0 {
                return Err(crate::errors::rc_err(
                    602,
                    format!("file {raw} already exists"),
                ));
            }
            let raw_bytes = str_to_stata_bytes(content);
            if mode == 2 {
                use std::io::Write;
                let mut f = std::fs::OpenOptions::new()
                    .create(true)
                    .append(true)
                    .open(&path)
                    .map_err(|e| crate::errors::rc_err(603, format!("filewrite(): {e}")))?;
                f.write_all(&raw_bytes)
                    .map_err(|e| crate::errors::rc_err(603, format!("filewrite(): {e}")))?;
            } else {
                std::fs::write(&path, &raw_bytes)
                    .map_err(|e| crate::errors::rc_err(603, format!("filewrite(): {e}")))?;
            }
            Ok(Cell::Number(raw_bytes.len() as f64))
        }

        // --- Batch 2: Date & Time Functions ---
        "dmy" => {
            if values.len() != 3 {
                return Err("dmy() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(d), Some(m), Some(y)) => Ok(stata_mdy(m as i32, d as i32, y as i32)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing)),
                _ => Ok(Cell::Missing),
            }
        }
        "hms" | "chms" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(h), Some(m), Some(s))
                    if (0.0..24.0).contains(&h)
                        && (0.0..60.0).contains(&m)
                        && (0.0..60.0).contains(&s) =>
                {
                    Ok(Cell::Number((h * 3600.0 + m * 60.0 + s) * 1000.0))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "dhms" | "cdhms" => {
            if values.len() != 4 {
                return Err(format!("{name}() expects 4 arguments"));
            }
            let is_leap_tc = name == "Cdhms";
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
            ) {
                (Some(ed), Some(h), Some(m), Some(s)) => {
                    let ed_f = ed.floor();
                    if is_leap_tc && h == 23.0 && m == 59.0 && (60.0..61.0).contains(&s) {
                        if let Some((idx, _)) = UTC_LEAP_SECOND_DAYS
                            .iter()
                            .enumerate()
                            .find(|(_, &ld)| (ld - ed_f).abs() < 1e-9)
                        {
                            let tc = (ed_f + 1.0) * 86_400_000.0
                                + (idx as f64) * 1000.0
                                + (s - 60.0) * 1000.0;
                            return Ok(Cell::Number(tc));
                        }
                        return Ok(Cell::Missing);
                    }
                    let tc_unadj = ed_f * 86_400_000.0 + (h * 3600.0 + m * 60.0 + s) * 1000.0;
                    Ok(Cell::Number(if is_leap_tc {
                        tc_to_tc_leap_ms(tc_unadj)
                    } else {
                        tc_unadj
                    }))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "cmdyhms" => {
            if values.len() != 6 {
                return Err(format!("{name}() expects 6 arguments"));
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
                numeric_arg(&values, 4)?,
                numeric_arg(&values, 5)?,
            ) {
                (Some(m), Some(d), Some(y), Some(h), Some(min), Some(sec)) => {
                    let Some(ed_f) = stata_mdy(m as i32, d as i32, y as i32) else {
                        return Ok(Cell::Missing);
                    };
                    if h == 23.0 && min == 59.0 && (60.0..61.0).contains(&sec) {
                        if let Some((idx, _)) = UTC_LEAP_SECOND_DAYS
                            .iter()
                            .enumerate()
                            .find(|(_, &ld)| (ld - ed_f).abs() < 1e-9)
                        {
                            let tc = (ed_f + 1.0) * 86_400_000.0
                                + (idx as f64) * 1000.0
                                + (sec - 60.0) * 1000.0;
                            return Ok(Cell::Number(tc));
                        }
                        return Ok(Cell::Missing);
                    }
                    let tc_unadj = ed_f * 86_400_000.0 + (h * 3600.0 + min * 60.0 + sec) * 1000.0;
                    Ok(Cell::Number(tc_to_tc_leap_ms(tc_unadj)))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "hhc" => match numeric_arg(&values, 0)? {
            Some(etc) => Ok(Cell::Number(tc_leap_to_dhms(etc).1 as f64)),
            None => Ok(Cell::Missing),
        },
        "mmc" => match numeric_arg(&values, 0)? {
            Some(etc) => Ok(Cell::Number(tc_leap_to_dhms(etc).2 as f64)),
            None => Ok(Cell::Missing),
        },
        "ssc" => match numeric_arg(&values, 0)? {
            Some(etc) => Ok(Cell::Number(tc_leap_to_dhms(etc).3)),
            None => Ok(Cell::Missing),
        },
        "previousbirthday" => {
            if values.len() < 2 {
                return Err("previousbirthday() requires at least 2 arguments".to_string());
            }
            let (Some(dob), Some(ref_d)) = (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?)
            else {
                return Ok(Cell::Missing);
            };
            let use_28feb = values
                .get(2)
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .map(|s| s.to_ascii_lowercase().contains("28"))
                .unwrap_or(false);
            let (_, m, d) = stata_days_to_ymd(dob.floor() as i64);
            let (ref_y, _, _) = stata_days_to_ymd(ref_d.floor() as i64);
            let bday_in = |yi: i32| -> Option<f64> {
                let ly = (yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0);
                let (bm, bd) = if m == 2 && d == 29 && !ly {
                    if use_28feb { (2, 28) } else { (3, 1) }
                } else {
                    (m, d)
                };
                stata_mdy(bm, bd, yi)
            };
            let ref_floor = ref_d.floor();
            let cand1 = bday_in(ref_y);
            let ans = if let Some(c) = cand1 {
                if c < ref_floor {
                    Some(c)
                } else {
                    bday_in(ref_y - 1)
                }
            } else {
                bday_in(ref_y - 1)
            };
            Ok(ans.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "doy" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let ed = d.floor();
                let (y, _, _) = stata_days_to_ymd(ed as i64);
                Ok(stata_mdy(1, 1, y)
                    .map(|jan1| Cell::Number(ed - jan1 + 1.0))
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "week" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let ed = d.floor();
                let (y, _, _) = stata_days_to_ymd(ed as i64);
                Ok(stata_mdy(1, 1, y)
                    .map(|jan1| {
                        let doy = (ed - jan1) as i64 + 1;
                        Cell::Number(((doy - 1) / 7 + 1).min(52) as f64)
                    })
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "halfyear" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let (_, m, _) = stata_days_to_ymd(d.floor() as i64);
                Ok(Cell::Number(if m <= 6 { 1.0 } else { 2.0 }))
            }
            None => Ok(Cell::Missing),
        },
        "today" => {
            // Note: uses UTC SystemTime::now() for deterministic cross-platform behavior.
            let secs = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_secs())
                .unwrap_or(0);
            Ok(Cell::Number((secs / 86_400) as f64 + 3653.0))
        }
        "now" => {
            let ms = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_millis())
                .unwrap_or(0);
            Ok(Cell::Number(ms as f64 + 3653.0 * 86_400_000.0))
        }
        "dofh" => match numeric_arg(&values, 0)? {
            Some(eh) => {
                let hi = eh.floor() as i64;
                let y = 1960 + hi.div_euclid(2);
                let m = if hi.rem_euclid(2) == 0 { 1 } else { 7 };
                Ok(stata_mdy(m, 1, y as i32)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "dofw" => match numeric_arg(&values, 0)? {
            Some(ew) => {
                let wi = ew.floor() as i64;
                let y = 1960 + wi.div_euclid(52);
                let w = wi.rem_euclid(52);
                Ok(stata_mdy(1, 1, y as i32)
                    .map(|jan1| Cell::Number(jan1 + (w * 7) as f64))
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "dofy" => match numeric_arg(&values, 0)? {
            Some(ey) => Ok(stata_mdy(1, 1, ey.floor() as i32)
                .map(Cell::Number)
                .unwrap_or(Cell::Missing)),
            None => Ok(Cell::Missing),
        },
        "hofd" => match numeric_arg(&values, 0)? {
            Some(ed) => {
                let (y, m, _) = stata_days_to_ymd(ed.floor() as i64);
                Ok(Cell::Number(
                    ((y - 1960) * 2 + if m <= 6 { 0 } else { 1 }) as f64,
                ))
            }
            None => Ok(Cell::Missing),
        },
        "wofd" => match numeric_arg(&values, 0)? {
            Some(d) => {
                let ed = d.floor();
                let (y, _, _) = stata_days_to_ymd(ed as i64);
                Ok(stata_mdy(1, 1, y)
                    .map(|jan1| {
                        let doy = (ed - jan1) as i64 + 1;
                        let w = ((doy - 1) / 7).min(51);
                        Cell::Number(((y - 1960) * 52 + w as i32) as f64)
                    })
                    .unwrap_or(Cell::Missing))
            }
            None => Ok(Cell::Missing),
        },
        "yh" => {
            if values.len() != 2 {
                return Err("yh() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(y), Some(h)) => {
                    let hi = h.floor() as i64;
                    if (1..=2).contains(&hi) {
                        Ok(Cell::Number(((y.floor() as i64 - 1960) * 2 + (hi - 1)) as f64))
                    } else {
                        Ok(Cell::Missing)
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "yw" => {
            if values.len() != 2 {
                return Err("yw() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(y), Some(w)) => {
                    let wi = w.floor() as i64;
                    if (1..=52).contains(&wi) {
                        Ok(Cell::Number(((y.floor() as i64 - 1960) * 52 + (wi - 1)) as f64))
                    } else {
                        Ok(Cell::Missing)
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "h" | "th" => {
            let s = string_arg(&values, 0)?.trim().to_ascii_lowercase();
            if let Some((ys, hs)) = s.split_once('h') {
                if let (Ok(y), Ok(h)) = (ys.trim().parse::<i64>(), hs.trim().parse::<i64>()) {
                    if (1..=2).contains(&h) {
                        return Ok(Cell::Number(((y - 1960) * 2 + (h - 1)) as f64));
                    }
                }
            }
            Ok(Cell::Missing)
        }
        "w" | "tw" => {
            let s = string_arg(&values, 0)?.trim().to_ascii_lowercase();
            if let Some((ys, ws)) = s.split_once('w') {
                if let (Ok(y), Ok(w)) = (ys.trim().parse::<i64>(), ws.trim().parse::<i64>()) {
                    if (1..=52).contains(&w) {
                        return Ok(Cell::Number(((y - 1960) * 52 + (w - 1)) as f64));
                    }
                }
            }
            Ok(Cell::Missing)
        }
        "datediff" | "datediff_frac" => {
            if values.len() < 3 || values.len() > 4 {
                return Err(format!("{name}() expects 3 or 4 arguments"));
            }
            let frac = lower == "datediff_frac";
            let (Some(d1_raw), Some(d2_raw)) =
                (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?)
            else {
                return Ok(Cell::Missing);
            };
            let su = string_arg(&values, 2)?.trim().to_ascii_lowercase();
            let use_28feb = values
                .get(3)
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.to_ascii_lowercase().contains("28")),
                    _ => None,
                })
                .unwrap_or(false);
            let mut ed1 = d1_raw.floor();
            let mut ed2 = d2_raw.floor();
            let sign = if ed2 < ed1 {
                std::mem::swap(&mut ed1, &mut ed2);
                -1.0
            } else {
                1.0
            };
            let val = match su.as_str() {
                "d" | "day" | "days" => ed2 - ed1,
                "w" | "week" | "weeks" => {
                    let days = ed2 - ed1;
                    if frac { days / 7.0 } else { (days / 7.0).floor() }
                }
                "m" | "mon" | "month" | "months" => {
                    let (y1, m1, d1) = stata_days_to_ymd(ed1 as i64);
                    let (y2, m2, _) = stata_days_to_ymd(ed2 as i64);
                    let mut m = (y2 - y1) * 12 + (m2 - m1);
                    if let Some(a) = add_months_ed_helper(y1, m1, d1, m, use_28feb) {
                        if ed2 < a {
                            m -= 1;
                        }
                    }
                    if !frac {
                        m as f64
                    } else {
                        let (Some(anchor), Some(next_anchor)) = (
                            add_months_ed_helper(y1, m1, d1, m, use_28feb),
                            add_months_ed_helper(y1, m1, d1, m + 1, use_28feb),
                        ) else {
                            return Ok(Cell::Missing);
                        };
                        let span = next_anchor - anchor;
                        m as f64 + if span > 0.0 { (ed2 - anchor) / span } else { 0.0 }
                    }
                }
                "y" | "yr" | "year" | "years" => {
                    let (y1, m1, d1) = stata_days_to_ymd(ed1 as i64);
                    let (y2, _, _) = stata_days_to_ymd(ed2 as i64);
                    let mut y = y2 - y1;
                    if let Some(a) = add_months_ed_helper(y1, m1, d1, y * 12, use_28feb) {
                        if ed2 < a {
                            y -= 1;
                        }
                    }
                    if !frac {
                        y as f64
                    } else {
                        let (Some(anchor), Some(next_anchor)) = (
                            add_months_ed_helper(y1, m1, d1, y * 12, use_28feb),
                            add_months_ed_helper(y1, m1, d1, (y + 1) * 12, use_28feb),
                        ) else {
                            return Ok(Cell::Missing);
                        };
                        let span = next_anchor - anchor;
                        y as f64 + if span > 0.0 { (ed2 - anchor) / span } else { 0.0 }
                    }
                }
                _ => return Ok(Cell::Missing),
            };
            Ok(Cell::Number(sign * val))
        }
        "clockdiff" | "clockdiff_frac" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let frac = lower == "clockdiff_frac";
            let is_leap_tc = name == "Clockdiff" || name == "Clockdiff_frac";
            let (Some(mut t1), Some(mut t2)) =
                (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?)
            else {
                return Ok(Cell::Missing);
            };
            let su = string_arg(&values, 2)?.trim().to_ascii_lowercase();
            let Some(unit_ms) = clock_unit_ms(&su) else {
                return Ok(Cell::Missing);
            };
            let sign = if t2 < t1 {
                std::mem::swap(&mut t1, &mut t2);
                -1.0
            } else {
                1.0
            };
            let val = if !is_leap_tc || unit_ms <= 1000.0 {
                let raw = (t2 - t1) / unit_ms;
                if frac { raw } else { raw.floor() }
            } else {
                // For %tC minute/hour/day differences, step calendar-aligned anchors in unadjusted %tc time
                // and map each anchor to %tC via tc_to_tc_leap_ms so leap-second minutes have 61 seconds.
                let (ed1, h1, m1, s1) = tc_leap_to_dhms(t1);
                let base_tc = if h1 == 23 && m1 == 59 && s1 >= 60.0 {
                    // Leap second 23:59:60.xxx anchors at 23:59:59.xxx + step
                    ed1 * 86_400_000.0 + (23.0 * 3600.0 + 59.0 * 60.0 + s1.min(59.999)) * 1000.0
                } else {
                    ed1 * 86_400_000.0 + (h1 as f64 * 3600.0 + m1 as f64 * 60.0 + s1) * 1000.0
                };
                let anchor = |k: i64| tc_to_tc_leap_ms(base_tc + (k as f64) * unit_ms);
                let mut k = ((t2 - t1) / unit_ms).floor() as i64 - 1;
                if k < 0 {
                    k = 0;
                }
                while anchor(k + 1) <= t2 {
                    k += 1;
                }
                while k > 0 && anchor(k) > t2 {
                    k -= 1;
                }
                if !frac {
                    k as f64
                } else {
                    let a0 = anchor(k);
                    let a1 = anchor(k + 1);
                    let span = a1 - a0;
                    k as f64 + if span > 0.0 { (t2 - a0) / span } else { 0.0 }
                }
            };
            Ok(Cell::Number(sign * val))
        }
        "datepart" => {
            if values.len() != 2 {
                return Err("datepart() expects 2 arguments".to_string());
            }
            let Some(d) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let ed = d.floor();
            let (y, m, day) = stata_days_to_ymd(ed as i64);
            let su = string_arg(&values, 1)?.trim().to_ascii_lowercase();
            let out = match su.as_str() {
                "y" | "year" | "years" => y as f64,
                "m" | "mon" | "month" | "months" => m as f64,
                "d" | "day" | "days" => day as f64,
                "doy" => match stata_mdy(1, 1, y) {
                    Some(jan1) => ed - jan1 + 1.0,
                    None => return Ok(Cell::Missing),
                },
                "dow" => (ed as i64 + 5).rem_euclid(7) as f64,
                "q" | "quarter" | "quarters" => (((m - 1) / 3) + 1) as f64,
                "h" | "halfyear" | "halfyears" => if m <= 6 { 1.0 } else { 2.0 },
                "w" | "week" | "weeks" => match stata_mdy(1, 1, y) {
                    Some(jan1) => {
                        let doy = (ed - jan1) as i64 + 1;
                        ((doy - 1) / 7 + 1).min(52) as f64
                    }
                    None => return Ok(Cell::Missing),
                },
                _ => return Ok(Cell::Missing),
            };
            Ok(Cell::Number(out))
        }
        "clockpart" => {
            if values.len() != 2 {
                return Err(format!("{name}() expects 2 arguments"));
            }
            let Some(t) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let is_leap_tc = name == "Clockpart";
            let (ed, h, min, sec) = if is_leap_tc {
                tc_leap_to_dhms(t)
            } else {
                let ed = (t / 86_400_000.0).floor();
                let rem = t - ed * 86_400_000.0;
                let h = (rem / 3_600_000.0).floor() as i64;
                let min = ((rem - h as f64 * 3_600_000.0) / 60_000.0).floor() as i64;
                let sec = (rem - h as f64 * 3_600_000.0 - min as f64 * 60_000.0) / 1000.0;
                (ed, h, min, sec)
            };
            let (y, m, day) = stata_days_to_ymd(ed as i64);
            let su = string_arg(&values, 1)?.trim().to_ascii_lowercase();
            let out = match su.as_str() {
                "y" | "year" | "years" => y as f64,
                "m" | "mon" | "month" | "months" => m as f64,
                "d" | "day" | "days" => day as f64,
                "h" | "hr" | "hour" | "hours" => h as f64,
                "min" | "minute" | "minutes" => min as f64,
                "s" | "sec" | "second" | "seconds" => sec.floor(),
                "ms" | "millisecond" | "milliseconds" => ((sec - sec.floor()) * 1000.0).round(),
                _ => return Ok(Cell::Missing),
            };
            Ok(Cell::Number(out))
        }
        "firstdowofmonth" => {
            if values.len() < 3 {
                return Err("firstdowofmonth() requires 3 arguments".to_string());
            }
            let (Some(m), Some(y)) = (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) else {
                return Ok(Cell::Missing);
            };
            let Some(target_dow) = parse_weekday_cell(&values[2]) else {
                return Ok(Cell::Missing);
            };
            let Some(first) = stata_mdy(m.floor() as i32, 1, y.floor() as i32) else {
                return Ok(Cell::Missing);
            };
            let first_dow = (first.floor() as i64 + 5).rem_euclid(7);
            let diff = (target_dow - first_dow).rem_euclid(7);
            Ok(Cell::Number(first + diff as f64))
        }
        "lastweekdayofmonth" | "lastdowofmonth" => {
            if values.len() < 3 {
                return Err(format!("{name}() requires 3 arguments"));
            }
            let (Some(m), Some(y)) = (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) else {
                return Ok(Cell::Missing);
            };
            let Some(target_dow) = parse_weekday_cell(&values[2]) else {
                return Ok(Cell::Missing);
            };
            let yi = y.floor() as i32;
            let mi = m.floor() as i32;
            let ly = (yi % 4 == 0 && yi % 100 != 0) || (yi % 400 == 0);
            let dim = match mi {
                1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
                4 | 6 | 9 | 11 => 30,
                2 => if ly { 29 } else { 28 },
                _ => return Ok(Cell::Missing),
            };
            let Some(last) = stata_mdy(mi, dim, yi) else {
                return Ok(Cell::Missing);
            };
            let last_dow = (last.floor() as i64 + 5).rem_euclid(7);
            let diff = (last_dow - target_dow).rem_euclid(7);
            Ok(Cell::Number(last - diff as f64))
        }
        "dayssinceweekday" | "dayssincedow" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let Some(ed) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let Some(target) = parse_weekday_cell(&values[1]) else {
                return Ok(Cell::Missing);
            };
            let ed_dow = (ed.floor() as i64 + 5).rem_euclid(7);
            Ok(Cell::Number((ed_dow - target).rem_euclid(7) as f64))
        }
        "daysuntilweekday" | "daysuntildow" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let Some(ed) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let Some(target) = parse_weekday_cell(&values[1]) else {
                return Ok(Cell::Missing);
            };
            let ed_dow = (ed.floor() as i64 + 5).rem_euclid(7);
            Ok(Cell::Number((target - ed_dow).rem_euclid(7) as f64))
        }
        "nextweekday" | "nextdow" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let Some(ed) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let Some(target) = parse_weekday_cell(&values[1]) else {
                return Ok(Cell::Missing);
            };
            let ed_f = ed.floor();
            let ed_dow = (ed_f as i64 + 5).rem_euclid(7);
            let step = (target - ed_dow - 1).rem_euclid(7) + 1;
            Ok(Cell::Number(ed_f + step as f64))
        }
        "previousweekday" | "previousdow" => {
            if values.len() < 2 {
                return Err(format!("{name}() requires 2 arguments"));
            }
            let Some(ed) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let Some(target) = parse_weekday_cell(&values[1]) else {
                return Ok(Cell::Missing);
            };
            let ed_f = ed.floor();
            let ed_dow = (ed_f as i64 + 5).rem_euclid(7);
            let step = (ed_dow - target - 1).rem_euclid(7) + 1;
            Ok(Cell::Number(ed_f - step as f64))
        }
        // --- Batch 3: String, Unicode & Locale Functions ---
        "strcat" | "strdup" => Err(crate::errors::rc_err(
            133,
            format!("unknown function {name}()"),
        )),
        "indexnot" => {
            if values.len() != 2 {
                return Err("indexnot() requires 2 arguments".to_string());
            }
            let s1 = string_arg(&values, 0)?;
            let s2 = string_arg(&values, 1)?;
            let pos = s1
                .chars()
                .enumerate()
                .find(|(_, c)| !s2.contains(*c))
                .map(|(i, _)| i + 1)
                .unwrap_or(0);
            Ok(Cell::Number(pos as f64))
        }
        "soundex" | "soundex_nara" => {
            if values.len() != 1 {
                return Err(format!("{name}() requires 1 argument"));
            }
            let s = string_arg(&values, 0)?;
            Ok(Cell::String(stata_soundex(s, lower == "soundex_nara")))
        }
        "tobytes" => {
            if values.is_empty() || values.len() > 2 {
                return Err("tobytes() requires 1 or 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let hex = values
                .get(1)
                .and_then(|c| c.as_number())
                .is_some_and(|v| v != 0.0);
            let bytes = str_to_stata_bytes(s);
            let mut out = String::with_capacity(bytes.len() * 4);
            for b in bytes {
                if hex {
                    out.push_str(&format!("\\x{b:02x}"));
                } else {
                    out.push_str(&format!("\\d{b:03}"));
                }
            }
            Ok(Cell::String(out))
        }
        "uisdigit" => {
            if values.len() != 1 {
                return Err("uisdigit() requires 1 argument".to_string());
            }
            let s = string_arg(&values, 0)?;
            let ok = s.chars().next().is_some_and(is_unicode_decimal_digit);
            Ok(Cell::Number(if ok { 1.0 } else { 0.0 }))
        }
        "uisletter" => {
            if values.len() != 1 {
                return Err("uisletter() requires 1 argument".to_string());
            }
            let s = string_arg(&values, 0)?;
            let ok = s.chars().next().is_some_and(|c| c.is_alphabetic());
            Ok(Cell::Number(if ok { 1.0 } else { 0.0 }))
        }
        "ustrleft" => {
            if values.len() != 2 {
                return Err("ustrleft() requires 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let Some(n_f) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(String::new()));
            };
            let n = n_f.trunc() as i64;
            if n <= 0 {
                return Ok(Cell::String(String::new()));
            }
            Ok(Cell::String(s.chars().take(n as usize).collect()))
        }
        "ustrright" => {
            if values.len() != 2 {
                return Err("ustrright() requires 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let Some(n_f) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(String::new()));
            };
            let n = n_f.trunc() as i64;
            if n <= 0 {
                return Ok(Cell::String(String::new()));
            }
            let chars: Vec<char> = s.chars().collect();
            let start = chars.len().saturating_sub(n as usize);
            Ok(Cell::String(chars[start..].iter().collect()))
        }
        "ustrpos" => {
            if values.len() < 2 || values.len() > 3 {
                return Err("ustrpos() requires 2 or 3 arguments".to_string());
            }
            let hay = string_arg(&values, 0)?;
            let needle = string_arg(&values, 1)?;
            if needle.is_empty() {
                return Ok(Cell::Number(0.0));
            }
            let start_char = if values.len() == 3 {
                match numeric_arg(&values, 2)? {
                    Some(v) if v >= 1.0 => (v.trunc() as usize) - 1,
                    Some(_) => 0,
                    None => return Ok(Cell::Number(0.0)),
                }
            } else {
                0
            };
            let byte_off = hay
                .char_indices()
                .nth(start_char)
                .map(|(i, _)| i);
            let pos = match byte_off {
                Some(off) => hay[off..]
                    .find(needle)
                    .map(|rel| hay[..off + rel].chars().count() + 1)
                    .unwrap_or(0),
                None => 0,
            };
            Ok(Cell::Number(pos as f64))
        }
        "ustrfix" => {
            if values.is_empty() || values.len() > 2 {
                return Err("ustrfix() requires 1 or 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let rep = if values.len() == 2 {
                string_arg(&values, 1)?
            } else {
                "\u{FFFD}"
            };
            let mut out = String::with_capacity(s.len());
            for c in s.chars() {
                let cp = c as u32;
                if c == '\u{FFFD}' || (0xE080..=0xE0FF).contains(&cp) {
                    out.push_str(rep);
                } else {
                    out.push(c);
                }
            }
            Ok(Cell::String(out))
        }
        "ustrfrom" => {
            if values.len() != 3 {
                return Err("ustrfrom() requires 3 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let enc = string_arg(&values, 1)?.trim().to_ascii_lowercase();
            let mode = numeric_arg(&values, 2)?.map(|v| v.trunc() as i32).unwrap_or(1);
            let bytes = str_to_stata_bytes(s);
            let out = match enc.as_str() {
                "latin1" | "iso-8859-1" | "iso8859-1" | "iso88591" => {
                    bytes.into_iter().map(char::from).collect()
                }
                "windows-1252" | "cp1252" => {
                    bytes.into_iter().map(decode_cp1252).collect()
                }
                "ascii" | "us-ascii" => {
                    let mut buf = String::with_capacity(bytes.len());
                    for b in bytes {
                        if b < 128 {
                            buf.push(b as char);
                        } else {
                            match mode {
                                2 => {}
                                3 => break,
                                4 => buf.push_str(&format!("\\x{b:02x}")),
                                _ => buf.push('\u{FFFD}'),
                            }
                        }
                    }
                    buf
                }
                _ => decode_utf8_with_mode(&bytes, mode),
            };
            Ok(Cell::String(out))
        }
        "ustrto" => {
            if values.len() != 3 {
                return Err("ustrto() requires 3 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let enc = string_arg(&values, 1)?.trim().to_ascii_lowercase();
            let mode = numeric_arg(&values, 2)?.map(|v| v.trunc() as i32).unwrap_or(1);
            let mut out = String::with_capacity(s.len());
            match enc.as_str() {
                "ascii" | "us-ascii" => {
                    for c in s.chars() {
                        let cp = c as u32;
                        if cp <= 0x7F {
                            out.push(c);
                        } else {
                            match mode {
                                2 => {}
                                3 => break,
                                4 => {
                                    if cp <= 0xFFFF {
                                        out.push_str(&format!("\\u{cp:04x}"));
                                    } else {
                                        out.push_str(&format!("\\U{cp:08x}"));
                                    }
                                }
                                _ => out.push('?'),
                            }
                        }
                    }
                }
                "latin1" | "iso-8859-1" | "iso8859-1" | "iso88591" => {
                    for c in s.chars() {
                        let cp = c as u32;
                        if cp <= 0x7F {
                            out.push(c);
                        } else if cp <= 0xFF {
                            if let Some(pua) = char::from_u32(0xE000 + cp) {
                                out.push(pua);
                            }
                        } else {
                            match mode {
                                2 => {}
                                3 => break,
                                4 => {
                                    if cp <= 0xFFFF {
                                        out.push_str(&format!("\\u{cp:04x}"));
                                    } else {
                                        out.push_str(&format!("\\U{cp:08x}"));
                                    }
                                }
                                _ => out.push('?'),
                            }
                        }
                    }
                }
                _ => {
                    for c in s.chars() {
                        let cp = c as u32;
                        if c == '\u{FFFD}' || (0xE080..=0xE0FF).contains(&cp) {
                            match mode {
                                2 => {}
                                3 => break,
                                _ => out.push('\u{FFFD}'),
                            }
                        } else {
                            out.push(c);
                        }
                    }
                }
            }
            Ok(Cell::String(out))
        }
        "ustrtohex" => {
            if values.is_empty() || values.len() > 2 {
                return Err("ustrtohex() requires 1 or 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let skip = values
                .get(1)
                .and_then(|c| c.as_number())
                .map(|v| (v.trunc().max(1.0) as usize).saturating_sub(1))
                .unwrap_or(0);
            let mut out = String::new();
            for c in s.chars().skip(skip) {
                let cp = c as u32;
                if cp <= 0xFFFF {
                    out.push_str(&format!("\\u{cp:04x}"));
                } else {
                    out.push_str(&format!("\\U{cp:08x}"));
                }
            }
            Ok(Cell::String(out))
        }
        "ustrunescape" => {
            if values.len() != 1 {
                return Err("ustrunescape() requires 1 argument".to_string());
            }
            let s = string_arg(&values, 0)?;
            Ok(Cell::String(stata_ustrunescape(s)))
        }
        "ustrword" => {
            if values.len() < 2 || values.len() > 3 {
                return Err("ustrword() requires 2 or 3 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let Some(n_f) = numeric_arg(&values, 1)? else {
                return Ok(Cell::String(String::new()));
            };
            let loc = values.get(2).and_then(|c| match c {
                Cell::String(t) => Some(t.as_str()),
                _ => None,
            }).unwrap_or("");
            let words = unicode_words(s, loc);
            let n = n_f.trunc() as isize;
            let idx = if n > 0 {
                let i = (n - 1) as usize;
                (i < words.len()).then_some(i)
            } else if n < 0 {
                words.len().checked_sub((-n) as usize)
            } else {
                None
            };
            Ok(Cell::String(
                idx.and_then(|i| words.get(i).cloned()).unwrap_or_default(),
            ))
        }
        "ustrwordcount" => {
            if values.is_empty() || values.len() > 2 {
                return Err("ustrwordcount() requires 1 or 2 arguments".to_string());
            }
            let s = string_arg(&values, 0)?;
            let loc = values.get(1).and_then(|c| match c {
                Cell::String(t) => Some(t.as_str()),
                _ => None,
            }).unwrap_or("");
            Ok(Cell::Number(unicode_words(s, loc).len() as f64))
        }
        "ustrsortkey" | "ustrsortkeyex" => {
            if values.is_empty() {
                return Err(format!("{name}() requires at least 1 argument"));
            }
            let s = string_arg(&values, 0)?;
            if s.is_empty() {
                return Ok(Cell::String(String::new()));
            }
            let st_raw = if lower == "ustrsortkeyex" {
                numeric_arg(&values, 2).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1)
            } else {
                -1
            };
            let st = if st_raw <= 0 { 3 } else { st_raw };
            let alt = if lower == "ustrsortkeyex" {
                numeric_arg(&values, 7).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1)
            } else {
                -1
            };
            let fr = if lower == "ustrsortkeyex" {
                numeric_arg(&values, 8).ok().flatten().map(|v| v.trunc() as i32).unwrap_or(-1)
            } else {
                -1
            };
            let nfd = stata_ustrnormalize(s, "nfd").unwrap_or_else(|_| s.to_string());
            let base: String = if alt == 1 {
                nfd.chars()
                    .filter(|c| !c.is_whitespace() && !c.is_ascii_punctuation())
                    .collect()
            } else {
                nfd
            };
            let primary: String = base
                .chars()
                .filter(|&c| !is_combining_mark(c))
                .flat_map(|c| c.to_lowercase())
                .collect();
            let mut key = primary;
            if st >= 2 {
                key.push('\x01');
                let sec: String = base.chars().flat_map(|c| c.to_lowercase()).collect();
                if fr == 1 {
                    key.extend(sec.chars().rev());
                } else {
                    key.push_str(&sec);
                }
            }
            if st >= 3 {
                key.push('\x01');
                key.push_str(&base);
            }
            Ok(Cell::String(key))
        }
        "collatorlocale" => {
            if values.len() != 2 {
                return Err("collatorlocale() requires 2 arguments".to_string());
            }
            let loc = string_arg(&values, 0)?;
            let ty = numeric_arg(&values, 1)?.map(|v| v.trunc() as i32).unwrap_or(0);
            Ok(Cell::String(stata_collator_locale(loc, ty)))
        }
        "collatorversion" => {
            if values.len() != 1 {
                return Err("collatorversion() requires 1 argument".to_string());
            }
            let _loc = string_arg(&values, 0)?;
            Ok(Cell::String("153.112.0.0".to_string()))
        }
        "wordbreaklocale" => {
            if values.len() != 2 {
                return Err("wordbreaklocale() requires 2 arguments".to_string());
            }
            let loc = string_arg(&values, 0)?;
            let ty = numeric_arg(&values, 1)?.map(|v| v.trunc() as i32).unwrap_or(0);
            Ok(Cell::String(stata_wordbreak_locale(loc, ty)))
        }
        // --- Batch 4: Statistical Distributions, Densities, Tails, Inverses & RNG ---
        "lnnormal" => {
            if values.len() != 1 {
                return Err("lnnormal() expects 1 argument".to_string());
            }
            Ok(numeric_arg(&values, 0)?
                .and_then(crate::distributions::lnnormal)
                .map(Cell::Number)
                .unwrap_or(Cell::Missing))
        }
        "lnnormalden" => {
            if values.is_empty() || values.len() > 3 {
                return Err("lnnormalden() expects 1, 2, or 3 arguments".to_string());
            }
            let x = numeric_arg(&values, 0)?;
            let (m, s) = match values.len() {
                1 => (Some(0.0), Some(1.0)),
                2 => (Some(0.0), numeric_arg(&values, 1)?),
                _ => (numeric_arg(&values, 1)?, numeric_arg(&values, 2)?),
            };
            Ok(match (x, m, s) {
                (Some(x), Some(m), Some(s)) => crate::distributions::lnnormalden(x, m, s)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing),
                _ => Cell::Missing,
            })
        }
        "cauchyden" | "lncauchyden" | "cauchy" | "cauchytail" | "invcauchy" | "invcauchytail" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(a), Some(b), Some(x)) => match lower.as_str() {
                    "cauchyden" => crate::distributions::cauchyden(a, b, x),
                    "lncauchyden" => crate::distributions::lncauchyden(a, b, x),
                    "cauchy" => crate::distributions::cauchy(a, b, x),
                    "cauchytail" => crate::distributions::cauchytail(a, b, x),
                    "invcauchy" => crate::distributions::invcauchy(a, b, x),
                    _ => crate::distributions::invcauchytail(a, b, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "exponentialden" | "exponential" | "exponentialtail" | "invexponential" | "invexponentialtail" => {
            if values.len() != 2 {
                return Err(format!("{name}() expects 2 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(b), Some(x)) => match lower.as_str() {
                    "exponentialden" => crate::distributions::exponentialden(b, x),
                    "exponential" => crate::distributions::exponential(b, x),
                    "exponentialtail" => crate::distributions::exponentialtail(b, x),
                    "invexponential" => crate::distributions::invexponential(b, x),
                    _ => crate::distributions::invexponentialtail(b, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "laplaceden" | "lnlaplaceden" | "laplace" | "laplacetail" | "invlaplace" | "invlaplacetail" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(m), Some(b), Some(x)) => match lower.as_str() {
                    "laplaceden" => crate::distributions::laplaceden(m, b, x),
                    "lnlaplaceden" => crate::distributions::lnlaplaceden(m, b, x),
                    "laplace" => crate::distributions::laplace(m, b, x),
                    "laplacetail" => crate::distributions::laplacetail(m, b, x),
                    "invlaplace" => crate::distributions::invlaplace(m, b, x),
                    _ => crate::distributions::invlaplacetail(m, b, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "logisticden" | "logistic" | "logistictail" | "invlogistic" | "invlogistictail" => {
            if values.is_empty() || values.len() > 3 {
                return Err(format!("{name}() expects 1, 2, or 3 arguments"));
            }
            let (m, s, x) = match values.len() {
                1 => (Some(0.0), Some(1.0), numeric_arg(&values, 0)?),
                2 => (Some(0.0), numeric_arg(&values, 0)?, numeric_arg(&values, 1)?),
                _ => (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?),
            };
            let out = match (m, s, x) {
                (Some(m), Some(s), Some(x)) => match lower.as_str() {
                    "logisticden" => crate::distributions::logisticden(m, s, x),
                    "logistic" => crate::distributions::logistic(m, s, x),
                    "logistictail" => crate::distributions::logistictail(m, s, x),
                    "invlogistic" => crate::distributions::invlogistic(m, s, x),
                    _ => crate::distributions::invlogistictail(m, s, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "weibullden" | "weibull" | "weibulltail" | "invweibull" | "invweibulltail"
        | "weibullphden" | "weibullph" | "weibullphtail" | "invweibullph" | "invweibullphtail" => {
            if values.len() != 3 && values.len() != 4 {
                return Err(format!("{name}() expects 3 or 4 arguments"));
            }
            let (a, b, g, x) = if values.len() == 3 {
                (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, Some(0.0), numeric_arg(&values, 2)?)
            } else {
                (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?, numeric_arg(&values, 3)?)
            };
            let out = match (a, b, g, x) {
                (Some(a), Some(b), Some(g), Some(x)) => match lower.as_str() {
                    "weibullden" => crate::distributions::weibullden(a, b, g, x),
                    "weibull" => crate::distributions::weibull(a, b, g, x),
                    "weibulltail" => crate::distributions::weibulltail(a, b, g, x),
                    "invweibull" => crate::distributions::invweibull(a, b, g, x),
                    "invweibulltail" => crate::distributions::invweibulltail(a, b, g, x),
                    "weibullphden" => crate::distributions::weibullphden(a, b, g, x),
                    "weibullph" => crate::distributions::weibullph(a, b, g, x),
                    "weibullphtail" => crate::distributions::weibullphtail(a, b, g, x),
                    "invweibullph" => crate::distributions::invweibullph(a, b, g, x),
                    _ => crate::distributions::invweibullphtail(a, b, g, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "igaussianden" | "lnigaussianden" | "igaussian" | "igaussiantail" | "invigaussian" | "invigaussiantail" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(m), Some(a), Some(x)) => match lower.as_str() {
                    "igaussianden" => crate::distributions::igaussianden(m, a, x),
                    "lnigaussianden" => crate::distributions::lnigaussianden(m, a, x),
                    "igaussian" => crate::distributions::igaussian(m, a, x),
                    "igaussiantail" => crate::distributions::igaussiantail(m, a, x),
                    "invigaussian" => crate::distributions::invigaussian(m, a, x),
                    _ => crate::distributions::invigaussiantail(m, a, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "chi2den" => {
            if values.len() != 2 {
                return Err("chi2den() expects 2 arguments".to_string());
            }
            Ok(match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(df), Some(x)) => crate::distributions::chi2den(df, x)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing),
                _ => Cell::Missing,
            })
        }
        "tden" => {
            if values.len() != 2 {
                return Err("tden() expects 2 arguments".to_string());
            }
            Ok(match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(df), Some(t)) => crate::distributions::tden(df, t)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing),
                _ => Cell::Missing,
            })
        }
        "f" | "fden" | "invf" | "invftail" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(d1), Some(d2), Some(x)) => match lower.as_str() {
                    "f" => crate::distributions::f_cdf(d1, d2, x),
                    "fden" => crate::distributions::f_den(d1, d2, x),
                    "invf" => crate::distributions::inv_f(d1, d2, x),
                    _ => crate::distributions::inv_ftail(d1, d2, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "gammaden" => {
            if values.len() != 4 {
                return Err("gammaden() expects 4 arguments".to_string());
            }
            let out = match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
            ) {
                (Some(a), Some(b), Some(g), Some(x)) => crate::distributions::gammaden(a, b, g, x),
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "lnigammaden" => {
            if values.len() != 3 {
                return Err("lnigammaden() expects 3 arguments".to_string());
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(a), Some(b), Some(x)) => crate::distributions::lnigammaden(a, b, x),
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "gammaptail" | "invgammaptail" | "dgammapda" | "dgammapdada" | "dgammapdadx" | "dgammapdx" | "dgammapdxdx" => {
            if values.len() != 2 {
                return Err(format!("{name}() expects 2 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(x)) => match lower.as_str() {
                    "gammaptail" => crate::distributions::gammaptail(a, x),
                    "invgammaptail" => crate::distributions::inv_gammaptail(a, x),
                    "dgammapda" => crate::distributions::dgammapda(a, x),
                    "dgammapdada" => crate::distributions::dgammapdada(a, x),
                    "dgammapdadx" => crate::distributions::dgammapdadx(a, x),
                    "dgammapdx" => crate::distributions::dgammapdx(a, x),
                    _ => crate::distributions::dgammapdxdx(a, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "ibetatail" | "invibetatail" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(a), Some(b), Some(x)) => {
                    if lower == "ibetatail" {
                        crate::distributions::ibetatail(a, b, x)
                    } else {
                        crate::distributions::inv_ibetatail(a, b, x)
                    }
                }
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "nchi2den" | "npnchi2" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(df), Some(a), Some(b)) => {
                    if lower == "nchi2den" {
                        crate::distributions::nchi2den(df, a, b)
                    } else {
                        crate::distributions::npnchi2(df, a, b)
                    }
                }
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "nbetaden" | "nibeta" | "invnibeta" => {
            if values.len() != 4 {
                return Err(format!("{name}() expects 4 arguments"));
            }
            let out = match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
            ) {
                (Some(a), Some(b), Some(np), Some(x)) => match lower.as_str() {
                    "nbetaden" => crate::distributions::nbetaden(a, b, np, x),
                    "nibeta" => crate::distributions::nibeta(a, b, np, x),
                    _ => crate::distributions::inv_nibeta(a, b, np, x),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "nf" | "nfden" | "nftail" | "invnf" | "invnftail" | "npnf" => {
            if values.len() != 4 {
                return Err(format!("{name}() expects 4 arguments"));
            }
            let out = match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
            ) {
                (Some(d1), Some(d2), Some(a), Some(b)) => match lower.as_str() {
                    "nf" => crate::distributions::nf_cdf(d1, d2, a, b),
                    "nfden" => crate::distributions::nf_den(d1, d2, a, b),
                    "nftail" => crate::distributions::nf_tail(d1, d2, a, b),
                    "invnf" => crate::distributions::inv_nf(d1, d2, a, b),
                    "invnftail" => crate::distributions::inv_nftail(d1, d2, a, b),
                    _ => crate::distributions::npn_f(d1, d2, a, b),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "nt" | "ntden" | "nttail" | "invnt" | "invnttail" | "npnt" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(df), Some(a), Some(b)) => match lower.as_str() {
                    "nt" => crate::distributions::nt_cdf(df, a, b),
                    "ntden" => crate::distributions::nt_den(df, a, b),
                    "nttail" => crate::distributions::nt_tail(df, a, b),
                    "invnt" => crate::distributions::inv_nt(df, a, b),
                    "invnttail" => crate::distributions::inv_nttail(df, a, b),
                    _ => crate::distributions::npn_t(df, a, b),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "dunnettprob" | "invdunnettprob" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let Some(k) = numeric_arg(&values, 0)? else {
                return Ok(Cell::Missing);
            };
            let df = numeric_arg(&values, 1)?;
            let Some(xp) = numeric_arg(&values, 2)? else {
                return Ok(Cell::Missing);
            };
            let out = if lower == "dunnettprob" {
                crate::distributions::dunnettprob(k, df, xp)
            } else {
                crate::distributions::invdunnettprob(k, df, xp)
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "invbinomial" | "invbinomialtail" | "nbinomial" | "nbinomialp" | "nbinomialtail"
        | "invnbinomial" | "invnbinomialtail" => {
            if values.len() != 3 {
                return Err(format!("{name}() expects 3 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, numeric_arg(&values, 2)?) {
                (Some(n), Some(k), Some(p)) => match lower.as_str() {
                    "invbinomial" => crate::distributions::invbinomial(n, k, p),
                    "invbinomialtail" => crate::distributions::invbinomialtail(n, k, p),
                    "nbinomial" => crate::distributions::nbinomial(n, k, p),
                    "nbinomialp" => crate::distributions::nbinomialp(n, k, p),
                    "nbinomialtail" => crate::distributions::nbinomialtail(n, k, p),
                    "invnbinomial" => crate::distributions::invnbinomial(n, k, p),
                    _ => crate::distributions::invnbinomialtail(n, k, p),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "poisson" | "poissonp" | "poissontail" | "invpoisson" | "invpoissontail" => {
            if values.len() != 2 {
                return Err(format!("{name}() expects 2 arguments"));
            }
            let out = match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(b)) => match lower.as_str() {
                    "poisson" => crate::distributions::poisson(a, b),
                    "poissonp" => crate::distributions::poissonp(a, b),
                    "poissontail" => crate::distributions::poissontail(a, b),
                    "invpoisson" => crate::distributions::invpoisson(a, b),
                    _ => crate::distributions::invpoissontail(a, b),
                },
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "hypergeometric" | "hypergeometricp" => {
            if values.len() != 4 {
                return Err(format!("{name}() expects 4 arguments"));
            }
            let out = match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
                numeric_arg(&values, 3)?,
            ) {
                (Some(big_n), Some(big_k), Some(n), Some(k)) => {
                    if lower == "hypergeometric" {
                        crate::distributions::hypergeometric(big_n, big_k, n, k)
                    } else {
                        crate::distributions::hypergeometricp(big_n, big_k, n, k)
                    }
                }
                _ => None,
            };
            Ok(out.map(Cell::Number).unwrap_or(Cell::Missing))
        }
        "rcauchy" => {
            if values.len() != 2 {
                return Err("rcauchy() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(a), Some(b)) if b > 0.0 => {
                    let u = next_uniform(env.rng_state).clamp(1e-15, 1.0 - 1e-15);
                    Ok(Cell::Number(a + b * (std::f64::consts::PI * (u - 0.5)).tan()))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rexponential" => {
            if values.len() != 1 {
                return Err("rexponential() expects 1 argument".to_string());
            }
            match numeric_arg(&values, 0)? {
                Some(b) if b > 0.0 => {
                    let u = next_uniform(env.rng_state).max(1e-300);
                    Ok(Cell::Number(-b * u.ln()))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rlaplace" => {
            if values.len() != 2 {
                return Err("rlaplace() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(m), Some(b)) if b > 0.0 => {
                    let u = next_uniform(env.rng_state).clamp(1e-300, 1.0 - 1e-16);
                    let x = if u <= 0.5 {
                        m + b * (2.0 * u).ln()
                    } else {
                        m - b * (2.0 * (1.0 - u)).ln()
                    };
                    Ok(Cell::Number(x))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rt" => {
            if values.len() != 1 {
                return Err("rt() expects 1 argument".to_string());
            }
            match numeric_arg(&values, 0)? {
                Some(df) if df > 0.0 => {
                    let u1 = next_uniform(env.rng_state).max(1e-300);
                    let u2 = next_uniform(env.rng_state);
                    let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                    let w = sample_gamma(env.rng_state, 0.5 * df) * 2.0;
                    Ok(Cell::Number(z / (w / df).sqrt()))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rweibull" | "rweibullph" => {
            if values.len() != 2 && values.len() != 3 {
                return Err(format!("{name}() expects 2 or 3 arguments"));
            }
            let g = if values.len() == 3 {
                numeric_arg(&values, 2)?
            } else {
                Some(0.0)
            };
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?, g) {
                (Some(a), Some(b), Some(g)) if a > 0.0 && b > 0.0 => {
                    let u = next_uniform(env.rng_state).max(1e-300);
                    let x = if lower == "rweibull" {
                        g + b * (-u.ln()).powf(1.0 / a)
                    } else {
                        g + (-u.ln() / b).powf(1.0 / a)
                    };
                    Ok(Cell::Number(x))
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rigaussian" => {
            if values.len() != 2 {
                return Err("rigaussian() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(m), Some(a)) if m > 0.0 && a > 0.0 => {
                    // Michael-Schucany-Haas exact algorithm
                    let u1 = next_uniform(env.rng_state).max(1e-300);
                    let u2 = next_uniform(env.rng_state);
                    let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                    let y = z * z;
                    let x = m + (m * m * y) / (2.0 * a)
                        - (m / (2.0 * a)) * (4.0 * m * a * y + m * m * y * y).sqrt();
                    let u = next_uniform(env.rng_state);
                    if u <= m / (m + x) {
                        Ok(Cell::Number(x))
                    } else {
                        Ok(Cell::Number((m * m) / x))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rnbinomial" => {
            if values.len() != 2 {
                return Err("rnbinomial() expects 2 arguments".to_string());
            }
            match (numeric_arg(&values, 0)?, numeric_arg(&values, 1)?) {
                (Some(n), Some(p)) if n > 0.0 && p > 0.0 && p <= 1.0 => {
                    if p == 1.0 {
                        Ok(Cell::Number(0.0))
                    } else {
                        let scale = (1.0 - p) / p;
                        let lam = sample_gamma(env.rng_state, n) * scale;
                        Ok(Cell::Number(sample_poisson(env.rng_state, lam) as f64))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        "rhypergeometric" => {
            if values.len() != 3 {
                return Err("rhypergeometric() expects 3 arguments".to_string());
            }
            match (
                numeric_arg(&values, 0)?,
                numeric_arg(&values, 1)?,
                numeric_arg(&values, 2)?,
            ) {
                (Some(big_n), Some(big_k), Some(n))
                    if big_n >= 0.0 && big_k >= 0.0 && n >= 0.0 && big_k <= big_n && n <= big_n =>
                {
                    let mut rem_n = big_n.floor();
                    let mut rem_k = big_k.floor();
                    let draw = n.floor() as u64;
                    let mut successes = 0u64;
                    if draw <= 10_000 {
                        for _ in 0..draw {
                            if rem_k <= 0.0 || rem_n <= 0.0 {
                                break;
                            }
                            if next_uniform(env.rng_state) < rem_k / rem_n {
                                successes += 1;
                                rem_k -= 1.0;
                            }
                            rem_n -= 1.0;
                        }
                        Ok(Cell::Number(successes as f64))
                    } else {
                        let u = next_uniform(env.rng_state);
                        let nn = big_n.floor();
                        let kk = big_k.floor();
                        let d = n.floor();
                        let lo = (d - (nn - kk)).max(0.0);
                        let hi = d.min(kk);
                        let mut cdf = 0.0;
                        let mut k = lo;
                        while k < hi {
                            cdf += crate::distributions::hypergeometricp(nn, kk, d, k).unwrap_or(0.0);
                            if cdf >= u {
                                break;
                            }
                            k += 1.0;
                        }
                        Ok(Cell::Number(k))
                    }
                }
                _ => Ok(Cell::Missing),
            }
        }
        _ => Err(format!("function '{name}()' is not supported")),
    }
}

const FILEREAD_ERR_PREFIX: &str = "\0__DODO_FILEREAD_ERR__:";

fn char_display_width(c: char) -> usize {
    let cp = c as u32;
    if matches!(
        cp,
        0x0300..=0x036F
            | 0x1AB0..=0x1AFF
            | 0x1DC0..=0x1DFF
            | 0x20D0..=0x20FF
            | 0xFE20..=0xFE2F
            | 0x200B..=0x200D
            | 0xFEFF
    ) {
        return 0;
    }
    if matches!(
        cp,
        0x1100..=0x115F
            | 0x2329..=0x232A
            | 0x2E80..=0x303E
            | 0x3041..=0x33FF
            | 0x3400..=0x4DBF
            | 0x4E00..=0x9FFF
            | 0xA000..=0xA4CF
            | 0xAC00..=0xD7A3
            | 0xF900..=0xFAFF
            | 0xFE10..=0xFE19
            | 0xFE30..=0xFE6F
            | 0xFF01..=0xFF60
            | 0xFFE0..=0xFFE6
            | 0x1F300..=0x1F9FF
            | 0x1FA00..=0x1FAFF
            | 0x20000..=0x2FFFD
            | 0x30000..=0x3FFFD
    ) {
        return 2;
    }
    1
}

fn is_combining_mark(c: char) -> bool {
    let cp = c as u32;
    matches!(
        cp,
        0x0300..=0x036F | 0x1AB0..=0x1AFF | 0x1DC0..=0x1DFF | 0x20D0..=0x20FF | 0xFE20..=0xFE2F
    )
}

fn ustr_compare_ex(
    s1: &str,
    s2: &str,
    loc: &str,
    st: i32,
    case_opt: i32,
    alt_opt: i32,
    fr_opt: i32,
) -> Ordering {
    let loc_low = loc.trim().to_ascii_lowercase();
    let is_sv = loc_low == "sv" || loc_low.starts_with("sv_") || loc_low.starts_with("sv-");
    let nfd1 = stata_ustrnormalize(s1, "nfd").unwrap_or_else(|_| s1.to_string());
    let nfd2 = stata_ustrnormalize(s2, "nfd").unwrap_or_else(|_| s2.to_string());
    let filter_alt = |s: &str| -> String {
        if alt_opt == 1 {
            s.chars()
                .filter(|c| !c.is_whitespace() && !c.is_ascii_punctuation())
                .collect()
        } else {
            s.to_string()
        }
    };
    let primary_key = |raw: &str, nfd: &str| -> Vec<u32> {
        let mut out = Vec::new();
        if is_sv {
            // In Swedish collation, å, ä, ö are primary letters sorted after z.
            for c in filter_alt(raw).chars() {
                for lc in c.to_lowercase() {
                    let cp = match lc {
                        'å' => 0x0100_0001,
                        'ä' => 0x0100_0002,
                        'ö' => 0x0100_0003,
                        _ => {
                            let n = stata_ustrnormalize(&lc.to_string(), "nfd")
                                .unwrap_or_else(|_| lc.to_string());
                            if let Some(base) = n.chars().find(|&ch| !is_combining_mark(ch)) {
                                base as u32
                            } else {
                                continue;
                            }
                        }
                    };
                    out.push(cp);
                }
            }
            return out;
        }
        for c in filter_alt(nfd).chars() {
            if !is_combining_mark(c) {
                for lc in c.to_lowercase() {
                    out.push(lc as u32);
                }
            }
        }
        out
    };
    let p_ord = primary_key(s1, &nfd1).cmp(&primary_key(s2, &nfd2));
    if p_ord != Ordering::Equal || st == 1 {
        return p_ord;
    }
    let secondary_key = |nfd: &str| -> String {
        let base: String = filter_alt(nfd)
            .chars()
            .flat_map(|c| c.to_lowercase())
            .collect();
        if fr_opt == 1 {
            base.chars().rev().collect()
        } else {
            base
        }
    };
    let s_ord = secondary_key(&nfd1).cmp(&secondary_key(&nfd2));
    if s_ord != Ordering::Equal || st == 2 {
        return s_ord;
    }
    let f1 = filter_alt(&nfd1);
    let f2 = filter_alt(&nfd2);
    let t_ord = if case_opt == 0 {
        // uppercase first
        let mut ord = Ordering::Equal;
        for (c1, c2) in f1.chars().zip(f2.chars()) {
            let l1: String = c1.to_lowercase().collect();
            let l2: String = c2.to_lowercase().collect();
            if l1 == l2 && c1 != c2 {
                ord = c2.is_uppercase().cmp(&c1.is_uppercase());
                if ord != Ordering::Equal {
                    break;
                }
            }
        }
        if ord == Ordering::Equal { f1.cmp(&f2) } else { ord }
    } else if case_opt == 1 {
        // lowercase first
        let mut ord = Ordering::Equal;
        for (c1, c2) in f1.chars().zip(f2.chars()) {
            let l1: String = c1.to_lowercase().collect();
            let l2: String = c2.to_lowercase().collect();
            if l1 == l2 && c1 != c2 {
                ord = c1.is_uppercase().cmp(&c2.is_uppercase());
                if ord != Ordering::Equal {
                    break;
                }
            }
        }
        if ord == Ordering::Equal { f1.cmp(&f2) } else { ord }
    } else {
        f1.cmp(&f2)
    };
    if t_ord != Ordering::Equal || st == 3 {
        return t_ord;
    }
    s1.cmp(s2)
}

fn cholesky_lower(mat: &StataMatrix) -> Option<Vec<f64>> {
    if mat.rows == 0 || mat.rows != mat.cols {
        return None;
    }
    let n = mat.rows;
    for i in 0..n {
        for j in (i + 1)..n {
            let a = mat.get(i, j);
            let b = mat.get(j, i);
            if !a.is_finite() || !b.is_finite() {
                return None;
            }
            if (a - b).abs() > 1e-10 * (a.abs() + b.abs() + 1.0) {
                return None;
            }
        }
    }
    let mut l = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = 0.5 * (mat.get(i, j) + mat.get(j, i));
            for p in 0..j {
                s -= l[i * n + p] * l[j * n + p];
            }
            if i == j {
                if !s.is_finite() || s <= 0.0 {
                    return None;
                }
                l[i * n + j] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    Some(l)
}

fn solve_lower(l: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0_f64; n];
    for i in 0..n {
        let mut s = rhs[i];
        for j in 0..i {
            s -= l[i * n + j] * y[j];
        }
        y[i] = s / l[i * n + i];
    }
    y
}

fn ln_mv_gamma(p: usize, a: f64) -> f64 {
    let mut out = 0.25 * (p * (p - 1)) as f64 * std::f64::consts::PI.ln();
    for j in 1..=p {
        out += crate::regression::ln_gamma(a + 0.5 * (1.0 - j as f64));
    }
    out
}

fn tc_to_tc_leap_ms(tc_unadj: f64) -> f64 {
    let mut offset = 0.0_f64;
    for &ls_day in UTC_LEAP_SECOND_DAYS {
        let ls_ms = (ls_day + 1.0) * 86_400_000.0;
        if tc_unadj >= ls_ms {
            offset += 1000.0;
        }
    }
    tc_unadj + offset
}

fn tc_leap_to_dhms(etc: f64) -> (f64, i64, i64, f64) {
    let mut offset = 0.0_f64;
    for (i, &ls_day) in UTC_LEAP_SECOND_DAYS.iter().enumerate() {
        let start = (ls_day + 1.0) * 86_400_000.0 + (i as f64) * 1000.0;
        let end = start + 1000.0;
        if etc >= end {
            offset += 1000.0;
        } else if etc >= start {
            return (ls_day, 23, 59, 60.0 + (etc - start) / 1000.0);
        } else {
            break;
        }
    }
    let tc_unadj = etc - offset;
    let ed = (tc_unadj / 86_400_000.0).floor();
    let rem = tc_unadj - ed * 86_400_000.0;
    let h = (rem / 3_600_000.0).floor() as i64;
    let m = ((rem - h as f64 * 3_600_000.0) / 60_000.0).floor() as i64;
    let s = (rem - h as f64 * 3_600_000.0 - m as f64 * 60_000.0) / 1000.0;
    (ed, h, m, s)
}

pub(crate) fn stata_digamma(mut x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    if x <= 0.0 {
        if (x - x.round()).abs() == 0.0 {
            return f64::NAN;
        }
        return stata_digamma(1.0 - x) - std::f64::consts::PI / (std::f64::consts::PI * x).tan();
    }
    let mut res = 0.0_f64;
    while x < 8.0 {
        res -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    res + x.ln()
        - 0.5 * inv
        - inv2
            * (1.0 / 12.0
                - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 * (1.0 / 240.0 - inv2 / 132.0))))
}

pub(crate) fn stata_trigamma(mut x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    if x <= 0.0 {
        if (x - x.round()).abs() == 0.0 {
            return f64::NAN;
        }
        let s = (std::f64::consts::PI * x).sin();
        return (std::f64::consts::PI / s).powi(2) - stata_trigamma(1.0 - x);
    }
    let mut res = 0.0_f64;
    while x < 8.0 {
        res += 1.0 / (x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    res + inv
        + 0.5 * inv2
        + inv2 * inv
            * (1.0 / 6.0
                - inv2 * (1.0 / 30.0 - inv2 * (1.0 / 42.0 - inv2 * (1.0 / 30.0 - inv2 * (5.0 / 66.0)))))
}

fn resolve_expr_path(raw: &str, env: &EvalEnv<'_>, check_write: bool) -> Result<std::path::PathBuf, i32> {
    if !env.allow_file_io {
        return Err(603);
    }
    let p = Path::new(raw);
    if env.sandbox {
        if p.is_absolute()
            || p.components()
                .any(|c| matches!(c, std::path::Component::ParentDir))
        {
            return Err(603);
        }
        let root = std::fs::canonicalize(env.workdir).map_err(|_| 603)?;
        let candidate = env.cwd.join(p);
        // Reject any existing symlink component or symlink target.
        let mut cur = env.cwd.to_path_buf();
        for comp in p.components() {
            if let std::path::Component::Normal(seg) = comp {
                cur.push(seg);
                if let Ok(meta) = std::fs::symlink_metadata(&cur) {
                    if meta.file_type().is_symlink() {
                        if check_write {
                            return Err(603);
                        }
                        let canon = std::fs::canonicalize(&cur).map_err(|_| 603)?;
                        if !canon.starts_with(&root) {
                            return Err(603);
                        }
                    }
                }
            }
        }
        if let Ok(canon) = std::fs::canonicalize(&candidate) {
            if !canon.starts_with(&root) {
                return Err(603);
            }
        } else if let Some(parent) = candidate.parent() {
            if let Ok(pcanon) = std::fs::canonicalize(parent) {
                if !pcanon.starts_with(&root) {
                    return Err(603);
                }
            } else {
                return Err(603);
            }
        }
        Ok(candidate)
    } else if p.is_absolute() {
        Ok(p.to_path_buf())
    } else {
        Ok(env.cwd.join(p))
    }
}

fn parse_weekday_cell(cell: &Cell) -> Option<i64> {
    match cell {
        Cell::Number(v) if v.is_finite() => {
            let d = v.floor() as i64;
            if (0..=6).contains(&d) { Some(d) } else { None }
        }
        Cell::String(s) => match s.trim().to_ascii_lowercase().as_str() {
            "su" | "sun" | "sunday" => Some(0),
            "mo" | "mon" | "monday" => Some(1),
            "tu" | "tue" | "tuesday" => Some(2),
            "we" | "wed" | "wednesday" => Some(3),
            "th" | "thu" | "thursday" => Some(4),
            "fr" | "fri" | "friday" => Some(5),
            "sa" | "sat" | "saturday" => Some(6),
            _ => None,
        },
        _ => None,
    }
}

fn add_months_ed_helper(y: i32, mo: i32, d: i32, k: i32, use_28feb: bool) -> Option<f64> {
    let total = (y * 12 + (mo - 1)) + k;
    let ny = total.div_euclid(12);
    let nm = total.rem_euclid(12) + 1;
    let ly = (ny % 4 == 0 && ny % 100 != 0) || (ny % 400 == 0);
    let mdays = match nm {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 => if ly { 29 } else { 28 },
        _ => return None,
    };
    if mo == 2 && d == 29 && nm == 2 && !ly && !use_28feb {
        return stata_mdy(3, 1, ny);
    }
    stata_mdy(nm, d.min(mdays), ny)
}

fn clock_unit_ms(su: &str) -> Option<f64> {
    match su {
        "ms" | "millisecond" | "milliseconds" => Some(1.0),
        "s" | "sec" | "second" | "seconds" => Some(1_000.0),
        "m" | "min" | "minute" | "minutes" => Some(60_000.0),
        "h" | "hr" | "hour" | "hours" => Some(3_600_000.0),
        "d" | "day" | "days" => Some(86_400_000.0),
        _ => None,
    }
}

fn stata_bytes_to_str(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        match std::str::from_utf8(&bytes[i..]) {
            Ok(valid) => {
                out.push_str(valid);
                break;
            }
            Err(e) => {
                let good = e.valid_up_to();
                if good > 0 {
                    out.push_str(std::str::from_utf8(&bytes[i..i + good]).unwrap());
                }
                i += good;
                let b = bytes[i];
                if b >= 0x80 {
                    if let Some(pua) = char::from_u32(0xE000 + b as u32) {
                        out.push(pua);
                    }
                } else {
                    out.push(b as char);
                }
                i += 1;
            }
        }
    }
    out
}

fn str_to_stata_bytes(s: &str) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    for c in s.chars() {
        let cp = c as u32;
        if (0xE080..=0xE0FF).contains(&cp) {
            out.push((cp - 0xE000) as u8);
        } else {
            let mut buf = [0u8; 4];
            out.extend_from_slice(c.encode_utf8(&mut buf).as_bytes());
        }
    }
    out
}

fn decode_cp1252(b: u8) -> char {
    match b {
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
        other => char::from(other),
    }
}

fn decode_utf8_with_mode(bytes: &[u8], mode: i32) -> String {
    let mut out = String::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        match std::str::from_utf8(&bytes[i..]) {
            Ok(valid) => {
                out.push_str(valid);
                break;
            }
            Err(e) => {
                let good = e.valid_up_to();
                if good > 0 {
                    out.push_str(std::str::from_utf8(&bytes[i..i + good]).unwrap());
                }
                i += good;
                let err_len = e.error_len().unwrap_or(1);
                match mode {
                    2 => {}
                    3 => break,
                    4 => {
                        for &b in &bytes[i..i + err_len] {
                            out.push_str(&format!("\\x{b:02x}"));
                        }
                    }
                    _ => out.push('\u{FFFD}'),
                }
                i += err_len;
            }
        }
    }
    out
}

fn is_unicode_decimal_digit(c: char) -> bool {
    let cp = c as u32;
    c.is_ascii_digit()
        || matches!(
            cp,
            0x0660..=0x0669
                | 0x06F0..=0x06F9
                | 0x0966..=0x096F
                | 0x09E6..=0x09EF
                | 0x0A66..=0x0A6F
                | 0x0AE6..=0x0AEF
                | 0x0B66..=0x0B6F
                | 0x0BE6..=0x0BEF
                | 0x0C66..=0x0C6F
                | 0x0CE6..=0x0CEF
                | 0x0D66..=0x0D6F
                | 0x0E50..=0x0E59
                | 0x0ED0..=0x0ED9
                | 0x0F20..=0x0F29
                | 0xFF10..=0xFF19
        )
}

fn soundex_digit(c: char) -> Option<char> {
    match c {
        'B' | 'F' | 'P' | 'V' => Some('1'),
        'C' | 'G' | 'J' | 'K' | 'Q' | 'S' | 'X' | 'Z' => Some('2'),
        'D' | 'T' => Some('3'),
        'L' => Some('4'),
        'M' | 'N' => Some('5'),
        'R' => Some('6'),
        _ => None,
    }
}

fn stata_soundex(s: &str, nara: bool) -> String {
    let mut chars = s.chars().filter(|c| c.is_ascii_alphabetic()).map(|c| c.to_ascii_uppercase());
    let Some(first) = chars.next() else {
        return String::new();
    };
    let mut out = String::with_capacity(4);
    out.push(first);
    let mut prev_code = soundex_digit(first);
    for ch in chars {
        if nara && (ch == 'H' || ch == 'W') {
            continue;
        }
        let code = soundex_digit(ch);
        if let Some(d) = code {
            if Some(d) != prev_code {
                out.push(d);
                if out.len() == 4 {
                    break;
                }
            }
            prev_code = Some(d);
        } else {
            prev_code = None;
        }
    }
    while out.len() < 4 {
        out.push('0');
    }
    out
}

fn stata_ustrunescape(s: &str) -> String {
    let chars: Vec<char> = s.chars().collect();
    let mut out = String::with_capacity(s.len());
    let mut i = 0usize;
    while i < chars.len() {
        if chars[i] == '\\' && i + 1 < chars.len() {
            match chars[i + 1] {
                '\\' => { out.push('\\'); i += 2; continue; }
                'n' => { out.push('\n'); i += 2; continue; }
                'r' => { out.push('\r'); i += 2; continue; }
                't' => { out.push('\t'); i += 2; continue; }
                '"' => { out.push('"'); i += 2; continue; }
                '\'' => { out.push('\''); i += 2; continue; }
                'a' => { out.push('\x07'); i += 2; continue; }
                'b' => { out.push('\x08'); i += 2; continue; }
                'f' => { out.push('\x0C'); i += 2; continue; }
                'v' => { out.push('\x0B'); i += 2; continue; }
                'u' if i + 6 <= chars.len() => {
                    let hex: String = chars[i + 2..i + 6].iter().collect();
                    if let Ok(cp) = u32::from_str_radix(&hex, 16) {
                        if let Some(ch) = char::from_u32(cp) {
                            out.push(ch);
                            i += 6;
                            continue;
                        }
                    }
                }
                'U' if i + 10 <= chars.len() => {
                    let hex: String = chars[i + 2..i + 10].iter().collect();
                    if let Ok(cp) = u32::from_str_radix(&hex, 16) {
                        if let Some(ch) = char::from_u32(cp) {
                            out.push(ch);
                            i += 10;
                            continue;
                        }
                    }
                }
                'x' if i + 4 <= chars.len() => {
                    let hex: String = chars[i + 2..i + 4].iter().collect();
                    if let Ok(b) = u8::from_str_radix(&hex, 16) {
                        if b < 128 {
                            out.push(b as char);
                        } else if let Some(pua) = char::from_u32(0xE000 + b as u32) {
                            out.push(pua);
                        }
                        i += 4;
                        continue;
                    }
                }
                _ => {}
            }
        }
        out.push(chars[i]);
        i += 1;
    }
    out
}

fn unicode_words(s: &str, loc: &str) -> Vec<String> {
    let is_fr = loc.trim().to_ascii_lowercase().starts_with("fr");
    let chars: Vec<char> = s.chars().collect();
    let mut words = Vec::new();
    let mut i = 0usize;
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        if c.is_alphabetic() {
            let mut w = String::new();
            while i < chars.len() {
                let ch = chars[i];
                let is_internal_apos = !is_fr
                    && ch == '\''
                    && i + 1 < chars.len()
                    && chars[i + 1].is_alphabetic();
                if ch.is_alphabetic() || is_combining_mark(ch) || is_internal_apos {
                    w.push(ch);
                    i += 1;
                } else {
                    break;
                }
            }
            words.push(w);
        } else if is_unicode_decimal_digit(c) {
            let mut w = String::new();
            while i < chars.len() && is_unicode_decimal_digit(chars[i]) {
                w.push(chars[i]);
                i += 1;
            }
            words.push(w);
        } else {
            words.push(c.to_string());
            i += 1;
        }
    }
    words
}

fn stata_collator_locale(loc: &str, ty: i32) -> String {
    let parts: Vec<&str> = loc
        .trim()
        .split(|c: char| c.is_whitespace() || c == '_' || c == '-')
        .filter(|p| !p.is_empty())
        .collect();
    if parts.is_empty() {
        return if ty == 2 { "root".to_string() } else { "en".to_string() };
    }
    let canon: Vec<String> = parts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if i == 0 {
                p.to_ascii_lowercase()
            } else if i == 1 && p.len() == 4 {
                let mut ch = p.chars();
                match ch.next() {
                    Some(first) => format!("{}{}", first.to_ascii_uppercase(), ch.as_str().to_ascii_lowercase()),
                    None => String::new(),
                }
            } else {
                p.to_ascii_uppercase()
            }
        })
        .collect();
    match ty {
        1 => {
            if canon.len() >= 2 {
                format!("{}_{}", canon[0], canon[1])
            } else {
                canon[0].clone()
            }
        }
        2 => {
            if matches!(canon[0].as_str(), "en" | "und") {
                "root".to_string()
            } else {
                canon[0].clone()
            }
        }
        _ => canon.join("_"),
    }
}

fn stata_wordbreak_locale(loc: &str, ty: i32) -> String {
    if ty != 1 && ty != 2 {
        return String::new();
    }
    let parts: Vec<&str> = loc
        .trim()
        .split(|c: char| c.is_whitespace() || c == '_' || c == '-')
        .filter(|p| !p.is_empty())
        .collect();
    if parts.is_empty() {
        return if ty == 2 { "root".to_string() } else { String::new() };
    }
    let lang = parts[0].to_ascii_lowercase();
    if ty == 2 {
        if matches!(lang.as_str(), "th" | "lo" | "my" | "km" | "ja" | "zh") {
            lang
        } else {
            "root".to_string()
        }
    } else if parts.len() >= 2 {
        format!("{}_{}", lang, parts[1].to_ascii_uppercase())
    } else {
        lang
    }
}

fn next_uniform(rng_state: Option<&RefCell<crate::rng::Mt64>>) -> f64 {
    // Stata `runiform()` on the default mt64 generator: top 53 bits of each 64-bit
    // draw scaled to [0, 1) (reproduces the values printed in [R] set seed).
    let bits = match rng_state {
        Some(cell) => cell.borrow_mut().next_u64(),
        None => 0x8000_0000_0000_0000,
    };
    (bits >> 11) as f64 / ((1u64 << 53) as f64)
}

fn next_std_normal(rng_state: Option<&RefCell<crate::rng::Mt64>>) -> f64 {
    let u1 = next_uniform(rng_state).max(1e-300);
    let u2 = next_uniform(rng_state);
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

/// Marsaglia–Tsang Gamma(shape, 1) sampler with boost for shape < 1.
/// Exact Binomial(n, p) sampler in O(log n) time via Beta order-statistic
/// recursion, geometric waiting-time jumps, and a Bernoulli base case.
fn sample_binomial(rng_state: Option<&RefCell<crate::rng::Mt64>>, mut n: u64, mut p: f64) -> u64 {
    let mut acc = 0u64;
    let flipped = false;
    loop {
        if n == 0 || p <= 0.0 {
            return acc;
        }
        if p >= 1.0 {
            return acc + n;
        }
        let q = p.min(1.0 - p);
        if n <= 64 {
            let mut k = 0u64;
            for _ in 0..n {
                if next_uniform(rng_state) < q {
                    k += 1;
                }
            }
            let add = if p <= 0.5 { k } else { n - k };
            return if flipped { acc - add } else { acc + add };
        }
        if (n as f64) * q < 25.0 {
            let ln_1m_q = (-q).ln_1p();
            let mut rem = n;
            let mut k = 0u64;
            if ln_1m_q < 0.0 {
                loop {
                    let u = next_uniform(rng_state).max(1e-300);
                    let skip_f = (u.ln() / ln_1m_q).floor();
                    if !skip_f.is_finite() || skip_f < 0.0 || skip_f >= (rem as f64) {
                        break;
                    }
                    let skip = skip_f as u64;
                    k += 1;
                    rem -= skip + 1;
                    if rem == 0 {
                        break;
                    }
                }
            }
            let add = if p <= 0.5 { k } else { n - k };
            return if flipped { acc - add } else { acc + add };
        }
        let m = (n / 2) + 1;
        let a = m as f64;
        let b_shape = (n - m + 1) as f64;
        let g1 = sample_gamma(rng_state, a);
        let g2 = sample_gamma(rng_state, b_shape);
        let b_draw = (g1 / (g1 + g2).max(1e-300)).clamp(0.0, 1.0);
        if b_draw <= p {
            if flipped {
                acc -= m;
            } else {
                acc += m;
            }
            n -= m;
            p = if b_draw < 1.0 {
                ((p - b_draw) / (1.0 - b_draw)).clamp(0.0, 1.0)
            } else {
                0.0
            };
        } else {
            n = m - 1;
            p = if b_draw > 0.0 {
                (p / b_draw).clamp(0.0, 1.0)
            } else {
                0.0
            };
        }
    }
}

fn format_stata_hex_float(val: f64) -> String {
    if !val.is_finite() {
        return ".".to_string();
    }
    if val == 0.0 {
        return "+0.0000000000000X+000".to_string();
    }
    let bits = val.to_bits();
    let sign = if (bits >> 63) != 0 { '-' } else { '+' };
    let biased_exp = ((bits >> 52) & 0x7ff) as i32;
    let mant = bits & 0x000f_ffff_ffff_ffff;
    if biased_exp == 0 {
        let shift = mant.leading_zeros() - 11;
        let norm_mant = (mant << shift) & 0x000f_ffff_ffff_ffff;
        let exp = -1022 - (shift as i32);
        format!("{sign}1.{norm_mant:013x}X-{:03x}", exp.unsigned_abs())
    } else {
        let exp = biased_exp - 1023;
        let exp_sign = if exp < 0 { '-' } else { '+' };
        format!("{sign}1.{mant:013x}X{exp_sign}{:03x}", exp.unsigned_abs())
    }
}

fn sample_gamma(rng_state: Option<&RefCell<crate::rng::Mt64>>, shape: f64) -> f64 {
    if shape < 1.0 {
        let g = sample_gamma(rng_state, shape + 1.0);
        let u = next_uniform(rng_state).max(1e-300);
        return g * u.powf(1.0 / shape);
    }
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / (9.0 * d).sqrt();
    for _ in 0..10_000 {
        let x = next_std_normal(rng_state);
        let v = 1.0 + c * x;
        if v <= 0.0 {
            continue;
        }
        let v3 = v * v * v;
        let u = next_uniform(rng_state);
        let x2 = x * x;
        if u < 1.0 - 0.0331 * x2 * x2 || u.max(1e-300).ln() < 0.5 * x2 + d * (1.0 - v3 + v3.ln()) {
            return d * v3;
        }
    }
    shape
}

/// Exact Poisson sampler: Knuth for lambda < 30, Hörmann PTRS for lambda >= 30.
fn sample_poisson(rng_state: Option<&RefCell<crate::rng::Mt64>>, lambda: f64) -> u64 {
    if lambda < 30.0 {
        let l = (-lambda).exp();
        let mut k = 0u64;
        let mut p = 1.0_f64;
        loop {
            k += 1;
            p *= next_uniform(rng_state);
            if p <= l {
                return k - 1;
            }
        }
    }
    // PTRS transformed rejection (Hörmann 1993).
    let b = 0.931 + 2.53 * lambda.sqrt();
    let a = -0.059 + 0.02483 * b;
    let inv_alpha = 1.1239 + 1.1328 / (b - 3.4);
    let vr = 0.9277 - 3.6224 / (b - 2.0);
    let log_lam = lambda.ln();
    for _ in 0..10_000 {
        let u = next_uniform(rng_state) - 0.5;
        let v = next_uniform(rng_state);
        let us = 0.5 - u.abs();
        let k_f = ((2.0 * a / us + b) * u + lambda + 0.43).floor();
        if k_f < 0.0 {
            continue;
        }
        let k = k_f as u64;
        if us >= 0.07 && v <= vr {
            return k;
        }
        if k < 10 && us < 0.013 && v > us {
            continue;
        }
        // Log-factorial via Stirling/lgamma
        let lfac = ln_gamma_scalar(k_f + 1.0);
        if (v * inv_alpha / (a / (us * us) + b)).max(1e-300).ln()
            <= -lambda + k_f * log_lam - lfac
        {
            return k;
        }
    }
    lambda.round() as u64
}

fn ln_gamma_scalar(z: f64) -> f64 {
    crate::regression::ln_gamma(z)
}

pub(crate) fn comb_fn(n: f64, k: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || n < 0.0 || k < 0.0 || k > n {
        return None;
    }
    if n.fract() != 0.0 || k.fract() != 0.0 {
        return None;
    }
    let kk = k.min(n - k);
    if kk == 0.0 {
        return Some(1.0);
    }
    let val = (ln_gamma_scalar(n + 1.0) - ln_gamma_scalar(kk + 1.0) - ln_gamma_scalar(n - kk + 1.0))
        .exp();
    if !val.is_finite() {
        return None;
    }
    if val < 1e15 {
        Some(val.round())
    } else {
        Some(val)
    }
}

/// Regularized lower incomplete gamma P(a, x) (series for x < a+1, Lentz CF otherwise).
pub(crate) fn reg_lower_gamma(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    let gln = ln_gamma_scalar(a);
    if x < a + 1.0 {
        let mut ap = a;
        let mut sum = 1.0 / a;
        let mut del = sum;
        for _ in 0..500 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-15 {
                break;
            }
        }
        (sum * (-x + a * x.ln() - gln).exp()).clamp(0.0, 1.0)
    } else {
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / 1e-30;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=500 {
            let an = -(i as f64) * ((i as f64) - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < 1e-30 {
                d = 1e-30;
            }
            c = b + an / c;
            if c.abs() < 1e-30 {
                c = 1e-30;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        let q = ((-x + a * x.ln() - gln).exp() * h).clamp(0.0, 1.0);
        (1.0 - q).clamp(0.0, 1.0)
    }
}

fn string_arg(values: &[Cell], index: usize) -> Result<&str, String> {
    let Some(value) = values.get(index) else {
        return Err(format!("missing argument {}", index + 1));
    };
    match value {
        Cell::String(s) => Ok(s.as_str()),
        Cell::Missing => Ok(""),
        _ => Err("expected string argument".to_string()),
    }
}

pub(crate) fn parse_stata_date_mask(s: &str, mask: &str, topyear: Option<i32>) -> Option<f64> {
    let s = s.trim();
    if s.is_empty() {
        return None;
    }
    // Extract order of Y, M, D from mask (also capture optional 2-digit century prefix like "19Y" or "20Y")
    let mut order: Vec<char> = Vec::new();
    let mut century_prefix: Option<i32> = None;
    let m_up = mask.to_ascii_uppercase();
    let m_bytes = m_up.as_bytes();
    let mut idx = 0;
    while idx < m_bytes.len() {
        let ch = m_bytes[idx] as char;
        if ch == 'Y' || ch == 'M' || ch == 'D' {
            if !order.contains(&ch) {
                order.push(ch);
            }
            idx += 1;
        } else if idx + 2 < m_bytes.len()
            && m_bytes[idx].is_ascii_digit()
            && m_bytes[idx + 1].is_ascii_digit()
            && m_bytes[idx + 2] == b'Y'
        {
            if let Ok(c) = m_up[idx..idx + 2].parse::<i32>() {
                century_prefix = Some(c * 100);
            }
            if !order.contains(&'Y') {
                order.push('Y');
            }
            idx += 3;
        } else {
            idx += 1;
        }
    }
    if order.len() != 3 {
        return None;
    }

    // Tokenize into runs of digits and runs of letters (separators dropped), so both
    // "15 mar 2024", "15-03-2024" and "15mar2024" yield three tokens; a lone 8-digit
    // token (e.g. 20240315) falls back to fixed-width parsing below.
    let mut parts: Vec<String> = Vec::new();
    let mut current = String::new();
    let mut current_is_digit = false;
    for ch in s.chars() {
        if ch.is_ascii_alphanumeric() {
            let is_digit = ch.is_ascii_digit();
            if !current.is_empty() && is_digit != current_is_digit {
                parts.push(std::mem::take(&mut current));
            }
            current_is_digit = is_digit;
            current.push(ch);
        } else if !current.is_empty() {
            parts.push(std::mem::take(&mut current));
        }
    }
    if !current.is_empty() {
        parts.push(current);
    }
    if parts.len() == 1 && parts[0].len() == 8 && parts[0].chars().all(|c| c.is_ascii_digit()) {
        let raw = &parts[0];
        parts = match (order[0], order[1], order[2]) {
            ('Y', 'M', 'D') => vec![raw[0..4].into(), raw[4..6].into(), raw[6..8].into()],
            ('M', 'D', 'Y') | ('D', 'M', 'Y') => {
                vec![raw[0..2].into(), raw[2..4].into(), raw[4..8].into()]
            }
            _ => return None,
        };
    } else if parts.len() == 1
        && parts[0].len() == 6
        && parts[0].chars().all(|c| c.is_ascii_digit())
    {
        let raw = &parts[0];
        parts = vec![raw[0..2].into(), raw[2..4].into(), raw[4..6].into()];
    }
    if parts.len() != 3 {
        return None;
    }

    let parse_month = |tok: &str| -> Option<i32> {
        if let Ok(m) = tok.parse::<i32>() {
            return Some(m);
        }
        let low = tok.to_ascii_lowercase();
        let m = if low.starts_with("jan") {
            1
        } else if low.starts_with("feb") {
            2
        } else if low.starts_with("mar") {
            3
        } else if low.starts_with("apr") {
            4
        } else if low.starts_with("may") {
            5
        } else if low.starts_with("jun") {
            6
        } else if low.starts_with("jul") {
            7
        } else if low.starts_with("aug") {
            8
        } else if low.starts_with("sep") {
            9
        } else if low.starts_with("oct") {
            10
        } else if low.starts_with("nov") {
            11
        } else if low.starts_with("dec") {
            12
        } else {
            return None;
        };
        Some(m)
    };

    let mut year_v: Option<i32> = None;
    let mut month_v: Option<i32> = None;
    let mut day_v: Option<i32> = None;
    for (slot, tok) in order.iter().zip(parts.iter()) {
        match slot {
            'Y' => {
                let mut y = tok.parse::<i32>().ok()?;
                if tok.len() <= 2 && y < 100 {
                    if let Some(cp) = century_prefix {
                        y += cp;
                    } else {
                        let ty = topyear?;
                        let base = (ty / 100) * 100;
                        y = if base + y <= ty { base + y } else { base - 100 + y };
                    }
                }
                year_v = Some(y);
            }
            'M' => month_v = parse_month(tok),
            'D' => day_v = tok.parse::<i32>().ok(),
            _ => {}
        }
    }
    stata_mdy(month_v?, day_v?, year_v?)
}

/// Pure-Rust Unicode normalization (`nfc`, `nfd`, `nfkc`, `nfkd`, `nfkcc`) for
/// Stata's `ustrnormalize(s, norm)` covering Latin-1 Supplement, Latin Extended-A,
/// fullwidth ASCII, NBSP, and common typographic ligatures.
fn stata_ustrnormalize(s: &str, form: &str) -> Result<String, String> {
    const DECOMP: &[(char, char, char)] = &[
        // Latin-1 Supplement uppercase
        ('À', 'A', '\u{0300}'), ('Á', 'A', '\u{0301}'), ('Â', 'A', '\u{0302}'),
        ('Ã', 'A', '\u{0303}'), ('Ä', 'A', '\u{0308}'), ('Å', 'A', '\u{030A}'),
        ('Ç', 'C', '\u{0327}'), ('È', 'E', '\u{0300}'), ('É', 'E', '\u{0301}'),
        ('Ê', 'E', '\u{0302}'), ('Ë', 'E', '\u{0308}'), ('Ì', 'I', '\u{0300}'),
        ('Í', 'I', '\u{0301}'), ('Î', 'I', '\u{0302}'), ('Ï', 'I', '\u{0308}'),
        ('Ñ', 'N', '\u{0303}'), ('Ò', 'O', '\u{0300}'), ('Ó', 'O', '\u{0301}'),
        ('Ô', 'O', '\u{0302}'), ('Õ', 'O', '\u{0303}'), ('Ö', 'O', '\u{0308}'),
        ('Ù', 'U', '\u{0300}'), ('Ú', 'U', '\u{0301}'), ('Û', 'U', '\u{0302}'),
        ('Ü', 'U', '\u{0308}'), ('Ý', 'Y', '\u{0301}'),
        // Latin-1 Supplement lowercase
        ('à', 'a', '\u{0300}'), ('á', 'a', '\u{0301}'), ('â', 'a', '\u{0302}'),
        ('ã', 'a', '\u{0303}'), ('ä', 'a', '\u{0308}'), ('å', 'a', '\u{030A}'),
        ('ç', 'c', '\u{0327}'), ('è', 'e', '\u{0300}'), ('é', 'e', '\u{0301}'),
        ('ê', 'e', '\u{0302}'), ('ë', 'e', '\u{0308}'), ('ì', 'i', '\u{0300}'),
        ('í', 'i', '\u{0301}'), ('î', 'i', '\u{0302}'), ('ï', 'i', '\u{0308}'),
        ('ñ', 'n', '\u{0303}'), ('ò', 'o', '\u{0300}'), ('ó', 'o', '\u{0301}'),
        ('ô', 'o', '\u{0302}'), ('õ', 'o', '\u{0303}'), ('ö', 'o', '\u{0308}'),
        ('ù', 'u', '\u{0300}'), ('ú', 'u', '\u{0301}'), ('û', 'u', '\u{0302}'),
        ('ü', 'u', '\u{0308}'), ('ý', 'y', '\u{0301}'), ('ÿ', 'y', '\u{0308}'),
        // Latin Extended-A common European letters
        ('Ā', 'A', '\u{0304}'), ('ā', 'a', '\u{0304}'), ('Ă', 'A', '\u{0306}'),
        ('ă', 'a', '\u{0306}'), ('Ą', 'A', '\u{0328}'), ('ą', 'a', '\u{0328}'),
        ('Ć', 'C', '\u{0301}'), ('ć', 'c', '\u{0301}'), ('Ĉ', 'C', '\u{0302}'),
        ('ĉ', 'c', '\u{0302}'), ('Ċ', 'C', '\u{0307}'), ('ċ', 'c', '\u{0307}'),
        ('Č', 'C', '\u{030C}'), ('č', 'c', '\u{030C}'), ('Ď', 'D', '\u{030C}'),
        ('ď', 'd', '\u{030C}'), ('Ē', 'E', '\u{0304}'), ('ē', 'e', '\u{0304}'),
        ('Ĕ', 'E', '\u{0306}'), ('ĕ', 'e', '\u{0306}'), ('Ė', 'E', '\u{0307}'),
        ('ė', 'e', '\u{0307}'), ('Ę', 'E', '\u{0328}'), ('ę', 'e', '\u{0328}'),
        ('Ě', 'E', '\u{030C}'), ('ě', 'e', '\u{030C}'), ('Ĝ', 'G', '\u{0302}'),
        ('ĝ', 'g', '\u{0302}'), ('Ğ', 'G', '\u{0306}'), ('ğ', 'g', '\u{0306}'),
        ('Ġ', 'G', '\u{0307}'), ('ġ', 'g', '\u{0307}'), ('Ģ', 'G', '\u{0327}'),
        ('ģ', 'g', '\u{0327}'), ('Ī', 'I', '\u{0304}'), ('ī', 'i', '\u{0304}'),
        ('Ĭ', 'I', '\u{0306}'), ('ĭ', 'i', '\u{0306}'), ('Į', 'I', '\u{0328}'),
        ('į', 'i', '\u{0328}'), ('İ', 'I', '\u{0307}'), ('Ķ', 'K', '\u{0327}'),
        ('ķ', 'k', '\u{0327}'), ('Ĺ', 'L', '\u{0301}'), ('ĺ', 'l', '\u{0301}'),
        ('Ļ', 'L', '\u{0327}'), ('ļ', 'l', '\u{0327}'), ('Ľ', 'L', '\u{030C}'),
        ('ľ', 'l', '\u{030C}'), ('Ń', 'N', '\u{0301}'), ('ń', 'n', '\u{0301}'),
        ('Ņ', 'N', '\u{0327}'), ('ņ', 'n', '\u{0327}'), ('Ň', 'N', '\u{030C}'),
        ('ň', 'n', '\u{030C}'), ('Ō', 'O', '\u{0304}'), ('ō', 'o', '\u{0304}'),
        ('Ŏ', 'O', '\u{0306}'), ('ŏ', 'o', '\u{0306}'), ('Ő', 'O', '\u{030B}'),
        ('ő', 'o', '\u{030B}'), ('Ŕ', 'R', '\u{0301}'), ('ŕ', 'r', '\u{0301}'),
        ('Ŗ', 'R', '\u{0327}'), ('ŗ', 'r', '\u{0327}'), ('Ř', 'R', '\u{030C}'),
        ('ř', 'r', '\u{030C}'), ('Ś', 'S', '\u{0301}'), ('ś', 's', '\u{0301}'),
        ('Ŝ', 'S', '\u{0302}'), ('ŝ', 's', '\u{0302}'), ('Ş', 'S', '\u{0327}'),
        ('ş', 's', '\u{0327}'), ('Š', 'S', '\u{030C}'), ('š', 's', '\u{030C}'),
        ('Ţ', 'T', '\u{0327}'), ('ţ', 't', '\u{0327}'), ('Ť', 'T', '\u{030C}'),
        ('ť', 't', '\u{030C}'), ('Ū', 'U', '\u{0304}'), ('ū', 'u', '\u{0304}'),
        ('Ŭ', 'U', '\u{0306}'), ('ŭ', 'u', '\u{0306}'), ('Ů', 'U', '\u{030A}'),
        ('ů', 'u', '\u{030A}'), ('Ű', 'U', '\u{030B}'), ('ű', 'u', '\u{030B}'),
        ('Ų', 'U', '\u{0328}'), ('ų', 'u', '\u{0328}'), ('Ŵ', 'W', '\u{0302}'),
        ('ŵ', 'w', '\u{0302}'), ('Ŷ', 'Y', '\u{0302}'), ('ŷ', 'y', '\u{0302}'),
        ('Ÿ', 'Y', '\u{0308}'), ('Ź', 'Z', '\u{0301}'), ('ź', 'z', '\u{0301}'),
        ('Ż', 'Z', '\u{0307}'), ('ż', 'z', '\u{0307}'), ('Ž', 'Z', '\u{030C}'),
        ('ž', 'z', '\u{030C}'),
        // Romanian comma-below
        ('Ș', 'S', '\u{0326}'), ('ș', 's', '\u{0326}'), ('Ț', 'T', '\u{0326}'),
        ('ț', 't', '\u{0326}'),
    ];
    let compat = matches!(form, "nfkc" | "nfkd" | "nfkcc");
    let compose = matches!(form, "nfc" | "nfkc" | "nfkcc");
    if !matches!(form, "nfc" | "nfd" | "nfkc" | "nfkd" | "nfkcc") {
        return Err(crate::errors::rc_err(
            198,
            format!("ustrnormalize(): invalid normalization form '{form}'"),
        ));
    }
    // Step 1: decompose (plus compatibility expansions when compat=true)
    let mut decomp: Vec<char> = Vec::with_capacity(s.len());
    for ch in s.chars() {
        if compat {
            match ch {
                '\u{00A0}' | '\u{2002}'..='\u{200A}' | '\u{202F}' | '\u{205F}' | '\u{3000}' => {
                    decomp.push(' ');
                    continue;
                }
                '\u{FB00}' => { decomp.extend(['f', 'f']); continue; }
                '\u{FB01}' => { decomp.extend(['f', 'i']); continue; }
                '\u{FB02}' => { decomp.extend(['f', 'l']); continue; }
                '\u{FB03}' => { decomp.extend(['f', 'f', 'i']); continue; }
                '\u{FB04}' => { decomp.extend(['f', 'f', 'l']); continue; }
                '\u{FF01}'..='\u{FF5E}' => {
                    if let Some(asc) = char::from_u32((ch as u32) - 0xFEE0) {
                        decomp.push(asc);
                        continue;
                    }
                }
                _ => {}
            }
        }
        if let Some(&(_, base, comb)) = DECOMP.iter().find(|&&(pre, _, _)| pre == ch) {
            decomp.push(base);
            decomp.push(comb);
        } else {
            decomp.push(ch);
        }
    }
    if !compose {
        return Ok(decomp.into_iter().collect());
    }
    // Step 2: canonical composition
    let mut out = String::with_capacity(decomp.len());
    let mut i = 0;
    while i < decomp.len() {
        let ch = decomp[i];
        if i + 1 < decomp.len() {
            if let Some(&(pre, _, _)) = DECOMP
                .iter()
                .find(|&&(_, base, comb)| base == ch && comb == decomp[i + 1])
            {
                out.push(pre);
                i += 2;
                continue;
            }
        }
        out.push(ch);
        i += 1;
    }
    if form == "nfkcc" {
        Ok(out.to_lowercase())
    } else {
        Ok(out)
    }
}

/// Stata `[D] Datetime` `clock(s1, s2 [, Y])`: parses date and/or time-of-day string
/// according to mask `s2` (`MDYhms`, `DMYhms`, `YMDhms`, `#MDhms#Y`, `hms#MDY`, `hms`, `hm`, etc.)
/// and returns milliseconds since 01jan1960 00:00:00.000.
pub(crate) fn parse_stata_clock_mask(
    s: &str,
    mask: &str,
    topyear: Option<i32>,
    allow_leap_sec: bool,
) -> Option<(f64, bool)> {
    let s = s.trim();
    if s.is_empty() {
        return None;
    }

    #[derive(Clone, Copy)]
    enum ClockSlot {
        Year(Option<i32>),
        Month,
        Day,
        Hour,
        Minute,
        Second,
        Skip,
    }

    // Parse mask left-to-right preserving exact order of date, time, and `#` skip slots.
    // Note: uppercase M = month, lowercase m = minute, h/H = hour, s/S = second, # = skip one token.
    let mut slots: Vec<ClockSlot> = Vec::new();
    let m_bytes = mask.as_bytes();
    let mut i = 0;
    while i < m_bytes.len() {
        let ch = m_bytes[i] as char;
        if ch.is_ascii_digit()
            && i + 2 < m_bytes.len()
            && (m_bytes[i + 1] as char).is_ascii_digit()
            && (m_bytes[i + 2] as char).eq_ignore_ascii_case(&'Y')
        {
            let century = ((ch as u8 - b'0') as i32 * 10 + (m_bytes[i + 1] - b'0') as i32) * 100;
            slots.push(ClockSlot::Year(Some(century)));
            i += 3;
            continue;
        }
        match ch {
            'Y' => slots.push(ClockSlot::Year(None)),
            'M' => slots.push(ClockSlot::Month),
            'D' => slots.push(ClockSlot::Day),
            'h' | 'H' => slots.push(ClockSlot::Hour),
            'm' => slots.push(ClockSlot::Minute),
            's' | 'S' => slots.push(ClockSlot::Second),
            '#' => slots.push(ClockSlot::Skip),
            _ => {}
        }
        i += 1;
    }
    if slots.is_empty() {
        return None;
    }

    // Tokenize input string: split on whitespace, `:`, `-`, `/`, `,`
    let mut raw_tokens: Vec<String> = Vec::new();
    let mut start: Option<usize> = None;
    for (idx, ch) in s.char_indices() {
        let sep = ch.is_whitespace() || matches!(ch, ':' | '-' | '/' | ',');
        if sep {
            if let Some(st) = start.take() {
                raw_tokens.push(s[st..idx].to_string());
            }
        } else if start.is_none() {
            start = Some(idx);
        }
    }
    if let Some(st) = start {
        raw_tokens.push(s[st..].to_string());
    }
    if raw_tokens.is_empty() {
        return None;
    }

    // Check optional trailing AM/PM marker
    let mut am_pm: Option<bool> = None; // Some(true) = PM, Some(false) = AM
    if let Some(last) = raw_tokens.last() {
        let low = last.to_ascii_lowercase();
        if low == "am" || low == "a.m." {
            am_pm = Some(false);
            raw_tokens.pop();
        } else if low == "pm" || low == "p.m." {
            am_pm = Some(true);
            raw_tokens.pop();
        }
    }

    // If fewer tokens than slots (e.g. `"12may1998 14:35:15"`, `"2021.01.01 15:00"`, or
    // `"08:30:25 UTC 01252016"`), expand glued alpha/digit, multi-dot, and 8-digit date tokens.
    if raw_tokens.len() < slots.len() {
        let mut expanded: Vec<String> = Vec::with_capacity(slots.len());
        for tok in &raw_tokens {
            let dot_count = tok.bytes().filter(|&b| b == b'.').count();
            if dot_count >= 2 {
                for part in tok.split('.').filter(|p| !p.is_empty()) {
                    expanded.push(part.to_string());
                }
                continue;
            }
            let mut cur = String::new();
            let mut cur_is_num = false;
            for ch in tok.chars() {
                let is_num = ch.is_ascii_digit() || ch == '.';
                if !cur.is_empty() && is_num != cur_is_num {
                    expanded.push(std::mem::take(&mut cur));
                }
                cur_is_num = is_num;
                cur.push(ch);
            }
            if !cur.is_empty() {
                expanded.push(cur);
            }
        }
        raw_tokens = expanded;
    }

    // Expand an 8-digit glued date token (e.g., `20160125` or `01252016`) when needed.
    if raw_tokens.len() + 2 == slots.len() {
        let mut expanded: Vec<String> = Vec::with_capacity(slots.len());
        let mut split_done = false;
        for (idx, tok) in raw_tokens.iter().enumerate() {
            if !split_done
                && tok.len() == 8
                && tok.bytes().all(|b| b.is_ascii_digit())
                && idx + 2 < slots.len()
            {
                let triple = (slots[idx], slots[idx + 1], slots[idx + 2]);
                match triple {
                    (ClockSlot::Year(_), ClockSlot::Month, ClockSlot::Day) => {
                        expanded.push(tok[0..4].to_string());
                        expanded.push(tok[4..6].to_string());
                        expanded.push(tok[6..8].to_string());
                        split_done = true;
                        continue;
                    }
                    (ClockSlot::Month, ClockSlot::Day, ClockSlot::Year(_))
                    | (ClockSlot::Day, ClockSlot::Month, ClockSlot::Year(_)) => {
                        expanded.push(tok[0..2].to_string());
                        expanded.push(tok[2..4].to_string());
                        expanded.push(tok[4..8].to_string());
                        split_done = true;
                        continue;
                    }
                    _ => {}
                }
            }
            expanded.push(tok.clone());
        }
        raw_tokens = expanded;
    }

    // Expand a fully glued all-digit datetime token (e.g. `20060125110215` for `YMDhms`).
    if raw_tokens.len() == 1
        && raw_tokens[0].bytes().all(|b| b.is_ascii_digit())
        && slots.len() >= 2
    {
        let raw = &raw_tokens[0];
        let widths: Vec<usize> = slots
            .iter()
            .map(|sl| match sl {
                ClockSlot::Year(Some(_)) => 2,
                ClockSlot::Year(None) => 4,
                _ => 2,
            })
            .collect();
        let total_w: usize = widths.iter().sum();
        if raw.len() == total_w {
            let mut pos = 0usize;
            let mut expanded = Vec::with_capacity(slots.len());
            for w in widths {
                expanded.push(raw[pos..pos + w].to_string());
                pos += w;
            }
            raw_tokens = expanded;
        }
    }

    if raw_tokens.len() != slots.len() {
        return None;
    }

    let parse_month = |tok: &str| -> Option<i32> {
        if let Ok(m) = tok.parse::<i32>() {
            return Some(m);
        }
        let low = tok.to_ascii_lowercase();
        let m = if low.starts_with("jan") {
            1
        } else if low.starts_with("feb") {
            2
        } else if low.starts_with("mar") {
            3
        } else if low.starts_with("apr") {
            4
        } else if low.starts_with("may") {
            5
        } else if low.starts_with("jun") {
            6
        } else if low.starts_with("jul") {
            7
        } else if low.starts_with("aug") {
            8
        } else if low.starts_with("sep") {
            9
        } else if low.starts_with("oct") {
            10
        } else if low.starts_with("nov") {
            11
        } else if low.starts_with("dec") {
            12
        } else {
            return None;
        };
        Some(m)
    };

    let mut has_date = false;
    let mut year_v: Option<i32> = None;
    let mut month_v: Option<i32> = None;
    let mut day_v: Option<i32> = None;
    let mut hours = 0.0f64;
    let mut mins = 0.0f64;
    let mut secs = 0.0f64;

    for (slot, tok) in slots.iter().zip(raw_tokens.iter()) {
        match *slot {
            ClockSlot::Skip => {}
            ClockSlot::Year(century_prefix) => {
                has_date = true;
                let mut y = tok.parse::<i32>().ok()?;
                if tok.len() <= 2 && y < 100 {
                    if let Some(cp) = century_prefix {
                        y += cp;
                    } else {
                        let ty = topyear?;
                        let base = (ty / 100) * 100;
                        y = if base + y <= ty {
                            base + y
                        } else {
                            base - 100 + y
                        };
                    }
                }
                year_v = Some(y);
            }
            ClockSlot::Month => {
                has_date = true;
                month_v = Some(parse_month(tok)?);
            }
            ClockSlot::Day => {
                has_date = true;
                day_v = Some(tok.parse::<i32>().ok()?);
            }
            ClockSlot::Hour => {
                hours = tok.parse::<f64>().ok()?;
            }
            ClockSlot::Minute => {
                mins = tok.parse::<f64>().ok()?;
            }
            ClockSlot::Second => {
                secs = tok.parse::<f64>().ok()?;
            }
        }
    }

    let days = if has_date {
        stata_mdy(month_v.unwrap_or(1), day_v.unwrap_or(1), year_v.unwrap_or(1960))?
    } else {
        0.0
    };

    if let Some(is_pm) = am_pm {
        if is_pm && hours < 12.0 {
            hours += 12.0;
        } else if !is_pm && (hours - 12.0).abs() < 1e-9 {
            hours = 0.0;
        }
    }
    let valid_leap_sec = allow_leap_sec
        && (secs - 60.0 >= 0.0 && secs < 61.0)
        && (hours - 23.0).abs() < 1e-9
        && (mins - 59.0).abs() < 1e-9
        && UTC_LEAP_SECOND_DAYS.iter().any(|&ld| (ld - days).abs() < 1e-9);
    if !(0.0..24.0).contains(&hours)
        || !(0.0..60.0).contains(&mins)
        || (!(0.0..60.0).contains(&secs) && !valid_leap_sec)
    {
        return None;
    }
    Some((
        days * 86_400_000.0 + ((hours * 60.0 + mins) * 60.0 + secs) * 1000.0,
        valid_leap_sec,
    ))
}

pub(crate) fn stata_mdy(m: i32, d: i32, y: i32) -> Option<f64> {
    if !(1..=12).contains(&m) || !(1..=31).contains(&d) {
        return None;
    }
    // Reject impossible calendar dates (e.g. 30feb2023, 31apr2024): Stata returns missing
    let leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    let days_in_month = match m {
        2 => {
            if leap {
                29
            } else {
                28
            }
        }
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    };
    if d > days_in_month {
        return None;
    }
    // Howard Hinnant's civil-from-days algorithm shifted to Stata epoch 1960-01-01 (day 0)
    let y_adj = y - i32::from(m <= 2);
    let era = y_adj.div_euclid(400);
    let yoe = (y_adj - era * 400) as u32;
    let m_u = m as u32;
    let d_u = d as u32;
    let doy = (153 * (if m_u > 2 { m_u - 3 } else { m_u + 9 }) + 2) / 5 + d_u - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    let days_since_0000 = (era as i64) * 146_097 + (doe as i64);
    // 1960-01-01 is day 715_815 in Hinnant's March-0000 epoch
    Some((days_since_0000 - 715_815) as f64)
}

pub(crate) fn stata_days_to_ymd(stata_day: i64) -> (i32, i32, i32) {
    let z = stata_day + 715_815;
    let era = z.div_euclid(146_097);
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let y = (yoe as i64) + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y_final = y + i64::from(m <= 2);
    (y_final as i32, m as i32, d as i32)
}

fn parse_stata_td(s: &str) -> Option<f64> {
    let months = [
        ("jan", 1), ("feb", 2), ("mar", 3), ("apr", 4),
        ("may", 5), ("jun", 6), ("jul", 7), ("aug", 8),
        ("sep", 9), ("oct", 10), ("nov", 11), ("dec", 12),
    ];
    for (mstr, mnum) in months {
        if let Some(pos) = s.find(mstr) {
            let d: i32 = s[..pos].trim().parse().ok()?;
            let y: i32 = s[pos + 3..].trim().parse().ok()?;
            return stata_mdy(mnum, d, y);
        }
    }
    None
}

fn numeric_arg(values: &[Cell], index: usize) -> Result<Option<f64>, String> {
    let Some(value) = values.get(index) else {
        return Err(format!("missing argument {}", index + 1));
    };
    match value {
        Cell::Number(value) => Ok(Some(*value)),
        Cell::Missing | Cell::ExtendedMissing(_) => Ok(None),
        Cell::String(_) => Err("expected numeric argument".to_string()),
    }
}

pub(crate) fn stata_wildcard_match(text: &str, pattern: &str) -> bool {
    let t: Vec<char> = text.chars().collect();
    let p: Vec<char> = pattern.chars().collect();
    let (mut ti, mut pi) = (0usize, 0usize);
    let mut star_pi: Option<usize> = None;
    let mut star_ti = 0usize;
    while ti < t.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi] == t[ti]) {
            ti += 1;
            pi += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star_pi = Some(pi);
            star_ti = ti;
            pi += 1;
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

fn resolve_est_coef(is_se: bool, term: &str, env: &EvalEnv<'_>) -> Option<f64> {
    let raw_term = term.trim();
    if raw_term.is_empty() {
        return None;
    }

    let mut eq_order: Vec<String> = Vec::new();
    if let Some(b_mat) = env.e_matrices.and_then(|m| m.get("b")) {
        for eq in &b_mat.col_eqs {
            let e = eq.trim();
            if !e.is_empty() && e != "_" && !eq_order.iter().any(|x| x == e) {
                eq_order.push(e.to_string());
            }
        }
    }
    if eq_order.is_empty() {
        if let Some(reg) = env.last_regression {
            for pn in reg.param_names() {
                if let Some((eq, _)) = pn.split_once(':') {
                    let e = eq.trim();
                    if !e.is_empty() && e != "_" && !eq_order.iter().any(|x| x == e) {
                        eq_order.push(e.to_string());
                    }
                }
            }
        }
    }

    let expanded_hash_eq: Option<String> =
        raw_term.split_once(':').and_then(|(eq_raw, rest)| {
            let idx_str = eq_raw.trim().strip_prefix('#')?;
            let k = idx_str.parse::<usize>().ok().filter(|&k| k >= 1)?;
            if eq_order.is_empty() {
                (k == 1).then(|| rest.trim().to_string())
            } else {
                eq_order.get(k - 1).map(|eq| format!("{eq}:{}", rest.trim()))
            }
        });
    let primary = expanded_hash_eq.as_deref().unwrap_or(raw_term);

    let mut candidates: Vec<String> = vec![primary.to_string()];
    if let Some(anc) = primary.strip_prefix("/:") {
        candidates.push(format!("/{anc}"));
        candidates.push(format!("{anc}:_cons"));
    } else if let Some(anc) = primary.strip_prefix('/') {
        if !anc.contains(':') && !anc.contains('#') {
            candidates.push(format!("/:{anc}"));
            candidates.push(format!("{anc}:_cons"));
        }
    } else if let Some(anc) = primary.strip_suffix(":_cons") {
        if !anc.is_empty() && !anc.contains(':') {
            candidates.push(format!("/{anc}"));
            candidates.push(format!("/:{anc}"));
        }
    }
    if !primary.contains(':') && !primary.starts_with('/') {
        for eq in &eq_order {
            if eq != "/" {
                candidates.push(format!("{eq}:{primary}"));
                break;
            }
        }
    }

    let map = if is_se { env.se_coefs } else { env.b_coefs };
    if let Some(m) = map {
        for cand in &candidates {
            if let Some(&v) = m.get(cand.as_str()) {
                return Some(v);
            }
            let target_canon = canonicalize_est_term(cand);
            let mut matched: Option<(&str, f64)> = None;
            for (k, &v) in m {
                if k.eq_ignore_ascii_case(cand) || canonicalize_est_term(k) == target_canon {
                    if matched.is_none_or(|(prev_k, _)| k.as_str() < prev_k) {
                        matched = Some((k.as_str(), v));
                    }
                }
            }
            if let Some((_, v)) = matched {
                return Some(v);
            }
        }
    }

    let b_mat = env.e_matrices.and_then(|m| m.get("b"))?;
    let v_mat = if is_se {
        Some(env.e_matrices.and_then(|m| m.get("V"))?)
    } else {
        None
    };
    let n_cols = b_mat.cols;
    for cand in &candidates {
        let target_canon = canonicalize_est_term(cand);
        for j in 0..n_cols {
            let eq = b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
            let nm = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
            let full = if !eq.is_empty() && eq != "_" {
                format!("{eq}:{nm}")
            } else {
                nm.to_string()
            };
            if full == *cand
                || full.eq_ignore_ascii_case(cand)
                || canonicalize_est_term(&full) == target_canon
            {
                return if let Some(vm) = v_mat {
                    vm.data
                        .get(j * vm.cols + j)
                        .map(|&vv| vv.max(0.0).sqrt())
                } else {
                    b_mat.data.get(j).copied()
                };
            }
        }
    }
    None
}

fn canonicalize_est_term(term: &str) -> Vec<String> {
    let trimmed_term = term.trim();
    let (eq_opt, body) = if let Some((eq, rest)) = trimmed_term.split_once(':') {
        (Some(eq.trim().to_ascii_lowercase()), rest.trim())
    } else if let Some(rest) = trimmed_term.strip_prefix('[') {
        if let Some((eq, body)) = rest.split_once(']') {
            (Some(eq.trim().to_ascii_lowercase()), body.trim())
        } else {
            (None, trimmed_term)
        }
    } else if trimmed_term.starts_with('/') {
        if let Some((eq, body)) = trimmed_term.split_once('#') {
            (Some(eq.trim().to_ascii_lowercase()), body.trim())
        } else {
            (None, trimmed_term)
        }
    } else {
        (None, trimmed_term)
    };
    let mut parts: Vec<String> = body
        .split('#')
        .filter(|s| !s.is_empty())
        .map(|part| {
            let trimmed = part.trim();
            let stripped = trimmed
                .strip_prefix("c.")
                .or_else(|| trimmed.strip_prefix("C."))
                .unwrap_or(trimmed);
            let low = stripped.to_ascii_lowercase();
            // Normalize Stata base-level aliases (e.g., 1bn.Class -> 1.Class, 0b.sex -> 0.sex)
            if let Some((lvl, var)) = low.split_once('.') {
                let norm_lvl = lvl
                    .strip_suffix("bn")
                    .or_else(|| lvl.strip_suffix('b'))
                    .unwrap_or(lvl);
                if !norm_lvl.is_empty() && norm_lvl.bytes().all(|b| b.is_ascii_digit() || b == b'-') {
                    return format!("{norm_lvl}.{var}");
                }
            }
            low
        })
        .collect();
    parts.sort();
    if let Some(eq) = eq_opt {
        parts.insert(0, format!("@{eq}:"));
    }
    parts
}

pub fn format_with_stata_fmt(val: f64, fmt: &str) -> String {
    format_with_stata_fmt_in_dir(val, fmt, None)
}

pub fn format_with_stata_fmt_in_dir(val: f64, fmt: &str, dir: Option<&Path>) -> String {
    let f = fmt.trim();
    let Some(body) = f.strip_prefix('%') else {
        return String::new();
    };
    let body = body.strip_prefix('-').unwrap_or(body);
    let body_low = body.to_ascii_lowercase();
    if body_low.starts_with("td") || body_low.starts_with("tc") || body_low == "d" {
        if !val.is_finite() {
            return ".".to_string();
        }
        let is_big_tc = body.starts_with("tC");
        let is_tc = is_big_tc || body_low.starts_with("tc");
        let (day_num, sec_of_day, ms_of_sec) = if is_big_tc {
            let mut offset = 0.0_f64;
            let mut leap_day: Option<(i64, i64)> = None;
            for (i, &ls_day) in UTC_LEAP_SECOND_DAYS.iter().enumerate() {
                let start = (ls_day + 1.0) * 86_400_000.0 + (i as f64) * 1000.0;
                let end = start + 1000.0;
                if val >= end {
                    offset += 1000.0;
                } else if val >= start {
                    let ms = (val - start).floor().clamp(0.0, 999.0) as i64;
                    leap_day = Some((ls_day.floor() as i64, ms));
                    break;
                } else {
                    break;
                }
            }
            if let Some((ld, ms)) = leap_day {
                (ld, 86_400i64, ms)
            } else {
                let total_ms = (val - offset).floor() as i64;
                let total_secs = total_ms.div_euclid(1000);
                let ms = total_ms.rem_euclid(1000);
                (total_secs.div_euclid(86_400), total_secs.rem_euclid(86_400), ms)
            }
        } else if is_tc {
            let total_ms = val.floor() as i64;
            let total_secs = total_ms.div_euclid(1000);
            let ms = total_ms.rem_euclid(1000);
            (total_secs.div_euclid(86_400), total_secs.rem_euclid(86_400), ms)
        } else {
            (val.floor() as i64, 0i64, 0i64)
        };
        // Stata daily date: 0 = 01jan1960; civil_from_days(z) uses 1970-01-01 = 0, so shift by -3653.
        let unix_days = day_num - 3653;
        let z = unix_days + 719468;
        let era = if z >= 0 { z } else { z - 146096 } / 146097;
        let doe = (z - era * 146097) as u64;
        let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        let y = (yoe as i64) + era * 400;
        let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
        let mp = (5 * doy + 2) / 153;
        let d = doy - (153 * mp + 2) / 5 + 1;
        let m = if mp < 10 { mp + 3 } else { mp - 9 };
        let year = y + if m <= 2 { 1 } else { 0 };
        // Day of week: 1970-01-01 was Thursday (4)
        let dow = (unix_days + 4).rem_euclid(7) as usize;
        const MON_LOWER: [&str; 12] = [
            "jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec",
        ];
        const MON_CAP: [&str; 12] = [
            "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
        ];
        const MONTH_FULL: [&str; 12] = [
            "January", "February", "March", "April", "May", "June",
            "July", "August", "September", "October", "November", "December",
        ];
        const DAY_SHORT: [&str; 7] = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"];
        const DAY_FULL: [&str; 7] = [
            "Sunday", "Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday",
        ];
        let mi = (m as usize).saturating_sub(1).min(11);
        let (hour24, minute, second) = if sec_of_day == 86_400 {
            (23, 59, 60)
        } else {
            (sec_of_day / 3600, (sec_of_day % 3600) / 60, sec_of_day % 60)
        };
        let hour12 = match hour24 % 12 {
            0 => 12,
            h => h,
        };
        let is_pm = hour24 >= 12;
        let custom = if (body_low.starts_with("td") || body_low.starts_with("tc")) && body.len() > 2 {
            body[2..].trim()
        } else {
            ""
        };
        if custom.is_empty() {
            return if is_tc {
                format!("{d:02}{}{year:04} {hour24:02}:{minute:02}:{second:02}", MON_LOWER[mi])
            } else {
                format!("{d:02}{}{year:04}", MON_LOWER[mi])
            };
        }
        // Render Stata %td / %tc format template tokens
        let mut out = String::new();
        let mut i = 0;
        let len = custom.len();
        while i < len {
            let rem = &custom[i..];
            if rem.starts_with("Month") {
                out.push_str(MONTH_FULL[mi]);
                i += 5;
            } else if rem.starts_with("month") {
                out.push_str(&MONTH_FULL[mi].to_ascii_lowercase());
                i += 5;
            } else if rem.starts_with("CCYY") {
                out.push_str(&format!("{year:04}"));
                i += 4;
            } else if rem.starts_with("Mon") {
                out.push_str(MON_CAP[mi]);
                i += 3;
            } else if rem.starts_with("mon") {
                out.push_str(MON_LOWER[mi]);
                i += 3;
            } else if rem.starts_with("Dayname") {
                out.push_str(DAY_FULL[dow]);
                i += 7;
            } else if rem.starts_with("dayname") {
                out.push_str(&DAY_FULL[dow].to_ascii_lowercase());
                i += 7;
            } else if rem.starts_with("Day") {
                out.push_str(DAY_SHORT[dow]);
                i += 3;
            } else if rem.starts_with("day") {
                out.push_str(&DAY_SHORT[dow].to_ascii_lowercase());
                i += 3;
            } else if rem.starts_with("DD") {
                out.push_str(&format!("{d:02}"));
                i += 2;
            } else if rem.starts_with("dd") {
                out.push_str(&format!("{d}"));
                i += 2;
            } else if rem.starts_with("NN") {
                out.push_str(&format!("{m:02}"));
                i += 2;
            } else if rem.starts_with("nn") {
                out.push_str(&format!("{m}"));
                i += 2;
            } else if rem.starts_with("YY") {
                out.push_str(&format!("{:02}", year.rem_euclid(100)));
                i += 2;
            } else if rem.starts_with("HH") {
                out.push_str(&format!("{hour24:02}"));
                i += 2;
            } else if rem.starts_with("hh") {
                out.push_str(&format!("{hour12}"));
                i += 2;
            } else if rem.starts_with("MM") {
                out.push_str(&format!("{minute:02}"));
                i += 2;
            } else if rem.starts_with("SS") {
                out.push_str(&format!("{second:02}"));
                i += 2;
            } else if rem.starts_with("sss") {
                out.push_str(&format!("{ms_of_sec:03}"));
                i += 3;
            } else if rem.starts_with("ss") {
                out.push_str(&format!("{:02}", ms_of_sec / 10));
                i += 2;
            } else if rem.starts_with('s') && out.ends_with('.') {
                out.push_str(&format!("{}", ms_of_sec / 100));
                i += 1;
            } else if (rem.starts_with("am") || rem.starts_with("AM"))
                && !custom[..i]
                    .chars()
                    .next_back()
                    .is_some_and(|c| c.is_ascii_alphabetic())
                && !rem[2..]
                    .chars()
                    .next()
                    .is_some_and(|c| c.is_ascii_alphabetic())
            {
                let upper = rem.starts_with("AM");
                out.push_str(match (upper, is_pm) {
                    (false, false) => "am",
                    (false, true) => "pm",
                    (true, false) => "AM",
                    (true, true) => "PM",
                });
                i += 2;
            } else {
                let ch = rem.chars().next().unwrap();
                out.push(if ch == '_' { ' ' } else { ch });
                i += ch.len_utf8();
            }
        }
        return out;
    }
    if body_low.starts_with("tb") {
        if !val.is_finite() {
            return ".".to_string();
        }
        let (cname, detail_opt) = match body[2..].split_once(':') {
            Some((c, d)) => (c.trim(), Some(d.trim())),
            None => (body[2..].trim(), None),
        };
        let cal_opt = dir.and_then(|d| load_stbcal_from_dir(cname, d));
        if let Some(cal) = cal_opt {
            if let Some(td) = cal.dofb(val) {
                let td_fmt = match detail_opt {
                    Some(d) if !d.is_empty() => format!("%td{d}"),
                    _ => "%td".to_string(),
                };
                return format_with_stata_fmt(td, &td_fmt);
            }
        }
        return format!("{val}");
    }
    if body_low.starts_with("tm") {
        if !val.is_finite() {
            return ".".to_string();
        }
        let m_total = val.floor() as i64;
        let year = 1960 + m_total.div_euclid(12);
        let month = m_total.rem_euclid(12) + 1;
        return format!("{year:04}m{month}");
    }
    if body_low.starts_with("tq") {
        if !val.is_finite() {
            return ".".to_string();
        }
        let q_total = val.floor() as i64;
        let year = 1960 + q_total.div_euclid(4);
        let q = q_total.rem_euclid(4) + 1;
        return format!("{year:04}q{q}");
    }
    if body_low.starts_with("th") {
        if !val.is_finite() {
            return ".".to_string();
        }
        let h_total = val.floor() as i64;
        let year = 1960 + h_total.div_euclid(2);
        let h = h_total.rem_euclid(2) + 1;
        return format!("{year:04}h{h}");
    }
    if body_low.starts_with("tw") {
        if !val.is_finite() {
            return ".".to_string();
        }
        let w_total = val.floor() as i64;
        let year = 1960 + w_total.div_euclid(52);
        let w = w_total.rem_euclid(52) + 1;
        return format!("{year:04}w{w}");
    }
    if body_low.starts_with("ty") {
        if !val.is_finite() {
            return ".".to_string();
        }
        return format!("{:04}", val.floor() as i64);
    }
    let leading_zero = body.starts_with('0');
    let body = body.strip_prefix('0').unwrap_or(body);
    let commas = body.ends_with('c') || body.ends_with('C');
    let body = if commas { &body[..body.len() - 1] } else { body };
    let Some(last_ch) = body.chars().last() else {
        return String::new();
    };
    let spec = last_ch.to_ascii_lowercase();
    if !matches!(spec, 'f' | 'g' | 'e' | 'x') {
        return String::new();
    }
    let num_part = &body[..body.len() - 1];
    if num_part.is_empty() || !num_part.chars().all(|c| c.is_ascii_digit() || c == '.') {
        return String::new();
    }
    let (width, decimals) = match num_part.split_once('.') {
        Some((w, d)) => (
            w.parse::<usize>().unwrap_or(9),
            d.parse::<usize>().unwrap_or(0),
        ),
        None => (num_part.parse::<usize>().unwrap_or(9), 0),
    };

    let raw = match spec {
        'f' => {
            let s = format!("{val:.decimals$}");
            if leading_zero && s.len() < width {
                if let Some(rest) = s.strip_prefix('-') {
                    let pad = width - s.len();
                    format!("-{}{rest}", "0".repeat(pad))
                } else {
                    let pad = width - s.len();
                    format!("{}{s}", "0".repeat(pad))
                }
            } else {
                s
            }
        }
        'e' => format!("{val:.decimals$e}"),
        'x' => format_stata_hex_float(val),
        _ => {
            // 'g': Stata `%w.0g` prints as many significant digits as fit cleanly (up to width);
            // `%w.dg` (d > 0) formats with up to `d` decimals trimming trailing zeros.
            if decimals == 0 {
                if val == 0.0 {
                    "0".to_string()
                } else {
                    let sig = width.saturating_sub(2).clamp(6, 15);
                    let e = val.abs().log10().floor() as i32;
                    if e < -5 || e >= sig as i32 {
                        // Stata `%w.0g` scientific notation reserves 7 chars (`-`, lead digit, `.`, `e±dd`)
                        // so total width stays within `w` (e.g. `%12.0g` -> 5 decimals: `2.10470e-06`).
                        let sci_dec = width.saturating_sub(7).clamp(1, 14);
                        let s = format!("{val:.*e}", sci_dec);
                        let (m, ex) = s.split_at(s.find('e').unwrap());
                        let exp: i32 = ex[1..].parse().unwrap_or(0);
                        format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
                    } else {
                        let dp = ((sig as i32 - 1 - e).max(0) as usize).min(sig);
                        let s = format!("{val:.dp$}");
                        let trimmed = if s.contains('.') {
                            s.trim_end_matches('0').trim_end_matches('.')
                        } else {
                            s.as_str()
                        };
                        if !leading_zero {
                            if let Some(after) = trimmed.strip_prefix("0.") {
                                format!(".{after}")
                            } else if let Some(after) = trimmed.strip_prefix("-0.") {
                                format!("-.{after}")
                            } else {
                                trimmed.to_string()
                            }
                        } else {
                            trimmed.to_string()
                        }
                    }
                }
            } else if val == 0.0 {
                "0".to_string()
            } else {
                // Stata `%w.dg` (d > 0): `d` significant digits, using fixed notation when
                // the integer part fits cleanly and scientific notation for very small/large values.
                let e = val.abs().log10().floor() as i32;
                let max_int_digits = width.saturating_sub(if val < 0.0 { 1 } else { 0 }).max(decimals);
                if e < -4 || (e >= max_int_digits as i32) {
                    let sci_dec = decimals.saturating_sub(1);
                    let s = format!("{val:.*e}", sci_dec);
                    let (m, ex) = s.split_at(s.find('e').unwrap());
                    let exp: i32 = ex[1..].parse().unwrap_or(0);
                    format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
                } else {
                    let dp = (decimals as i32 - 1 - e).max(0) as usize;
                    let s = format!("{val:.dp$}");
                    if s.contains('.') {
                        s.trim_end_matches('0').trim_end_matches('.').to_string()
                    } else {
                        s
                    }
                }
            }
        }
    };
    if !commas {
        return raw;
    }
    let (sign, rest) = if let Some(r) = raw.strip_prefix('-') {
        ("-", r)
    } else {
        ("", raw.as_str())
    };
    let (int_part, frac_part) = match rest.split_once('.') {
        Some((i, fr)) => (i, Some(fr)),
        None => (rest, None),
    };
    let mut with_commas = String::with_capacity(int_part.len() + int_part.len() / 3);
    let len = int_part.len();
    for (idx, ch) in int_part.chars().enumerate() {
        if idx > 0 && (len - idx).is_multiple_of(3) {
            with_commas.push(',');
        }
        with_commas.push(ch);
    }
    match frac_part {
        Some(fr) => format!("{sign}{with_commas}.{fr}"),
        None => format!("{sign}{with_commas}"),
    }
}

/// Matches `pat` against `s` using `regex::Regex`, adding support for leading
/// lookbehind `(?<=...)` / `(?<!...)` and trailing lookahead `(?=...)` / `(?!...)`
/// assertions used by Stata ICU `ustrregexm()` patterns.
pub(crate) fn regex_match_with_lookaround(
    s: &str,
    pat: &str,
    case_insensitive: bool,
) -> Result<Option<Vec<String>>, String> {
    Ok(regex_match_with_lookaround_named(s, pat, case_insensitive)?.map(|(caps, _)| caps))
}

pub(crate) type RegexMatchCaptures = (Vec<String>, HashMap<String, String>);

pub(crate) fn regex_match_with_lookaround_named(
    s: &str,
    pat: &str,
    case_insensitive: bool,
) -> Result<Option<RegexMatchCaptures>, String> {
    let find_matching_paren = |text: &str, open_idx: usize| -> Option<usize> {
        let bytes = text.as_bytes();
        let mut depth = 0usize;
        let mut in_class = false;
        let mut i = open_idx;
        while i < bytes.len() {
            if bytes[i] == b'\\' {
                i += 2;
                continue;
            }
            if in_class {
                if bytes[i] == b']' {
                    in_class = false;
                }
            } else {
                match bytes[i] {
                    b'[' => in_class = true,
                    b'(' => depth += 1,
                    b')' => {
                        depth -= 1;
                        if depth == 0 {
                            return Some(i);
                        }
                    }
                    _ => {}
                }
            }
            i += 1;
        }
        None
    };

    let mut core = pat;
    // Parse optional leading lookbehind (?<=...) or (?<!...)
    let mut lookbehind: Option<(bool, String)> = None;
    if core.starts_with("(?<=") || core.starts_with("(?<!") {
        let positive = core.starts_with("(?<=");
        if let Some(close) = find_matching_paren(core, 0) {
            lookbehind = Some((positive, core[4..close].to_string()));
            core = &core[close + 1..];
        }
    }
    // Parse optional trailing lookahead (?=...) or (?!...)
    let mut lookahead: Option<(bool, String)> = None;
    if core.ends_with(')') {
        // Find matching '(' for the final ')'
        let bytes = core.as_bytes();
        let mut depth = 0usize;
        let mut open_idx = None;
        let mut i = bytes.len();
        while i > 0 {
            i -= 1;
            // Count preceding backslashes to detect escaped parens
            let mut bs = 0usize;
            let mut k = i;
            while k > 0 && bytes[k - 1] == b'\\' {
                bs += 1;
                k -= 1;
            }
            if bs % 2 == 1 {
                continue;
            }
            if bytes[i] == b')' {
                depth += 1;
            } else if bytes[i] == b'(' {
                depth -= 1;
                if depth == 0 {
                    open_idx = Some(i);
                    break;
                }
            }
        }
        if let Some(oi) = open_idx {
            let tail = &core[oi..];
            if tail.starts_with("(?=") || tail.starts_with("(?!") {
                let positive = tail.starts_with("(?=");
                lookahead = Some((positive, tail[3..tail.len() - 1].to_string()));
                core = &core[..oi];
            }
        }
    }

    // Handle interior positive/negative lookahead (?=...) / (?!...) such as `^* require (?=\d)(.*)$`.
    if lookbehind.is_none() && lookahead.is_none() {
        let la_pos = core.find("(?=").into_iter().chain(core.find("(?!")).min();
        if let Some(pos) = la_pos {
            if let Some(close) = find_matching_paren(core, pos) {
                let positive = core[pos..].starts_with("(?=");
                let prefix = &core[..pos];
                let la_body = &core[pos + 3..close];
                let suffix = &core[close + 1..];
                let pre_re = regex::RegexBuilder::new(prefix)
                    .case_insensitive(case_insensitive)
                    .build()
                    .map_err(|e| e.to_string())?;
                let la_re = regex::RegexBuilder::new(&format!(r"\A(?:{la_body})"))
                    .case_insensitive(case_insensitive)
                    .build()
                    .map_err(|e| e.to_string())?;
                let suf_re = regex::RegexBuilder::new(&format!(r"\A(?:{suffix})"))
                    .case_insensitive(case_insensitive)
                    .build()
                    .map_err(|e| e.to_string())?;
                for caps in pre_re.captures_iter(s) {
                    let Some(m0) = caps.get(0) else { continue };
                    let mid = m0.end();
                    let tail = &s[mid..];
                    if la_re.is_match(tail) != positive {
                        continue;
                    }
                    if let Some(scaps) = suf_re.captures(tail) {
                        let sm0 = scaps.get(0).unwrap();
                        let mut out = vec![s[m0.start()..mid + sm0.end()].to_string()];
                        for i in 1..caps.len() {
                            out.push(caps.get(i).map(|m| m.as_str().to_string()).unwrap_or_default());
                        }
                        for i in 1..scaps.len() {
                            out.push(scaps.get(i).map(|m| m.as_str().to_string()).unwrap_or_default());
                        }
                        let mut named = HashMap::new();
                        for cname in pre_re.capture_names().flatten() {
                            if let Some(g) = caps.name(cname) {
                                named.insert(cname.to_string(), g.as_str().to_string());
                            }
                        }
                        for cname in suf_re.capture_names().flatten() {
                            if let Some(g) = scaps.name(cname) {
                                named.insert(cname.to_string(), g.as_str().to_string());
                            }
                        }
                        return Ok(Some((out, named)));
                    }
                }
                return Ok(None);
            }
        }
    }

    let core_re = regex::RegexBuilder::new(core)
        .case_insensitive(case_insensitive)
        .build()
        .map_err(|e| e.to_string())?;

    if lookbehind.is_none() && lookahead.is_none() {
        return Ok(core_re.captures(s).map(|caps| {
            let positional: Vec<String> = (0..caps.len())
                .map(|i| caps.get(i).map(|m| m.as_str().to_string()).unwrap_or_default())
                .collect();
            let mut named = HashMap::new();
            for cname in core_re.capture_names().flatten() {
                if let Some(g) = caps.name(cname) {
                    named.insert(cname.to_string(), g.as_str().to_string());
                }
            }
            (positional, named)
        }));
    }

    let lb_re = match lookbehind {
        Some((pos, ref p)) => {
            let anchored = format!("(?:{p})$");
            let re = regex::RegexBuilder::new(&anchored)
                .case_insensitive(case_insensitive)
                .build()
                .map_err(|e| e.to_string())?;
            Some((pos, re))
        }
        None => None,
    };
    let la_re = match lookahead {
        Some((pos, ref p)) => {
            let anchored = format!("^(?:{p})");
            let re = regex::RegexBuilder::new(&anchored)
                .case_insensitive(case_insensitive)
                .build()
                .map_err(|e| e.to_string())?;
            Some((pos, re))
        }
        None => None,
    };

    // Scan from every char boundary so overlapping matches can satisfy look-around.
    let mut start = 0usize;
    while start <= s.len() {
        let Some(caps) = core_re.captures_at(s, start) else {
            break;
        };
        let m = caps.get(0).unwrap();
        let lb_ok = match &lb_re {
            Some((pos, re)) => re.is_match(&s[..m.start()]) == *pos,
            None => true,
        };
        let la_ok = match &la_re {
            Some((pos, re)) => re.is_match(&s[m.end()..]) == *pos,
            None => true,
        };
        if lb_ok && la_ok {
            let positional: Vec<String> = (0..caps.len())
                .map(|i| caps.get(i).map(|g| g.as_str().to_string()).unwrap_or_default())
                .collect();
            let mut named = HashMap::new();
            for cname in core_re.capture_names().flatten() {
                if let Some(g) = caps.name(cname) {
                    named.insert(cname.to_string(), g.as_str().to_string());
                }
            }
            return Ok(Some((positional, named)));
        }
        // Advance past m.start() by one UTF-8 character
        if m.start() >= s.len() {
            break;
        }
        let next_ch = s[m.start()..].chars().next().map(|c| c.len_utf8()).unwrap_or(1);
        start = m.start() + next_ch;
    }
    Ok(None)
}

/// Replaces first (`all == false`) or all (`all == true`) matches of `pat` in `s`
/// with `rep`, supporting leading lookbehind and trailing lookahead assertions.
pub(crate) fn regex_replace_with_lookaround(
    s: &str,
    pat: &str,
    rep: &str,
    all: bool,
    case_insensitive: bool,
) -> Result<String, String> {
    if let Ok(re) = regex::RegexBuilder::new(pat)
        .case_insensitive(case_insensitive)
        .build()
    {
        return Ok(if all {
            re.replace_all(s, rep).into_owned()
        } else {
            re.replace(s, rep).into_owned()
        });
    }
    let find_matching_paren = |text: &str, open_idx: usize| -> Option<usize> {
        let bytes = text.as_bytes();
        let mut depth = 0usize;
        let mut in_class = false;
        let mut i = open_idx;
        while i < bytes.len() {
            if bytes[i] == b'\\' {
                i += 2;
                continue;
            }
            if in_class {
                if bytes[i] == b']' {
                    in_class = false;
                }
            } else {
                match bytes[i] {
                    b'[' => in_class = true,
                    b'(' => depth += 1,
                    b')' => {
                        depth -= 1;
                        if depth == 0 {
                            return Some(i);
                        }
                    }
                    _ => {}
                }
            }
            i += 1;
        }
        None
    };
    let mut core = pat;
    let mut lookbehind: Option<(bool, String)> = None;
    if core.starts_with("(?<=") || core.starts_with("(?<!") {
        let positive = core.starts_with("(?<=");
        if let Some(close) = find_matching_paren(core, 0) {
            lookbehind = Some((positive, core[4..close].to_string()));
            core = &core[close + 1..];
        }
    }
    let mut lookahead: Option<(bool, String)> = None;
    if core.ends_with(')') {
        let bytes = core.as_bytes();
        let mut depth = 0usize;
        let mut open_idx = None;
        let mut i = bytes.len();
        while i > 0 {
            i -= 1;
            let mut bs = 0usize;
            let mut k = i;
            while k > 0 && bytes[k - 1] == b'\\' {
                bs += 1;
                k -= 1;
            }
            if bs % 2 == 1 {
                continue;
            }
            if bytes[i] == b')' {
                depth += 1;
            } else if bytes[i] == b'(' {
                depth -= 1;
                if depth == 0 {
                    open_idx = Some(i);
                    break;
                }
            }
        }
        if let Some(oi) = open_idx {
            let tail = &core[oi..];
            if tail.starts_with("(?=") || tail.starts_with("(?!") {
                let positive = tail.starts_with("(?=");
                lookahead = Some((positive, tail[3..tail.len() - 1].to_string()));
                core = &core[..oi];
            }
        }
    }
    let core_re = regex::RegexBuilder::new(core)
        .case_insensitive(case_insensitive)
        .build()
        .map_err(|e| e.to_string())?;
    let lb_re = match lookbehind {
        Some((pos, ref p)) => Some((
            pos,
            regex::RegexBuilder::new(&format!("(?:{p})$"))
                .case_insensitive(case_insensitive)
                .build()
                .map_err(|e| e.to_string())?,
        )),
        None => None,
    };
    let la_re = match lookahead {
        Some((pos, ref p)) => Some((
            pos,
            regex::RegexBuilder::new(&format!("^(?:{p})"))
                .case_insensitive(case_insensitive)
                .build()
                .map_err(|e| e.to_string())?,
        )),
        None => None,
    };
    let mut out = String::with_capacity(s.len());
    let mut last_copied = 0usize;
    let mut start = 0usize;
    while start <= s.len() {
        let Some(caps) = core_re.captures_at(s, start) else {
            break;
        };
        let m = caps.get(0).unwrap();
        let lb_ok = match &lb_re {
            Some((pos, re)) => re.is_match(&s[..m.start()]) == *pos,
            None => true,
        };
        let la_ok = match &la_re {
            Some((pos, re)) => re.is_match(&s[m.end()..]) == *pos,
            None => true,
        };
        if lb_ok && la_ok {
            out.push_str(&s[last_copied..m.start()]);
            caps.expand(rep, &mut out);
            last_copied = m.end();
            if !all {
                break;
            }
            if m.end() > m.start() {
                start = m.end();
            } else if m.end() < s.len() {
                let next_ch = s[m.end()..].chars().next().map(|c| c.len_utf8()).unwrap_or(1);
                start = m.end() + next_ch;
            } else {
                break;
            }
        } else {
            if m.start() >= s.len() {
                break;
            }
            let next_ch = s[m.start()..].chars().next().map(|c| c.len_utf8()).unwrap_or(1);
            start = m.start() + next_ch;
        }
    }
    out.push_str(&s[last_copied..]);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn eval(expr: &str) -> Result<Cell, String> {
        let env = EvalEnv::scalar("tester", Path::new("."));
        evaluate(expr, &env)
    }

    fn eval_num(expr: &str) -> f64 {
        match eval(expr).unwrap_or_else(|e| panic!("expected number for `{expr}`, got err: {e}")) {
            Cell::Number(v) => v,
            other => panic!("expected number for `{expr}`, got {other:?}"),
        }
    }

    fn eval_str(expr: &str) -> String {
        match eval(expr).unwrap_or_else(|e| panic!("expected string for `{expr}`, got err: {e}")) {
            Cell::String(v) => v,
            other => panic!("expected string for `{expr}`, got {other:?}"),
        }
    }

    #[test]
    fn u13_basic_arithmetic_and_literals() {
        assert_eq!(eval_num("2 + 3"), 5.0);
        assert_eq!(eval_num("10 - 3 - 2"), 5.0);
        assert_eq!(eval_num("2 * 3"), 6.0);
        assert_eq!(eval_num("20 / 4 / 2"), 2.5);
        assert_eq!(eval_num("2 ^ 3"), 8.0);
        assert_eq!(eval_num(".5 + .25"), 0.75);
        assert_eq!(eval_num("1e3 + 2.5e2"), 1250.0);
        assert_eq!(eval_num("+5"), 5.0);
        assert_eq!(eval_num("-5"), -5.0);
    }

    #[test]
    fn u13_operator_precedence() {
        // [U] 13.2.5: ! (or ~), ^, - (negation), /, *, -, +, relational, &, |
        assert_eq!(eval_num("-2^2"), -4.0);
        assert_eq!(eval_num("(-2)^2"), 4.0);
        assert_eq!(eval_num("2^-2"), 0.25);
        assert_eq!(eval_num("-2^3"), -8.0);
        assert_eq!(eval_num("!0^2"), 1.0);
        assert_eq!(eval_num("!1^2"), 0.0);

        // [U] 13.1 Example 1: multiplication/division before addition/subtraction
        assert_eq!(eval_num("2 + 6 / 3"), 4.0);
        assert_eq!(eval_num("(2 + 6) / 3"), 8.0 / 3.0);
        assert_eq!(eval_num("2 + 3 * 4"), 14.0);
        assert_eq!(eval_num("(2 + 3) * 4"), 20.0);

        // [U] 13.2.3 Technical note: relational after arithmetic
        assert_eq!(eval_num("(2 == 2) + 1"), 2.0);
        assert_eq!(eval_num("(3 > 2) + 1"), 2.0);
        assert_eq!(eval_num("3 > 2 + 1"), 0.0);

        // [U] 13.2.4 Example 7 & Technical note: & before |, both after relational
        assert_eq!(eval_num("1 | 0 & 0"), 1.0);
        assert_eq!(eval_num("(1 | 0) & 0"), 0.0);
        assert_eq!(eval_num("3 > 2 & 5 > 4"), 1.0);
    }

    #[test]
    fn u13_missing_values_and_impossible_arithmetic() {
        // [U] 13.2.1: arithmetic with missing or division by zero yields missing
        assert_eq!(eval("1 + .").unwrap(), Cell::Missing);
        assert_eq!(eval("1 - .").unwrap(), Cell::Missing);
        assert_eq!(eval("0 * .").unwrap(), Cell::Missing);
        assert_eq!(eval(". / 2").unwrap(), Cell::Missing);
        assert_eq!(eval("2 ^ .").unwrap(), Cell::Missing);
        assert_eq!(eval("-.").unwrap(), Cell::Missing);
        assert_eq!(eval("1 / 0").unwrap(), Cell::Missing);
        assert_eq!(eval("0 / 0").unwrap(), Cell::Missing);
        assert_eq!(eval("ln(0)").unwrap(), Cell::Missing);
        assert_eq!(eval("ln(-1)").unwrap(), Cell::Missing);
        assert_eq!(eval("sqrt(-4)").unwrap(), Cell::Missing);
    }

    #[test]
    fn u13_string_operators() {
        // [U] 13.2.2 Examples 3 & 4
        assert_eq!(eval_str(r#""this" + "that""#), "thisthat");
        assert_eq!(eval_str(r#""this" * 3"#), "thisthisthis");
        assert_eq!(eval_str(r#"3 * "this""#), "thisthisthis");
        assert_eq!(eval_str(r#""this" * 0"#), "");
        assert!(eval(r#"2 + "this""#).is_err());
        assert!(eval(r#"2 + "3""#).is_err());
        assert!(eval(r#""this" * "that""#).is_err());
    }

    #[test]
    fn u13_relational_and_logical_operators() {
        // [U] 13.2.3 numeric, string, and missing comparisons
        assert_eq!(eval_num("3 > 2"), 1.0);
        assert_eq!(eval_num("2 > 3"), 0.0);
        assert_eq!(eval_num("2 == 2"), 1.0);
        assert_eq!(eval_num("2 != 3"), 1.0);
        assert_eq!(eval_num("2 ~= 3"), 1.0);
        assert_eq!(eval_num("2 <= 2"), 1.0);
        assert_eq!(eval_num("2 >= 2"), 1.0);
        assert_eq!(eval_num(r#""zebra" > "cat""#), 1.0);
        assert_eq!(eval_num(r#""cat" > "Zebra""#), 1.0);
        assert_eq!(eval_num(". > 1000000"), 1.0);
        assert_eq!(eval_num(". >= ."), 1.0);
        assert_eq!(eval_num(". == ."), 1.0);
        assert_eq!(eval_num(". < 0"), 0.0);

        // [U] 13.2.4 logical operators treat nonzero and missing as true, 0 as false
        assert_eq!(eval_num("5 & ."), 1.0);
        assert_eq!(eval_num("0 & ."), 0.0);
        assert_eq!(eval_num("0 | ."), 1.0);
        assert_eq!(eval_num("!."), 0.0);
        assert_eq!(eval_num("!0"), 1.0);
        assert_eq!(eval_num("!5"), 0.0);
        assert_eq!(eval_num("~0"), 1.0);
        assert_eq!(eval_num("~5"), 0.0);
    }

    #[test]
    fn issue3_date_mofd_dofm_match_stata_18() {
        // Values reported from Stata 18 MP in GitHub issue #3
        assert_eq!(eval_num("date(\"2024-03-15\", \"YMD\")"), 23450.0);
        assert_eq!(eval_num("mofd(date(\"2024-03-15\", \"YMD\"))"), 770.0);
        assert_eq!(eval_num("dofm(770)"), 23436.0);
        assert!(matches!(eval("date(\"not a date\", \"YMD\")"), Ok(Cell::Missing)));
        assert!(matches!(eval("mofd(.)"), Ok(Cell::Missing)));
        // other masks and consistency with mdy()
        assert_eq!(eval_num("date(\"15mar2024\", \"DMY\")"), 23450.0);
        assert_eq!(eval_num("date(\"03/15/2024\", \"MDY\")"), 23450.0);
        assert_eq!(eval_num("date(\"20240315\", \"YMD\")"), 23450.0);
        assert_eq!(eval_num("date(\"15mar24\", \"DM20Y\")"), 23450.0);
        assert_eq!(eval_num("date(\"2024-03-15\", \"YMD\")"), eval_num("mdy(3, 15, 2024)"));
        // invalid calendar dates are missing
        assert!(matches!(eval("date(\"2023-02-30\", \"YMD\")"), Ok(Cell::Missing)));
        // quarters and years
        assert_eq!(eval_num("qofd(23450)"), 256.0);
        assert_eq!(eval_num("dofq(256)"), 23376.0);
        assert_eq!(eval_num("yofd(23450)"), 2024.0);
        // dofm is the first day of the month; round trip through mofd
        assert_eq!(eval_num("mofd(dofm(770))"), 770.0);
        assert_eq!(eval_num("dofm(0)"), 0.0);
    }

    #[test]
    fn review_normal_cdf_is_double_precision() {
        assert_eq!(eval_num("normal(0)"), 0.5);
        assert!((eval_num("normal(1.959963984540054)") - 0.975).abs() < 1e-14);
        assert!((eval_num("normal(1)") - 0.8413447460685429).abs() < 1e-14);
        assert!((eval_num("normal(-1)") - 0.15865525393145707).abs() < 1e-14);
        // deep tail, relative accuracy
        let tail = eval_num("normal(-5)");
        assert!((tail / 2.866515718791939e-7 - 1.0).abs() < 1e-10, "normal(-5) = {tail}");
        assert_eq!(eval_num("normal(-40)"), 0.0);
        assert_eq!(eval_num("normal(40)"), 1.0);
        // symmetry
        assert!((eval_num("normal(2.5) + normal(-2.5)") - 1.0).abs() < 1e-15);
    }

    #[test]
    fn review_unicode_string_functions() {
        // strlen counts bytes, ustrlen counts code points
        assert_eq!(eval_num("strlen(\"é\")"), 2.0);
        assert_eq!(eval_num("ustrlen(\"é\")"), 1.0);
        assert_eq!(eval_num("ustrlen(\"café\")"), 4.0);
        assert_eq!(eval_num("strlen(\"abc\")"), 3.0);
        assert_eq!(eval_str("proper(\"jOHN o'neil-smith émile\")"), "John O'Neil-Smith Émile");
        assert_eq!(eval_str("word(\"alpha beta  gamma\", 2)"), "beta");
        assert_eq!(eval_str("word(\"alpha beta gamma\", -1)"), "gamma");
        assert_eq!(eval_str("word(\"alpha beta\", 5)"), "");
        assert_eq!(eval_num("wordcount(\"  a b   c \")"), 3.0);
    }

    #[test]
    fn review_float_and_chi2tail() {
        // float() rounds to single precision
        assert_eq!(eval_num("float(0.1)"), f64::from(0.1_f32));
        assert_ne!(eval_num("float(0.1)"), 0.1);
        assert_eq!(eval_num("float(2)"), 2.0);
        // chi2tail(1, 3.841459) ~ 0.05; chi2tail(2, x) = exp(-x/2)
        assert!((eval_num("chi2tail(1, 3.841458820694124)") - 0.05).abs() < 1e-6);
        assert!((eval_num("chi2tail(2, 4)") - (-2.0_f64).exp()).abs() < 1e-8);
        assert!(matches!(eval("chi2tail(0, 1)"), Ok(Cell::Missing)));
    }

    #[test]
    fn review_string_with_numeric_format_inserts_thousands_separators() {
        assert_eq!(eval_str("string(1234567.4, \"%12.0fc\")"), "1,234,567");
        assert_eq!(eval_str("string(-1234.5, \"%9.2fc\")"), "-1,234.50");
        assert_eq!(eval_str("string(999, \"%9.0fc\")"), "999");
        assert_eq!(eval_str("string(1234.5678, \"%9.2f\")"), "1234.57");
    }

    #[test]
    fn u13_math_and_utility_functions() {
        assert_eq!(eval_num("abs(-4.5)"), 4.5);
        assert_eq!(eval_num("floor(-2.7)"), -3.0);
        assert_eq!(eval_num("ceil(-2.7)"), -2.0);
        assert_eq!(eval_num("int(-2.7)"), -2.0);
        assert_eq!(eval_num("round(2.6)"), 3.0);
        assert_eq!(eval_num("round(2.6, 0.5)"), 2.5);
        assert_eq!(eval_num("sqrt(9)"), 3.0);
        assert!((eval_num("ln(exp(2))") - 2.0).abs() < 1e-12);
        assert_eq!(eval_num("min(3, -1, 5)"), -1.0);
        assert_eq!(eval_num("max(3, -1, 5)"), 5.0);
        assert_eq!(eval_num("missing(.)"), 1.0);
        assert_eq!(eval_num("missing(0)"), 0.0);
        assert_eq!(eval_num("cond(1, 10, 20)"), 10.0);
        assert_eq!(eval_num("cond(0, 10, 20)"), 20.0);
        // Missing is truthy in Stata, so cond(., 10, 20) selects the true branch
        assert_eq!(eval_num("cond(., 10, 20)"), 10.0);
    }

    #[test]
    fn r_stored_results_lookup_is_case_sensitive_and_missing_when_undefined() {
        let mut r_results = HashMap::new();
        r_results.insert("N".to_string(), Cell::Number(42.0));
        r_results.insert("mean".to_string(), Cell::Number(12.5));
        let env = EvalEnv::scalar("tester", Path::new(".")).with_r_results(&r_results);

        assert_eq!(evaluate("r(N)", &env).unwrap(), Cell::Number(42.0));
        assert_eq!(evaluate("r(mean) * 2", &env).unwrap(), Cell::Number(25.0));
        assert_eq!(evaluate("r(n)", &env).unwrap(), Cell::Missing);
        assert_eq!(evaluate("r(undefined_scalar)", &env).unwrap(), Cell::Missing);
        assert_eq!(evaluate("missing(r(undefined_scalar))", &env).unwrap(), Cell::Number(1.0));
    }

    #[test]
    fn u12_extended_missing_ordering_and_functions() {
        // [U] 12.2.1: all finite numbers < . < .a < .b < ... < .z
        assert_eq!(eval_num("1e100 < ."), 1.0);
        assert_eq!(eval_num(". < .a"), 1.0);
        assert_eq!(eval_num(".a < .b"), 1.0);
        assert_eq!(eval_num(".b < .z"), 1.0);
        assert_eq!(eval_num(".a == .a"), 1.0);
        assert_eq!(eval_num(".a != ."), 1.0);
        assert_eq!(eval_num(".a != .b"), 1.0);
        assert_eq!(eval_num("missing(.a)"), 1.0);
        assert_eq!(eval_num("missing(.z)"), 1.0);

        // Truthiness and arithmetic with extended missing values
        assert_eq!(eval_num("5 & .a"), 1.0);
        assert_eq!(eval_num("!.b"), 0.0);
        assert_eq!(eval("1 + .a").unwrap(), Cell::Missing);
        assert_eq!(eval("-.z").unwrap(), Cell::Missing);

        // min()/max() ignore missing and extended missing values
        assert_eq!(eval_num("min(.a, 4, .z, 2)"), 2.0);
        assert_eq!(eval_num("max(.a, 4, .z, 2)"), 4.0);
        assert_eq!(eval("min(., .a, .z)").unwrap(), Cell::Missing);

        // inlist() and inrange() with missing values
        assert_eq!(eval_num("inlist(.a, ., .a, .b)"), 1.0);
        assert_eq!(eval_num("inlist(.a, ., .b)"), 0.0);
        assert_eq!(eval_num("inrange(.a, 1, 10)"), 0.0);
        assert_eq!(eval_num("inrange(5, ., 10)"), 1.0);
        assert_eq!(eval_num("inrange(5, 1, .)"), 1.0);
    }

    #[test]
    fn estcoef_preserves_dots_and_underscores_faithfully() {
        let parse_term = |src: &str| {
            let tokens = tokenize(src).unwrap();
            let mut parser = Parser { tokens, pos: 0 };
            match parser.parse_expr(0).unwrap() {
                Expr::EstCoef { term, .. } => term,
                other => panic!("expected EstCoef for {src}, got {other:?}"),
            }
        };
        assert_eq!(parse_term("_b[1.foreign]"), "1.foreign");
        assert_eq!(parse_term("_b[1._outcome]"), "1._outcome");
        assert_eq!(parse_term("_b[2._at]"), "2._at");
        assert_eq!(parse_term("_b[1._outcome#2._at]"), "1._outcome#2._at");
        assert_eq!(parse_term("_b[/1_tau]"), "/1_tau");
        assert_eq!(parse_term("_b[1_tau:_cons]"), "1_tau:_cons");
        assert_eq!(parse_term("_b[1b.foreign]"), "1b.foreign");
        assert_eq!(parse_term("_b[1e_tau]"), "1e_tau");
    }

    #[test]
    fn date_literals_and_single_letter_arith_tokenization() {
        assert_eq!(eval_num("w(2020w1)"), eval_num("tw(2020w1)"));
        assert_eq!(eval_num("h(2020h1)"), eval_num("th(2020h1)"));
        assert_eq!(eval_num("m(2020m3)"), eval_num("tm(2020m3)"));
        assert_eq!(eval_num("q(2020q2)"), eval_num("tq(2020q2)"));
        assert_eq!(eval_num("w(2020w1)"), (2020.0 - 1960.0) * 52.0);
        assert_eq!(eval_num("h(2020h1)"), (2020.0 - 1960.0) * 2.0);
        assert_eq!(eval_num("h(2020h2)"), (2020.0 - 1960.0) * 2.0 + 1.0);

        // Single-letter arithmetic expressions must not be rewritten into date string literals.
        for src in ["m(2 * myvar)", "q(1 + q_val)", "w(a + w1)", "h(h1 * 2)"] {
            let tokens = tokenize(src).unwrap();
            assert!(
                tokens.iter().all(|t| !matches!(t, Token::String(_))),
                "unexpected date-literal string token in {src}: {tokens:?}"
            );
        }
    }

    #[test]
    fn pr1_estcoef_nested_brackets_multieq_and_ancillary_aliases() {
        let mut b_coefs = HashMap::new();
        b_coefs.insert("wage:x1".to_string(), 1.25);
        b_coefs.insert("wage:_cons".to_string(), -0.5);
        b_coefs.insert("select:z1".to_string(), 0.75);
        b_coefs.insert("/:lnsig2u".to_string(), -1.1);
        b_coefs.insert("/:var(wage[id])".to_string(), 0.42);

        let mut b_mat = StataMatrix::new(1, 5, vec![1.25, -0.5, 0.75, -1.1, 0.42]);
        b_mat.col_eqs = vec![
            "wage".into(),
            "wage".into(),
            "select".into(),
            "/".into(),
            "/".into(),
        ];
        b_mat.col_names = vec![
            "x1".into(),
            "_cons".into(),
            "z1".into(),
            "lnsig2u".into(),
            "var(wage[id])".into(),
        ];
        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), b_mat);

        let mut env = EvalEnv::scalar("tester", Path::new("."))
            .with_est_coefs(Some(&b_coefs), None);
        env.e_matrices = Some(&e_mats);

        assert_eq!(evaluate("_cons", &env).unwrap(), Cell::Number(1.0));
        assert_eq!(evaluate("_b[_cons]", &env).unwrap(), Cell::Number(-0.5));
        assert_eq!(evaluate("_b[x1]", &env).unwrap(), Cell::Number(1.25));
        assert_eq!(evaluate("[#1]_b[x1]", &env).unwrap(), Cell::Number(1.25));
        assert_eq!(evaluate("[#2]_b[z1]", &env).unwrap(), Cell::Number(0.75));
        assert_eq!(evaluate("_b[/lnsig2u]", &env).unwrap(), Cell::Number(-1.1));
        assert_eq!(evaluate("_b[/:lnsig2u]", &env).unwrap(), Cell::Number(-1.1));
        assert_eq!(
            evaluate("_b[/var(wage[id])]", &env).unwrap(),
            Cell::Number(0.42)
        );
    }

    #[test]
    fn pr1_numeric_overflow_byte_strpos_hex_fmt_and_rng_domains() {
        assert_eq!(eval("exp(1000)").unwrap(), Cell::Missing);
        assert_eq!(eval("sinh(1000)").unwrap(), Cell::Missing);
        assert_eq!(eval("cosh(1000)").unwrap(), Cell::Missing);
        assert_eq!(eval("betaden(0.5, 2, 0)").unwrap(), Cell::Missing);
        assert_eq!(eval("betaden(2, 0.5, 1)").unwrap(), Cell::Missing);
        assert_eq!(eval_num("round(3.75, 0)"), 3.75);

        assert_eq!(eval_num(r#"strpos("café_1", "_")"#), 6.0);
        assert_eq!(eval_str(r#"substr("café_1", strpos("café_1", "_"), 2)"#), "_1");
        assert_eq!(eval_num(r#"strrpos("café_a_b", "_")"#), 8.0);
        assert_eq!(eval_num(r#"ustrrpos("café_a_b", "_")"#), 7.0);

        assert_eq!(eval_str(r#"string(1, "%21x")"#), "+1.0000000000000X+000");
        assert_eq!(eval_str(r#"string(-2.5, "%21x")"#), "-1.4000000000000X+001");

        assert!(eval("cofc(0)").is_err());
        assert_eq!(eval_num("Cofc(0)"), 0.0);

        let rng = RefCell::new(crate::rng::Mt64::new(12345));
        let env = EvalEnv::scalar("tester", Path::new(".")).with_rng(&rng);
        assert_eq!(
            evaluate("runiformint(1.9, 1.9)", &env).unwrap(),
            Cell::Number(1.0)
        );
        assert_eq!(evaluate("rbinomial(0, 0.5)", &env).unwrap(), Cell::Missing);
        assert_eq!(evaluate("rbinomial(5.5, 0.5)", &env).unwrap(), Cell::Missing);
        let draw = evaluate("rbinomial(1e10, 0.25)", &env)
            .unwrap()
            .as_number()
            .unwrap();
        assert!((2.49e9..=2.51e9).contains(&draw), "unexpected draw {draw}");
    }
}
