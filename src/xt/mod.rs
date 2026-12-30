//! Shared panel-data (`[XT]`) utilities: panel indexing, time-grid & balance
//! analysis, Gauss-Hermite quadrature (nonadaptive and adaptive), MLE helpers,
//! and `quadchk` refit specifications.

pub mod count_cens_surv;
pub mod dynamic;
pub mod explore;
pub mod gee_binary;
pub mod linear;
pub mod linear_iv_sf;
pub mod mlogit;
pub mod tests_ur_coint;

use std::collections::{BTreeMap, HashMap};

use crate::dataset::{Cell, Dataset, VariableMeta};
use crate::regression::{invert_matrix, VceMode};
use dta::stata::dta::variable_type::VariableType;

/// Returns true if a variable meta describes a string (`str#` or `strL`) variable.
pub fn is_string_var(v: &VariableMeta) -> bool {
    matches!(v.storage_type, VariableType::FixedString(_) | VariableType::LongString)
}

/// Look up value label text for a numeric cell in column `col` of `ds`.
pub fn value_label_text(ds: &Dataset, col: usize, val: f64) -> Option<String> {
    let lname = ds.variables.get(col)?.value_label.as_str();
    if lname.is_empty() {
        return None;
    }
    let code = val.round() as i32;
    if (val - code as f64).abs() > 1e-9 {
        return None;
    }
    ds.value_labels
        .iter()
        .find(|s| s.name() == lname)
        .and_then(|s| s.entries().iter().find(|e| e.value() == code))
        .map(|e| e.label().to_string())
}

/// Panel-level row grouping preserving panel order and within-panel time order.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct PanelIndex {
    pub panel_col: usize,
    pub time_col: Option<usize>,
    /// Unique panel keys in sorted order, each holding dataset row indices.
    pub panels: Vec<(PanelKey, Vec<usize>)>,
    /// Flat row indices included in the index.
    pub rows: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PanelKey {
    Num(u64, u64), // unsigned IEEE-754 sortable key + canonical bits
    Str(String),
}

impl serde::Serialize for PanelKey {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(serde::Serialize)]
        #[serde(tag = "k")]
        enum SerKey<'a> {
            Num { a: String, b: String },
            Str { s: &'a str },
        }
        let repr = match self {
            PanelKey::Num(a, b) => SerKey::Num {
                a: format!("{a:016x}"),
                b: format!("{b:016x}"),
            },
            PanelKey::Str(s) => SerKey::Str { s },
        };
        repr.serialize(serializer)
    }
}

impl<'de> serde::Deserialize<'de> for PanelKey {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(serde::Deserialize)]
        #[serde(tag = "k")]
        enum DeKey {
            Num { a: String, b: String },
            Str { s: String },
        }
        match DeKey::deserialize(deserializer)? {
            DeKey::Num { a, b } => {
                let av = u64::from_str_radix(&a, 16).map_err(serde::de::Error::custom)?;
                let bv = u64::from_str_radix(&b, 16).map_err(serde::de::Error::custom)?;
                Ok(PanelKey::Num(av, bv))
            }
            DeKey::Str { s } => Ok(PanelKey::Str(s)),
        }
    }
}

/// TOML-safe serde helper for `HashMap<usize, Vec<f64>>`.
pub mod serde_usize_vec_map {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    use std::collections::HashMap;

    #[derive(Serialize, Deserialize)]
    struct Entry {
        k: usize,
        v: Vec<f64>,
    }

    pub fn serialize<S: Serializer>(map: &HashMap<usize, Vec<f64>>, s: S) -> Result<S::Ok, S::Error> {
        let entries: Vec<Entry> = map.iter().map(|(&k, v)| Entry { k, v: v.clone() }).collect();
        entries.serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<HashMap<usize, Vec<f64>>, D::Error> {
        let entries = Vec::<Entry>::deserialize(d)?;
        Ok(entries.into_iter().map(|e| (e.k, e.v)).collect())
    }
}

/// TOML-safe serde helper for `HashMap<PanelKey, Vec<f64>>`.
pub mod serde_panel_vec_map {
    use super::PanelKey;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    use std::collections::HashMap;

    #[derive(Serialize, Deserialize)]
    struct Entry {
        k: PanelKey,
        v: Vec<f64>,
    }

    pub fn serialize<S: Serializer>(
        map: &HashMap<PanelKey, Vec<f64>>,
        s: S,
    ) -> Result<S::Ok, S::Error> {
        let entries: Vec<Entry> = map
            .iter()
            .map(|(k, v)| Entry {
                k: k.clone(),
                v: v.clone(),
            })
            .collect();
        entries.serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        d: D,
    ) -> Result<HashMap<PanelKey, Vec<f64>>, D::Error> {
        let entries = Vec::<Entry>::deserialize(d)?;
        Ok(entries.into_iter().map(|e| (e.k, e.v)).collect())
    }
}

/// TOML-safe serde helper for `HashMap<PanelKey, f64>`.
pub mod serde_panel_f64_map {
    use super::PanelKey;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    use std::collections::HashMap;

    #[derive(Serialize, Deserialize)]
    struct Entry {
        k: PanelKey,
        v: f64,
    }

    pub fn serialize<S: Serializer>(
        map: &HashMap<PanelKey, f64>,
        s: S,
    ) -> Result<S::Ok, S::Error> {
        let entries: Vec<Entry> = map
            .iter()
            .map(|(k, &v)| Entry { k: k.clone(), v })
            .collect();
        entries.serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        d: D,
    ) -> Result<HashMap<PanelKey, f64>, D::Error> {
        let entries = Vec::<Entry>::deserialize(d)?;
        Ok(entries.into_iter().map(|e| (e.k, e.v)).collect())
    }
}

/// TOML-safe serde helper for `Vec<Option<T>>` (TOML forbids `null` inside arrays).
pub mod serde_opt_vec {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    #[derive(Serialize)]
    struct SerOptItem<'a, T: Serialize> {
        #[serde(skip_serializing_if = "Option::is_none")]
        v: Option<&'a T>,
    }

    #[derive(Deserialize)]
    struct DeOptItem<T> {
        #[serde(default = "default_none")]
        v: Option<T>,
    }

    fn default_none<T>() -> Option<T> {
        None
    }

    pub fn serialize<S: Serializer, T: Serialize>(items: &[Option<T>], s: S) -> Result<S::Ok, S::Error> {
        let wrapped: Vec<SerOptItem<'_, T>> = items.iter().map(|o| SerOptItem { v: o.as_ref() }).collect();
        wrapped.serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>, T: Deserialize<'de>>(
        d: D,
    ) -> Result<Vec<Option<T>>, D::Error> {
        let wrapped = Vec::<DeOptItem<T>>::deserialize(d)?;
        Ok(wrapped.into_iter().map(|w| w.v).collect())
    }
}

/// TOML-safe serde helper for `u64` values that may exceed `i64::MAX`.
pub mod serde_u64_hex {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    pub fn serialize<S: Serializer>(val: &u64, s: S) -> Result<S::Ok, S::Error> {
        format!("{val:016x}").serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<u64, D::Error> {
        let hex = String::deserialize(d)?;
        u64::from_str_radix(&hex, 16).map_err(serde::de::Error::custom)
    }
}

impl PanelKey {
    pub fn from_num(v: f64) -> Option<Self> {
        if !v.is_finite() {
            return None;
        }
        let vn = if v == 0.0 { 0.0 } else { v };
        // Preserve numeric ordering using unsigned IEEE-754 sortable key
        let bits = vn.to_bits();
        let ord = if (bits >> 63) != 0 { !bits } else { bits ^ (1u64 << 63) };
        Some(PanelKey::Num(ord, bits))
    }

    pub fn from_cell(cell: &Cell) -> Option<Self> {
        match cell {
            Cell::Number(v) => Self::from_num(*v),
            Cell::String(s) if !s.is_empty() => Some(PanelKey::Str(s.clone())),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            PanelKey::Num(_, bits) => Some(f64::from_bits(*bits)),
            PanelKey::Str(_) => None,
        }
    }
}

/// Build a `PanelIndex` over rows where `mask[r]` is true and panel key is non-missing.
/// Within each panel, if `time_col` is present, rows are sorted ascending by time.
pub fn build_panel_index(
    ds: &Dataset,
    panel_col: usize,
    time_col: Option<usize>,
    mask: &[bool],
) -> PanelIndex {
    let mut map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
    let mut rows = Vec::new();
    for (r, &keep) in mask.iter().enumerate() {
        if !keep {
            continue;
        }
        let Some(pk) = PanelKey::from_cell(&ds.rows[r][panel_col]) else {
            continue;
        };
        map.entry(pk).or_default().push(r);
        rows.push(r);
    }
    let mut panels: Vec<(PanelKey, Vec<usize>)> = map.into_iter().collect();
    if let Some(tc) = time_col {
        for (_, grp) in &mut panels {
            grp.sort_by(|&a, &b| {
                let ta = ds.rows[a][tc].as_number();
                let tb = ds.rows[b][tc].as_number();
                match (ta, tb) {
                    (Some(x), Some(y)) => x.total_cmp(&y).then_with(|| a.cmp(&b)),
                    (Some(_), None) => std::cmp::Ordering::Less,
                    (None, Some(_)) => std::cmp::Ordering::Greater,
                    (None, None) => a.cmp(&b),
                }
            });
        }
    }
    PanelIndex {
        panel_col,
        time_col,
        panels,
        rows,
    }
}

/// Summary of `xtset` panel/time properties.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtsetInfo {
    pub panel_var: String,
    pub time_var: Option<String>,
    pub balanced: &'static str,
    pub imin: f64,
    pub imax: f64,
    pub tmin: f64,
    pub tmax: f64,
    pub tdelta: f64,
    pub tdeltas: String,
    pub tsfmt: String,
    pub unit: &'static str,
    pub unit1: &'static str,
    pub tmins: String,
    pub tmaxs: String,
    pub gaps: Option<u8>,
    pub n_panels: usize,
    pub has_dups: bool,
}

/// Format a numeric time delta using Stata's unit naming rules.
pub fn format_tdeltas(delta: f64, unit: &str) -> String {
    let fmt_num = |v: f64| {
        if (v - v.round()).abs() < 1e-9 && v.abs() < 1e15 {
            format!("{}", v.round() as i64)
        } else {
            format!("{v}")
        }
    };
    let plural = |n: f64, sing: &str, plur: &str| {
        if (n - 1.0).abs() < 1e-9 {
            format!("{} {sing}", fmt_num(n))
        } else {
            format!("{} {plur}", fmt_num(n))
        }
    };
    match unit {
        "yearly" => plural(delta, "year", "years"),
        "halfyearly" => plural(delta, "halfyear", "halfyears"),
        "quarterly" => plural(delta, "quarter", "quarters"),
        "monthly" => plural(delta, "month", "months"),
        "weekly" => plural(delta, "week", "weeks"),
        "daily" => plural(delta, "day", "days"),
        "clock" | "Clock" => {
            const WEEK: f64 = 604_800_000.0;
            const DAY: f64 = 86_400_000.0;
            const HOUR: f64 = 3_600_000.0;
            const MIN: f64 = 60_000.0;
            const SEC: f64 = 1_000.0;
            if delta >= WEEK && (delta % WEEK).abs() < 1e-6 {
                plural(delta / WEEK, "week", "weeks")
            } else if delta >= DAY && (delta % DAY).abs() < 1e-6 {
                plural(delta / DAY, "day", "days")
            } else if delta >= HOUR && (delta % HOUR).abs() < 1e-6 {
                plural(delta / HOUR, "hour", "hours")
            } else if delta >= MIN && (delta % MIN).abs() < 1e-6 {
                plural(delta / MIN, "minute", "minutes")
            } else if delta >= SEC && (delta % SEC).abs() < 1e-6 {
                plural(delta / SEC, "second", "seconds")
            } else {
                plural(delta, "millisecond", "milliseconds")
            }
        }
        _ => plural(delta, "unit", "units"),
    }
}

/// Infer `(unit, unit1, canonical_tsfmt)` from a Stata variable display format.
pub fn time_unit_info_from_fmt(fmt: &str) -> (&'static str, &'static str, String) {
    let raw = fmt.trim();
    let f = raw.to_ascii_lowercase();
    if f.starts_with("%tm") {
        ("monthly", "m", if raw.is_empty() { "%tm".into() } else { raw.to_string() })
    } else if f.starts_with("%tq") {
        ("quarterly", "q", if raw.is_empty() { "%tq".into() } else { raw.to_string() })
    } else if f.starts_with("%td") || f.starts_with("%d") {
        ("daily", "d", if raw.is_empty() { "%td".into() } else { raw.to_string() })
    } else if f.starts_with("%tw") {
        ("weekly", "w", if raw.is_empty() { "%tw".into() } else { raw.to_string() })
    } else if f.starts_with("%th") {
        ("halfyearly", "h", if raw.is_empty() { "%th".into() } else { raw.to_string() })
    } else if f.starts_with("%ty") {
        ("yearly", "y", if raw.is_empty() { "%ty".into() } else { raw.to_string() })
    } else if f.starts_with("%tc") {
        let is_big = raw.starts_with("%tC");
        if is_big {
            ("Clock", "C", raw.to_string())
        } else {
            ("clock", "c", raw.to_string())
        }
    } else {
        ("generic", "", if raw.is_empty() { "%9.0g".into() } else { raw.to_string() })
    }
}

/// Parse a `delta(...)` option string such as `"2"`, `"1 hour"`, `"10 minutes"`,
/// `"7 days"`, `"500 milliseconds"`, `"2*1"`.
pub fn parse_delta_spec(raw: &str, unit: &str) -> Result<f64, String> {
    let mut trimmed = raw.trim();
    // Unwrap balanced outer parentheses, e.g. `delta((60000))`
    if trimmed.starts_with('(') && trimmed.ends_with(')') {
        let inner = &trimmed[1..trimmed.len() - 1];
        let mut depth = 0i32;
        let balanced = inner.chars().all(|c| {
            if c == '(' {
                depth += 1;
            } else if c == ')' {
                depth -= 1;
            }
            depth >= 0
        }) && depth == 0;
        if balanced {
            trimmed = inner.trim();
        }
    }
    let parts: Vec<&str> = trimmed.split_whitespace().collect();
    match parts.as_slice() {
        [num_s] => {
            let v = num_s
                .parse::<f64>()
                .map_err(|_| crate::errors::rc_err(198, format!("invalid delta({raw})")))?;
            if !v.is_finite() || v <= 0.0 {
                return Err(crate::errors::rc_err(
                    198,
                    "delta() must be a positive number",
                ));
            }
            Ok(v)
        }
        [num_s, u_raw] => {
            let num = num_s
                .parse::<f64>()
                .map_err(|_| crate::errors::rc_err(198, format!("invalid delta({raw})")))?;
            if !num.is_finite() || num <= 0.0 {
                return Err(crate::errors::rc_err(
                    198,
                    "delta() must be a positive number",
                ));
            }
            let u = u_raw.to_ascii_lowercase();
            let mult = match (unit, u.as_str()) {
                ("clock" | "Clock", "ms" | "msec" | "msecs" | "millisecond" | "milliseconds") => {
                    1.0
                }
                ("clock" | "Clock", "s" | "sec" | "secs" | "second" | "seconds") => 1_000.0,
                ("clock" | "Clock", "m" | "min" | "mins" | "minute" | "minutes") => 60_000.0,
                ("clock" | "Clock", "h" | "hr" | "hrs" | "hour" | "hours") => 3_600_000.0,
                ("clock" | "Clock", "d" | "day" | "days") => 86_400_000.0,
                ("clock" | "Clock", "w" | "wk" | "wks" | "week" | "weeks") => 604_800_000.0,
                ("daily" | "business", "d" | "day" | "days") => 1.0,
                ("daily", "w" | "wk" | "wks" | "week" | "weeks") => 7.0,
                ("weekly", "w" | "wk" | "wks" | "week" | "weeks") => 1.0,
                ("monthly", "m" | "mon" | "mons" | "month" | "months") => 1.0,
                ("monthly", "q" | "qtr" | "qtrs" | "quarter" | "quarters") => 3.0,
                ("monthly", "y" | "yr" | "yrs" | "year" | "years") => 12.0,
                ("quarterly", "q" | "qtr" | "qtrs" | "quarter" | "quarters") => 1.0,
                ("quarterly", "y" | "yr" | "yrs" | "year" | "years") => 4.0,
                ("halfyearly", "h" | "halfyear" | "halfyears") => 1.0,
                ("halfyearly", "y" | "yr" | "yrs" | "year" | "years") => 2.0,
                ("yearly", "y" | "yr" | "yrs" | "year" | "years") => 1.0,
                (_, "u" | "unit" | "units") => 1.0,
                _ => {
                    return Err(crate::errors::rc_err(
                        198,
                        format!("invalid time-delta unit '{u_raw}' for {unit} time variable"),
                    ));
                }
            };
            Ok(num * mult)
        }
        _ => Err(crate::errors::rc_err(198, format!("invalid delta({raw})"))),
    }
}

/// Inspect dataset panel/time balance and gaps.
pub fn analyze_xtset(
    ds: &Dataset,
    pcol: usize,
    tcol: Option<usize>,
    tdelta: f64,
    tsfmt_override: Option<&str>,
) -> XtsetInfo {
    let all_rows = vec![true; ds.row_count()];
    let idx = build_panel_index(ds, pcol, tcol, &all_rows);
    let mut imin = f64::INFINITY;
    let mut imax = f64::NEG_INFINITY;
    let mut lens: Vec<usize> = Vec::with_capacity(idx.panels.len());
    for (pk, grp) in &idx.panels {
        if let Some(v) = pk.as_f64() {
            if v < imin {
                imin = v;
            }
            if v > imax {
                imax = v;
            }
        }
        lens.push(grp.len());
    }
    let panel_var = ds.variables[pcol].name.clone();
    let Some(tc) = tcol else {
        let balanced = if lens.is_empty() {
            "unbalanced"
        } else if lens.iter().all(|&l| l == lens[0]) {
            "balanced"
        } else {
            "unbalanced"
        };
        return XtsetInfo {
            panel_var,
            time_var: None,
            balanced,
            imin,
            imax,
            tmin: f64::NAN,
            tmax: f64::NAN,
            tdelta: 1.0,
            tdeltas: String::new(),
            tsfmt: String::new(),
            unit: "",
            unit1: "",
            tmins: String::new(),
            tmaxs: String::new(),
            gaps: None,
            n_panels: idx.panels.len(),
            has_dups: false,
        };
    };

    let fmt_str = tsfmt_override.unwrap_or(&ds.variables[tc].format);
    let (unit, unit1, tsfmt) = time_unit_info_from_fmt(fmt_str);
    let mut tmin = f64::INFINITY;
    let mut tmax = f64::NEG_INFINITY;
    let mut gaps = false;
    let mut has_dups = false;
    let mut panel_times: Vec<Vec<f64>> = Vec::with_capacity(idx.panels.len());
    for (_, grp) in &idx.panels {
        let mut ts: Vec<f64> = Vec::with_capacity(grp.len());
        for &r in grp {
            if let Some(tv) = ds.rows[r][tc].as_number() {
                if tv < tmin {
                    tmin = tv;
                }
                if tv > tmax {
                    tmax = tv;
                }
                ts.push(tv);
            }
        }
        for w in ts.windows(2) {
            let diff = w[1] - w[0];
            if diff <= 1e-12 {
                has_dups = true;
            } else if diff > tdelta * (1.0 + 1e-9) {
                gaps = true;
            }
        }
        panel_times.push(ts);
    }
    let balanced = if panel_times.is_empty() {
        "unbalanced"
    } else {
        let first = &panel_times[0];
        let same_len = panel_times.iter().all(|ts| ts.len() == first.len());
        let same_times = same_len
            && panel_times.iter().all(|ts| {
                ts.iter()
                    .zip(first.iter())
                    .all(|(a, b)| (a - b).abs() <= time_grid_tol(*b, tdelta))
            });
        if same_times {
            "strongly balanced"
        } else if same_len {
            "weakly balanced"
        } else {
            "unbalanced"
        }
    };
    let tdeltas = format_tdeltas(tdelta, unit);
    let tmins = if tmin.is_finite() {
        crate::expression::format_with_stata_fmt(tmin, &tsfmt)
    } else {
        String::new()
    };
    let tmaxs = if tmax.is_finite() {
        crate::expression::format_with_stata_fmt(tmax, &tsfmt)
    } else {
        String::new()
    };
    let tmins_final = if tmins.is_empty() && tmin.is_finite() {
        format_plain_time(tmin)
    } else {
        tmins
    };
    let tmaxs_final = if tmaxs.is_empty() && tmax.is_finite() {
        format_plain_time(tmax)
    } else {
        tmaxs
    };
    XtsetInfo {
        panel_var,
        time_var: Some(ds.variables[tc].name.clone()),
        balanced,
        imin,
        imax,
        tmin,
        tmax,
        tdelta,
        tdeltas,
        tsfmt,
        unit,
        unit1,
        tmins: tmins_final,
        tmaxs: tmaxs_final,
        gaps: Some(if gaps { 1 } else { 0 }),
        n_panels: idx.panels.len(),
        has_dups,
    }
}

fn format_plain_time(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 && v.abs() < 1e15 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

// ---------------------------------------------------------------------------
// Gauss-Hermite quadrature (Golub-Welsch) for arbitrary number of points
// ---------------------------------------------------------------------------

/// Physicists' Gauss-Hermite nodes `x_q` and weights `w_q` for
/// `integral_{-inf}^{inf} f(x) exp(-x^2) dx ≈ sum_q w_q f(x_q)`.
/// Also returns standard-normal nodes `z_q = sqrt(2) * x_q` and
/// `log_w_q = ln(w_q / sqrt(pi))` for `E_{Z~N(0,1)}[g(Z)]`.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct GhRule {
    pub x: Vec<f64>,
    pub w: Vec<f64>,
    pub z: Vec<f64>,
    pub log_w: Vec<f64>,
}

/// Compute eigenvalues of a symmetric tridiagonal matrix with diagonal `d`
/// and off-diagonal `e` (length `n`, with `e[0]` unused, `e[1..n]` subdiagonal)
/// using the implicit QL algorithm with Wilkinson shifts (`tql1`).
/// Returns eigenvalues sorted ascending.
fn tql_eigenvalues(mut d: Vec<f64>, mut e: Vec<f64>) -> Vec<f64> {
    let n = d.len();
    if n <= 1 {
        return d;
    }
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;
    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m + 1 < n {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 60 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + r.copysign(g));
            let mut s = 1.0_f64;
            let mut c = 1.0_f64;
            let mut p = 0.0_f64;
            let mut i = m;
            while i > l {
                i -= 1;
                let f = s * e[i];
                let b = c * e[i];
                let r_val = f.hypot(g);
                e[i + 1] = r_val;
                if r_val == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r_val;
                c = g / r_val;
                g = d[i + 1] - p;
                let r2 = (d[i] - g) * s + 2.0 * c * b;
                p = s * r2;
                d[i + 1] = g + p;
                g = c * r2 - b;
            }
            if e[i + 1] != 0.0 || i == l {
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        }
    }
    d.sort_by(|a, b| a.total_cmp(b));
    d
}

/// Evaluate log-scaled orthonormal physicists' Hermite polynomials `(h_prev, h_curr, lsc)`
/// at `x` up to degree `deg`, where the true value is `h * exp(lsc)`.
fn hermite_orthonormal_scaled(deg: usize, x: f64) -> (f64, f64, f64) {
    let c0 = std::f64::consts::PI.powf(-0.25);
    let mut h_prev = 0.0_f64;
    let mut h_curr = c0;
    let mut lsc = 0.0_f64;
    const SCALE_HI: f64 = 1e50;
    const SCALE_LO: f64 = 1e-50;
    let log_scale = SCALE_HI.ln();
    for k in 1..=deg {
        let kf = k as f64;
        let h_next = (2.0 / kf).sqrt() * x * h_curr - ((kf - 1.0) / kf).sqrt() * h_prev;
        h_prev = h_curr;
        h_curr = h_next;
        let m = h_curr.abs().max(h_prev.abs());
        if m > SCALE_HI {
            h_curr *= SCALE_LO;
            h_prev *= SCALE_LO;
            lsc += log_scale;
        } else if m > 0.0 && m < SCALE_LO {
            h_curr *= SCALE_HI;
            h_prev *= SCALE_HI;
            lsc -= log_scale;
        }
    }
    (h_prev, h_curr, lsc)
}

/// Compute `n`-point Gauss-Hermite rule via symmetric tridiagonal implicit QL
/// eigenvalues followed by Newton polishing and log-scaled orthonormal Hermite
/// recurrence. Accurate to full machine precision for arbitrary `n` (including
/// `n = 80, 120, 160, 200+` where `log_w` reaches `-300` or lower).
pub fn gh_rule(n: usize) -> GhRule {
    let n = n.max(2);
    let d = vec![0.0_f64; n];
    let mut e = vec![0.0_f64; n];
    for (k, ek) in e.iter_mut().enumerate().skip(1) {
        *ek = (0.5 * k as f64).sqrt();
    }
    let mut x = tql_eigenvalues(d, e);
    let sqrt_pi = std::f64::consts::PI.sqrt();
    let half_log_pi = 0.5 * std::f64::consts::PI.ln();
    let log_n = (n as f64).ln();
    let sqrt_2n = (2.0 * n as f64).sqrt();
    let sqrt2 = std::f64::consts::SQRT_2;

    let mut w = Vec::with_capacity(n);
    let mut z = Vec::with_capacity(n);
    let mut log_w = Vec::with_capacity(n);
    for xi in &mut x {
        let mut xv = *xi;
        for _ in 0..4 {
            let (h_prev, h_curr, _lsc) = hermite_orthonormal_scaled(n, xv);
            let deriv = sqrt_2n * h_prev;
            if deriv == 0.0 || !deriv.is_finite() {
                break;
            }
            let dx = h_curr / deriv;
            xv -= dx;
            if dx.abs() < 1e-15 * (1.0 + xv.abs()) {
                break;
            }
        }
        *xi = xv;
        let (_h_n2, h_nm1, lsc) = hermite_orthonormal_scaled(n - 1, xv);
        let lw = -log_n - 2.0 * (h_nm1.abs().max(1e-300).ln() + lsc) - half_log_pi;
        log_w.push(lw);
        let raw_w = (lw + half_log_pi).exp();
        w.push(if raw_w.is_finite() { raw_w } else { sqrt_pi * lw.exp() });
        z.push(sqrt2 * xv);
    }
    GhRule { x, w, z, log_w }
}

/// Log-sum-exp helper for numerically stable marginal likelihood accumulation.
#[inline]
pub fn log_sum_exp(vals: &[f64]) -> f64 {
    let max_v = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !max_v.is_finite() {
        return max_v;
    }
    let s: f64 = vals.iter().map(|&v| (v - max_v).exp()).sum();
    max_v + s.ln()
}

/// Integration method matching Stata's `intmethod()` options.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum IntMethod {
    Mvaghermite,
    Aghermite,
    Ghermite,
}

impl IntMethod {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "mvaghermite" | "mvag" | "mv" => Ok(Self::Mvaghermite),
            "aghermite" | "agh" | "ag" => Ok(Self::Aghermite),
            "ghermite" | "gh" => Ok(Self::Ghermite),
            other => Err(crate::errors::rc_err(198, format!("invalid intmethod({other})"))),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Mvaghermite => "mvaghermite",
            Self::Aghermite => "aghermite",
            Self::Ghermite => "ghermite",
        }
    }
}

/// Snapshot stored by any quadrature-based RE estimator for `quadchk`.
#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct QuadchkSpec {
    pub cmd: String,
    pub depvar: String,
    pub rhs_tokens: Vec<String>,
    pub panel_var: String,
    pub time_var: Option<String>,
    pub mask: Vec<bool>,
    pub offset_var: Option<String>,
    pub offset_is_log: bool,
    pub noconstant: bool,
    pub intmethod: IntMethod,
    pub intpoints: usize,
    pub vce: VceMode,
    pub extra_opts: HashMap<String, String>,
    pub orig_ll: f64,
    pub orig_param_names: Vec<String>,
    pub orig_coefs: Vec<f64>,
    pub orig_raw_theta: Vec<f64>,
}

/// Helper: symmetric 4-point finite-difference Hessian of a scalar log-likelihood `f`
/// at parameter vector `theta`.
#[allow(clippy::needless_range_loop)]
pub fn numerical_hessian<F>(f: &F, theta: &[f64]) -> Vec<Vec<f64>>
where
    F: Fn(&[f64]) -> f64,
{
    let p = theta.len();
    let f0 = f(theta);
    let mut h = vec![0.0; p];
    for i in 0..p {
        // Optimal eps^(1/4) step for second-order finite differences of log-likelihoods
        h[i] = 1e-4 * (1.0 + theta[i].abs());
    }
    let mut hess = vec![vec![0.0; p]; p];
    let mut t = theta.to_vec();
    for i in 0..p {
        t[i] = theta[i] + h[i];
        let fp = f(&t);
        t[i] = theta[i] - h[i];
        let fm = f(&t);
        t[i] = theta[i];
        hess[i][i] = (fp - 2.0 * f0 + fm) / (h[i] * h[i]);
    }
    for i in 0..p {
        for j in (i + 1)..p {
            t[i] = theta[i] + h[i];
            t[j] = theta[j] + h[j];
            let fpp = f(&t);
            t[j] = theta[j] - h[j];
            let fpm = f(&t);
            t[i] = theta[i] - h[i];
            let fmm = f(&t);
            t[j] = theta[j] + h[j];
            let fmp = f(&t);
            t[i] = theta[i];
            t[j] = theta[j];
            let hij = (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j]);
            hess[i][j] = hij;
            hess[j][i] = hij;
        }
    }
    hess
}

/// Central finite-difference gradient of scalar function `f` at `theta`.
pub fn numerical_gradient<F>(f: &F, theta: &[f64]) -> Vec<f64>
where
    F: Fn(&[f64]) -> f64,
{
    let p = theta.len();
    let mut g = vec![0.0; p];
    let mut t = theta.to_vec();
    for i in 0..p {
        let hi = 1e-6 * (1.0 + theta[i].abs());
        t[i] = theta[i] + hi;
        let fp = f(&t);
        t[i] = theta[i] - hi;
        let fm = f(&t);
        t[i] = theta[i];
        g[i] = (fp - fm) / (2.0 * hi);
    }
    g
}

/// Maximize a smooth log-likelihood via BFGS (with diagonal scaling and Armijo
/// backtracking), then optionally polish with damped Newton using numerical Hessian.
#[allow(clippy::needless_range_loop)]
pub fn maximize_bfgs<F>(f: &F, init: &[f64], max_iter: usize, tol: f64) -> (Vec<f64>, f64, usize)
where
    F: Fn(&[f64]) -> f64,
{
    let p = init.len();
    let mut x = init.to_vec();
    let mut fx = f(&x);
    let mut grad = numerical_gradient(f, &x);
    let mut inv_h = vec![vec![0.0; p]; p];
    for i in 0..p {
        inv_h[i][i] = 1.0;
    }
    let mut iters = 0usize;
    for iter in 0..max_iter {
        iters = iter + 1;
        let gnorm = grad.iter().map(|g| g * g).sum::<f64>().sqrt();
        if gnorm < tol {
            break;
        }
        // Ascent direction d = inv_h * grad
        let mut d = vec![0.0; p];
        for i in 0..p {
            for j in 0..p {
                d[i] += inv_h[i][j] * grad[j];
            }
        }
        let mut dg: f64 = d.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        if dg <= 0.0 || !dg.is_finite() {
            d = grad.clone();
            inv_h = vec![vec![0.0; p]; p];
            for i in 0..p {
                inv_h[i][i] = 1.0;
            }
            dg = d.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        }
        let max_d = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = if max_d > 5.0 { 5.0 / max_d } else { 1.0 };
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        while alpha > 1e-10 {
            for i in 0..p {
                x_new[i] = x[i] + alpha * d[i];
            }
            f_new = f(&x_new);
            if f_new.is_finite() && f_new >= fx + 1e-4 * alpha * dg {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Try plain gradient direction
            let g_max = grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            alpha = if g_max > 1.0 { 1.0 / g_max } else { 1.0 };
            while alpha > 1e-10 {
                for i in 0..p {
                    x_new[i] = x[i] + alpha * grad[i];
                }
                f_new = f(&x_new);
                if f_new.is_finite() && f_new > fx {
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
        }
        if !accepted {
            break;
        }
        let grad_new = numerical_gradient(f, &x_new);
        let s: Vec<f64> = (0..p).map(|i| x_new[i] - x[i]).collect();
        let y: Vec<f64> = (0..p).map(|i| grad[i] - grad_new[i]).collect(); // -Δgrad for maximization
        let sy: f64 = s.iter().zip(y.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-12 && sy.is_finite() {
            let mut hy = vec![0.0; p];
            for i in 0..p {
                for j in 0..p {
                    hy[i] += inv_h[i][j] * y[j];
                }
            }
            let yhy: f64 = y.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let c1 = (sy + yhy) / (sy * sy);
            for i in 0..p {
                for j in 0..p {
                    inv_h[i][j] += c1 * s[i] * s[j] - (hy[i] * s[j] + s[i] * hy[j]) / sy;
                }
            }
        }
        let step_norm = s.iter().map(|v| v * v).sum::<f64>().sqrt();
        let df = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        grad = grad_new;
        if step_norm < 1e-9 && df < 1e-9 * (1.0 + fx.abs()) {
            break;
        }
    }
    // Polish with damped Newton steps using numerical Hessian so OIM SEs match exact MLE
    for _ in 0..12 {
        let g = numerical_gradient(f, &x);
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-10 {
            break;
        }
        let h = numerical_hessian(f, &x);
        let neg_h: Vec<Vec<f64>> = h
            .iter()
            .map(|r| r.iter().map(|&v| -v).collect())
            .collect();
        let Ok(inv) = invert_matrix(&neg_h) else {
            break;
        };
        let mut step = vec![0.0; p];
        for i in 0..p {
            for j in 0..p {
                step[i] += inv[i][j] * g[j];
            }
        }
        let dir: f64 = step.iter().zip(g.iter()).map(|(a, b)| a * b).sum();
        if dir <= 0.0 || !dir.is_finite() {
            break;
        }
        let mut alpha = 1.0;
        let mut improved = false;
        while alpha > 1e-10 {
            let xn: Vec<f64> = (0..p).map(|i| x[i] + alpha * step[i]).collect();
            let fnv = f(&xn);
            if fnv.is_finite() && fnv > fx {
                x = xn;
                fx = fnv;
                improved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !improved {
            break;
        }
    }
    (x, fx, iters)
}

/// Invert negative numerical Hessian to get OIM covariance matrix.
pub fn oim_vcov<F>(f: &F, theta: &[f64]) -> Vec<Vec<f64>>
where
    F: Fn(&[f64]) -> f64,
{
    let h = numerical_hessian(f, theta);
    let neg_h: Vec<Vec<f64>> = h
        .iter()
        .map(|r| r.iter().map(|&v| -v).collect())
        .collect();
    invert_matrix(&neg_h).unwrap_or_else(|_| vec![vec![0.0; theta.len()]; theta.len()])
}

/// Compute Stata-style linear interpolation percentile (for `xtdescribe` / `theta`).
pub fn stata_quantile(sorted: &[f64], p: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return sorted[0];
    }
    // Stata's `summarize, detail` / `xtdescribe` percentile formula:
    // np = p * n / 100; if integer, average sorted[np-1] and sorted[np], else sorted[floor(np)].
    let np = p * (n as f64) / 100.0;
    let rounded = np.round();
    if (np - rounded).abs() < 1e-9 {
        let k = rounded as usize;
        if k == 0 {
            sorted[0]
        } else if k >= n {
            sorted[n - 1]
        } else {
            0.5 * (sorted[k - 1] + sorted[k])
        }
    } else {
        let k = np.floor() as usize;
        sorted[k.min(n - 1)]
    }
}

/// Format integer with thousands commas (e.g. `28534` -> `"28,534"`).
pub fn fmt_commas(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// Escape XML special characters for SVG output.
/// Bounded tolerance for matching panel timestamps on a grid with spacing `delta`.
/// Always strictly below `0.25 * |delta|` so large `%tc` or `YYYYMMDD` timestamps never
/// alias adjacent periods.
pub fn time_grid_tol(target: f64, delta: f64) -> f64 {
    let d = delta.abs();
    if d > 0.0 {
        (1e-6 * d)
            .max(64.0 * f64::EPSILON * target.abs().max(1.0))
            .min(0.25 * d)
    } else {
        1e-9 * (1.0 + target.abs())
    }
}

pub fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn panel_key_num_orders_negatives_zero_positives_monotonically() {
        let vals = [12.0, -2.0, 0.0, 3.0, -10.0, -0.0];
        let mut map: BTreeMap<PanelKey, usize> = BTreeMap::new();
        for &v in &vals {
            let pk = PanelKey::from_cell(&Cell::Number(v)).expect("finite key");
            *map.entry(pk).or_insert(0) += 1;
        }
        let sorted: Vec<f64> = map.keys().filter_map(PanelKey::as_f64).collect();
        assert_eq!(sorted, vec![-10.0, -2.0, 0.0, 3.0, 12.0]);
        assert_eq!(map[&PanelKey::from_cell(&Cell::Number(0.0)).unwrap()], 2);
        assert_eq!(
            PanelKey::from_cell(&Cell::Number(-0.0)),
            PanelKey::from_cell(&Cell::Number(0.0))
        );
    }

    #[test]
    fn parse_delta_spec_clock_units() {
        assert_eq!(parse_delta_spec("500 ms", "clock").unwrap(), 500.0);
        assert_eq!(parse_delta_spec("1 s", "clock").unwrap(), 1_000.0);
        assert_eq!(parse_delta_spec("2 seconds", "Clock").unwrap(), 2_000.0);
        assert_eq!(parse_delta_spec("5 minutes", "clock").unwrap(), 300_000.0);
        assert_eq!(parse_delta_spec("2 weeks", "daily").unwrap(), 14.0);
        assert!(parse_delta_spec("-1 s", "clock").is_err());
    }
}
