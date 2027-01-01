//! Adapter around the `sas7bdat` crate for reading SAS7BDAT datasets and
//! companion `.sas7bcat` value-label catalogs into Dodo's `Dataset`.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::characteristic::CharacteristicTarget;
use dta::stata::dta::release::Release;
use dta::stata::dta::value_label::{ValueLabelEntry, ValueLabelSet};
use dta::stata::dta::variable_type::VariableType;
use dta::stata::missing_value::MissingValue;
use sas7bdat::catalog::parse_catalog_file;
use sas7bdat::{
    special_missing_tag, ColumnBuffer, Dataset as SasDataset, DecodeMode, LogicalType,
    OpenOptions, OrderingMode, TemporalDecodeOptions, ValueKey, ValueType,
};

use crate::dataset::{make_characteristic, Cell, Dataset, VariableMeta};

fn is_valid_stata_name(name: &str) -> bool {
    if name.is_empty() || name.len() > 32 {
        return false;
    }
    let mut chars = name.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !(first.is_ascii_alphabetic() || first == '_') {
        return false;
    }
    chars.all(|ch| ch.is_ascii_alphanumeric() || ch == '_')
}

fn sanitize_var_name(raw: &str, used: &mut Vec<String>, reserved: &[String]) -> (String, bool) {
    let trimmed = raw.trim();
    if is_valid_stata_name(trimmed) && !used.iter().any(|u| u.eq_ignore_ascii_case(trimmed)) {
        used.push(trimmed.to_string());
        return (trimmed.to_string(), false);
    }
    let mut idx = 1usize;
    loop {
        let cand = format!("v{idx}");
        if !used.iter().any(|u| u.eq_ignore_ascii_case(&cand))
            && !reserved.iter().any(|r| r.eq_ignore_ascii_case(&cand))
        {
            used.push(cand.clone());
            return (cand, true);
        }
        idx += 1;
    }
}

fn sanitize_label_name(raw: &str, used: &mut Vec<String>) -> String {
    let trimmed = raw.trim().trim_start_matches('$').trim_end_matches('.');
    let mut base = String::new();
    for (i, ch) in trimmed.chars().enumerate() {
        if ch.is_ascii_alphanumeric() || ch == '_' {
            if i == 0 && ch.is_ascii_digit() {
                base.push('_');
            }
            base.push(ch);
        } else {
            base.push('_');
        }
    }
    if base.is_empty() {
        base.push('_');
    }
    if base.len() > 32 {
        base.truncate(32);
    }
    if !used.iter().any(|u| u.eq_ignore_ascii_case(&base)) {
        used.push(base.clone());
        return base;
    }
    let mut suffix = 1usize;
    loop {
        let sfx = format!("_{suffix}");
        let keep = 32usize.saturating_sub(sfx.len());
        let mut cand = base[..base.len().min(keep)].to_string();
        cand.push_str(&sfx);
        if !used.iter().any(|u| u.eq_ignore_ascii_case(&cand)) {
            used.push(cand.clone());
            return cand;
        }
        suffix += 1;
    }
}

fn normalize_sas_format_name(fmt: &str) -> String {
    let s = fmt.trim().trim_end_matches('.').trim();
    // Strip trailing decimals/width digits like `FMT8.2` -> `FMT8.` -> `FMT`,
    // keeping digits embedded in the format name itself when followed by letters.
    let s = s.split('.').next().unwrap_or(s);
    s.trim_end_matches(|c: char| c.is_ascii_digit()).to_ascii_uppercase()
}

fn match_catalog_label(
    fmt_opt: Option<&str>,
    catalog_map: &HashMap<String, String>,
) -> String {
    let Some(raw) = fmt_opt else {
        return String::new();
    };
    let exact = raw.trim().trim_end_matches('.').trim().to_ascii_uppercase();
    if exact.is_empty() {
        return String::new();
    }
    if let Some(name) = catalog_map.get(&exact) {
        return name.clone();
    }
    let stripped = normalize_sas_format_name(raw);
    if !stripped.is_empty() {
        if let Some(name) = catalog_map.get(&stripped) {
            return name.clone();
        }
    }
    String::new()
}

fn truncate_80_chars(s: &str) -> (String, Option<String>) {
    if s.chars().count() <= 80 {
        (s.to_string(), None)
    } else {
        (s.chars().take(80).collect(), Some(s.to_string()))
    }
}

#[inline]
fn is_valid(valid: Option<&[u64]>, row: usize) -> bool {
    match valid {
        None => true,
        Some(bits) => bits
            .get(row / 64)
            .is_some_and(|word| (word >> (row % 64)) & 1 != 0),
    }
}

fn map_missing_bits(bits: u64) -> Cell {
    let mv = match special_missing_tag(bits) {
        Some('A') => Some(MissingValue::A),
        Some('B') => Some(MissingValue::B),
        Some('C') => Some(MissingValue::C),
        Some('D') => Some(MissingValue::D),
        Some('E') => Some(MissingValue::E),
        Some('F') => Some(MissingValue::F),
        Some('G') => Some(MissingValue::G),
        Some('H') => Some(MissingValue::H),
        Some('I') => Some(MissingValue::I),
        Some('J') => Some(MissingValue::J),
        Some('K') => Some(MissingValue::K),
        Some('L') => Some(MissingValue::L),
        Some('M') => Some(MissingValue::M),
        Some('N') => Some(MissingValue::N),
        Some('O') => Some(MissingValue::O),
        Some('P') => Some(MissingValue::P),
        Some('Q') => Some(MissingValue::Q),
        Some('R') => Some(MissingValue::R),
        Some('S') => Some(MissingValue::S),
        Some('T') => Some(MissingValue::T),
        Some('U') => Some(MissingValue::U),
        Some('V') => Some(MissingValue::V),
        Some('W') => Some(MissingValue::W),
        Some('X') => Some(MissingValue::X),
        Some('Y') => Some(MissingValue::Y),
        Some('Z') => Some(MissingValue::Z),
        _ => None,
    };
    match mv {
        Some(m) => Cell::ExtendedMissing(m),
        None => Cell::Missing,
    }
}

/// Read a `.sas7bdat` file (and optional `.sas7bcat` value-label catalog) into a Dodo `Dataset`.
pub fn read_sas7bdat_file(
    path: &Path,
    bcat_path: Option<&Path>,
    encoding_override: Option<&str>,
) -> Result<Dataset, String> {
    let mut open_builder = OpenOptions::builder();
    if let Some(enc) = encoding_override {
        open_builder = open_builder
            .encoding(enc)
            .map_err(|e| format!("invalid encoding '{enc}': {e}"))?;
    }
    let open_opts = open_builder.build();
    let sas_ds = SasDataset::open_with(path, open_opts).map_err(|e| e.to_string())?;

    let mut value_labels = Vec::new();
    let mut catalog_map: HashMap<String, String> = HashMap::new();
    let mut used_label_names: Vec<String> = Vec::new();
    if let Some(bp) = bcat_path {
        let catalog = parse_catalog_file(bp).map_err(|e| e.to_string())?;
        for ls in catalog.label_sets {
            if ls.value_type != ValueType::Numeric {
                continue;
            }
            let mut dedup: BTreeMap<i32, String> = BTreeMap::new();
            for lbl in ls.labels {
                let code_opt = match lbl.key {
                    ValueKey::Integer(v) => Some(v),
                    ValueKey::Numeric(v)
                        if v.is_finite()
                            && v.fract() == 0.0
                            && v >= i32::MIN as f64
                            && v <= i32::MAX as f64 =>
                    {
                        Some(v as i32)
                    }
                    _ => None,
                };
                if let Some(code) = code_opt {
                    dedup.insert(code, lbl.label);
                }
            }
            if !dedup.is_empty() {
                let stata_name = sanitize_label_name(&ls.name, &mut used_label_names);
                let raw_key = ls.name.trim().trim_end_matches('.').trim().to_ascii_uppercase();
                catalog_map.entry(raw_key).or_insert_with(|| stata_name.clone());
                let entries: Vec<ValueLabelEntry> = dedup
                    .into_iter()
                    .map(|(code, text)| ValueLabelEntry::new(code, text))
                    .collect();
                value_labels.push(ValueLabelSet::new(stata_name, entries));
            }
        }
    }

    let mut characteristics = Vec::new();
    let raw_ds_label = sas_ds.metadata().file_label.as_deref().unwrap_or("");
    let (ds_lbl_trunc, ds_lbl_orig) = truncate_80_chars(raw_ds_label);
    if let Some(orig) = ds_lbl_orig {
        characteristics.push(make_characteristic(
            CharacteristicTarget::Dataset,
            "sas_orig_label",
            &orig,
        )?);
    }

    let sas_cols = sas_ds.columns();
    let n_cols = sas_cols.len();
    let mut variables = Vec::with_capacity(n_cols);
    let mut logical_types = Vec::with_capacity(n_cols);
    let mut used_names = Vec::with_capacity(n_cols);
    let reserved_names: Vec<String> = sas_cols
        .iter()
        .map(|col| col.name.trim().to_string())
        .filter(|name| is_valid_stata_name(name))
        .collect();

    for (c, col) in sas_cols.iter().enumerate() {
        let raw_name = if col.name.trim().is_empty() {
            format!("v{}", c + 1)
        } else {
            col.name.trim().to_string()
        };
        let (vname, renamed) = sanitize_var_name(&raw_name, &mut used_names, &reserved_names);
        if renamed {
            characteristics.push(make_characteristic(
                CharacteristicTarget::Variable(vname.clone()),
                "sas_orig_name",
                &raw_name,
            )?);
        }

        let raw_vlabel = col.label.as_deref().unwrap_or("");
        let (vlabel, orig_vlabel) = truncate_80_chars(raw_vlabel);
        if let Some(orig) = orig_vlabel {
            characteristics.push(make_characteristic(
                CharacteristicTarget::Variable(vname.clone()),
                "sas_orig_label",
                &orig,
            )?);
        }

        let (storage_type, format) = match col.logical_type {
            LogicalType::String | LogicalType::Bytes => {
                if (col.physical_width as usize) > 2045 {
                    (VariableType::LongString, "%9s".to_string())
                } else {
                    let w = (col.physical_width as usize).clamp(1, 2045);
                    (VariableType::FixedString(w as u16), format!("%{w}s"))
                }
            }
            LogicalType::Date => (VariableType::Double, "%td".to_string()),
            LogicalType::DateTime => (VariableType::Double, "%tc".to_string()),
            LogicalType::Time => (VariableType::Double, "%tcHH:MM:SS".to_string()),
            LogicalType::Float | LogicalType::Integer => {
                (VariableType::Double, "%10.0g".to_string())
            }
        };
        let value_label = if matches!(col.logical_type, LogicalType::String | LogicalType::Bytes) {
            String::new()
        } else {
            match_catalog_label(col.format.as_deref(), &catalog_map)
        };
        logical_types.push(col.logical_type);
        variables.push(VariableMeta {
            name: vname,
            storage_type,
            format,
            label: vlabel,
            value_label,
        });
    }

    // Keep numeric/temporal columns as raw f64 so special missing-value NaN tags
    // are preserved behind the batch validity mask.
    let temporal_opts = TemporalDecodeOptions::builder()
        .decode_dates(false)
        .decode_datetimes(false)
        .decode_times(false)
        .build();

    let mut rows: Vec<Vec<Cell>> = Vec::new();
    let batches = sas_ds
        .scan()
        .with_ordering(OrderingMode::Stable)
        .with_decode_mode(DecodeMode::TypedLossless)
        .with_temporal_options(temporal_opts)
        .collect_batches()
        .map_err(|e| e.to_string())?;

    for batch in batches {
        let cols = batch.borrowed_columns();
        let n_rows = batch.row_count;
        rows.reserve(n_rows);
        for r in 0..n_rows {
            let mut row = Vec::with_capacity(n_cols);
            for (c, col_buf) in cols.iter().enumerate() {
                let ltype = logical_types[c];
                let cell = match col_buf {
                    ColumnBuffer::F64(buf) => {
                        let v = buf.values[r];
                        if !is_valid(buf.valid, r) || v.is_nan() {
                            map_missing_bits(v.to_bits())
                        } else if !v.is_finite() {
                            Cell::Missing
                        } else if matches!(ltype, LogicalType::DateTime | LogicalType::Time) {
                            Cell::Number(v * 1000.0)
                        } else {
                            Cell::Number(v)
                        }
                    }
                    ColumnBuffer::I32(buf) => {
                        if is_valid(buf.valid, r) {
                            Cell::Number(f64::from(buf.values[r]))
                        } else {
                            Cell::Missing
                        }
                    }
                    ColumnBuffer::I64(buf) => {
                        if is_valid(buf.valid, r) {
                            Cell::Number(buf.values[r] as f64)
                        } else {
                            Cell::Missing
                        }
                    }
                    ColumnBuffer::Date(buf) => {
                        if is_valid(buf.valid, r) {
                            Cell::Number(f64::from(buf.values[r].days_since_sas_epoch))
                        } else {
                            Cell::Missing
                        }
                    }
                    ColumnBuffer::DateTime(buf) => {
                        if is_valid(buf.valid, r) {
                            Cell::Number(buf.values[r].seconds_since_sas_epoch as f64 * 1000.0)
                        } else {
                            Cell::Missing
                        }
                    }
                    ColumnBuffer::Time(buf) => {
                        if is_valid(buf.valid, r) {
                            Cell::Number(f64::from(buf.values[r].seconds_since_midnight) * 1000.0)
                        } else {
                            Cell::Missing
                        }
                    }
                    ColumnBuffer::Utf8(buf) => {
                        if is_valid(buf.valid, r) {
                            let start = buf.offsets[r] as usize;
                            let end = buf.offsets[r + 1] as usize;
                            let s = std::str::from_utf8(&buf.data[start..end])
                                .map(str::to_string)
                                .unwrap_or_else(|_| {
                                    String::from_utf8_lossy(&buf.data[start..end]).into_owned()
                                });
                            Cell::String(s)
                        } else {
                            Cell::String(String::new())
                        }
                    }
                    ColumnBuffer::RawBytes(buf) => {
                        if is_valid(buf.valid, r) {
                            let start = buf.offsets[r] as usize;
                            let mut end = buf.offsets[r + 1] as usize;
                            while end > start && buf.data[end - 1] == b' ' {
                                end -= 1;
                            }
                            Cell::String(
                                String::from_utf8_lossy(&buf.data[start..end]).into_owned(),
                            )
                        } else {
                            Cell::String(String::new())
                        }
                    }
                };
                row.push(cell);
            }
            rows.push(row);
        }
    }

    Ok(Dataset {
        release: Release::V118,
        byte_order: ByteOrder::LittleEndian,
        dataset_label: ds_lbl_trunc,
        timestamp: None,
        variables,
        rows,
        sort_order: Vec::new(),
        value_labels,
        characteristics,
        sort_preserve_tags: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_ordinal_and_complement_missing_tags() {
        // Ordinal `.A` (0xFD) and complement `.A` (0xBE) / `.Z` (0xA5)
        assert_eq!(
            map_missing_bits(0xFFFF_FD00_0000_0000),
            Cell::ExtendedMissing(MissingValue::A)
        );
        assert_eq!(
            map_missing_bits(0x7FF8_BE00_0000_0000),
            Cell::ExtendedMissing(MissingValue::A)
        );
        assert_eq!(
            map_missing_bits(0x7FF8_A500_0000_0000),
            Cell::ExtendedMissing(MissingValue::Z)
        );
        // Plain `.` in both spellings maps to system missing.
        assert_eq!(map_missing_bits(0xFFFF_FE00_0000_0000), Cell::Missing);
        assert_eq!(map_missing_bits(0x7FF8_D100_0000_0000), Cell::Missing);
    }

    #[test]
    fn rejects_invalid_sas7bdat_file() {
        let p = std::env::temp_dir().join(format!("dodo_bad_sas_{}.sas7bdat", std::process::id()));
        std::fs::write(&p, vec![0u8; 512]).unwrap();
        let res = read_sas7bdat_file(&p, None, None);
        std::fs::remove_file(&p).ok();
        assert!(res.is_err());
    }

    #[test]
    fn normalizes_and_sanitizes_catalog_label_names() {
        let mut used = Vec::new();
        assert_eq!(sanitize_label_name("$sex-fmt.", &mut used), "sex_fmt");
        assert_eq!(sanitize_label_name("sex_fmt", &mut used), "sex_fmt_1");
        let long_raw = "abcdefghijklmnopqrstuvwxyz1234567890";
        let san = sanitize_label_name(long_raw, &mut used);
        assert!(san.len() <= 32);
        assert_eq!(sanitize_label_name("9bad", &mut used), "_9bad");

        assert_eq!(normalize_sas_format_name("SEXFMT."), "SEXFMT");
        assert_eq!(normalize_sas_format_name("YESNO8."), "YESNO");
        assert_eq!(normalize_sas_format_name("FMT12.2"), "FMT");

        let mut cmap = HashMap::new();
        cmap.insert("YESNO".to_string(), "yesno_lbl".to_string());
        cmap.insert("FMT8".to_string(), "fmt8_lbl".to_string());
        assert_eq!(match_catalog_label(Some("yesno8."), &cmap), "yesno_lbl");
        assert_eq!(match_catalog_label(Some("FMT8."), &cmap), "fmt8_lbl");
        assert_eq!(match_catalog_label(Some("OTHER."), &cmap), "");
    }

    #[test]
    fn sanitize_var_name_avoids_later_valid_v_columns() {
        let reserved = vec!["v1".to_string()];
        let mut used = Vec::new();
        let (n1, r1) = sanitize_var_name("bad-name", &mut used, &reserved);
        let (n2, r2) = sanitize_var_name("v1", &mut used, &reserved);
        assert_eq!(n1, "v2");
        assert!(r1);
        assert_eq!(n2, "v1");
        assert!(!r2);
    }
}
