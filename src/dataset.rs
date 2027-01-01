use std::borrow::Cow;
use std::cell::Cell as StdCell;
use std::io::Cursor;
use std::path::Path;

thread_local! {
    static VARABBREV_ENABLED: StdCell<bool> = const { StdCell::new(true) };
}

pub fn set_varabbrev(enabled: bool) {
    VARABBREV_ENABLED.with(|c| c.set(enabled));
}

pub fn varabbrev_enabled() -> bool {
    VARABBREV_ENABLED.with(|c| c.get())
}

use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::characteristic::{Characteristic, CharacteristicTarget};
use dta::stata::dta::dta_reader::DtaReader;
use dta::stata::dta::dta_writer::DtaWriter;
use dta::stata::dta::header::Header;
use dta::stata::dta::release::Release;
use dta::stata::dta::schema::Schema;
use dta::stata::dta::value::Value;
use dta::stata::dta::value_label::{ValueLabelEntry, ValueLabelSet};
use dta::stata::dta::variable::Variable;
use dta::stata::dta::variable_type::VariableType;
use dta::stata::missing_value::MissingValue;
use dta::stata::stata_byte::StataByte;
use dta::stata::stata_double::StataDouble;
use dta::stata::stata_float::StataFloat;
use dta::stata::stata_int::StataInt;
use dta::stata::stata_long::StataLong;
use dta::stata::stata_timestamp::StataTimestamp;

#[derive(Debug, Clone, PartialEq)]
pub enum Cell {
    Missing,
    ExtendedMissing(MissingValue),
    Number(f64),
    String(String),
}

impl Cell {
    pub fn from_missing_value(value: MissingValue) -> Self {
        if value == MissingValue::System {
            Cell::Missing
        } else {
            Cell::ExtendedMissing(value)
        }
    }

    pub fn as_number(&self) -> Option<f64> {
        match self {
            Cell::Number(value) => Some(*value),
            _ => None,
        }
    }

    pub fn is_missing(&self) -> bool {
        matches!(self, Cell::Missing | Cell::ExtendedMissing(_))
    }

    pub fn truthy(&self) -> bool {
        match self {
            // In Stata ([U] 13.2.4), any nonzero value — including missing (.)
            // and extended missing values (.a..z) — is interpreted as true;
            // only 0 (or empty string) is false.
            Cell::Missing | Cell::ExtendedMissing(_) => true,
            Cell::Number(value) => *value != 0.0 && !value.is_nan(),
            Cell::String(value) => !value.is_empty(),
        }
    }
}

#[derive(Debug, Clone)]
pub struct VariableMeta {
    pub name: String,
    pub storage_type: VariableType,
    pub format: String,
    pub label: String,
    pub value_label: String,
}

#[derive(Debug, Clone)]
pub struct Dataset {
    pub release: Release,
    pub byte_order: ByteOrder,
    pub dataset_label: String,
    pub timestamp: Option<StataTimestamp>,
    pub variables: Vec<VariableMeta>,
    pub rows: Vec<Vec<Cell>>,
    pub value_labels: Vec<ValueLabelSet>,
    pub characteristics: Vec<Characteristic>,
    pub sort_order: Vec<u32>,
    pub sort_preserve_tags: Vec<Vec<usize>>,
}

impl Dataset {
    pub fn empty() -> Self {
        Self {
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
        }
    }

    pub fn from_dta(path: &Path) -> Result<Self, String> {
        let mut characteristic_reader = DtaReader::new()
            .from_path(path)
            .map_err(|err| format!("{}: {err}", path.display()))?
            .read_header()
            .map_err(|err| err.to_string())?
            .read_schema()
            .map_err(|err| err.to_string())?;

        let header = characteristic_reader.header().clone();
        let schema = characteristic_reader.schema().clone();

        let mut characteristics = Vec::new();
        while let Some(characteristic) = characteristic_reader
            .read_characteristic()
            .map_err(|err| err.to_string())?
        {
            characteristics.push(characteristic);
        }

        let mut record_reader = characteristic_reader
            .into_record_reader()
            .map_err(|err| err.to_string())?;

        let mut rows = Vec::with_capacity(header.observation_count() as usize);
        let mut strl_refs: Vec<(usize, usize, dta::stata::dta::long_string_ref::LongStringRef)> =
            Vec::new();
        while let Some(record) = record_reader
            .read_record()
            .map_err(|err| err.to_string())?
        {
            let mut row = Vec::with_capacity(record.values().len());
            for value in record.values() {
                let cell = match value {
                    Value::Byte(value) => match *value {
                        StataByte::Present(value) => Cell::Number(f64::from(value)),
                        StataByte::Missing(value) => Cell::from_missing_value(value),
                    },
                    Value::Int(value) => match *value {
                        StataInt::Present(value) => Cell::Number(f64::from(value)),
                        StataInt::Missing(value) => Cell::from_missing_value(value),
                    },
                    Value::Long(value) => match *value {
                        StataLong::Present(value) => Cell::Number(f64::from(value)),
                        StataLong::Missing(value) => Cell::from_missing_value(value),
                    },
                    Value::Float(value) => match *value {
                        StataFloat::Present(value) => Cell::Number(f64::from(value)),
                        StataFloat::Missing(value) => Cell::from_missing_value(value),
                    },
                    Value::Double(value) => match *value {
                        StataDouble::Present(value) => Cell::Number(value),
                        StataDouble::Missing(value) => Cell::from_missing_value(value),
                    },
                    Value::String(value) => Cell::String(value.to_string()),
                    Value::LongStringRef(lref) => {
                        strl_refs.push((rows.len(), row.len(), *lref));
                        Cell::String(String::new())
                    }
                };
                row.push(cell);
            }
            rows.push(row);
        }

        let mut long_string_reader = record_reader
            .into_long_string_reader()
            .map_err(|err| err.to_string())?;
        if !strl_refs.is_empty() {
            let encoding = long_string_reader.encoding();
            let mut strl_table = dta::stata::dta::long_string_table::LongStringTable::for_reading();
            long_string_reader
                .read_remaining_into(&mut strl_table)
                .map_err(|err| err.to_string())?;
            for (row_idx, col_idx, lref) in strl_refs {
                if let Some(ls) = strl_table.get(&lref) {
                    let text = ls
                        .data_str(encoding)
                        .map(|c| c.into_owned())
                        .unwrap_or_else(|| {
                            String::from_utf8_lossy(ls.data())
                                .trim_end_matches('\0')
                                .to_string()
                        });
                    rows[row_idx][col_idx] = Cell::String(text);
                }
            }
        } else {
            long_string_reader
                .skip_to_end()
                .map_err(|err| err.to_string())?;
        }
        let mut value_label_reader = long_string_reader
            .into_value_label_reader()
            .map_err(|err| err.to_string())?;
        let mut value_labels = Vec::new();
        while let Some(set) = value_label_reader
            .read_value_label_set()
            .map_err(|err| err.to_string())?
        {
            value_labels.push(set);
        }

        let variables = schema
            .variables()
            .iter()
            .map(|variable| VariableMeta {
                name: variable.name().to_string(),
                storage_type: variable.variable_type(),
                format: variable.format().to_string(),
                label: variable.label().to_string(),
                value_label: variable.value_label_name().to_string(),
            })
            .collect();

        Ok(Self {
            release: header.release(),
            byte_order: header.byte_order(),
            dataset_label: header.dataset_label().to_string(),
            timestamp: header.timestamp().cloned(),
            variables,
            rows,
            value_labels,
            characteristics,
            sort_order: schema.sort_order().to_vec(),
            sort_preserve_tags: Vec::new(),
        })
    }

    pub fn to_dta(&self, path: &Path) -> Result<(), String> {
        let header = Header::builder(self.release, self.byte_order)
            .dataset_label(self.dataset_label.clone())
            .timestamp(self.timestamp)
            .build();

        let mut effective_types = Vec::with_capacity(self.variables.len());
        let mut schema_builder = Schema::builder().sort_order(self.sort_order.clone());
        for (col_idx, variable) in self.variables.iter().enumerate() {
            let eff_type = match variable.storage_type {
                VariableType::LongString => {
                    let max_len = self
                        .rows
                        .iter()
                        .filter_map(|r| match r.get(col_idx) {
                            Some(Cell::String(s)) => Some(s.len()),
                            _ => None,
                        })
                        .max()
                        .unwrap_or(1);
                    if max_len > 2045 {
                        return Err(format!(
                            "writing strL variable '{}' exceeding 2045 bytes ({max_len} bytes) is not supported yet",
                            variable.name
                        ));
                    }
                    VariableType::FixedString(max_len.max(1) as u16)
                }
                other => other,
            };
            effective_types.push(eff_type);
            let mut builder = Variable::builder(eff_type, &variable.name)
                .format(&variable.format);
            if !variable.label.is_empty() {
                builder = builder.label(&variable.label);
            }
            if !variable.value_label.is_empty() {
                builder = builder.value_label_name(&variable.value_label);
            }
            schema_builder = schema_builder.add_variable(builder);
        }
        let schema = schema_builder.build().map_err(|err| err.to_string())?;

        let mut characteristic_writer = DtaWriter::new()
            .from_path(path)
            .map_err(|err| format!("{}: {err}", path.display()))?
            .write_header(header)
            .map_err(|err| err.to_string())?
            .write_schema(schema)
            .map_err(|err| err.to_string())?;

        for characteristic in &self.characteristics {
            characteristic_writer
                .write_characteristic(characteristic)
                .map_err(|err| err.to_string())?;
        }

        let mut record_writer = characteristic_writer
            .into_record_writer()
            .map_err(|err| err.to_string())?;

        for (row_index, row) in self.rows.iter().enumerate() {
            if row.len() != self.variables.len() {
                return Err(format!(
                    "row {row_index} has {} values but schema has {} variables",
                    row.len(),
                    self.variables.len()
                ));
            }
            let mut values = Vec::with_capacity(row.len());
            for (&eff_type, cell) in effective_types.iter().zip(row) {
                let cell = match (cell, eff_type) {
                    (Cell::String(value), VariableType::FixedString(width)) => {
                        Cell::String(truncate_fixed_string(value, width, self.release))
                    }
                    _ => coerce_cell(cell.clone(), eff_type),
                };
                values.push(cell_to_value(&cell, eff_type)?);
            }
            record_writer
                .write_record(&values)
                .map_err(|err| err.to_string())?;
        }

        let mut value_label_writer = record_writer
            .into_long_string_writer()
            .map_err(|err| err.to_string())?
            .into_value_label_writer()
            .map_err(|err| err.to_string())?;
        for set in &self.value_labels {
            value_label_writer
                .write_value_label_set(set)
                .map_err(|err| err.to_string())?;
        }
        value_label_writer.finish().map_err(|err| err.to_string())?;
        Ok(())
    }

    pub fn variable_index(&self, name: &str) -> Option<usize> {
        self.variables
            .iter()
            .position(|variable| variable.name == name)
    }

    pub fn set_characteristic(
        &mut self,
        target: CharacteristicTarget,
        name: &str,
        value: &str,
    ) -> Result<(), String> {
        self.characteristics
            .retain(|c| !(c.target() == &target && c.name() == name));
        if !value.is_empty() {
            let ch = make_characteristic(target, name, value)?;
            self.characteristics.push(ch);
        }
        Ok(())
    }

    pub fn column_index(&self, name: &str) -> Result<usize, String> {
        if let Some(index) = self.variable_index(name) {
            return Ok(index);
        }
        // Stata variable abbreviations (`set varabbrev on`, the default): a name that is
        // a unique prefix of exactly one variable refers to that variable.
        if varabbrev_enabled()
            && !name.is_empty()
            && name.chars().all(|c| c.is_alphanumeric() || c == '_')
        {
            let hits: Vec<usize> = self
                .variables
                .iter()
                .enumerate()
                .filter(|(_, v)| v.name.starts_with(name))
                .map(|(i, _)| i)
                .collect();
            match hits.len() {
                1 => return Ok(hits[0]),
                n if n > 1 => {
                    return Err(crate::errors::rc_err(
                        111,
                        format!("ambiguous abbreviation: {name}"),
                    ))
                }
                _ => {}
            }
        }
        Err(crate::errors::rc_err(111, format!("variable '{name}' not found")))
    }

    pub fn row_count(&self) -> usize {
        self.rows.len()
    }

    pub fn get_value(&self, row: usize, column: usize) -> Option<&Cell> {
        self.rows.get(row).and_then(|values| values.get(column))
    }

    pub fn add_variable(
        &mut self,
        name: String,
        storage_type: VariableType,
        values: Vec<Cell>,
    ) -> Result<(), String> {
        if self.variable_index(&name).is_some() {
            return Err(crate::errors::rc_err(110, format!("variable {name} already defined")));
        }
        if values.len() != self.rows.len() {
            return Err(format!(
                "new variable '{name}' has {} values for {} observations",
                values.len(),
                self.rows.len()
            ));
        }
        let format = default_format(storage_type).to_string();
        self.variables.push(VariableMeta {
            name,
            storage_type,
            format,
            label: String::new(),
            value_label: String::new(),
        });
        for (row, value) in self.rows.iter_mut().zip(values) {
            row.push(coerce_cell(value, storage_type));
        }
        Ok(())
    }

    pub fn rename_variables(&mut self, pairs: &[(String, String)]) -> Result<(), String> {
        let mut names: Vec<String> = self.variables.iter().map(|variable| variable.name.clone()).collect();
        for (old_name, new_name) in pairs {
            let index = self.variable_index(old_name).ok_or_else(|| {
                crate::errors::rc_err(111, format!("variable '{old_name}' not found"))
            })?;
            names[index] = new_name.clone();
        }
        let mut seen: std::collections::HashSet<String> = std::collections::HashSet::new();
        for name in &names {
            if !valid_variable_name(name) {
                return Err(format!("invalid variable name '{name}'"));
            }
            if !seen.insert(name.clone()) {
                return Err(format!("variable name '{name}' already defined"));
            }
        }
        for (variable, name) in self.variables.iter_mut().zip(names) {
            variable.name = name;
        }
        Ok(())
    }

    pub fn set_value_label_name(&mut self, variable: &str, label_name: &str) -> Result<(), String> {
        let index = self.column_index(variable)?;
        self.variables[index].value_label = if label_name == "." {
            String::new()
        } else {
            label_name.to_string()
        };
        Ok(())
    }

    pub fn define_value_label(&mut self, name: &str, pairs: &[(i32, String)], add: bool) {
        let mut entries: Vec<(i32, String)> = Vec::new();
        if add {
            if let Some(existing) = self.value_labels.iter().find(|set| set.name() == name) {
                entries.extend(
                    existing
                        .entries()
                        .iter()
                        .map(|entry| (entry.value(), entry.label().to_string())),
                );
            }
        }
        for (value, label) in pairs {
            if let Some(existing) = entries.iter_mut().find(|(v, _)| v == value) {
                existing.1 = label.clone();
            } else {
                entries.push((*value, label.clone()));
            }
        }
        entries.sort_by_key(|(value, _)| *value);
        self.value_labels
            .retain(|set| set.name() != name);
        let entries = entries
            .into_iter()
            .map(|(value, label)| ValueLabelEntry::new(value, label))
            .collect();
        self.value_labels.push(ValueLabelSet::new(name.to_string(), entries));
    }

    pub fn drop_value_label(&mut self, name: &str) {
        self.value_labels.retain(|set| set.name() != name);
        for variable in &mut self.variables {
            if variable.value_label == name {
                variable.value_label.clear();
            }
        }
    }

    pub fn reorder_variables(&mut self, new_order: &[usize]) -> Result<(), String> {
        if new_order.len() != self.variables.len() {
            return Err("variable order must include every variable exactly once".to_string());
        }
        let mut seen = vec![false; self.variables.len()];
        for &index in new_order {
            if index >= seen.len() || seen[index] {
                return Err("variable order contains duplicate or invalid indices".to_string());
            }
            seen[index] = true;
        }
        let mut old_to_new = vec![usize::MAX; self.variables.len()];
        for (new_index, &old_index) in new_order.iter().enumerate() {
            old_to_new[old_index] = new_index;
        }
        let old_variables = std::mem::take(&mut self.variables);
        self.variables = new_order.iter().map(|&index| old_variables[index].clone()).collect();
        for row in &mut self.rows {
            let old_row = std::mem::take(row);
            *row = new_order.iter().map(|&index| old_row[index].clone()).collect();
        }
        let mut sort_order = Vec::new();
        for &entry in &self.sort_order {
            let old_index = entry as usize;
            if old_index < old_to_new.len() && old_to_new[old_index] != usize::MAX {
                sort_order.push(old_to_new[old_index] as u32);
            }
        }
        self.sort_order = sort_order;
        Ok(())
    }

    pub fn retain_variables(&mut self, keep: &[usize]) -> Result<(), String> {
        let mut seen = vec![false; self.variables.len()];
        for &index in keep {
            if index >= seen.len() || seen[index] {
                return Err("kept variables contain duplicate or invalid indices".to_string());
            }
            seen[index] = true;
        }
        let mut old_to_new = vec![usize::MAX; self.variables.len()];
        for (new_index, &old_index) in keep.iter().enumerate() {
            old_to_new[old_index] = new_index;
        }
        let old_variables = std::mem::take(&mut self.variables);
        self.variables = keep.iter().map(|&index| old_variables[index].clone()).collect();
        for row in &mut self.rows {
            let old_row = std::mem::take(row);
            *row = keep.iter().map(|&index| old_row[index].clone()).collect();
        }
        let mut sort_order = Vec::new();
        for &entry in &self.sort_order {
            let old_index = entry as usize;
            if old_index < old_to_new.len() && old_to_new[old_index] != usize::MAX {
                sort_order.push(old_to_new[old_index] as u32);
            }
        }
        self.sort_order = sort_order;
        Ok(())
    }

    pub fn sort_rows(&mut self, keys: &[(usize, bool)]) {
        self.sort_rows_with_missing(keys, false);
    }

    /// Sort rows by `(column, ascending)`.
    /// Matches Stata `[D] sort` and `[D] gsort`:
    /// - Ascending: missing values sort LAST (`.`, `.a`, ..., `.z`).
    /// - Descending: missing values STILL sort LAST unless `missing_first_desc` (`gsort ..., mfirst`) is true.
    pub fn sort_rows_with_missing(&mut self, keys: &[(usize, bool)], missing_first_desc: bool) {
        let mut order: Vec<usize> = (0..self.rows.len()).collect();
        order.sort_by(|&left, &right| {
            for &(column, ascending) in keys {
                let a = &self.rows[left][column];
                let b = &self.rows[right][column];
                let ordering = if ascending || missing_first_desc {
                    let ord = compare_cells(a, b);
                    if ascending { ord } else { ord.reverse() }
                } else {
                    match (a.is_missing(), b.is_missing()) {
                        (false, true) => std::cmp::Ordering::Less,
                        (true, false) => std::cmp::Ordering::Greater,
                        (true, true) => compare_cells(a, b),
                        (false, false) => compare_cells(a, b).reverse(),
                    }
                };
                if ordering != std::cmp::Ordering::Equal {
                    return ordering;
                }
            }
            std::cmp::Ordering::Equal
        });
        let old_rows = std::mem::take(&mut self.rows);
        let mut slots: Vec<Option<Vec<Cell>>> = old_rows.into_iter().map(Some).collect();
        self.rows = order
            .iter()
            .map(|&index| slots[index].take().expect("row index appears once"))
            .collect();
        for tags in &mut self.sort_preserve_tags {
            if tags.len() == order.len() {
                let old_tags = std::mem::take(tags);
                *tags = order.iter().map(|&index| old_tags[index]).collect();
            }
        }
        if !missing_first_desc && keys.iter().all(|&(_, asc)| asc) {
            self.sort_order = keys.iter().map(|&(column, _)| column as u32).collect();
        } else {
            self.sort_order.clear();
        }
    }

    /// Push a sort-preserve tracking permutation before entering a `sortpreserve` program.
    pub fn push_sort_preserve(&mut self) -> Vec<u32> {
        self.sort_preserve_tags.push((0..self.rows.len()).collect());
        self.sort_order.clone()
    }

    /// Restore row order and `sort_order` when exiting a `sortpreserve` program.
    pub fn pop_sort_preserve(&mut self, saved_sort_order: Vec<u32>) {
        if let Some(tags) = self.sort_preserve_tags.pop() {
            if tags.len() == self.rows.len() {
                let mut order: Vec<usize> = (0..tags.len()).collect();
                order.sort_by_key(|&i| tags[i]);
                let old_rows = std::mem::take(&mut self.rows);
                let mut slots: Vec<Option<Vec<Cell>>> = old_rows.into_iter().map(Some).collect();
                self.rows = order
                    .iter()
                    .map(|&index| slots[index].take().expect("row index appears once"))
                    .collect();
                for outer_tags in &mut self.sort_preserve_tags {
                    if outer_tags.len() == order.len() {
                        let old_tags = std::mem::take(outer_tags);
                        *outer_tags = order.iter().map(|&index| old_tags[index]).collect();
                    }
                }
                self.sort_order = saved_sort_order;
            }
        }
    }

    #[allow(dead_code)]
    pub fn compress(&mut self) {
        let all: Vec<usize> = (0..self.variables.len()).collect();
        self.compress_columns(&all);
    }

    pub fn compress_columns(&mut self, columns: &[usize]) {
        for &column in columns {
            if column >= self.variables.len() {
                continue;
            }
            let current = self.variables[column].storage_type;
            let target = match current {
                VariableType::Byte
                | VariableType::Int
                | VariableType::Long
                | VariableType::Float
                | VariableType::Double => compress_numeric_type(
                    self.rows.iter().map(|row| &row[column]),
                    current,
                ),
                VariableType::FixedString(width) => {
                    let max_len = self
                        .rows
                        .iter()
                        .filter_map(|row| match &row[column] {
                            Cell::String(value) => Some(value.len()),
                            _ => None,
                        })
                        .max()
                        .unwrap_or(0);
                    let width = usize::from(width).min(max_len.max(1)).max(1);
                    VariableType::FixedString(width as u16)
                }
                VariableType::LongString => VariableType::LongString,
            };
            if target != current && type_size(target) <= type_size(current) {
                self.variables[column].storage_type = target;
                self.variables[column].format = default_format(target).to_string();
            }
        }
    }

    pub fn drop_variable(&mut self, name: &str) -> Result<(), String> {
        let index = self.column_index(name)?;
        self.variables.remove(index);
        for row in &mut self.rows {
            row.remove(index);
        }
        self.sort_order.retain(|&entry| entry != index as u32);
        for entry in &mut self.sort_order {
            if *entry > index as u32 {
                *entry -= 1;
            }
        }
        if self.variables.is_empty() {
            self.rows.clear();
        }
        Ok(())
    }

}

fn valid_variable_name(name: &str) -> bool {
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

/// Constructs a `dta::Characteristic` via an in-memory Stata V118 round-trip
/// (since `dta 0.6.0` keeps `Characteristic::new` crate-private).
pub fn make_characteristic(
    target: CharacteristicTarget,
    name: &str,
    value: &str,
) -> Result<Characteristic, String> {
    let header = Header::builder(Release::V118, ByteOrder::LittleEndian).build();
    let schema = Schema::builder().build().map_err(|e| e.to_string())?;
    let mut cursor = Cursor::new(Vec::new());
    {
        let cw = DtaWriter::new()
            .from_writer(&mut cursor)
            .write_header(header)
            .map_err(|e| e.to_string())?
            .write_schema(schema)
            .map_err(|e| e.to_string())?;
        let rw = cw.into_record_writer().map_err(|e| e.to_string())?;
        let vlw = rw
            .into_long_string_writer()
            .map_err(|e| e.to_string())?
            .into_value_label_writer()
            .map_err(|e| e.to_string())?;
        vlw.finish().map_err(|e| e.to_string())?;
    }
    let mut bytes = cursor.into_inner();
    let close_tag = b"</characteristics>";
    let pos = bytes
        .windows(close_tag.len())
        .position(|w| w == close_tag)
        .ok_or_else(|| "internal error: missing characteristics tag".to_string())?;
    let var_name_len = 129usize; // Stata V118 fixed string length for var/char names
    let mut var_buf = vec![0u8; var_name_len];
    let target_bytes = target.as_variable_name().as_bytes();
    let copy_t = target_bytes.len().min(var_name_len - 1);
    var_buf[..copy_t].copy_from_slice(&target_bytes[..copy_t]);

    let mut name_buf = vec![0u8; var_name_len];
    let name_bytes = name.as_bytes();
    let copy_n = name_bytes.len().min(var_name_len - 1);
    name_buf[..copy_n].copy_from_slice(&name_bytes[..copy_n]);

    let val_bytes = value.as_bytes();
    let payload_len = (var_name_len + var_name_len + val_bytes.len() + 1) as u32;
    let mut entry = Vec::with_capacity(4 + 4 + payload_len as usize + 5);
    entry.extend_from_slice(b"<ch>");
    entry.extend_from_slice(&payload_len.to_le_bytes());
    entry.extend_from_slice(&var_buf);
    entry.extend_from_slice(&name_buf);
    entry.extend_from_slice(val_bytes);
    entry.push(0);
    entry.extend_from_slice(b"</ch>");

    bytes.splice(pos..pos, entry);
    let mut cr = DtaReader::new()
        .from_reader(Cursor::new(bytes))
        .read_header()
        .map_err(|e| e.to_string())?
        .read_schema()
        .map_err(|e| e.to_string())?;
    cr.read_characteristic()
        .map_err(|e| e.to_string())?
        .ok_or_else(|| "internal error: failed to decode characteristic".to_string())
}

pub fn default_format(storage_type: VariableType) -> &'static str {
    match storage_type {
        VariableType::Byte | VariableType::Int => "%8.0g",
        VariableType::Long => "%12.0g",
        VariableType::Float => "%9.0g",
        VariableType::Double => "%10.0g",
        VariableType::FixedString(_) => "%9s",
        VariableType::LongString => "%9s",
    }
}

pub fn compare_cells(left: &Cell, right: &Cell) -> std::cmp::Ordering {
    let left_rank = match left {
        Cell::Missing => Some(0i32),
        Cell::ExtendedMissing(value) => Some(i32::from(value.code())),
        _ => None,
    };
    let right_rank = match right {
        Cell::Missing => Some(0i32),
        Cell::ExtendedMissing(value) => Some(i32::from(value.code())),
        _ => None,
    };
    match (left_rank, right_rank) {
        (Some(left), Some(right)) => left.cmp(&right),
        (Some(_), None) => std::cmp::Ordering::Greater,
        (None, Some(_)) => std::cmp::Ordering::Less,
        (None, None) => match (left, right) {
            (Cell::Number(left), Cell::Number(right)) => {
                left.partial_cmp(right).unwrap_or(std::cmp::Ordering::Equal)
            }
            (Cell::String(left), Cell::String(right)) => left.cmp(right),
            _ => std::cmp::Ordering::Equal,
        },
    }
}

/// Truncates a string to fit a fixed-string variable's storage width.
///
/// Formats >= 118 store UTF-8, so the width is a byte count and truncation
/// must land on a UTF-8 character boundary. Older formats use Windows-1252
/// (one byte per representable character), where the width counts characters
/// rather than UTF-8 bytes.
fn truncate_fixed_string(value: &str, width: u16, release: Release) -> String {
    let width = usize::from(width);
    if release >= Release::V118 {
        if value.len() <= width {
            return value.to_string();
        }
        let mut end = width;
        while end > 0 && !value.is_char_boundary(end) {
            end -= 1;
        }
        value[..end].to_string()
    } else {
        value.chars().take(width).collect()
    }
}

pub fn coerce_cell(cell: Cell, storage_type: VariableType) -> Cell {
    match storage_type {
        VariableType::Byte => coerce_integer(cell, -128.0, 100.0),
        VariableType::Int => coerce_integer(cell, -32768.0, 32740.0),
        VariableType::Long => coerce_integer(cell, -2_147_483_648.0, 2_147_483_620.0),
        VariableType::Float => match cell {
            Cell::Number(value) => {
                let value = value as f32;
                if value.is_finite() {
                    Cell::Number(f64::from(value))
                } else {
                    Cell::Missing
                }
            }
            other => other,
        },
        VariableType::Double => cell,
        VariableType::FixedString(width) => match cell {
            Cell::String(mut value) => {
                let width = usize::from(width);
                while value.len() > width {
                    if value.pop().is_none() {
                        break;
                    }
                }
                Cell::String(value)
            }
            other => other,
        },
        VariableType::LongString => cell,
    }
}

fn coerce_integer(cell: Cell, minimum: f64, maximum: f64) -> Cell {
    match cell {
        Cell::Number(value) => {
            let value = value.trunc();
            if value.is_finite() && (minimum..=maximum).contains(&value) {
                Cell::Number(value)
            } else {
                Cell::Missing
            }
        }
        other => other,
    }
}

fn type_size(storage_type: VariableType) -> u32 {
    match storage_type {
        VariableType::Byte => 1,
        VariableType::Int => 2,
        VariableType::Long | VariableType::Float => 4,
        VariableType::Double => 8,
        VariableType::FixedString(width) => u32::from(width),
        VariableType::LongString => 255,
    }
}

fn compress_numeric_type<'a>(
    cells: impl Iterator<Item = &'a Cell>,
    current: VariableType,
) -> VariableType {
    let mut all_integer = true;
    let mut fits_float = true;
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    for cell in cells {
        let Cell::Number(value) = cell else {
            if matches!(cell, Cell::String(_)) {
                return current;
            }
            continue;
        };
        if value.fract() != 0.0 || !value.is_finite() {
            all_integer = false;
        }
        if f64::from(*value as f32) != *value {
            fits_float = false;
        }
        minimum = minimum.min(*value);
        maximum = maximum.max(*value);
    }
    if minimum == f64::INFINITY {
        return VariableType::Byte;
    }
    if all_integer {
        if minimum >= -128.0 && maximum <= 100.0 {
            VariableType::Byte
        } else if minimum >= -32768.0 && maximum <= 32740.0 {
            VariableType::Int
        } else if minimum >= -2_147_483_648.0 && maximum <= 2_147_483_620.0 {
            VariableType::Long
        } else if fits_float {
            VariableType::Float
        } else {
            VariableType::Double
        }
    } else if fits_float {
        VariableType::Float
    } else {
        VariableType::Double
    }
}

fn cell_to_value(cell: &Cell, storage_type: VariableType) -> Result<Value<'static>, String> {
    match storage_type {
        VariableType::Byte => match cell {
            Cell::Missing => Ok(Value::Byte(StataByte::Missing(MissingValue::System))),
            Cell::ExtendedMissing(value) => Ok(Value::Byte(StataByte::Missing(*value))),
            Cell::String(_) => Err("cannot write string to byte variable".to_string()),
            Cell::Number(value) => {
                let value = value.trunc();
                if !(-128.0..=100.0).contains(&value) {
                    return Err(format!("value {value} out of range for byte"));
                }
                Ok(Value::Byte(StataByte::Present(value as i8)))
            }
        },
        VariableType::Int => match cell {
            Cell::Missing => Ok(Value::Int(StataInt::Missing(MissingValue::System))),
            Cell::ExtendedMissing(value) => Ok(Value::Int(StataInt::Missing(*value))),
            Cell::String(_) => Err("cannot write string to int variable".to_string()),
            Cell::Number(value) => {
                let value = value.trunc();
                if !(-32768.0..=32740.0).contains(&value) {
                    return Err(format!("value {value} out of range for int"));
                }
                Ok(Value::Int(StataInt::Present(value as i16)))
            }
        },
        VariableType::Long => match cell {
            Cell::Missing => Ok(Value::Long(StataLong::Missing(MissingValue::System))),
            Cell::ExtendedMissing(value) => Ok(Value::Long(StataLong::Missing(*value))),
            Cell::String(_) => Err("cannot write string to long variable".to_string()),
            Cell::Number(value) => {
                let value = value.trunc();
                if !(-2_147_483_648.0..=2_147_483_620.0).contains(&value) {
                    return Err(format!("value {value} out of range for long"));
                }
                Ok(Value::Long(StataLong::Present(value as i32)))
            }
        },
        VariableType::Float => match cell {
            Cell::Missing => Ok(Value::Float(StataFloat::Missing(MissingValue::System))),
            Cell::ExtendedMissing(value) => Ok(Value::Float(StataFloat::Missing(*value))),
            Cell::String(_) => Err("cannot write string to float variable".to_string()),
            Cell::Number(value) => Ok(Value::Float(StataFloat::Present(*value as f32))),
        },
        VariableType::Double => match cell {
            Cell::Missing => Ok(Value::Double(StataDouble::Missing(MissingValue::System))),
            Cell::ExtendedMissing(value) => Ok(Value::Double(StataDouble::Missing(*value))),
            Cell::String(_) => Err("cannot write string to double variable".to_string()),
            Cell::Number(value) => Ok(Value::Double(StataDouble::Present(*value))),
        },
        VariableType::FixedString(_) => match cell {
            Cell::Missing | Cell::ExtendedMissing(_) => Ok(Value::String(Cow::Owned(String::new()))),
            Cell::Number(value) => Ok(Value::String(Cow::Owned(format!("{value}")))),
            Cell::String(value) => Ok(Value::String(Cow::Owned(value.clone()))),
        },
        VariableType::LongString => Err("writing strL variables is not supported yet".to_string()),
    }
}

/// Typed columnar representation of a Stata variable with native extended-missing tags.
#[derive(Debug, Clone, PartialEq)]
#[allow(dead_code)]
pub enum ColumnData {
    Numeric {
        values: Vec<f64>,
        missing: Vec<Option<MissingValue>>,
    },
    Str(Vec<String>),
}

#[allow(dead_code)]
impl ColumnData {
    pub fn len(&self) -> usize {
        match self {
            ColumnData::Numeric { values, .. } => values.len(),
            ColumnData::Str(items) => items.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn get_cell(&self, row: usize) -> Cell {
        match self {
            ColumnData::Numeric { values, missing } => match missing[row] {
                None => Cell::Number(values[row]),
                Some(MissingValue::System) => Cell::Missing,
                Some(ext) => Cell::ExtendedMissing(ext),
            },
            ColumnData::Str(items) => Cell::String(items[row].clone()),
        }
    }
}

#[allow(dead_code)]
impl Dataset {
    /// Extract a single column in typed columnar layout (preserving `.` and `.a`..`.z`).
    pub fn column_data(&self, col: usize) -> ColumnData {
        let n = self.rows.len();
        let is_str = matches!(
            self.variables[col].storage_type,
            VariableType::FixedString(_) | VariableType::LongString
        );
        if is_str {
            let mut items = Vec::with_capacity(n);
            for row in &self.rows {
                match &row[col] {
                    Cell::String(s) => items.push(s.clone()),
                    Cell::Number(v) => items.push(format!("{v}")),
                    Cell::Missing | Cell::ExtendedMissing(_) => items.push(String::new()),
                }
            }
            ColumnData::Str(items)
        } else {
            let mut values = Vec::with_capacity(n);
            let mut missing = Vec::with_capacity(n);
            for row in &self.rows {
                match &row[col] {
                    Cell::Number(v) => {
                        values.push(*v);
                        missing.push(None);
                    }
                    Cell::Missing => {
                        values.push(0.0);
                        missing.push(Some(MissingValue::System));
                    }
                    Cell::ExtendedMissing(ext) => {
                        values.push(0.0);
                        missing.push(Some(*ext));
                    }
                    Cell::String(_) => {
                        values.push(0.0);
                        missing.push(Some(MissingValue::System));
                    }
                }
            }
            ColumnData::Numeric { values, missing }
        }
    }

    /// Convert all columns into typed columnar vectors.
    pub fn to_columns(&self) -> Vec<ColumnData> {
        (0..self.variables.len())
            .map(|c| self.column_data(c))
            .collect()
    }

    /// Reconstruct row storage from typed columns.
    pub fn apply_columns(&mut self, columns: &[ColumnData]) -> Result<(), String> {
        if columns.len() != self.variables.len() {
            return Err("column count mismatch".to_string());
        }
        let n = columns.first().map_or(0, ColumnData::len);
        let mut rows = Vec::with_capacity(n);
        for r in 0..n {
            let mut row = Vec::with_capacity(columns.len());
            for col in columns {
                row.push(col.get_cell(r));
            }
            rows.push(row);
        }
        self.rows = rows;
        Ok(())
    }
}

/// Parse a Stata time-series operator token like `L.x`, `L2.x`, `F.x`, `D.x`, `D2.x`, `S4.x`.
/// Returns `Some((op_upper, order, var_name))` if valid.
pub fn parse_ts_op(token: &str) -> Option<(char, usize, &str)> {
    let (prefix, var) = token.split_once('.')?;
    if prefix.is_empty() || var.is_empty() {
        return None;
    }
    let mut chars = prefix.chars();
    let op = chars.next()?.to_ascii_uppercase();
    if !matches!(op, 'L' | 'F' | 'D' | 'S') {
        return None;
    }
    let rest: String = chars.collect();
    let order = if rest.is_empty() {
        1
    } else if rest.chars().all(|c| c.is_ascii_digit()) {
        rest.parse::<usize>().ok()?
    } else {
        return None;
    };
    Some((op, order, var))
}

/// Evaluate a Stata time-series operator (`L`, `F`, `D`, `S`) at `row` using the
/// active `tsset`/`xtset` `panel_var` and `time_var`.
pub fn eval_ts_op(
    dataset: &Dataset,
    row: usize,
    panel_var: Option<&str>,
    time_var: Option<&str>,
    var_col: usize,
    op: char,
    order: usize,
) -> Result<Cell, String> {
    let tname = time_var.ok_or_else(|| "time variable not set (run tsset or xtset)".to_string())?;
    let t_col = dataset.column_index(tname)?;
    let p_col = match panel_var {
        Some(pv) => Some(dataset.column_index(pv)?),
        None => None,
    };
    let Some(t_cur) = dataset.rows[row][t_col].as_number() else {
        return Ok(Cell::Missing);
    };
    let lookup_delta = |delta: f64| -> Option<f64> {
        let target_t = t_cur + delta;
        if delta == 0.0 {
            return dataset.rows[row][var_col].as_number();
        }
        let n = dataset.rows.len();
        let p_cur = p_col.map(|c| &dataset.rows[row][c]);
        if delta < 0.0 {
            let mut r = row;
            while r > 0 {
                r -= 1;
                if let Some(pc) = p_col {
                    if compare_cells(&dataset.rows[r][pc], p_cur.unwrap()) != std::cmp::Ordering::Equal {
                        break;
                    }
                }
                if let Some(tr) = dataset.rows[r][t_col].as_number() {
                    if (tr - target_t).abs() < 1e-9 {
                        return dataset.rows[r][var_col].as_number();
                    }
                    if tr < target_t - 1e-9 {
                        break;
                    }
                }
            }
        } else {
            let mut r = row + 1;
            while r < n {
                if let Some(pc) = p_col {
                    if compare_cells(&dataset.rows[r][pc], p_cur.unwrap()) != std::cmp::Ordering::Equal {
                        break;
                    }
                }
                if let Some(tr) = dataset.rows[r][t_col].as_number() {
                    if (tr - target_t).abs() < 1e-9 {
                        return dataset.rows[r][var_col].as_number();
                    }
                    if tr > target_t + 1e-9 {
                        break;
                    }
                }
                r += 1;
            }
        }
        None
    };

    match op {
        'L' => Ok(lookup_delta(-(order as f64))
            .map(Cell::Number)
            .unwrap_or(Cell::Missing)),
        'F' => Ok(lookup_delta(order as f64)
            .map(Cell::Number)
            .unwrap_or(Cell::Missing)),
        'S' => {
            if order == 0 {
                return Ok(dataset.rows[row][var_col].clone());
            }
            match (lookup_delta(0.0), lookup_delta(-(order as f64))) {
                (Some(cur), Some(prev)) => Ok(Cell::Number(cur - prev)),
                _ => Ok(Cell::Missing),
            }
        }
        'D' => {
            if order == 0 {
                return Ok(dataset.rows[row][var_col].clone());
            }
            // k-th difference: sum_{j=0..=k} (-1)^j * C(k, j) * x_{t - j}
            let mut acc = 0.0;
            let mut binom = 1.0_f64;
            for j in 0..=order {
                let Some(val) = lookup_delta(-(j as f64)) else {
                    return Ok(Cell::Missing);
                };
                let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                acc += sign * binom * val;
                binom = binom * ((order - j) as f64) / ((j + 1) as f64);
            }
            Ok(Cell::Number(acc))
        }
        _ => Ok(Cell::Missing),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columnar_round_trip_preserves_numbers_strings_and_extended_missings() {
        let mut ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vec![
                VariableMeta {
                    name: "x".to_string(),
                    storage_type: VariableType::Double,
                    format: "%10.0g".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                },
                VariableMeta {
                    name: "s".to_string(),
                    storage_type: VariableType::FixedString(8),
                    format: "%8s".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                },
            ],
            rows: vec![
                vec![Cell::Number(42.5), Cell::String("alpha".to_string())],
                vec![Cell::Missing, Cell::String(String::new())],
                vec![
                    Cell::ExtendedMissing(MissingValue::A),
                    Cell::String("beta".to_string()),
                ],
                vec![
                    Cell::ExtendedMissing(MissingValue::Z),
                    Cell::String("gamma".to_string()),
                ],
            ],
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        let orig_rows = ds.rows.clone();
        let cols = ds.to_columns();
        assert_eq!(cols.len(), 2);
        ds.rows.clear();
        ds.apply_columns(&cols).unwrap();
        assert_eq!(ds.rows, orig_rows);
    }
}
