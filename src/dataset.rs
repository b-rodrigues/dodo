use std::borrow::Cow;
use std::path::Path;

use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::characteristic::Characteristic;
use dta::stata::dta::dta_reader::DtaReader;
use dta::stata::dta::dta_writer::DtaWriter;
use dta::stata::dta::header::Header;
use dta::stata::dta::release::Release;
use dta::stata::dta::schema::Schema;
use dta::stata::dta::value::Value;
use dta::stata::dta::value_label::ValueLabelSet;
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
    Number(f64),
    String(String),
}

impl Cell {
    pub fn as_number(&self) -> Option<f64> {
        match self {
            Cell::Number(value) => Some(*value),
            _ => None,
        }
    }

    pub fn as_string(&self) -> Option<&str> {
        match self {
            Cell::String(value) => Some(value),
            _ => None,
        }
    }

    pub fn is_missing(&self) -> bool {
        matches!(self, Cell::Missing)
    }

    pub fn truthy(&self) -> bool {
        match self {
            // In Stata ([U] 13.2.4), any nonzero value — including missing (.) —
            // is interpreted as true; only 0 (or empty string) is false.
            Cell::Missing => true,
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
}

impl Dataset {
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
        while let Some(record) = record_reader
            .read_record()
            .map_err(|err| err.to_string())?
        {
            let mut row = Vec::with_capacity(record.values().len());
            for value in record.values() {
                let cell = match value {
                    Value::Byte(value) => value
                        .present()
                        .map(|value| Cell::Number(f64::from(value)))
                        .unwrap_or(Cell::Missing),
                    Value::Int(value) => value
                        .present()
                        .map(|value| Cell::Number(f64::from(value)))
                        .unwrap_or(Cell::Missing),
                    Value::Long(value) => value
                        .present()
                        .map(|value| Cell::Number(f64::from(value)))
                        .unwrap_or(Cell::Missing),
                    Value::Float(value) => value
                        .present()
                        .map(|value| Cell::Number(f64::from(value)))
                        .unwrap_or(Cell::Missing),
                    Value::Double(value) => value
                        .present()
                        .map(Cell::Number)
                        .unwrap_or(Cell::Missing),
                    Value::String(value) => Cell::String(value.to_string()),
                    Value::LongStringRef(_) => {
                        return Err(format!(
                            "{}: strL long strings are not supported yet",
                            path.display()
                        ));
                    }
                };
                row.push(cell);
            }
            rows.push(row);
        }

        let mut long_string_reader = record_reader
            .into_long_string_reader()
            .map_err(|err| err.to_string())?;
        long_string_reader
            .skip_to_end()
            .map_err(|err| err.to_string())?;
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
        })
    }

    pub fn to_dta(&self, path: &Path) -> Result<(), String> {
        let header = Header::builder(self.release, self.byte_order)
            .dataset_label(self.dataset_label.clone())
            .timestamp(self.timestamp.clone())
            .build();

        let mut schema_builder = Schema::builder().sort_order(self.sort_order.clone());
        for variable in &self.variables {
            let mut builder = Variable::builder(variable.storage_type, &variable.name)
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
            for (variable, cell) in self.variables.iter().zip(row) {
                values.push(cell_to_value(cell, variable.storage_type)?);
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
            .position(|variable| variable.name.eq_ignore_ascii_case(name))
    }

    pub fn column_index(&self, name: &str) -> Result<usize, String> {
        self.variable_index(name)
            .ok_or_else(|| format!("variable '{name}' not found"))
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
            return Err(format!("variable '{name}' already defined"));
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
            row.push(value);
        }
        Ok(())
    }

    pub fn set_column(&mut self, column: usize, values: Vec<Cell>) -> Result<(), String> {
        if column >= self.variables.len() {
            return Err(format!("column index {column} out of range"));
        }
        if values.len() != self.rows.len() {
            return Err(format!(
                "replacement column has {} values for {} observations",
                values.len(),
                self.rows.len()
            ));
        }
        for (row, value) in self.rows.iter_mut().zip(values) {
            row[column] = value;
        }
        Ok(())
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
        Ok(())
    }

    pub fn drop_rows_where(&mut self, predicate: impl Fn(usize) -> bool) {
        let mut index = 0usize;
        self.rows.retain(|_| {
            let keep = !predicate(index);
            index += 1;
            keep
        });
    }

    pub fn keep_rows_where(&mut self, predicate: impl Fn(usize) -> bool) {
        let mut index = 0usize;
        self.rows.retain(|_| {
            let keep = predicate(index);
            index += 1;
            keep
        });
    }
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

fn cell_to_value(cell: &Cell, storage_type: VariableType) -> Result<Value<'static>, String> {
    match storage_type {
        VariableType::Byte => match cell {
            Cell::Missing => Ok(Value::Byte(StataByte::Missing(MissingValue::System))),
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
            Cell::String(_) => Err("cannot write string to float variable".to_string()),
            Cell::Number(value) => Ok(Value::Float(StataFloat::Present(*value as f32))),
        },
        VariableType::Double => match cell {
            Cell::Missing => Ok(Value::Double(StataDouble::Missing(MissingValue::System))),
            Cell::String(_) => Err("cannot write string to double variable".to_string()),
            Cell::Number(value) => Ok(Value::Double(StataDouble::Present(*value))),
        },
        VariableType::FixedString(width) => match cell {
            Cell::Missing => Ok(Value::String(Cow::Owned(String::new()))),
            Cell::Number(value) => Ok(Value::String(Cow::Owned(format!("{value}")))),
            Cell::String(value) => {
                let mut truncated = value.clone();
                let width = usize::from(width);
                if truncated.len() > width {
                    while truncated.len() > width {
                        if truncated.pop().is_none() {
                            break;
                        }
                    }
                }
                Ok(Value::String(Cow::Owned(truncated)))
            }
        },
        VariableType::LongString => Err("writing strL variables is not supported yet".to_string()),
    }
}
