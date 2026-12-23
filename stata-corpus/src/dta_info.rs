use std::path::Path;

use dta::stata::dta::dta_reader::DtaReader;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VariableInfo {
    pub name: String,
    #[serde(rename = "type")]
    pub storage_type: String,
    pub format: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub label: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub value_label: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DtaInfo {
    pub release: String,
    pub observations: u64,
    pub variables: Vec<VariableInfo>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub dataset_label: String,
}

pub fn inspect_dta(path: &Path) -> Result<DtaInfo, String> {
    let mut characteristic_reader = DtaReader::new()
        .from_path(path)
        .map_err(|err| err.to_string())?
        .read_header()
        .map_err(|err| err.to_string())?
        .read_schema()
        .map_err(|err| err.to_string())?;

    let header = characteristic_reader.header().clone();
    let schema = characteristic_reader.schema().clone();
    characteristic_reader
        .skip_to_end()
        .map_err(|err| err.to_string())?;

    let variables = schema
        .variables()
        .iter()
        .map(|var| VariableInfo {
            name: var.name().to_string(),
            storage_type: var.variable_type().to_string(),
            format: var.format().to_string(),
            label: var.label().to_string(),
            value_label: var.value_label_name().to_string(),
        })
        .collect();

    Ok(DtaInfo {
        release: header.release().to_string(),
        observations: header.observation_count(),
        variables,
        dataset_label: header.dataset_label().to_string(),
    })
}
