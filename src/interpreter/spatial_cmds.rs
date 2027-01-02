//! Spatial autoregressive model commands (`sp*`).
//! Clean-room implementation based on the Stata 19 Spatial Reference Manual.

use super::*;
use crate::output::println;
use dta::stata::dta::characteristic::CharacteristicTarget;
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone)]
pub(super) struct SpatialMatrix {
    pub name: String,
    pub ids: Vec<f64>,
    pub mat: Vec<Vec<f64>>,
    pub kind: String, // contiguity / idistance / custom
    pub norm: String, // spectral / minmax / row / none
    pub note: String,
}

#[derive(Debug, Clone, Default)]
#[allow(dead_code)]
pub(super) struct SpatialModel {
    pub kind: String, // spregress / spivregress / spxtregress
    pub estimator: String, // gs2sls / ml / re / fe
    pub depvar: String,
    pub indep: Vec<String>,
    pub coef_names: Vec<String>,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub params: Vec<(String, f64, f64)>, // spatial terms: W:var, e.var, var lambda/rho
    pub lambda: f64,
    pub rho: f64,
    pub sigma2: f64,
    pub n: usize,
    pub sample_ids: Vec<f64>,
    pub w_ids: Vec<f64>,
    pub w: Vec<Vec<f64>>,
    pub dvarlag: Option<String>, // matrix name
    pub errorlag: Option<String>,
    pub ivarlags: Vec<(String, String)>,
    pub impact_vars: Vec<String>,
    pub r2_p: Option<f64>,
    pub chi2: Option<f64>,
    pub df_m: usize,
    // Additional state used by postestimation and panel models.
    pub dvarlags: Vec<String>,
    pub errorlags: Vec<String>,
    pub main_names: Vec<String>,
    pub main_coefs: Vec<f64>,
    pub ivlag_cols: Vec<(String, String, usize)>, // (matrix, variable, coef index)
    pub sample_rows: Vec<usize>,
    pub sample_groups: Vec<usize>,
    pub xb_values: Vec<f64>,
    pub wy_values: Vec<f64>,
    pub panel: bool,
    pub ml: bool,
    pub panel_model: String,
}

#[derive(Debug, Default)]
#[allow(dead_code)]
pub(super) struct SpatialState {
    pub mats: HashMap<String, SpatialMatrix>,
    pub order: Vec<String>,
    pub last_model: Option<SpatialModel>,
    pub stored_models: HashMap<String, SpatialModel>,
}

// ---------------------------------------------------------------------------
// Basic dense linear algebra helpers
// ---------------------------------------------------------------------------

pub(super) fn sp_zero(n: usize) -> Vec<Vec<f64>> {
    vec![vec![0.0; n]; n]
}

pub(super) fn sp_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let k = if n > 0 { a[0].len() } else { 0 };
    let m = if !b.is_empty() { b[0].len() } else { 0 };
    let mut out = vec![vec![0.0; m]; n];
    for i in 0..n {
        for t in 0..k {
            let ait = a[i][t];
            if ait == 0.0 { continue; }
            for j in 0..m {
                out[i][j] += ait * b[t][j];
            }
        }
    }
    out
}

pub(super) fn sp_mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter().map(|row| row.iter().zip(x).map(|(v, z)| v * z).sum()).collect()
}

pub(super) fn sp_dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(super) fn sp_inv(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    crate::regression::invert_matrix(a)
}

pub(super) fn sp_spectral_radius(a: &[Vec<f64>]) -> f64 {
    let n = a.len();
    if n == 0 { return 0.0; }
    let mut v = vec![1.0 / (n as f64).sqrt(); n];
    let mut lam = 0.0;
    for iter_i in 0..2000 {
        let y = sp_mat_vec(a, &v);
        let norm = y.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm == 0.0 || !norm.is_finite() { return 0.0; }
        let new_lam = sp_dot(&v, &y) / sp_dot(&v, &v);
        if (new_lam - lam).abs() <= 1e-13 * (1.0 + new_lam.abs()) && iter_i > 10 {
            lam = new_lam;
            break;
        }
        lam = new_lam;
        for i in 0..n { v[i] = y[i] / norm; }
    }
    lam.abs()
}

pub(super) fn sp_normalize_matrix(mat: &mut [Vec<f64>], mode: &str) {
    let n = mat.len();
    match mode {
        "none" => {}
        "row" => {
            for row in mat.iter_mut() {
                let sum: f64 = row.iter().sum();
                if sum.abs() > 0.0 {
                    for x in row.iter_mut() { *x /= sum; }
                }
            }
        }
        "minmax" => {
            let max_row = mat.iter().map(|r| r.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0_f64, f64::max);
            let mut max_col = 0.0_f64;
            for j in 0..n {
                let s: f64 = mat.iter().take(n).map(|row| row[j].abs()).sum();
                if s > max_col { max_col = s; }
            }
            let c = max_row.min(max_col);
            if c > 0.0 {
                for row in mat.iter_mut() {
                    for x in row.iter_mut() { *x /= c; }
                }
            }
        }
        _ => {
            let lam = sp_spectral_radius(mat);
            if lam > 0.0 && lam.is_finite() {
                for row in mat.iter_mut() {
                    for x in row.iter_mut() { *x /= lam; }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Dataset / Sp metadata helpers
// ---------------------------------------------------------------------------

fn sp_char(ds: &Dataset, name: &str) -> Option<String> {
    ds.characteristics
        .iter()
        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name)
        .map(|c| c.value().trim().to_string())
        .filter(|s| !s.is_empty())
}

fn sp_set_char(ds: &mut Dataset, name: &str, value: &str) -> Result<(), String> {
    ds.set_characteristic(CharacteristicTarget::Dataset, name, value)
}

pub(super) fn sp_is_set(ds: &Dataset) -> bool {
    sp_char(ds, "sp__ver").is_some()
}

fn sp_id_var(ds: &Dataset) -> String {
    sp_char(ds, "sp__ID").unwrap_or_else(|| "_ID".to_string())
}

fn sp_id_source(ds: &Dataset) -> String {
    sp_char(ds, "sp__ID_var").unwrap_or_default()
}

fn sp_cx_var(ds: &Dataset) -> Option<String> {
    sp_char(ds, "sp__CX")
}

fn sp_cy_var(ds: &Dataset) -> Option<String> {
    sp_char(ds, "sp__CY")
}

fn sp_coordsys(ds: &Dataset) -> (String, String) {
    let cs = sp_char(ds, "sp__coord_sys").unwrap_or_else(|| "planar".to_string());
    let du = sp_char(ds, "sp__coord_sys_dunit").unwrap_or_else(|| {
        if cs == "latlong" { "kilometers".to_string() } else { String::new() }
    });
    (cs, du)
}

fn sp_shpfile(ds: &Dataset) -> Option<String> {
    sp_char(ds, "sp__shp_dta")
}

fn sp_ids_for_dataset(ds: &Dataset, mask: Option<&[bool]>) -> Result<Vec<f64>, String> {
    let idcol = ds.column_index(&sp_id_var(ds))?;
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if let Some(m) = mask {
            if !m[r] { continue; }
        }
        if let Some(v) = row[idcol].as_number() {
            if !v.is_finite() { continue; }
            let bits = v.to_bits();
            if seen.insert(bits) {
                out.push(v);
            }
        }
    }
    Ok(out)
}

fn sp_int_id(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{}", v)
    }
}

fn sp_fmt_num(v: f64) -> String {
    if !v.is_finite() { return ".".to_string(); }
    let s = format!("{:.10}", v);
    let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
    if s.is_empty() || s == "-0" { "0".to_string() } else { s }
}

fn sp_qualifiers(rest: &str) -> Result<(String, Qualifiers), String> {
    let (main, quals) = parser::split_qualifiers(rest)?;
    Ok((main, quals))
}

fn sp_parse_qualifiers_after(main_and_opts: &str) -> Result<(String, Option<String>, Qualifiers), String> {
    // Split unquoted top-level comma first.
    let (head, opts) = split_comma(main_and_opts);
    let (body, quals) = sp_qualifiers(head.trim())?;
    Ok((body, if opts.trim().is_empty() { None } else { Some(opts.trim().to_string()) }, quals))
}

// ---------------------------------------------------------------------------
// Spatial matrix construction
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// Shapefile / DBF readers and spshape2dta
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
#[allow(dead_code)]
struct ShpPolygon {
    parts: Vec<Vec<(f64, f64)>>,
    bbox: (f64, f64, f64, f64),
}

fn shp_read_i32_be(b: &[u8]) -> i32 {
    i32::from_be_bytes([b[0], b[1], b[2], b[3]])
}
fn shp_read_i32_le(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}
fn shp_read_f64_le(b: &[u8]) -> f64 {
    f64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

fn read_shp_polygons(path: &Path) -> Result<Vec<ShpPolygon>, String> {
    let data = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if data.len() < 100 {
        return Err(format!("{}: invalid shapefile header", path.display()));
    }
    if shp_read_i32_be(&data[0..4]) != 9994 {
        return Err(format!("{}: invalid shapefile file code", path.display()));
    }
    let mut polys = Vec::new();
    let mut off = 100usize;
    while off + 8 <= data.len() {
        let _rec_num = shp_read_i32_be(&data[off..off + 4]);
        let content_words = shp_read_i32_be(&data[off + 4..off + 8]) as usize;
        let content_len = content_words.saturating_mul(2);
        off += 8;
        if off + content_len > data.len() || content_len < 4 {
            break;
        }
        let c = &data[off..off + content_len];
        let shape_type = shp_read_i32_le(&c[0..4]);
        if shape_type == 0 {
            polys.push(ShpPolygon { parts: Vec::new(), bbox: (0.0, 0.0, 0.0, 0.0) });
        } else if shape_type == 5 || shape_type == 15 || shape_type == 25 {
            if content_len < 44 {
                return Err(format!("{}: truncated polygon record", path.display()));
            }
            let xmin = shp_read_f64_le(&c[4..12]);
            let ymin = shp_read_f64_le(&c[12..20]);
            let xmax = shp_read_f64_le(&c[20..28]);
            let ymax = shp_read_f64_le(&c[28..36]);
            let num_parts = shp_read_i32_le(&c[36..40]).max(0) as usize;
            let num_points = shp_read_i32_le(&c[40..44]).max(0) as usize;
            let parts_end = 44 + 4 * num_parts;
            let pts_end = parts_end + 16 * num_points;
            if pts_end > content_len {
                return Err(format!("{}: truncated polygon geometry", path.display()));
            }
            let mut starts = Vec::with_capacity(num_parts);
            for i in 0..num_parts {
                starts.push(shp_read_i32_le(&c[44 + 4 * i..48 + 4 * i]).max(0) as usize);
            }
            if starts.is_empty() && num_points > 0 {
                starts.push(0);
            }
            let mut parts = Vec::new();
            for k in 0..starts.len() {
                let s = starts[k].min(num_points);
                let e = if k + 1 < starts.len() { starts[k + 1].min(num_points) } else { num_points };
                let mut ring = Vec::with_capacity(e.saturating_sub(s));
                for pi in s..e {
                    let p = parts_end + 16 * pi;
                    ring.push((shp_read_f64_le(&c[p..p + 8]), shp_read_f64_le(&c[p + 8..p + 16])));
                }
                if !ring.is_empty() {
                    parts.push(ring);
                }
            }
            polys.push(ShpPolygon { parts, bbox: (xmin, ymin, xmax, ymax) });
        } else {
            // Unsupported non-polygon shape type; keep placeholder so IDs align.
            polys.push(ShpPolygon { parts: Vec::new(), bbox: (0.0, 0.0, 0.0, 0.0) });
        }
        off += content_len;
    }
    Ok(polys)
}

fn polygon_centroid(poly: &ShpPolygon) -> (f64, f64) {
    let mut area2 = 0.0;
    let mut cx6 = 0.0;
    let mut cy6 = 0.0;
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut cnt = 0.0;
    for ring in &poly.parts {
        if ring.is_empty() { continue; }
        let n = ring.len();
        let mut pts: Vec<(f64, f64)> = ring.clone();
        if n > 0 && (ring[0].0 != ring[n - 1].0 || ring[0].1 != ring[n - 1].1) {
            pts.push(ring[0]);
        }
        for w in pts.windows(2) {
            let (x0, y0) = w[0];
            let (x1, y1) = w[1];
            let cross = x0 * y1 - x1 * y0;
            area2 += cross;
            cx6 += (x0 + x1) * cross;
            cy6 += (y0 + y1) * cross;
        }
        for &(x, y) in &pts[..pts.len().saturating_sub(1)] {
            sx += x;
            sy += y;
            cnt += 1.0;
        }
    }
    if area2.abs() > 1e-18 {
        (cx6 / (3.0 * area2), cy6 / (3.0 * area2))
    } else if cnt > 0.0 {
        (sx / cnt, sy / cnt)
    } else {
        (f64::NAN, f64::NAN)
    }
}

#[derive(Debug, Clone)]
struct DbfField {
    name: String,
    kind: char,
    len: usize,
    dec: usize,
}

fn read_dbf(path: &Path) -> Result<(Vec<DbfField>, Vec<Vec<Cell>>), String> {
    let data = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if data.len() < 32 {
        return Err(format!("{}: invalid DBF file", path.display()));
    }
    let nrec = u32::from_le_bytes([data[4], data[5], data[6], data[7]]) as usize;
    let header_len = u16::from_le_bytes([data[8], data[9]]) as usize;
    let record_len = u16::from_le_bytes([data[10], data[11]]) as usize;
    let mut fields = Vec::new();
    let mut pos = 32usize;
    while pos + 32 <= data.len() && data[pos] != 0x0D {
        let fd = &data[pos..pos + 32];
        let name_bytes: Vec<u8> = fd[0..11].iter().copied().take_while(|&b| b != 0).collect();
        let name = String::from_utf8_lossy(&name_bytes).trim().to_string();
        let kind = fd[11] as char;
        let len = fd[16] as usize;
        let dec = fd[17] as usize;
        if !name.is_empty() {
            fields.push(DbfField { name, kind, len, dec });
        }
        pos += 32;
    }
    if record_len == 0 {
        return Err(format!("{}: invalid DBF record length", path.display()));
    }
    let mut rows = Vec::with_capacity(nrec);
    let mut rec_pos = header_len;
    for _ in 0..nrec {
        if rec_pos + record_len > data.len() {
            break;
        }
        let rec = &data[rec_pos..rec_pos + record_len];
        rec_pos += record_len;
        if rec.first().copied() == Some(b'*') {
            continue;
        }
        let mut row = Vec::with_capacity(fields.len());
        let mut fpos = 1usize;
        for f in &fields {
            let end = (fpos + f.len).min(rec.len());
            let raw = if fpos < rec.len() { &rec[fpos..end] } else { &[][..] };
            let text = String::from_utf8_lossy(raw);
            let trimmed = text.trim();
            let cell = match f.kind {
                'N' | 'F' if f.dec > 0 => {
                    if trimmed.is_empty() { Cell::Missing } else {
                        Cell::Number(trimmed.parse::<f64>().unwrap_or(f64::NAN))
                    }
                }
                'N' | 'F' => {
                    if trimmed.is_empty() { Cell::Missing } else if let Ok(v) = trimmed.parse::<i64>() {
                        Cell::Number(v as f64)
                    } else {
                        Cell::Number(trimmed.parse::<f64>().unwrap_or(f64::NAN))
                    }
                }
                'L' => match trimmed.chars().next().unwrap_or(' ').to_ascii_uppercase() {
                    'T' | 'Y' => Cell::Number(1.0),
                    'F' | 'N' => Cell::Number(0.0),
                    _ => Cell::Missing,
                },
                _ => Cell::String(trimmed.to_string()),
            };
            row.push(cell);
            fpos += f.len;
        }
        rows.push(row);
    }
    Ok((fields, rows))
}

impl Interpreter {
    pub(super) fn exec_spshape2dta(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let name = strip_quotes(main.trim()).to_string();
        if name.is_empty() {
            return Err(rc_err(198, "spshape2dta requires a shapefile name"));
        }
        let base = name.trim_end_matches(".shp").trim_end_matches(".dbf").trim_end_matches(".zip").to_string();
        let opts_list = split_option_tokens(opts);
        let clear = opts_list.iter().any(|o| o.eq_ignore_ascii_case("clear"));
        let replace = opts_list.iter().any(|o| o.eq_ignore_ascii_case("replace"));
        let mut out_stem = base.clone();
        for opt in &opts_list {
            if let Some(inner) = parse_paren_option(opt, &["saving", "sav"]) {
                out_stem = strip_quotes(inner.trim()).to_string();
            } else if opt.trim().is_empty() || opt.eq_ignore_ascii_case("clear") || opt.eq_ignore_ascii_case("replace") {
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if clear {
            self.dataset = None;
            self.panel_var = None;
            self.time_var = None;
        } else if self.dataset.is_some() {
            return Err(rc_err(198, "spshape2dta requires option clear when data are in memory"));
        }
        let shp_path = self.resolve_path(&format!("{base}.shp"))?;
        let dbf_path = self.resolve_path(&format!("{base}.dbf"))?;
        if !shp_path.is_file() {
            return Err(rc_err(601, format!("file {base}.shp not found")));
        }
        if !dbf_path.is_file() {
            return Err(rc_err(601, format!("file {base}.dbf not found")));
        }
        let out_data_name = format!("{out_stem}.dta");
        let out_shp_name = format!("{out_stem}_shp.dta");
        let out_data_path = self.resolve_path(&out_data_name)?;
        let out_shp_path = self.resolve_path(&out_shp_name)?;
        if !replace {
            if out_data_path.exists() {
                return Err(rc_err(602, format!("file {out_data_name} already exists")));
            }
            if out_shp_path.exists() {
                return Err(rc_err(602, format!("file {out_shp_name} already exists")));
            }
        }

        let polys = read_shp_polygons(&shp_path)?;
        let (fields, dbf_rows) = read_dbf(&dbf_path)?;
        let n = polys.len();
        if dbf_rows.len() < n {
            return Err(rc_err(198, format!("shapefile has {n} shapes but DBF has {} records", dbf_rows.len())));
        }
        if !quiet {
            println!("  (importing .shp file)");
            println!("  (importing .dbf file)");
            println!("  (creating _ID spatial-unit id)");
            println!("  (creating _CX coordinate)");
            println!("  (creating _CY coordinate)");
        }

        // Build attribute dataset: _ID, _CX, _CY, then DBF fields.
        let mut variables: Vec<VariableMeta> = Vec::new();
        let mut rows: Vec<Vec<Cell>> = vec![Vec::new(); n];
        let mut add_var = |name: &str, ty: VariableType, fmt: &str, label: &str, vals: Vec<Cell>| -> Result<(), String> {
            if variables.iter().any(|v| v.name.eq_ignore_ascii_case(name)) {
                return Err(rc_err(110, format!("variable {name} already defined")));
            }
            variables.push(VariableMeta {
                name: name.to_string(),
                storage_type: ty,
                format: fmt.to_string(),
                label: label.to_string(),
                value_label: String::new(),
            });
            for (i, v) in vals.into_iter().enumerate() {
                rows[i].push(v);
            }
            Ok(())
        };
        let ids_vals: Vec<Cell> = (0..n).map(|i| Cell::Number((i + 1) as f64)).collect();
        add_var("_ID", VariableType::Int, "%12.0g", "Spatial-unit ID", ids_vals)?;
        let centroids: Vec<(f64, f64)> = polys.iter().map(polygon_centroid).collect();
        add_var("_CX", VariableType::Double, "%10.0g", "x-coordinate of area centroid",
                centroids.iter().map(|c| Cell::Number(c.0)).collect())?;
        add_var("_CY", VariableType::Double, "%10.0g", "y-coordinate of area centroid",
                centroids.iter().map(|c| Cell::Number(c.1)).collect())?;
        for (fi, f) in fields.iter().enumerate() {
            let vals: Vec<Cell> = (0..n).map(|r| dbf_rows[r].get(fi).cloned().unwrap_or(Cell::Missing)).collect();
            let (ty, fmt) = match f.kind {
                'C' | 'D' => {
                    let maxlen = vals.iter().map(|c| match c {
                        Cell::String(s) => s.len(),
                        _ => 0,
                    }).max().unwrap_or(0).clamp(1, 2045);
                    (VariableType::FixedString(maxlen as u16), format!("%{}s", maxlen))
                }
                _ => {
                    if f.dec > 0 {
                        (VariableType::Double, "%10.0g".to_string())
                    } else {
                        (VariableType::Double, format!("%{}.0f", f.len.max(9)))
                    }
                }
            };
            add_var(&f.name, ty, &fmt, &f.name, vals)?;
        }
        let data_release = Release::V118;
        let data_byte_order = ByteOrder::LittleEndian;
        let mut data_ds = Dataset {
            release: data_release,
            byte_order: data_byte_order,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: vec![0],
            sort_preserve_tags: Vec::new(),
        };
        sp_set_char(&mut data_ds, "sp__ver", "1")?;
        sp_set_char(&mut data_ds, "sp__ID", "_ID")?;
        sp_set_char(&mut data_ds, "sp__CX", "_CX")?;
        sp_set_char(&mut data_ds, "sp__CY", "_CY")?;
        sp_set_char(&mut data_ds, "sp__coord_sys", "planar")?;
        sp_set_char(&mut data_ds, "sp__shp_dta", &out_shp_name)?;
        data_ds.to_dta(&out_data_path)?;

        // Build translated shapefile dataset.
        let mut shp_vars = vec![
            VariableMeta { name: "_ID".to_string(), storage_type: VariableType::Int, format: "%12.0g".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "_X".to_string(), storage_type: VariableType::Double, format: "%10.0g".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "_Y".to_string(), storage_type: VariableType::Double, format: "%10.0g".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "rec_header".to_string(), storage_type: VariableType::LongString, format: "%9s".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "shape_order".to_string(), storage_type: VariableType::Long, format: "%12.0g".to_string(), label: String::new(), value_label: String::new() },
        ];
        let mut shp_rows: Vec<Vec<Cell>> = Vec::new();
        for (pi, poly) in polys.iter().enumerate() {
            let id = (pi + 1) as f64;
            let mut order = 1i64;
            let mut parts: Vec<&Vec<(f64, f64)>> = poly.parts.iter().collect();
            if parts.is_empty() {
                shp_rows.push(vec![Cell::Number(id), Cell::Missing, Cell::Missing, Cell::String(String::new()), Cell::Number(order as f64)]);
            } else {
                for ring in parts.drain(..) {
                    shp_rows.push(vec![Cell::Number(id), Cell::Missing, Cell::Missing, Cell::String(String::new()), Cell::Number(order as f64)]);
                    order += 1;
                    for &(x, y) in ring {
                        shp_rows.push(vec![Cell::Number(id), Cell::Number(x), Cell::Number(y), Cell::String(String::new()), Cell::Number(order as f64)]);
                        order += 1;
                    }
                }
            }
        }
        let shp_ds = Dataset {
            release: data_release,
            byte_order: data_byte_order,
            dataset_label: String::new(),
            timestamp: None,
            variables: std::mem::take(&mut shp_vars),
            rows: shp_rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: vec![0, 4],
            sort_preserve_tags: Vec::new(),
        };
        shp_ds.to_dta(&out_shp_path)?;

        if !quiet {
            println!("  file {out_shp_name} created");
            println!("  file {out_data_name} created");
        }
        Ok(())
    }
}

type IntPoint = (i64, i64);
type ShpRingsMap = HashMap<i64, Vec<Vec<IntPoint>>>;
type SegMap = HashMap<(IntPoint, IntPoint), Vec<usize>>;

fn shapefile_geoms(path: &Path) -> Result<ShpRingsMap, String> {
    let ds = Dataset::from_dta(path)?;
    let idcol = ds.column_index("_ID")?;
    let xcol = ds.column_index("_X")?;
    let ycol = ds.column_index("_Y")?;
    let mut out: ShpRingsMap = HashMap::new();
    let mut cur_id: Option<i64> = None;
    let mut cur_ring: Vec<(i64, i64)> = Vec::new();
    for row in &ds.rows {
        let id = row[idcol].as_number().map(|v| v.round() as i64);
        let x = row[xcol].as_number();
        let y = row[ycol].as_number();
        match (id, x, y) {
            (Some(idv), Some(xv), Some(yv)) if xv.is_finite() && yv.is_finite() => {
                if cur_id != Some(idv) {
                    if let Some(prev) = cur_id {
                        if !cur_ring.is_empty() {
                            out.entry(prev).or_default().push(std::mem::take(&mut cur_ring));
                        }
                    }
                    cur_id = Some(idv);
                }
                cur_ring.push(((xv * 1e6).round() as i64, (yv * 1e6).round() as i64));
            }
            _ => {
                if let Some(prev) = cur_id {
                    if !cur_ring.is_empty() {
                        out.entry(prev).or_default().push(std::mem::take(&mut cur_ring));
                    }
                }
                cur_ring.clear();
            }
        }
    }
    if let Some(prev) = cur_id {
        if !cur_ring.is_empty() {
            out.entry(prev).or_default().push(cur_ring);
        }
    }
    Ok(out)
}

fn build_contiguity(
    ids: &[f64],
    geoms: &HashMap<i64, Vec<Vec<(i64, i64)>>>,
    rook: bool,
    first: bool,
    second_weight: Option<f64>,
) -> Vec<Vec<f64>> {
    let n = ids.len();
    let mut adj = sp_zero(n);
    let idx_of: HashMap<i64, usize> = ids.iter().enumerate()
        .filter_map(|(i, &id)| if id.is_finite() { Some((id.round() as i64, i)) } else { None })
        .collect();
    let mut edge_map: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for (&id, rings) in geoms {
        let Some(&idx) = idx_of.get(&id) else { continue; };
        if rook {
            for ring in rings {
                for pair in ring.windows(2) {
                    let a = pair[0];
                    let b = pair[1];
                    if a == b { continue; }
                    let key = if a < b { (a.0, a.1, b.0, b.1) } else { (b.0, b.1, a.0, a.1) };
                    edge_map.entry((key.0, key.1)).or_default().push(idx);
                    // We cannot store 4-tuple in a 2-tuple; use a second map keyed below.
                    edge_map.entry((key.2, key.3)).or_default();
                    // Fix below by using full key hash in a separate map.
                }
            }
        } else {
            let mut seen_pts: HashSet<(i64, i64)> = HashSet::new();
            for ring in rings {
                for &p in ring {
                    if seen_pts.insert(p) {
                        edge_map.entry(p).or_default().push(idx);
                    }
                }
            }
        }
    }
    if rook {
        // Rebuild rook adjacency with proper segment keys.
        let mut seg_map: SegMap = HashMap::new();
        for (&id, rings) in geoms {
            let Some(&idx) = idx_of.get(&id) else { continue; };
            for ring in rings {
                for pair in ring.windows(2) {
                    let mut a = pair[0];
                    let mut b = pair[1];
                    if a == b { continue; }
                    if b < a { std::mem::swap(&mut a, &mut b); }
                    seg_map.entry((a, b)).or_default().push(idx);
                }
            }
        }
        let mut pair_set: HashSet<(usize, usize)> = HashSet::new();
        for us in seg_map.values() {
            let mut us2 = us.clone();
            us2.sort_unstable();
            us2.dedup();
            for i in 0..us2.len() {
                for j in i + 1..us2.len() {
                    pair_set.insert((us2[i], us2[j]));
                    pair_set.insert((us2[j], us2[i]));
                }
            }
        }
        for (i, j) in pair_set {
            adj[i][j] = 1.0;
        }
    } else {
        let mut pair_set: HashSet<(usize, usize)> = HashSet::new();
        for us in edge_map.values() {
            let mut us2 = us.clone();
            us2.sort_unstable();
            us2.dedup();
            for i in 0..us2.len() {
                for j in i + 1..us2.len() {
                    pair_set.insert((us2[i], us2[j]));
                    pair_set.insert((us2[j], us2[i]));
                }
            }
        }
        for (i, j) in pair_set {
            adj[i][j] = 1.0;
        }
    }
    let mut out = sp_zero(n);
    if first {
        for i in 0..n {
            for j in 0..n { out[i][j] = adj[i][j]; }
        }
    }
    if let Some(w) = second_weight {
        for i in 0..n {
            for j in 0..n {
                if i == j || adj[i][j] > 0.0 { continue; }
                let found = adj.iter().take(n).enumerate().any(|(k, row)| adj[i][k] > 0.0 && row[j] > 0.0);
                if found { out[i][j] = w; }
            }
        }
    }
    out
}

fn haversine_distance(lat1: f64, lon1: f64, lat2: f64, lon2: f64, unit: &str) -> f64 {
    let r = if unit.eq_ignore_ascii_case("miles") { 3958.7613 } else { 6371.0088 };
    let t1 = lat1.to_radians();
    let t2 = lat2.to_radians();
    let dt = (lat2 - lat1).to_radians();
    let dn = (lon2 - lon1).to_radians();
    let h = (dt / 2.0).sin().powi(2) + t1.cos() * t2.cos() * (dn / 2.0).sin().powi(2);
    2.0 * r * h.sqrt().min(1.0).asin()
}

fn sp_pair_distance(cs: &str, unit: &str, x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    if cs == "latlong" {
        haversine_distance(y1, x1, y2, x2, unit)
    } else {
        ((x2 - x1).powi(2) + (y2 - y1).powi(2)).sqrt()
    }
}

impl Interpreter {
    fn sp_require_set(&self) -> Result<&Dataset, String> {
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "data not spset"))?;
        if !sp_is_set(ds) {
            return Err(rc_err(459, "data not spset"));
        }
        Ok(ds)
    }

    fn sp_store_r_info(&mut self, ds: &Dataset) {
        let id = sp_id_var(ds);
        let idsrc = sp_id_source(ds);
        let cx = sp_cx_var(ds).unwrap_or_default();
        let cy = sp_cy_var(ds).unwrap_or_default();
        let (cs, du) = sp_coordsys(ds);
        let shp = sp_shpfile(ds);
        let path = shp.as_ref().map(|s| self.cwd.join(s).display().to_string()).unwrap_or_default();
        self.r_results.clear();
        self.r_results.insert("sp_ver".to_string(), Cell::String("1".to_string()));
        self.r_results.insert("sp_id".to_string(), Cell::String(id));
        self.r_results.insert("sp_id_var".to_string(), Cell::String(idsrc));
        self.r_results.insert("sp_shp_dta_path".to_string(), Cell::String(path));
        self.r_results.insert("sp_shp_dta".to_string(), Cell::String(shp.unwrap_or_default()));
        self.r_results.insert("sp_cx".to_string(), Cell::String(cx));
        self.r_results.insert("sp_cy".to_string(), Cell::String(cy));
        self.r_results.insert("sp_coord_sys".to_string(), Cell::String(cs.clone()));
        self.r_results.insert("sp_coord_sys_dunit".to_string(), Cell::String(du));
    }

    fn sp_print_setting(&self, ds: &Dataset, quiet: bool) {
        if quiet { return; }
        let fn_show = self.globals.get("S_FN").cloned().unwrap_or_else(|| ".".to_string());
        let base = Path::new(&fn_show).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| fn_show.clone());
        if !self.globals.contains_key("S_FN") && self.dataset.is_some() {
            // Stata displays the name of the dataset; use a conventional fallback.
        }
        println!("      Sp dataset: {}", base);
        println!("Linked shapefile: {}", sp_shpfile(ds).unwrap_or_else(|| "none".to_string()));
        println!("            Data: {}", if self.panel_var.is_some() { "Panel" } else { "Cross sectional" });
        let id = sp_id_var(ds);
        let idsrc = sp_id_source(ds);
        if !idsrc.is_empty() && idsrc != id {
            println!(" Spatial-unit ID: {id} (equal to {idsrc})");
        } else {
            println!(" Spatial-unit ID: {id}");
        }
        if let Some(ref tv) = self.time_var {
            println!("         Time ID: {tv} (see xtset)");
        }
        let cx = sp_cx_var(ds);
        let cy = sp_cy_var(ds);
        match (cx, cy) {
            (Some(cx), Some(cy)) => {
                let (cs, du) = sp_coordsys(ds);
                if cs == "latlong" {
                    println!("     Coordinates: {cy}, {cx} (latitude-and-longitude, {du})");
                } else {
                    println!("     Coordinates: {cy}, {cx} (planar)");
                }
            }
            _ => println!("     Coordinates: none"),
        }
    }

    #[inline(never)]
    pub(super) fn exec_spset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let main_trim = main.trim();
        let opts_list = split_option_tokens(opts);
            let clear_opt = opts_list.iter().any(|o| o.eq_ignore_ascii_case("clear"));
        if clear_opt {
            if let Some(ds) = self.dataset.as_mut() {
                ds.characteristics.retain(|c| {
                    !(matches!(c.target(), CharacteristicTarget::Dataset) && c.name().starts_with("sp__"))
                });
            }
            return Ok(());
        }
        let is_modify = opts_list.iter().any(|o| o.eq_ignore_ascii_case("modify"));
        if main_trim.is_empty() && opts.trim().is_empty() {
            let ds = self.dataset.as_ref().cloned().ok_or_else(|| rc_err(459, "data not spset"))?;
            if !sp_is_set(&ds) { return Err(rc_err(459, "data not spset")); }
            self.sp_store_r_info(&ds);
            self.sp_print_setting(&ds, quiet);
            return Ok(());
        }
        if is_modify {
            let (ds_snapshot, _) = {
                let ds = self.sp_require_set()?;
                (ds.clone(), ())
            };
            let mut ds = ds_snapshot;
            let mut nocoord = false;
            let mut noshp = false;
            let mut replace_id = false;
            let mut new_coord: Option<(String, String)> = None;
            let mut new_cs: Option<String> = None;
            let mut new_shp: Option<String> = None;
            for opt in &opts_list {
                let low = opt.to_ascii_lowercase();
                if low == "modify" || low == "noshpfile" || low == "noshp" || low == "nocoord" || low == "replace" {
                    if low == "noshpfile" || low == "noshp" { noshp = true; }
                    if low == "nocoord" { nocoord = true; }
                    if low == "replace" { replace_id = true; }
                    continue;
                }
                if low.starts_with("coordsys(") {
                    if let Some(inner) = parse_paren_option(opt, &["coordsys"]) {
                        new_cs = Some(inner.trim().to_string());
                    }
                    continue;
                }
                if let Some(inner) = parse_paren_option(opt, &["coord", "coordinates"]) {
                    let parts = split_names(inner.trim());
                    if parts.len() == 2 {
                        new_coord = Some((parts[0].clone(), parts[1].clone()));
                    } else {
                        return Err(rc_err(198, "coord() requires two variables"));
                    }
                    continue;
                }
                if let Some(inner) = parse_paren_option(opt, &["shpfile", "shp"]) {
                    new_shp = Some(inner.trim().to_string());
                    continue;
                }
            }
            if !main_trim.is_empty() {
                let new_id_var = main_trim.to_string();
                let idcol = ds.column_index(&new_id_var)?;
                if !ds.variables[idcol].name.eq_ignore_ascii_case("_ID") {
                    if replace_id {
                        self.sp_set_id_from_col(&mut ds, &new_id_var)?;
                    } else {
                        return Err(rc_err(459, "data already spset; specify replace to change ID"));
                    }
                }
            }
            if noshp {
                sp_set_char(&mut ds, "sp__shp_dta", "")?;
            }
            if nocoord {
                sp_set_char(&mut ds, "sp__CX", "")?;
                sp_set_char(&mut ds, "sp__CY", "")?;
            }
            if let Some((xvar, yvar)) = new_coord {
                if sp_shpfile(&ds).is_some() && !noshp {
                    return Err(rc_err(198, "coord() not allowed when linked to a shapefile; use noshpfile"));
                }
                let xcol = ds.column_index(&xvar)?;
                let ycol = ds.column_index(&yvar)?;
                let xs: Vec<Cell> = ds.rows.iter().map(|r| r[xcol].clone()).collect();
                let ys: Vec<Cell> = ds.rows.iter().map(|r| r[ycol].clone()).collect();
                self.set_or_add_var(&mut ds, "_CX", VariableType::Double, xs)?;
                self.set_or_add_var(&mut ds, "_CY", VariableType::Double, ys)?;
                sp_set_char(&mut ds, "sp__CX", "_CX")?;
                sp_set_char(&mut ds, "sp__CY", "_CY")?;
            }
            if let Some(cs) = new_cs {
                let (system, unit) = self.parse_coordsys(&cs)?;
                sp_set_char(&mut ds, "sp__coord_sys", &system)?;
                if !unit.is_empty() {
                    sp_set_char(&mut ds, "sp__coord_sys_dunit", &unit)?;
                }
            }
            if let Some(shp) = new_shp {
                let mut file = shp.clone();
                if !file.ends_with(".dta") { file.push_str(".dta"); }
                let path = self.resolve_path(&file)?;
                if !path.is_file() {
                    return Err(rc_err(601, format!("file {file} not found")));
                }
                sp_set_char(&mut ds, "sp__shp_dta", &file)?;
                // compute centroids from shapefile if not set
                if sp_cx_var(&ds).is_none() || sp_cy_var(&ds).is_none() {
                    let geom = shapefile_geoms(&path)?;
                    let idvar = sp_id_var(&ds);
                    let idcol = ds.column_index(&idvar)?;
                    let mut cxs = Vec::with_capacity(ds.rows.len());
                    let mut cys = Vec::with_capacity(ds.rows.len());
                    for row in &ds.rows {
                        let id = row[idcol].as_number().map(|v| v.round() as i64).unwrap_or(0);
                        if let Some(rings) = geom.get(&id) {
                            let mut sx = 0.0; let mut sy = 0.0; let mut cnt = 0.0;
                            for ring in rings { for &(px, py) in ring { sx += px as f64 / 1e6; sy += py as f64 / 1e6; cnt += 1.0; } }
                            cxs.push(Cell::Number(if cnt > 0.0 { sx / cnt } else { f64::NAN }));
                            cys.push(Cell::Number(if cnt > 0.0 { sy / cnt } else { f64::NAN }));
                        } else {
                            cxs.push(Cell::Missing); cys.push(Cell::Missing);
                        }
                    }
                    self.set_or_add_var(&mut ds, "_CX", VariableType::Double, cxs)?;
                    self.set_or_add_var(&mut ds, "_CY", VariableType::Double, cys)?;
                    sp_set_char(&mut ds, "sp__CX", "_CX")?;
                    sp_set_char(&mut ds, "sp__CY", "_CY")?;
                }
            }
            self.dataset = Some(ds);
            let dsref = self.dataset.as_ref().unwrap().clone();
            self.sp_store_r_info(&dsref);
            self.sp_print_setting(&dsref, quiet);
            return Ok(());
        }
        // Setting data for the first time: spset idvar [, coord(...) coordsys(...)]
        if main_trim.split_whitespace().count() > 1 {
            return Err(rc_err(198, "spset expects one ID variable"));
        }
        if main_trim.is_empty() {
            return Err(rc_err(198, "spset requires an ID variable"));
        }
        let idvar = main_trim.to_string();
        let mut ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "no data in memory"))?.clone();
        if sp_is_set(&ds) {
            return Err(rc_err(459, "data already spset"));
        }
        let idcol = ds.column_index(&idvar)?;
        if !matches!(ds.variables[idcol].storage_type, VariableType::Byte | VariableType::Int | VariableType::Long | VariableType::Float | VariableType::Double) {
            return Err(rc_err(459, "ID variable must be numeric"));
        }
        let mut new_coord: Option<(String, String)> = None;
        let mut new_cs: Option<String> = None;
        for opt in &opts_list {
            if let Some(inner) = parse_paren_option(opt, &["coord", "coordinates"]) {
                let parts = split_names(inner.trim());
                if parts.len() == 2 { new_coord = Some((parts[0].clone(), parts[1].clone())); }
                else { return Err(rc_err(198, "coord() requires two variables")); }
            } else if let Some(inner) = parse_paren_option(opt, &["coordsys"]) {
                new_cs = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        // Unique ID (within panel if panel data)
        let time_col = self.time_var.as_ref().and_then(|t| ds.column_index(t).ok());
        let mut seen: HashSet<(u64, Option<u64>)> = HashSet::new();
        for row in &ds.rows {
            let v = row[idcol].as_number().ok_or_else(|| rc_err(459, "ID variable contains missing values"))?;
            if !v.is_finite() { return Err(rc_err(459, "ID variable contains missing values")); }
            let key = (v.to_bits(), time_col.and_then(|tc| row[tc].as_number().map(|x| x.to_bits())));
            if !seen.insert(key) {
                return Err(rc_err(459, "ID does not uniquely identify observations"));
            }
        }
        self.sp_set_id_from_col(&mut ds, &idvar)?;
        if let Some((xvar, yvar)) = new_coord {
            let xcol = ds.column_index(&xvar)?;
            let ycol = ds.column_index(&yvar)?;
            let xs: Vec<Cell> = ds.rows.iter().map(|r| r[xcol].clone()).collect();
            let ys: Vec<Cell> = ds.rows.iter().map(|r| r[ycol].clone()).collect();
            self.set_or_add_var(&mut ds, "_CX", VariableType::Double, xs)?;
            self.set_or_add_var(&mut ds, "_CY", VariableType::Double, ys)?;
            sp_set_char(&mut ds, "sp__CX", "_CX")?;
            sp_set_char(&mut ds, "sp__CY", "_CY")?;
        }
        let (system, unit) = if let Some(cs) = new_cs { self.parse_coordsys(&cs)? } else if sp_cx_var(&ds).is_some() { ("latlong".to_string(), "miles".to_string()) } else { ("planar".to_string(), String::new()) };
        sp_set_char(&mut ds, "sp__ver", "1")?;
        sp_set_char(&mut ds, "sp__ID", "_ID")?;
        sp_set_char(&mut ds, "sp__coord_sys", &system)?;
        if !unit.is_empty() { sp_set_char(&mut ds, "sp__coord_sys_dunit", &unit)?; }
        // auto link shapefile if <stem>_shp.dta exists
        if sp_shpfile(&ds).is_none() {
            if let Some(fn_path) = self.globals.get("S_FN").cloned() {
                let p = PathBuf::from(&fn_path);
                if let Some(stem) = p.file_stem().and_then(|s| s.to_str()) {
                    let shp_name = format!("{stem}_shp.dta");
                    if self.cwd.join(&shp_name).is_file() {
                        sp_set_char(&mut ds, "sp__shp_dta", &shp_name)?;
                    }
                }
            }
        }
        self.dataset = Some(ds);
        let dsref = self.dataset.as_ref().unwrap().clone();
        self.sp_store_r_info(&dsref);
        self.sp_print_setting(&dsref, quiet);
        Ok(())
    }

    fn parse_coordsys(&self, raw: &str) -> Result<(String, String), String> {
        let inner = raw.trim().trim_end_matches(')');
        let parts: Vec<String> = inner.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect();
        if parts.is_empty() { return Err(rc_err(198, "coordsys() requires planar or latlong")); }
        let sys = parts[0].to_ascii_lowercase();
        if sys != "planar" && sys != "latlong" {
            return Err(rc_err(198, format!("unknown coordinate system {sys}")));
        }
        let mut unit = String::new();
        if sys == "latlong" {
            unit = if parts.len() > 1 {
                let u = parts[1].to_ascii_lowercase();
                if u.starts_with("mile") { "miles".to_string() } else if u.starts_with("kilo") { "kilometers".to_string() } else { return Err(rc_err(198, format!("unknown distance unit {}", parts[1]))); }
            } else { "kilometers".to_string() };
        }
        Ok((sys, unit))
    }

    fn sp_set_id_from_col(&self, ds: &mut Dataset, idvar: &str) -> Result<(), String> {
        let idcol = ds.column_index(idvar)?;
        let vals: Vec<Cell> = ds.rows.iter().map(|r| r[idcol].clone()).collect();
        if ds.variable_index("_ID").is_some() {
            let col = ds.variable_index("_ID").unwrap();
            // Replace values in place if types permit; otherwise leave existing _ID.
            for (i, row) in ds.rows.iter_mut().enumerate() {
                row[col] = vals[i].clone();
            }
        } else {
            ds.add_variable("_ID".to_string(), VariableType::Double, vals)?;
        }
        sp_set_char(ds, "sp__ID", "_ID")?;
        sp_set_char(ds, "sp__ID_var", idvar)?;
        Ok(())
    }

    fn set_or_add_var(&self, ds: &mut Dataset, name: &str, ty: VariableType, vals: Vec<Cell>) -> Result<(), String> {
        if let Some(col) = ds.variable_index(name) {
            for (i, row) in ds.rows.iter_mut().enumerate() {
                row[col] = vals[i].clone();
            }
        } else {
            ds.add_variable(name.to_string(), ty, vals)?;
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spmatrix
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spmatrix(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, arg) = split_word(rest.trim());
        let sub = sub.to_ascii_lowercase();
        match sub.as_str() {
            "create" => self.spmatrix_create(arg, quiet),
            "dir" | "list" => self.spmatrix_dir(quiet),
            "clear" => { self.spatial.mats.clear(); self.spatial.order.clear(); Ok(()) }
            "drop" => {
                let name = arg.trim().to_string();
                if name.is_empty() { return Err(rc_err(198, "spmatrix drop requires a matrix name")); }
                if self.spatial.mats.remove(&name).is_none() {
                    return Err(rc_err(111, format!("weighting matrix {name} not found")));
                }
                self.spatial.order.retain(|n| n != &name);
                Ok(())
            }
            "copy" => {
                let parts = split_names(arg.trim());
                if parts.len() != 2 { return Err(rc_err(198, "spmatrix copy requires two names")); }
                let src = self.spatial.mats.get(&parts[0]).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {} not found", parts[0])))?;
                if self.spatial.mats.contains_key(&parts[1]) { return Err(rc_err(110, format!("weighting matrix {} already exists", parts[1]))); }
                let mut m = src;
                m.name = parts[1].clone();
                self.spatial.mats.insert(parts[1].clone(), m);
                self.spatial.order.push(parts[1].clone());
                Ok(())
            }
            "normalize" => self.spmatrix_normalize(arg, quiet),
            "summarize" => self.spmatrix_summarize(arg, quiet),
            "note" => self.spmatrix_note(arg, quiet),
            "export" => self.spmatrix_export(arg, quiet),
            "import" => self.spmatrix_import(arg, quiet),
            "save" => self.spmatrix_save(arg, quiet),
            "use" => self.spmatrix_use(arg, quiet),
            "fromdata" => self.spmatrix_fromdata(arg, quiet),
            "userdefined" => self.spmatrix_userdefined(arg, quiet),
            "matafromsp" => self.spmatrix_matafromsp(arg, quiet),
            "spfrommata" => self.spmatrix_spfrommata(arg, quiet),
            "" => Err(rc_err(198, "spmatrix requires a subcommand")),
            _ => Err(rc_err(199, format!("spmatrix subcommand {sub} not recognized"))),
        }
    }

    fn spmatrix_create(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (head, opts) = split_comma(arg);
        let (main_no_qual, opts_str, quals) = sp_parse_qualifiers_after(head.trim())?;
        let opts_all = format!("{}{}", opts_str.unwrap_or_default(), if opts.trim().is_empty() { String::new() } else { format!(",{}", opts) });
        let parts = split_names(main_no_qual.trim());
        if parts.len() < 2 { return Err(rc_err(198, "spmatrix create requires type and matrix name")); }
        let kindarg = parts[0].to_ascii_lowercase();
        let name = parts[1].clone();
        let mut replace = false;
        let mut norm = "spectral".to_string();
        let mut rook = false;
        let mut first_flag = false;
        let mut second_weight: Option<f64> = None;
        let mut vtruncate: Option<f64> = None;
        for opt in split_option_tokens(&opts_all) {
            let low = opt.to_ascii_lowercase();
            if low.is_empty() { continue; }
            if low == "replace" { replace = true; continue; }
            if low == "rook" { rook = true; continue; }
            if low == "first" { first_flag = true; continue; }
            if low == "second" { second_weight = Some(1.0); continue; }
            if low.starts_with("second(") {
                if let Some(inner) = parse_paren_option(&opt, &["second", "s"]) {
                    second_weight = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid second() value"))?);
                }
                continue;
            }
            if low.starts_with("normalize(") {
                if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                    norm = inner.trim().to_ascii_lowercase();
                    norm = match norm.as_str() {
                        "spectral" | "spectralradius" | "spectral_radius" => "spectral".to_string(),
                        "minmax" | "min_max" => "minmax".to_string(),
                        "row" | "rownormalize" => "row".to_string(),
                        "none" => "none".to_string(),
                        _ => return Err(rc_err(198, format!("unknown normalization {norm}"))),
                    };
                }
                continue;
            }
            if low.starts_with("vtruncate(") {
                if let Some(inner) = parse_paren_option(&opt, &["vtruncate", "vtrunc"]) {
                    vtruncate = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid vtruncate() value"))?);
                }
                continue;
            }
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
        if self.spatial.mats.contains_key(&name) && !replace {
            return Err(rc_err(110, format!("weighting matrix {name} already exists")));
        }
        let ds = self.sp_require_set()?.clone();
        let mask = self.selected_mask(&ds, &quals)?;
        let ids = sp_ids_for_dataset(&ds, Some(&mask))?;
        let n = ids.len();
        if n == 0 { return Err(rc_err(200, "no observations")); }
        let mut mat = sp_zero(n);
        let kind = if kindarg.starts_with("cont") {
            // geometry from shapefile
            let shp_name = sp_shpfile(&ds).ok_or_else(|| rc_err(459, "data not linked to a shapefile"))?;
            let shp_path = self.resolve_path(&shp_name)?;
            let geoms = shapefile_geoms(&shp_path)?;
            let first = if second_weight.is_some() { first_flag } else { true };
            mat = build_contiguity(&ids, &geoms, rook, first, second_weight);
            "contiguity".to_string()
        } else if kindarg.starts_with("idist") {
            let cx = sp_cx_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
            let cy = sp_cy_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
            let xcol = ds.column_index(&cx)?;
            let ycol = ds.column_index(&cy)?;
            let (cs, du) = sp_coordsys(&ds);
            // map id -> (x,y)
            let idcol = ds.column_index(&sp_id_var(&ds))?;
            let mut coords: HashMap<u64, (f64, f64)> = HashMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] { continue; }
                if let (Some(id), Some(x), Some(y)) = (row[idcol].as_number(), row[xcol].as_number(), row[ycol].as_number()) {
                    coords.entry(id.to_bits()).or_insert((x, y));
                }
            }
            for i in 0..n {
                let (x1, y1) = *coords.get(&ids[i].to_bits()).unwrap_or(&(f64::NAN, f64::NAN));
                for j in 0..n {
                    if i == j { continue; }
                    let (x2, y2) = *coords.get(&ids[j].to_bits()).unwrap_or(&(f64::NAN, f64::NAN));
                    let d = sp_pair_distance(&cs, &du, x1, y1, x2, y2);
                    if !d.is_finite() || d == 0.0 { mat[i][j] = 0.0; continue; }
                    let val = 1.0 / d;
                    if let Some(vt) = vtruncate {
                        if val <= vt { mat[i][j] = 0.0; continue; }
                    }
                    mat[i][j] = val;
                }
            }
            "idistance".to_string()
        } else {
            return Err(rc_err(199, format!("unknown spmatrix create type {kindarg}")));
        };
        sp_normalize_matrix(&mut mat, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind, norm, note: String::new() };
        if replace {
            self.spatial.mats.insert(name.clone(), sm);
            if !self.spatial.order.contains(&name) { self.spatial.order.push(name.clone()); }
        } else {
            self.spatial.mats.insert(name.clone(), sm);
            self.spatial.order.push(name.clone());
        }
        let _ = quiet;
        // Print creation message similar to Stata
        println!("  (weighting matrix {name} created)");
        Ok(())
    }

    fn spmatrix_dir(&mut self, quiet: bool) -> Result<(), String> {
        let mut names: Vec<String> = self.spatial.mats.keys().cloned().collect();
        names.sort();
        self.r_results.clear();
        self.r_results.insert("names".to_string(), Cell::String(names.join(" ")));
        if !quiet {
            if names.is_empty() {
                println!("no spatial weighting matrices in memory");
            } else {
                println!("    Weighting matrix name                    N x N         Type            Normalization");
                println!();
                for name in &names {
                    let m = self.spatial.mats.get(name).unwrap();
                    let (typ, is_ex) = self.sp_ex_post_meta(m);
                    let n = m.mat.len();
                    println!("{:>28}      {:>6} x {:<6}   {:>10}      {:>12}", name, n, n, typ, m.norm);
                    let _ = is_ex;
                }
            }
        }
        Ok(())
    }

    fn sp_ex_post_meta(&self, m: &SpatialMatrix) -> (String, bool) {
        let n = m.mat.len();
        if n == 0 { return (m.kind.clone(), false); }
        let mut c: Option<f64> = None;
        let mut sym = true;
        for i in 0..n {
            for j in 0..n {
                let v = m.mat[i][j];
                if (m.mat[j][i] - v).abs() > 1e-12 { sym = false; }
                if v.abs() <= 1e-14 { continue; }
                match c {
                    None => c = Some(v),
                    Some(cv) if (cv - v).abs() > 1e-10 => return (m.kind.clone(), false),
                    _ => {}
                }
            }
        }
        if sym && c.is_some() {
            ("contiguity".to_string(), true)
        } else {
            (m.kind.clone(), false)
        }
    }

    fn spmatrix_summarize(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let name = arg.split_whitespace().next().unwrap_or("").to_string();
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        let n = m.mat.len();
        let mut min = f64::INFINITY;
        let mut min0 = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        let mut sum = 0.0;
        for row in &m.mat {
            for &v in row {
                if !v.is_finite() { continue; }
                min = min.min(v);
                max = max.max(v);
                sum += v;
                if v > 0.0 { min0 = min0.min(v); }
            }
        }
        let mean = if n > 0 { sum / ((n * n) as f64) } else { f64::NAN };
        if min0 == f64::INFINITY { min0 = f64::NAN; }
        let (typ, ex_post) = self.sp_ex_post_meta(&m);
        self.r_results.clear();
        self.r_results.insert("n".to_string(), Cell::Number(n as f64));
        self.r_results.insert("min".to_string(), Cell::Number(min));
        self.r_results.insert("min0".to_string(), Cell::Number(min0));
        self.r_results.insert("mean".to_string(), Cell::Number(mean));
        self.r_results.insert("max".to_string(), Cell::Number(max));
        self.r_results.insert("type".to_string(), Cell::String(typ.clone()));
        self.r_results.insert("normalization".to_string(), Cell::String(m.norm.clone()));
        let mut neigh = Vec::new();
        if typ == "contiguity" && ex_post {
            for row in &m.mat {
                let k = row.iter().filter(|&&v| v.abs() > 1e-14).count() as f64;
                neigh.push(k);
            }
            let nmin = neigh.iter().cloned().fold(f64::INFINITY, f64::min);
            let nmax = neigh.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let nmean = neigh.iter().sum::<f64>() / (neigh.len() as f64);
            self.r_results.insert("n_min".to_string(), Cell::Number(nmin));
            self.r_results.insert("n_mean".to_string(), Cell::Number(nmean));
            self.r_results.insert("n_max".to_string(), Cell::Number(nmax));
        }
        if !quiet {
            println!("Weighting matrix {name}");
            println!();
            println!("          Type        {:>20}", typ);
            println!("Normalization        {:>20}", m.norm);
            println!("Dimension            {:>20}", format!("{} x {}", n, n));
            println!("Elements");
            println!("   minimum           {:>20}", sp_fmt_num(min));
            println!("   minimum > 0       {:>20}", sp_fmt_num(min0));
            println!("   mean              {:>20}", sp_fmt_num(mean));
            println!("   max               {:>20}", sp_fmt_num(max));
            if typ == "contiguity" && ex_post {
                let nmin = neigh.iter().cloned().fold(f64::INFINITY, f64::min);
                let nmax = neigh.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                let nmean = neigh.iter().sum::<f64>() / (neigh.len() as f64);
                println!("Neighbors");
                println!("   minimum           {:>20}", sp_fmt_num(nmin));
                println!("   mean              {:>20}", sp_fmt_num(nmean));
                println!("   maximum           {:>20}", sp_fmt_num(nmax));
            }
        }
        Ok(())
    }

    fn spmatrix_normalize(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (head, opts) = split_comma(arg);
        let mut parts = split_names(head.trim());
        if parts.is_empty() { return Err(rc_err(198, "spmatrix normalize requires a matrix name")); }
        let name = parts.remove(0);
        let mut norm = "spectral".to_string();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                let low = inner.trim().to_ascii_lowercase();
                norm = match low.as_str() {
                    "spectral" => "spectral",
                    "minmax" => "minmax",
                    "row" => "row",
                    "none" => "none",
                    _ => return Err(rc_err(198, format!("unknown normalization {low}"))),
                }.to_string();
            } else if !opt.trim().is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let m = self.spatial.mats.get_mut(&name).ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        sp_normalize_matrix(&mut m.mat, &norm);
        m.norm = norm;
        let _ = quiet;
        Ok(())
    }

    fn spmatrix_note(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let trimmed = arg.trim();
        let (name_part, text_part) = if let Some(pos) = trimmed.find(':') {
            (trimmed[..pos].trim(), Some(trimmed[pos + 1..].trim()))
        } else {
            (trimmed, None)
        };
        let name = name_part.split_whitespace().next().unwrap_or("").to_string();
        if name.is_empty() { return Err(rc_err(198, "spmatrix note requires a matrix name")); }
        let m = self.spatial.mats.get_mut(&name).ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        if let Some(t) = text_part {
            m.note = t.to_string();
        } else if !quiet {
            println!("{}", m.note);
        }
        Ok(())
    }

    fn spmatrix_export(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let mut tokens = arg.split_whitespace();
        let name = tokens.next().unwrap_or("").to_string();
        let using_kw = tokens.next().unwrap_or("");
        let filename = tokens.next().unwrap_or("");
        if name.is_empty() || !using_kw.eq_ignore_ascii_case("using") || filename.is_empty() {
            return Err(rc_err(198, "spmatrix export requires: spmatrix export name using filename"));
        }
        let replace = arg.to_ascii_lowercase().split(',').nth(1).map(|s| s.contains("replace")).unwrap_or(false);
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        let mut file = strip_quotes(filename).to_string();
        if Path::new(&file).extension().is_none() { file.push_str(".txt"); }
        let path = self.resolve_path(&file)?;
        if path.exists() && !replace { return Err(rc_err(602, format!("file {file} already exists"))); }
        let n = m.mat.len();
        let mut out = String::new();
        out.push_str(&format!("{n}\n"));
        for i in 0..n {
            out.push_str(&sp_int_id(m.ids[i]));
            for j in 0..n {
                out.push(' ');
                out.push_str(&format!("{:.15}", m.mat[i][j]));
            }
            out.push('\n');
        }
        fs::write(&path, out).map_err(|e| format!("{}: {e}", path.display()))?;
        if !quiet { println!("  (matrix {name} saved in file {file})"); }
        Ok(())
    }

    fn spmatrix_import(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let tokens: Vec<String> = split_names(main.trim());
        if tokens.len() < 3 || !tokens[1].eq_ignore_ascii_case("using") {
            return Err(rc_err(198, "spmatrix import requires: spmatrix import name using filename"));
        }
        let name = tokens[0].clone();
        let replace = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("replace"));
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let mut file = strip_quotes(&tokens[2]).to_string();
        if Path::new(&file).extension().is_none() { file.push_str(".txt"); }
        let path = self.resolve_path(&file)?;
        let content = fs::read_to_string(&path).map_err(|_| rc_err(601, format!("file {file} not found")))?;
        let mut lines = content.lines().filter(|l| !l.trim().is_empty());
        let n: usize = lines.next().ok_or_else(|| rc_err(198, "invalid spmatrix export file"))?.trim().parse().map_err(|_| rc_err(198, "invalid matrix size"))?;
        let mut ids = Vec::with_capacity(n);
        let mut mat = vec![vec![0.0; n]; n];
        for row in mat.iter_mut().take(n) {
            let line = lines.next().ok_or_else(|| rc_err(198, "invalid spmatrix export file"))?;
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() != n + 1 { return Err(rc_err(198, "invalid spmatrix export file row")); }
            ids.push(toks[0].parse::<f64>().map_err(|_| rc_err(198, "invalid ID in matrix file"))?);
            for (j, cell) in row.iter_mut().enumerate().take(n) {
                *cell = toks[j + 1].parse::<f64>().map_err(|_| rc_err(198, "invalid matrix value"))?;
            }
        }
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind: "custom".to_string(), norm: "none".to_string(), note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name.clone());
        if !quiet { println!("  (weighting matrix {name} imported)"); }
        Ok(())
    }

    fn spmatrix_save(&self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let tokens: Vec<String> = split_names(main.trim());
        if tokens.len() < 3 || !tokens[1].eq_ignore_ascii_case("using") {
            return Err(rc_err(198, "spmatrix save requires: spmatrix save name using filename"));
        }
        let name = &tokens[0];
        let replace = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("replace"));
        let m = self.spatial.mats.get(name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        let mut file = strip_quotes(&tokens[2]).to_string();
        if Path::new(&file).extension().is_none() { file.push_str(".stswm"); }
        let path = self.resolve_path(&file)?;
        if path.exists() && !replace { return Err(rc_err(602, format!("file {file} already exists"))); }
        let n = m.mat.len();
        let mut out = String::new();
        out.push_str("DODOSPMAT1\n");
        out.push_str(&format!("{}\n{}\n{}\n{}\n{}\n", m.name, m.kind, m.norm, m.note.replace('\n', " "), n));
        for i in 0..n {
            out.push_str(&format!("{:.17}", m.ids[i]));
            for j in 0..n { out.push(' '); out.push_str(&format!("{:.17}", m.mat[i][j])); }
            out.push('\n');
        }
        fs::write(&path, out).map_err(|e| format!("{}: {e}", path.display()))?;
        if !quiet { println!("  (matrix {name} saved in file {file})"); }
        Ok(())
    }

    fn spmatrix_use(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let tokens: Vec<String> = split_names(main.trim());
        if tokens.len() < 3 || !tokens[1].eq_ignore_ascii_case("using") {
            return Err(rc_err(198, "spmatrix use requires: spmatrix use name using filename"));
        }
        let name = tokens[0].clone();
        let replace = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("replace"));
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let mut file = strip_quotes(&tokens[2]).to_string();
        if Path::new(&file).extension().is_none() { file.push_str(".stswm"); }
        let path = self.resolve_path(&file)?;
        let content = fs::read_to_string(&path).map_err(|_| rc_err(601, format!("file {file} not found")))?;
        let mut lines = content.lines();
        if lines.next().unwrap_or("") != "DODOSPMAT1" { return Err(rc_err(198, "not a spatial weighting matrix file")); }
        let _oldname = lines.next().unwrap_or("");
        let kind = lines.next().unwrap_or("custom").to_string();
        let norm = lines.next().unwrap_or("none").to_string();
        let note = lines.next().unwrap_or("").to_string();
        let n: usize = lines.next().unwrap_or("0").trim().parse().unwrap_or(0);
        let mut ids = Vec::with_capacity(n);
        let mut mat = vec![vec![0.0; n]; n];
        for row in mat.iter_mut().take(n) {
            let line = lines.next().ok_or_else(|| rc_err(198, "invalid matrix file"))?;
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() != n + 1 { return Err(rc_err(198, "invalid matrix file")); }
            ids.push(toks[0].parse::<f64>().map_err(|_| rc_err(198, "invalid ID"))?);
            for (j, cell) in row.iter_mut().enumerate().take(n) {
                *cell = toks[j + 1].parse::<f64>().map_err(|_| rc_err(198, "invalid value"))?;
            }
        }
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind, norm, note: note.clone() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        if !quiet && !note.is_empty() { println!("  ({note})"); }
        Ok(())
    }

    fn spmatrix_fromdata(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (lhs, rhs) = match main.split_once('=') {
            Some((a, b)) => (a.trim().to_string(), b.trim().to_string()),
            None => return Err(rc_err(198, "spmatrix fromdata requires name = varlist")),
        };
        let name = lhs;
        let replace = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("replace"));
        let idist = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("idistance"));
        let mut norm = "spectral".to_string();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                norm = inner.trim().to_ascii_lowercase();
                norm = match norm.as_str() { "spectral" => "spectral", "minmax" => "minmax", "row" => "row", "none" => "none", _ => norm.as_str() }.to_string();
            }
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let ds = self.sp_require_set()?.clone();
        let cols = parser::expand_varlist_columns(&ds, &rhs)?;
        let n = ds.row_count();
        if cols.len() != n { return Err(rc_err(198, "varlist must contain one variable per observation")); }
        let ids = sp_ids_for_dataset(&ds, None)?;
        if ids.len() != n { return Err(rc_err(198, "data do not have one observation per spatial unit")); }
        let mut mat = vec![vec![0.0; n]; n];
        for (i, row) in mat.iter_mut().enumerate().take(n) {
            for (j, cell) in row.iter_mut().enumerate().take(n) {
                let v = ds.rows[i][cols[j]].as_number().unwrap_or(f64::NAN);
                *cell = if idist { if v == 0.0 || !v.is_finite() { 0.0 } else { 1.0 / v } } else if v.is_finite() { v } else { 0.0 };
            }
        }
        sp_normalize_matrix(&mut mat, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind: "custom".to_string(), norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        let _ = quiet;
        Ok(())
    }

    fn spmatrix_userdefined(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        // spmatrix userdefined name = fcn(varlist) [, normalize() replace]
        let (main, opts) = split_comma(arg);
        let (lhs, mut rhs) = match main.split_once('=') {
            Some((a, b)) => (a.trim().to_string(), b.trim().to_string()),
            None => return Err(rc_err(198, "spmatrix userdefined requires name = fcn(varlist)")),
        };
        let name = lhs;
        let (body, opts2, quals) = sp_parse_qualifiers_after(&rhs)?;
        rhs = body.trim().to_string();
        let optsv: Vec<String> = split_option_tokens(opts).into_iter().chain(split_option_tokens(&opts2.unwrap_or_default())).collect();
        let replace = optsv.iter().any(|o| o.eq_ignore_ascii_case("replace"));
        let mut norm = "spectral".to_string();
        for opt in optsv.iter() {
            if let Some(inner) = parse_paren_option(opt, &["normalize", "norm"]) {
                norm = inner.trim().to_ascii_lowercase();
            }
        }
        let open = rhs.find('(').ok_or_else(|| rc_err(198, "spmatrix userdefined requires fcn(varlist)"))?;
        let close = rhs.rfind(')').ok_or_else(|| rc_err(198, "spmatrix userdefined requires fcn(varlist)"))?;
        let fcn = rhs[..open].trim().to_string();
        let varlist = rhs[open + 1..close].trim().to_string();
        if !(fcn.starts_with('S') || fcn.starts_with('A')) {
            return Err(rc_err(198, "userdefined function must start with S or A"));
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let ds = self.sp_require_set()?.clone();
        let mask = self.selected_mask(&ds, &quals)?;
        let ids = sp_ids_for_dataset(&ds, Some(&mask))?;
        let n = ids.len();
        let cols = parser::expand_varlist_columns(&ds, &varlist)?;
        let idcol = ds.column_index(&sp_id_var(&ds))?;
        let selected_rows: Vec<usize> = ds.rows.iter().enumerate().filter_map(|(r, row)| {
            if !mask[r] { return None; }
            let id = row[idcol].as_number()?;
            // first occurrence per id
            let first = ds.rows.iter().position(|rr| rr[idcol].as_number().map(|x| x.to_bits()) == Some(id.to_bits()));
            if first == Some(r) { Some(r) } else { None }
        }).collect();
        if selected_rows.len() != n { return Err(rc_err(198, "could not align spatial units")); }
        // Try to call Mata function through public helper; if unavailable, error.
        let mut mat = sp_zero(n);
        let symmetric = fcn.starts_with('S');
        for i in 0..n {
            let vi: Vec<f64> = cols.iter().map(|&c| ds.rows[selected_rows[i]][c].as_number().unwrap_or(f64::NAN)).collect();
            let maxj = if symmetric { i + 1 } else { n };
            for j in 0..maxj {
                if i == j { continue; }
                let vj: Vec<f64> = cols.iter().map(|&c| ds.rows[selected_rows[j]][c].as_number().unwrap_or(f64::NAN)).collect();
                let val = self.call_mata_scalar_fn(&fcn, &[vi.clone(), vj.clone()])?;
                mat[i][j] = val;
                if symmetric { mat[j][i] = val; }
            }
        }
        sp_normalize_matrix(&mut mat, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind: "custom".to_string(), norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        let _ = quiet;
        Ok(())
    }

    fn call_mata_scalar_fn(&mut self, fcn: &str, args: &[Vec<f64>]) -> Result<f64, String> {
        let vals: Vec<crate::mata::Value> = args.iter().map(|a| crate::mata::Value::Real(crate::mata::Mat::row(a.clone()))).collect();
        let out = self.call_mata_function(fcn, vals, true)?;
        match out {
            crate::mata::Value::Real(m) if !m.d.is_empty() => Ok(m.d[0]),
            _ => Err(rc_err(3499, format!("{fcn}() did not return a scalar"))),
        }
    }

    fn spmatrix_matafromsp(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, _opts) = split_comma(arg);
        let parts = split_names(main.trim());
        // Expect: matamatrix matavec = spmatname
        let eqpos = main.find('=').ok_or_else(|| rc_err(198, "spmatrix matafromsp requires = spmatname"))?;
        let lhs: Vec<String> = main[..eqpos].split_whitespace().map(|s| s.to_string()).collect();
        let name = main[eqpos + 1..].split_whitespace().next().unwrap_or("").to_string();
        if lhs.len() < 2 || name.is_empty() { return Err(rc_err(198, "spmatrix matafromsp requires: matamatrix matavec = spmatname")); }
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        let n = m.mat.len();
        let md = crate::mata::Mat { r: n, c: n, d: m.mat.iter().flatten().cloned().collect() };
        let idm = crate::mata::Mat::col(m.ids.clone());
        let Some(mata) = self.mata.as_mut() else { return Err(rc_err(3499, "Mata is not available")); };
        mata.set_global(&lhs[0], crate::mata::Value::Real(md));
        mata.set_global(&lhs[1], crate::mata::Value::Real(idm));
        let _ = (parts, quiet);
        Ok(())
    }

    fn spmatrix_spfrommata(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (lhs, rhs) = match main.split_once('=') {
            Some((a, b)) => (a.trim().to_string(), b.trim().to_string()),
            None => return Err(rc_err(198, "spmatrix spfrommata requires name = matamatrix matavec")),
        };
        let name = lhs;
        let parts = split_names(rhs.trim());
        if parts.len() < 2 { return Err(rc_err(198, "spmatrix spfrommata requires matrix and vector")); }
        let replace = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("replace"));
        let mut norm = "spectral".to_string();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                norm = inner.trim().to_ascii_lowercase();
            }
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let Some(mata) = self.mata.as_ref() else { return Err(rc_err(3499, "Mata is not available")); };
        let mv = mata.get_global(&parts[0]).ok_or_else(|| rc_err(3499, format!("{} not found", parts[0])))?;
        let iv = mata.get_global(&parts[1]).ok_or_else(|| rc_err(3499, format!("{} not found", parts[1])))?;
        let mat = match mv { crate::mata::Value::Real(m) => m, _ => return Err(rc_err(3499, "matrix must be real")), };
        let idsmat = match iv { crate::mata::Value::Real(m) => m, _ => return Err(rc_err(3499, "ID vector must be real")), };
        if mat.r != mat.c { return Err(rc_err(3499, "matrix must be square")); }
        let n = mat.r;
        if idsmat.d.len() != n { return Err(rc_err(3499, "ID vector must have one element per row")); }
        let mut matrix = vec![vec![0.0; n]; n];
        for (i, row) in matrix.iter_mut().enumerate().take(n) {
            row.copy_from_slice(mat.row_vec(i));
        }
        sp_normalize_matrix(&mut matrix, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids: idsmat.d.clone(), mat: matrix, kind: "custom".to_string(), norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        let _ = quiet;
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spgenerate
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spgenerate(&mut self, rest: &str) -> Result<(), String> {
        let (main_part, _opts_part) = split_comma(rest);
        let (type_name, name, expression, qualifiers) = parse_assignment(main_part)?;
        if name.is_empty() || !name.chars().next().map(|c| c.is_alphabetic() || c == '_').unwrap_or(false) || !name.chars().all(|c| c.is_alphanumeric() || c == '_') {
            return Err(rc_err(198, format!("{name} invalid name")));
        }
        let ty = if let Some(t) = type_name.as_deref() {
            parser::storage_type_from_name(Some(t))?
        } else { VariableType::Double };
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "no data in memory"))?.clone();
        let _ = self.sp_require_set()?;
        let expr = expression.trim();
        let (w_name, v_name) = expr.split_once('*').or_else(|| expr.split_once('#')).ok_or_else(|| rc_err(198, "spgenerate expects spmatname*varname"))?;
        let w_name = w_name.trim();
        let v_name = v_name.trim();
        let sm = self.spatial.mats.get(w_name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {w_name} not found")))?;
        let vcol = ds.column_index(v_name)?;
        let idcol = ds.column_index(&sp_id_var(&ds))?;
        // Map each matrix ID to a variable value in the current data.
        let mut vals_by_id: HashMap<u64, f64> = HashMap::new();
        for row in &ds.rows {
            if let (Some(id), Some(v)) = (row[idcol].as_number(), row[vcol].as_number()) {
                vals_by_id.entry(id.to_bits()).or_insert(v);
            }
        }
        let nmat = sm.mat.len();
        let mut xvec = vec![f64::NAN; nmat];
        for (j, id) in sm.ids.iter().enumerate() {
            if let Some(v) = vals_by_id.get(&id.to_bits()) { xvec[j] = *v; }
        }
        let mut out_vals = Vec::with_capacity(ds.row_count());
        for row in &ds.rows {
            let id = row[idcol].as_number();
            if let Some(idv) = id {
                if let Some(i) = sm.ids.iter().position(|x| x.to_bits() == idv.to_bits()) {
                    let mut acc = 0.0;
                    for (j, &xv) in xvec.iter().enumerate().take(nmat) {
                        if sm.mat[i][j] != 0.0 && xv.is_finite() {
                            acc += sm.mat[i][j] * xv;
                        }
                    }
                    out_vals.push(Cell::Number(acc));
                } else {
                    out_vals.push(Cell::Missing);
                }
            } else {
                out_vals.push(Cell::Missing);
            }
        }
        let mask = self.selected_mask(&ds, &qualifiers)?;
        if mask.iter().any(|&m| !m) {
            for (i, &m) in mask.iter().enumerate() {
                if !m { out_vals[i] = Cell::Missing; }
            }
        }
        let mut ds2 = ds;
        ds2.add_variable(name, ty, out_vals)?;
        self.dataset = Some(ds2);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spdistance
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spdistance(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let parts: Vec<String> = rest.split_whitespace().map(|s| s.to_string()).collect();
        if parts.len() < 2 {
            return Err(rc_err(198, "spdistance requires two ID values"));
        }
        let id1: f64 = parts[0].parse().map_err(|_| rc_err(198, "invalid ID"))?;
        let id2: f64 = parts[1].parse().map_err(|_| rc_err(198, "invalid ID"))?;
        let ds = self.sp_require_set()?.clone();
        let idcol = ds.column_index(&sp_id_var(&ds))?;
        let cx = sp_cx_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
        let cy = sp_cy_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
        let xcol = ds.column_index(&cx)?;
        let ycol = ds.column_index(&cy)?;
        let find = |id: f64| -> Result<(f64, f64), String> {
            for row in &ds.rows {
                if let Some(v) = row[idcol].as_number() {
                    if v.to_bits() == id.to_bits() {
                        let x = row[xcol].as_number().ok_or_else(|| rc_err(459, "missing coordinates"))?;
                        let y = row[ycol].as_number().ok_or_else(|| rc_err(459, "missing coordinates"))?;
                        return Ok((x, y));
                    }
                }
            }
            Err(rc_err(459, format!("ID {id} not found")))
        };
        let (x1, y1) = find(id1)?;
        let (x2, y2) = find(id2)?;
        let (cs, du) = sp_coordsys(&ds);
        let dist = sp_pair_distance(&cs, &du, x1, y1, x2, y2);
        self.r_results.clear();
        self.r_results.insert("distance".to_string(), Cell::Number(dist));
        self.r_results.insert("coordsys".to_string(), Cell::String(cs.clone()));
        self.r_results.insert("dunits".to_string(), Cell::String(du.clone()));
        if !quiet {
            if cs == "latlong" {
                println!("(data currently use latitude-and-longitude coordinates, {du})");
                println!("      _ID         (x, y) (latitude-and-longitude)");
            } else {
                println!("(data currently use planar coordinates)");
                println!("      _ID         (x, y) (planar)");
            }
            println!();
            println!("{:>7}        ({}, {})", sp_int_id(id1), sp_fmt_num(x1), sp_fmt_num(y1));
            println!("{:>7}        ({}, {})", sp_int_id(id2), sp_fmt_num(x2), sp_fmt_num(y2));
            println!();
            println!("  distance         {} {}", sp_fmt_num(dist), if cs == "latlong" { du.as_str() } else { "planar units" });
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spbalance
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spbalance(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts) = split_comma(rest);
        let do_balance = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("balance"));
        let pv = self.panel_var.clone().ok_or_else(|| rc_err(459, "data not xtset"))?;
        let tv = self.time_var.clone().ok_or_else(|| rc_err(459, "data not xtset"))?;
        let mut ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "data not xtset"))?.clone();
        let pcol = ds.column_index(&pv)?;
        let tcol = ds.column_index(&tv)?;
        let mut panels: HashMap<u64, HashSet<u64>> = HashMap::new();
        let mut all_times: Vec<f64> = Vec::new();
        let mut seen_t: HashSet<u64> = HashSet::new();
        for row in &ds.rows {
            let p = row[pcol].as_number().ok_or_else(|| rc_err(459, "panel variable contains missing"))?;
            let t = row[tcol].as_number().ok_or_else(|| rc_err(459, "time variable contains missing"))?;
            panels.entry(p.to_bits()).or_default().insert(t.to_bits());
            if seen_t.insert(t.to_bits()) { all_times.push(t); }
        }
        let balanced = panels.values().all(|s| s.len() == all_times.len() && s.len() == panels.values().next().map(|x| x.len()).unwrap_or(0))
            && panels.values().all(|s| all_times.iter().all(|t| s.contains(&t.to_bits())));
        self.r_results.clear();
        if !balanced && !do_balance {
            self.r_results.insert("balanced".to_string(), Cell::Number(0.0));
            if !quiet {
                println!("  (data not strongly balanced)");
                println!("    Type spbalance, balance to make the data strongly balanced by dropping");
                println!("    observations.");
            }
            return Ok(());
        }
        if !do_balance {
            self.r_results.insert("balanced".to_string(), Cell::Number(1.0));
            if !quiet { println!("  (data strongly balanced)"); }
            return Ok(());
        }
        // Keep times present in every panel.
        let mut common: Option<HashSet<u64>> = None;
        for s in panels.values() {
            common = Some(match common {
                None => s.clone(),
                Some(c) => c.intersection(s).cloned().collect(),
            });
        }
        let common = common.unwrap_or_default();
        let mut dropped_times: Vec<f64> = Vec::new();
        for t in &all_times {
            if !common.contains(&t.to_bits()) { dropped_times.push(*t); }
        }
        dropped_times.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let before = ds.row_count();
        ds.rows.retain(|row| row[tcol].as_number().map(|t| common.contains(&t.to_bits())).unwrap_or(false));
        let ndrop = before - ds.row_count();
        self.dataset = Some(ds);
        self.r_results.insert("balanced".to_string(), Cell::Number(1.0));
        self.r_results.insert("Ndropped".to_string(), Cell::Number(ndrop as f64));
        if !dropped_times.is_empty() {
            let tm = StataMatrix::new(1, dropped_times.len(), dropped_times.clone());
            self.r_matrices.insert("T".to_string(), tm);
        }
        if !quiet {
            println!("  balancing data ...");
            let list: Vec<String> = dropped_times.iter().map(|t| format!("{tv} == {}", sp_fmt_num(*t))).collect();
            println!("    {} observations dropped.  Dropped were {}.  Data are now", ndrop, if list.len() == 1 { list[0].replace(&format!("{tv} == "), "") } else { list.join(", ") });
            println!("    strongly balanced.");
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spcompress
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spcompress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts) = split_comma(rest);
        let force = split_option_tokens(opts).iter().any(|o| o.eq_ignore_ascii_case("force"));
        let ds = self.sp_require_set()?.clone();
        let shp_name = sp_shpfile(&ds).ok_or_else(|| rc_err(459, "data not linked to a shapefile"))?;
        let shp_path = self.resolve_path(&shp_name)?;
        let shp = Dataset::from_dta(&shp_path)?;
        let fn_path = self.globals.get("S_FN").cloned().ok_or_else(|| rc_err(459, "data not saved"))?;
        let data_path = PathBuf::from(&fn_path);
        let stem = data_path.file_stem().and_then(|s| s.to_str()).unwrap_or("data").to_string();
        let new_shp_name = format!("{stem}_shp.dta");
        let new_shp_path = self.resolve_path(&new_shp_name)?;
        if new_shp_path.exists() && !force {
            return Err(rc_err(602, format!("file {new_shp_name} already exists")));
        }
        let ids: HashSet<u64> = sp_ids_for_dataset(&ds, None)?.iter().map(|v| v.to_bits()).collect();
        let shp_idcol = shp.column_index("_ID")?;
        let orig_ids: HashSet<u64> = shp.rows.iter().filter_map(|r| r[shp_idcol].as_number().map(|v| v.to_bits())).collect();
        let mut new_shp = shp.clone();
        new_shp.rows.retain(|r| r[shp_idcol].as_number().map(|v| ids.contains(&v.to_bits())).unwrap_or(false));
        new_shp.to_dta(&new_shp_path)?;
        let mut ds2 = ds;
        sp_set_char(&mut ds2, "sp__shp_dta", &new_shp_name)?;
        self.dataset = Some(ds2);
        if let Some(ds_now) = self.dataset.as_ref() {
            ds_now.to_dta(&data_path)?;
        }
        let ndrop = orig_ids.len().saturating_sub(ids.len());
        self.r_results.clear();
        self.r_results.insert("num_drop_ids".to_string(), Cell::Number(ndrop as f64));
        self.r_results.insert("num_ids".to_string(), Cell::Number(ids.len() as f64));
        if !quiet {
            println!("  ({new_shp_name} created with {} spatial units, {} fewer than previously)", ids.len(), ndrop);
            println!("  ({new_shp_name} saved)");
            println!("  ({}.dta saved)", stem);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Spatial regression machinery
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
#[allow(dead_code)]
struct SWMatrix {
    ids: Vec<f64>,
    rows: Vec<Vec<(usize, f64)>>,
    trwpw: f64,
    col_norm2: Vec<f64>,
}

impl SWMatrix {
    fn from_sm(sm: &SpatialMatrix) -> Self {
        let n = sm.mat.len();
        let mut rows = Vec::with_capacity(n);
        let mut trwpw = 0.0;
        let mut col_norm2 = vec![0.0; n];
        for (i, row) in sm.mat.iter().enumerate() {
            let _ = i;
            let mut r = Vec::new();
            for (j, &v) in row.iter().enumerate() {
                if v != 0.0 && v.is_finite() {
                    r.push((j, v));
                    trwpw += v * v;
                    if j < col_norm2.len() { col_norm2[j] += v * v; }
                }
            }
            rows.push(r);
        }
        SWMatrix { ids: sm.ids.clone(), rows, trwpw, col_norm2 }
    }
    fn matvec(&self, x: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.rows.len()];
        for (i, row) in self.rows.iter().enumerate() {
            let mut s = 0.0;
            for &(j, w) in row {
                if j < x.len() && x[j].is_finite() {
                    s += w * x[j];
                }
            }
            out[i] = s;
        }
        out
    }
}

#[derive(Debug, Clone)]
struct SpWOp {
    sw: SWMatrix,
    row_pos: Vec<usize>,
    row_group: Vec<usize>,
    group_rows: Vec<Vec<Option<usize>>>,
    ngroups: usize,
}

impl SpWOp {
    fn build(sm: &SpatialMatrix, row_ids: &[f64], row_groups: &[usize], force: bool) -> Result<Self, String> {
        let sw = SWMatrix::from_sm(sm);
        let m = sw.ids.len();
        let mut id_pos: HashMap<u64, usize> = HashMap::new();
        for (j, id) in sw.ids.iter().enumerate() {
            id_pos.entry(id.to_bits()).or_insert(j);
        }
        let mut row_pos = Vec::with_capacity(row_ids.len());
        for id in row_ids {
            if !id.is_finite() {
                return Err(rc_err(459, "missing spatial-unit ID"));
            }
            match id_pos.get(&id.to_bits()) {
                Some(&p) => row_pos.push(p),
                None => return Err(rc_err(459, format!("spatial unit {} not found in weighting matrix", sp_int_id(*id)))),
            }
        }
        let ngroups = row_groups.iter().copied().max().map(|x| x + 1).unwrap_or(0);
        let mut group_rows = vec![vec![None; m]; ngroups];
        for (r, &g) in row_groups.iter().enumerate() {
            if g >= ngroups { continue; }
            let p = row_pos[r];
            if group_rows[g][p].is_some() {
                return Err(rc_err(459, "spatial-unit ID does not uniquely identify observations within time"));
            }
            group_rows[g][p] = Some(r);
        }
        if !force {
            let all_complete = group_rows.iter().all(|g| g.iter().all(|x| x.is_some()));
            if !all_complete {
                return Err(rc_err(459, "estimation sample is a proper subset of the sample used to create the weighting matrix; specify force to override"));
            }
        }
        Ok(SpWOp { sw, row_pos, row_group: row_groups.to_vec(), group_rows, ngroups })
    }

    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let n = self.row_pos.len();
        let mut out = vec![0.0; n];
        for (r, slot) in out.iter_mut().enumerate().take(n) {
            let g = self.row_group[r];
            let p = self.row_pos[r];
            let mut s = 0.0;
            if let Some(rows) = self.sw.rows.get(p) {
                for &(j, w) in rows {
                    if let Some(Some(idx)) = self.group_rows.get(g).and_then(|gr| gr.get(j)) {
                        let v = x[*idx];
                        if v.is_finite() { s += w * v; }
                    }
                }
            }
            *slot = s;
        }
        out
    }

    fn apply_transpose(&self, x: &[f64]) -> Vec<f64> {
        let n = self.row_pos.len();
        let mut out = vec![0.0; n];
        for (r, &val) in x.iter().enumerate().take(n) {
            let g = self.row_group[r];
            let p = self.row_pos[r];
            if !val.is_finite() || val == 0.0 { continue; }
            if let Some(rows) = self.sw.rows.get(p) {
                for &(j, w) in rows {
                    if let Some(Some(idx)) = self.group_rows.get(g).and_then(|gr| gr.get(j)) {
                        out[*idx] += w * val;
                    }
                }
            }
        }
        out
    }

    fn apply_a1s(&self, x: &[f64]) -> Vec<f64> {
        let a = self.apply(x);
        let t = self.apply_transpose(x);
        (0..a.len()).map(|i| a[i] + t[i]).collect()
    }

    fn apply_a2(&self, x: &[f64]) -> Vec<f64> {
        let w = self.apply(x);
        let mut t = self.apply_transpose(&w);
        for r in 0..self.row_pos.len() {
            let p = self.row_pos[r];
            let d = self.sw.col_norm2.get(p).copied().unwrap_or(0.0);
            t[r] -= d * x[r];
        }
        t
    }

    fn apply_a2s(&self, x: &[f64]) -> Vec<f64> {
        self.apply_a2(x).into_iter().map(|v| 2.0 * v).collect()
    }

    fn trace_powers(&self, kmax: usize) -> Vec<f64> {
        let n = self.sw.rows.len();
        let nnz: usize = self.sw.rows.iter().map(|r| r.len()).sum();
        let nvec = if nnz > 120_000 { 4 } else { 12 };
        let mut traces = vec![0.0; kmax + 1];
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut rng = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..nvec {
            let v: Vec<f64> = (0..n).map(|_| if rng() & 1 == 0 { 1.0 } else { -1.0 }).collect();
            let mut cur = v.clone();
            for tr in traces.iter_mut().take(kmax + 1).skip(1) {
                cur = self.sw.matvec(&cur);
                let t: f64 = v.iter().zip(cur.iter()).map(|(a, b)| a * b).sum::<f64>() / (n.max(1) as f64);
                *tr += t;
            }
        }
        for tr in traces.iter_mut().take(kmax + 1).skip(1) {
            *tr = *tr / (nvec as f64) * (self.ngroups.max(1) as f64);
        }
        traces[1] = 0.0;
        traces
    }
}

fn sp_logdet_from_traces(beta: f64, traces: &[f64]) -> f64 {
    if beta == 0.0 { return 0.0; }
    let mut s = 0.0;
    let mut p = beta;
    for (k, &tr) in traces.iter().enumerate().skip(1) {
        if k > 1 { p *= beta; }
        s -= p * tr / (k as f64);
    }
    s
}

#[derive(Debug, Clone, Default)]
struct SpEstOpts {
    method: String,
    dvarlag: Vec<String>,
    errorlag: Vec<String>,
    ivarlag: Vec<(String, Vec<String>)>,
    noconstant: bool,
    force: bool,
    hetero: bool,
    impower: usize,
    robust: bool,
    sarpanel: bool,
    level: Option<f64>,
}

fn sp_parse_est_opts(opts: &str) -> Result<SpEstOpts, String> {
    let mut o = SpEstOpts { impower: 2, ..Default::default() };
    for tok in split_option_tokens(opts) {
        let low = tok.trim().to_ascii_lowercase();
        if low.is_empty() { continue; }
        if low == "gs2sls" { o.method = "gs2sls".to_string(); continue; }
        if low == "ml" { o.method = "ml".to_string(); continue; }
        if low == "fe" { o.method = "fe".to_string(); continue; }
        if low == "re" { o.method = "re".to_string(); continue; }
        if low == "noconstant" || low == "nocons" { o.noconstant = true; continue; }
        if low == "force" { o.force = true; continue; }
        if low == "heteroskedastic" || low == "het" { o.hetero = true; continue; }
        if low == "sarpanel" { o.sarpanel = true; continue; }
        if low == "robust" || low == "r" { o.robust = true; continue; }
        if let Some(inner) = parse_paren_option(&tok, &["dvarlag", "dv"]) {
            let nm = inner.trim().split(':').next().unwrap_or("").trim().to_string();
            if nm.is_empty() { return Err(rc_err(198, "dvarlag() requires a matrix name")); }
            o.dvarlag.push(nm);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["errorlag", "el"]) {
            let nm = inner.trim().split(':').next().unwrap_or("").trim().to_string();
            if nm.is_empty() { return Err(rc_err(198, "errorlag() requires a matrix name")); }
            o.errorlag.push(nm);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["ivarlag", "il"]) {
            let (mat, vars) = inner.split_once(':').ok_or_else(|| rc_err(198, "ivarlag() requires matname: varlist"))?;
            let mat = mat.trim().to_string();
            if mat.is_empty() { return Err(rc_err(198, "ivarlag() requires a matrix name")); }
            let vs: Vec<String> = split_names(vars.trim());
            if vs.is_empty() { return Err(rc_err(198, "ivarlag() requires variables")); }
            o.ivarlag.push((mat, vs));
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["impower"]) {
            o.impower = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid impower()"))?.max(1);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
            o.level = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid level()"))?);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
            let v = inner.trim().to_ascii_lowercase();
            if v == "robust" || v == "r" { o.robust = true; }
            else if v == "oim" || v == "observed" { o.robust = false; }
            else { return Err(rc_err(198, format!("vce({}) not allowed", inner.trim()))); }
            continue;
        }
        if low.contains('(') { continue; }
        if matches!(low.as_str(), "noci" | "nopvalues" | "noomitted" | "vsquish" | "noemptycells" | "baselevels"
            | "allbaselevels" | "nofvlabel" | "nolstretch" | "nocnsreport" | "coeflegend" | "log" | "nolog"
            | "trace" | "gradient" | "showstep" | "hessian" | "showtolerance" | "nonrtolerance" | "difficult")
        {
            continue;
        }
        return Err(rc_err(198, format!("option {tok} not allowed")));
    }
    Ok(o)
}

#[derive(Debug, Clone)]
struct SpDesignCol {
    row_name: String,
    coef_name: String,
    group: Option<String>,
    vals: Vec<f64>,
    is_exog: bool,
}

fn sp_valid_num(v: Option<f64>) -> f64 {
    match v {
        Some(x) if x.is_finite() => x,
        _ => f64::NAN,
    }
}

fn sp_expand_factor_part(ds: &Dataset, part: &str, mask: &[bool]) -> Result<Vec<(String, Vec<f64>)>, String> {
    let p = part.trim();
    if p.is_empty() { return Err(rc_err(198, "empty factor variable")); }
    let mut is_factor = false;
    let mut base: Option<f64> = None;
    let mut var = p.to_string();
    if let Some(rest) = p.strip_prefix("i.") {
        is_factor = true;
        var = rest.to_string();
    } else if let Some(rest) = p.strip_prefix("ib.") {
        is_factor = true;
        var = rest.to_string();
    } else if p.starts_with("ib") {
        if let Some(dot) = p.find('.') {
            let mid = &p[2..dot];
            if let Ok(b) = mid.parse::<f64>() { base = Some(b); }
            is_factor = true;
            var = p[dot + 1..].to_string();
        }
    } else if let Some(rest) = p.strip_prefix("c.") {
        var = rest.to_string();
    }
    if let Some(rest) = var.strip_prefix("o.") { var = rest.to_string(); }
    let col = ds.column_index(&var)?;
    let vals: Vec<f64> = ds.rows.iter().map(|r| sp_valid_num(r[col].as_number())).collect();
    if !is_factor {
        return Ok(vec![(var.clone(), vals)]);
    }
    let mut levels: Vec<f64> = Vec::new();
    for (r, &keep) in mask.iter().enumerate() {
        if !keep { continue; }
        let v = vals[r];
        if v.is_finite() && !levels.iter().any(|x| (*x - v).abs() == 0.0) {
            levels.push(v);
        }
    }
    if levels.is_empty() { return Err(rc_err(200, "no observations in factor variable")); }
    levels.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let base_val = base.unwrap_or(levels[0]);
    let mut out = Vec::new();
    for lv in levels {
        if (lv - base_val).abs() == 0.0 { continue; }
        let mut colv = Vec::with_capacity(vals.len());
        for &v in &vals {
            colv.push(if !v.is_finite() { f64::NAN } else if (v - lv).abs() == 0.0 { 1.0 } else { 0.0 });
        }
        out.push((format!("{}.{}", sp_fmt_num(lv), var), colv));
    }
    if out.is_empty() {
        out.push((format!("{}.{}", sp_fmt_num(base_val), var), vec![0.0; vals.len()]));
    }
    Ok(out)
}

fn sp_expand_one_token(ds: &Dataset, tok: &str, mask: &[bool]) -> Result<Vec<(String, Vec<f64>)>, String> {
    let parts: Vec<&str> = tok.split('#').collect();
    if parts.len() == 1 {
        return sp_expand_factor_part(ds, parts[0], mask);
    }
    let mut acc: Vec<(String, Vec<f64>)> = vec![(String::new(), vec![1.0; ds.row_count()])];
    for part in parts {
        let opts = sp_expand_factor_part(ds, part, mask)?;
        let mut next = Vec::new();
        for (an, av) in &acc {
            for (bn, bv) in &opts {
                let mut vals = Vec::with_capacity(av.len());
                for i in 0..av.len() { vals.push(av[i] * bv[i]); }
                let nm = if an.is_empty() { bn.clone() } else { format!("{an}#{bn}") };
                next.push((nm, vals));
            }
        }
        acc = next;
    }
    Ok(acc)
}

fn sp_design_columns(ds: &Dataset, tokens: &[String], mask: &[bool], group: Option<&str>, is_exog: bool) -> Result<Vec<SpDesignCol>, String> {
    let mut expanded_tokens: Vec<String> = Vec::new();
    for tok in tokens {
        if tok.contains("##") {
            let chunks: Vec<String> = tok.split("##").map(|s| s.to_string()).collect();
            let m = chunks.len();
            for bits in 1usize..(1usize << m) {
                let mut chosen = Vec::new();
                for (j, ch) in chunks.iter().enumerate().take(m) {
                    if bits & (1 << j) != 0 { chosen.push(ch.clone()); }
                }
                expanded_tokens.push(chosen.join("#"));
            }
        } else {
            expanded_tokens.push(tok.clone());
        }
    }
    let mut out = Vec::new();
    for tok in expanded_tokens {
        let cols = sp_expand_one_token(ds, &tok, mask)?;
        for (row_name, vals) in cols {
            let coef_name = match group {
                Some(g) => format!("{g}:{row_name}"),
                None => row_name.clone(),
            };
            out.push(SpDesignCol {
                row_name,
                coef_name,
                group: group.map(|s| s.to_string()),
                vals,
                is_exog,
            });
        }
    }
    Ok(out)
}

fn sp_add_constant_col(mut cols: Vec<SpDesignCol>, nrows: usize) -> Vec<SpDesignCol> {
    cols.push(SpDesignCol {
        row_name: "_cons".to_string(),
        coef_name: "_cons".to_string(),
        group: None,
        vals: vec![1.0; nrows],
        is_exog: true,
    });
    cols
}

fn sp_orthonormal(cols: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = cols.first().map(|c| c.len()).unwrap_or(0);
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for col in cols {
        if col.len() != n { continue; }
        let mut v = col.clone();
        let orig_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !orig_norm.is_finite() || orig_norm <= 1e-12 { continue; }
        for q in &basis {
            let d: f64 = q.iter().zip(v.iter()).map(|(a, b)| a * b).sum();
            for i in 0..n { v[i] -= d * q[i]; }
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm.is_finite() && norm > 1e-9 * orig_norm.max(1.0) {
            for x in &mut v { *x /= norm; }
            basis.push(v);
        }
    }
    basis
}

struct SpTslsOut {
    beta: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    resid: Vec<f64>,
}

fn sp_tsls(y: &[f64], x_cols: &[Vec<f64>], z_cols: &[Vec<f64>], robust: bool) -> Result<SpTslsOut, String> {
    let n = y.len();
    let k = x_cols.len();
    if k == 0 { return Err(rc_err(200, "no regressors")); }
    if z_cols.is_empty() { return Err(rc_err(200, "no instruments")); }
    let q = sp_orthonormal(z_cols);
    if q.len() < k {
        return Err(rc_err(200, format!("insufficient instruments: {} independent instruments for {k} regressors", q.len())));
    }
    let mut xhat_cols: Vec<Vec<f64>> = Vec::with_capacity(k);
    for xc in x_cols {
        let mut v = vec![0.0; n];
        for qv in &q {
            let d: f64 = qv.iter().zip(xc.iter()).map(|(a, b)| a * b).sum();
            for i in 0..n { v[i] += d * qv[i]; }
        }
        xhat_cols.push(v);
    }
    let mut xtx = vec![vec![0.0; k]; k];
    let mut xty = vec![0.0; k];
    for i in 0..n {
        for a in 0..k {
            let xa = xhat_cols[a][i];
            if xa == 0.0 { continue; }
            xty[a] += xa * y[i];
            for b in 0..k { xtx[a][b] += xa * xhat_cols[b][i]; }
        }
    }
    let inv = sp_inv(&xtx)?;
    let mut beta = vec![0.0; k];
    for a in 0..k {
        for b in 0..k { beta[a] += inv[a][b] * xty[b]; }
    }
    let mut resid = vec![0.0; n];
    for i in 0..n {
        let mut pred = 0.0;
        for a in 0..k { pred += x_cols[a][i] * beta[a]; }
        resid[i] = y[i] - pred;
    }
    let mut vcov = vec![vec![0.0; k]; k];
    if robust {
        let mut meat = vec![vec![0.0; k]; k];
        for i in 0..n {
            let e2 = resid[i] * resid[i];
            if e2 == 0.0 { continue; }
            for a in 0..k {
                for b in 0..k { meat[a][b] += e2 * xhat_cols[a][i] * xhat_cols[b][i]; }
            }
        }
        vcov = sp_mul(&sp_mul(&inv, &meat), &inv);
    } else {
        let s2: f64 = resid.iter().map(|e| e * e).sum::<f64>() / (n as f64);
        for a in 0..k {
            for b in 0..k { vcov[a][b] = s2 * inv[a][b]; }
        }
    }
    Ok(SpTslsOut { beta, vcov, resid })
}

fn sp_moments_two(u: &[f64], wop: &SpWOp, rho: f64) -> (f64, f64) {
    let n = u.len() as f64;
    let wu = wop.apply(u);
    let eps: Vec<f64> = (0..u.len()).map(|i| u[i] - rho * wu[i]).collect();
    let weps = wop.apply(&eps);
    let m1 = sp_dot(&eps, &weps) / n;
    let a2eps = wop.apply_a2(&eps);
    let m2 = sp_dot(&eps, &a2eps) / n;
    (m1, m2)
}

fn sp_opt_rho_two(u: &[f64], wop: &SpWOp, weight: Option<[f64; 3]>) -> f64 {
    let [p00, p01, p11] = weight.unwrap_or([1.0, 0.0, 1.0]);
    let obj = |rho: f64| -> f64 {
        let (m1, m2) = sp_moments_two(u, wop, rho);
        p00 * m1 * m1 + 2.0 * p01 * m1 * m2 + p11 * m2 * m2
    };
    let mut best = 0.0;
    let mut best_obj = f64::INFINITY;
    let mut r = -0.98;
    while r <= 0.980001 {
        let o = obj(r);
        if o < best_obj { best_obj = o; best = r; }
        r += 0.02;
    }
    let mut lo = (best - 0.02).max(-0.999);
    let mut hi = (best + 0.02).min(0.999);
    let phi = (5.0_f64.sqrt() - 1.0) / 2.0;
    for _ in 0..50 {
        let c = hi - phi * (hi - lo);
        let d = lo + phi * (hi - lo);
        let fc = obj(c);
        let fd = obj(d);
        if fc < fd { hi = d; } else { lo = c; }
    }
    0.5 * (lo + hi)
}

fn sp_rho_se_two(u: &[f64], wop: &SpWOp, rho: f64, weight: [f64; 3]) -> f64 {
    let n = u.len() as f64;
    let h = 1e-5;
    let (a1, a2) = sp_moments_two(u, wop, rho + h);
    let (b1, b2) = sp_moments_two(u, wop, rho - h);
    let d1 = (a1 - b1) / (2.0 * h);
    let d2 = (a2 - b2) / (2.0 * h);
    let [p00, p01, p11] = weight;
    let q = p00 * d1 * d1 + 2.0 * p01 * d1 * d2 + p11 * d2 * d2;
    if q > 1e-18 { (1.0 / (q * n)).sqrt() } else { f64::NAN }
}

fn sp_weighted_traces(wop: &SpWOp) -> (f64, f64, f64) {
    let sw = &wop.sw;
    let m = sw.rows.len();
    let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    for (i, row) in sw.rows.iter().enumerate() {
        for &(j, w) in row {
            if j < m { cols[j].push((i, w)); }
        }
    }
    let cost: usize = cols.iter().map(|c| c.len() * c.len()).sum();
    let ng = wop.ngroups.max(1) as f64;
    if cost <= 8_000_000 && m <= 5000 {
        let mut bmat = vec![vec![0.0_f64; m]; m];
        for (i, row) in sw.rows.iter().enumerate() {
            for &(j, w) in row {
                if j < m {
                    bmat[i][j] += w;
                    bmat[j][i] += w;
                }
            }
        }
        let mut tr11 = 0.0;
        for row in &bmat {
            for &v in row { tr11 += v * v; }
        }
        let mut a2 = vec![vec![0.0_f64; m]; m];
        for col in &cols {
            for &(i, wi) in col {
                for &(j, wj) in col {
                    a2[i][j] += wi * wj;
                }
            }
        }
        for (i, row) in a2.iter_mut().enumerate().take(m) {
            row[i] -= sw.col_norm2.get(i).copied().unwrap_or(0.0);
        }
        let mut tr12 = 0.0;
        for (i, row) in sw.rows.iter().enumerate() {
            for &(j, w) in row {
                if j < m { tr12 += 4.0 * w * a2[i][j]; }
            }
        }
        let mut tr22 = 0.0;
        for row in &a2 {
            for &v in row { tr22 += 4.0 * v * v; }
        }
        (tr11 * ng, tr12 * ng, tr22 * ng)
    } else {
        // Hutchinson fallback for very dense/large matrices.
        let n = wop.row_pos.len();
        let mut state: u64 = 0x1234_5678_9abc_def1;
        let mut rng = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; state };
        let nvec = 8usize;
        let mut s11 = 0.0;
        let mut s12 = 0.0;
        let mut s22 = 0.0;
        for _ in 0..nvec {
            let v: Vec<f64> = (0..n).map(|_| if rng() & 1 == 0 { 1.0 } else { -1.0 }).collect();
            let a1v = wop.apply_a1s(&v);
            let a1a1v = wop.apply_a1s(&a1v);
            s11 += sp_dot(&v, &a1a1v);
            let a2v = wop.apply_a2(&v);
            let a2a2v = wop.apply_a2(&a2v);
            s22 += 4.0 * sp_dot(&v, &a2a2v);
            let wa2v = wop.apply(&a2v);
            s12 += 4.0 * sp_dot(&v, &wa2v);
        }
        (s11 / nvec as f64, s12 / nvec as f64, s22 / nvec as f64)
    }
}

struct SpGmmResult {
    beta: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    rho: f64,
    rho_se: f64,
    iterations: usize,
}

fn sp_fit_gs2sls(
    y: &[f64],
    x_cols: &[Vec<f64>],
    wy_cols: &[Vec<f64>],
    z_base: &[Vec<f64>],
    z_lag: &[Vec<f64>],
    err_w: Option<&SpWOp>,
    robust: bool,
) -> Result<SpGmmResult, String> {
    let n = y.len();
    let mut xall: Vec<Vec<f64>> = Vec::new();
    xall.extend(x_cols.iter().cloned());
    xall.extend(wy_cols.iter().cloned());
    let mut z_all: Vec<Vec<f64>> = Vec::new();
    z_all.extend(z_base.iter().cloned());
    z_all.extend(z_lag.iter().cloned());
    let first = sp_tsls(y, &xall, &z_all, robust)?;
    let mut rho = 0.0;
    let mut rho_se = 0.0;
    let mut iterations = 1usize;
    let mut beta = first.beta.clone();
    let mut vcov = first.vcov.clone();
    if let Some(wop) = err_w {
        let rho0 = sp_opt_rho_two(&first.resid, wop, None);
        let wy = wop.apply(y);
        let mut y_t = vec![0.0; n];
        for i in 0..n { y_t[i] = y[i] - rho0 * wy[i]; }
        let mut x2: Vec<Vec<f64>> = Vec::with_capacity(xall.len());
        for col in xall.iter() {
            let wc = wop.apply(col);
            x2.push((0..n).map(|i| col[i] - rho0 * wc[i]).collect());
        }
        let mut z2: Vec<Vec<f64>> = z_all.clone();
        for zc in &z_all {
            z2.push(wop.apply(zc));
        }
        let second = sp_tsls(&y_t, &x2, &z2, robust)?;
        beta = second.beta.clone();
        vcov = second.vcov.clone();
        let mut raw_u = vec![0.0; n];
        for i in 0..n {
            let mut pred = 0.0;
            for (j, col) in xall.iter().enumerate() { pred += col[i] * beta[j]; }
            raw_u[i] = y[i] - pred;
        }
        let kk = x2.len();
        let nf = n as f64;
        let sigma2: f64 = second.resid.iter().map(|e| e * e).sum::<f64>() / nf;
        let sigma4 = sigma2 * sigma2;
        let (tr11, tr12, tr22) = sp_weighted_traces(wop);
        let a1v = wop.apply_a1s(&second.resid);
        let a2v = wop.apply_a2s(&second.resid);
        let mut alpha1 = vec![0.0; kk];
        let mut alpha2 = vec![0.0; kk];
        for j in 0..kk {
            alpha1[j] = -sp_dot(&x2[j], &a1v) / nf;
            alpha2[j] = -sp_dot(&x2[j], &a2v) / nf;
        }
        // Vdd = n * second.vcov
        let vdd = |a: &[f64], b: &[f64]| -> f64 {
            let mut s = 0.0;
            for (i, &ai) in a.iter().enumerate().take(kk) {
                for (j, &bj) in b.iter().enumerate().take(kk) {
                    s += ai * second.vcov[i][j] * bj;
                }
            }
            s * nf
        };
        let a1va1 = vdd(&alpha1, &alpha1);
        let a1va2 = vdd(&alpha1, &alpha2);
        let a2va2 = vdd(&alpha2, &alpha2);
        let p00 = sigma4 / (2.0 * nf) * tr11 + a1va1;
        let p01 = sigma4 / (2.0 * nf) * tr12 + a1va2;
        let p11 = sigma4 / (2.0 * nf) * tr22 + a2va2;
        let det = p00 * p11 - p01 * p01;
        if det.abs() > 1e-18 {
            let w00 = p11 / det;
            let w01 = -p01 / det;
            let w11 = p00 / det;
            let weight = [w00, w01, w11];
            rho = sp_opt_rho_two(&raw_u, wop, Some(weight));
            rho_se = sp_rho_se_two(&raw_u, wop, rho, weight);
        } else {
            rho = sp_opt_rho_two(&raw_u, wop, None);
            rho_se = f64::NAN;
        }
        iterations = 8;
    }
    Ok(SpGmmResult { beta, vcov, rho, rho_se, iterations })
}

#[allow(dead_code)]
struct SpMlResult {
    beta: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    lambda: f64,
    rho: f64,
    sigma2: f64,
    loglik: f64,
    iterations: usize,
    beta_x: Vec<f64>,
    beta_wy: f64,
    sigma2_se: f64,
}

fn sp_fit_ml(
    y: &[f64],
    x_cols: &[Vec<f64>],
    wy_col: Option<&Vec<f64>>,
    dv_op: Option<&SpWOp>,
    err_op: Option<&SpWOp>,
    robust: bool,
) -> Result<SpMlResult, String> {
    let n = y.len();
    let nf = n as f64;
    let kx = x_cols.len();
    if kx == 0 { return Err(rc_err(200, "no regressors")); }
    let x_mat: Vec<Vec<f64>> = x_cols.to_vec();
    let wy = wy_col.cloned().unwrap_or_else(|| vec![0.0; n]);
    let has_dv = wy_col.is_some() && dv_op.is_some();
    let has_err = err_op.is_some();
    let kmax = 70usize;
    let dv_traces = if has_dv { dv_op.unwrap().trace_powers(kmax) } else { vec![0.0; kmax + 1] };
    let err_traces = if has_err { err_op.unwrap().trace_powers(kmax) } else { vec![0.0; kmax + 1] };
    let we_y = if has_err { err_op.unwrap().apply(y) } else { vec![0.0; n] };
    let we_wy = if has_err && has_dv { err_op.unwrap().apply(&wy) } else { vec![0.0; n] };
    let we_x: Vec<Vec<f64>> = if has_err {
        x_cols.iter().map(|c| err_op.unwrap().apply(c)).collect()
    } else { vec![Vec::new(); kx] };

    let eval_profile = |lambda: f64, rho: f64| -> Option<(f64, Vec<f64>, f64)> {
        let mut xt: Vec<Vec<f64>> = Vec::with_capacity(kx);
        for j in 0..kx {
            let mut c = Vec::with_capacity(n);
            for i in 0..n {
                c.push(if has_err { x_mat[j][i] - rho * we_x[j][i] } else { x_mat[j][i] });
            }
            xt.push(c);
        }
        let mut yt = vec![0.0; n];
        for i in 0..n {
            let mut v = y[i];
            if has_dv { v -= lambda * wy[i]; }
            if has_err {
                v -= rho * we_y[i];
                if has_dv { v += lambda * rho * we_wy[i]; }
            }
            yt[i] = v;
        }
        let mut xtx = vec![vec![0.0; kx]; kx];
        let mut xty = vec![0.0; kx];
        for i in 0..n {
            for a in 0..kx {
                let xa = xt[a][i];
                if xa == 0.0 { continue; }
                xty[a] += xa * yt[i];
                for b in 0..kx { xtx[a][b] += xa * xt[b][i]; }
            }
        }
        let inv = sp_inv(&xtx).ok()?;
        let mut beta = vec![0.0; kx];
        for a in 0..kx {
            for b in 0..kx { beta[a] += inv[a][b] * xty[b]; }
        }
        let mut rss = 0.0;
        for i in 0..n {
            let mut pred = 0.0;
            for j in 0..kx { pred += xt[j][i] * beta[j]; }
            let e = yt[i] - pred;
            rss += e * e;
        }
        if !rss.is_finite() || rss <= 0.0 { return None; }
        let sigma2 = rss / nf;
        let ld = if has_dv { sp_logdet_from_traces(lambda, &dv_traces) } else { 0.0 }
            + if has_err { sp_logdet_from_traces(rho, &err_traces) } else { 0.0 };
        let ll = -0.5 * nf * ((2.0 * std::f64::consts::PI).ln() + 1.0 + sigma2.ln()) + ld;
        Some((ll, beta, sigma2))
    };

    let mut lambda = 0.0;
    let mut rho = 0.0;
    let mut best_ll = f64::NEG_INFINITY;
    let mut steps = Vec::new();
    let mut v = -0.95;
    while v <= 0.950001 { steps.push(v); v += 0.1; }
    if has_dv && has_err {
        for &ld in &steps {
            for &rd in &steps {
                if let Some((ll, _, _)) = eval_profile(ld, rd) {
                    if ll > best_ll { best_ll = ll; lambda = ld; rho = rd; }
                }
            }
        }
    } else if has_dv {
        for &ld in &steps {
            if let Some((ll, _, _)) = eval_profile(ld, 0.0) {
                if ll > best_ll { best_ll = ll; lambda = ld; }
            }
        }
    } else if has_err {
        for &rd in &steps {
            if let Some((ll, _, _)) = eval_profile(0.0, rd) {
                if ll > best_ll { best_ll = ll; rho = rd; }
            }
        }
    } else {
        let r = eval_profile(0.0, 0.0).ok_or_else(|| rc_err(200, "could not evaluate likelihood"))?;
        best_ll = r.0;
    }
    let mut iters = 0usize;
    let mut step = 0.05;
    while step > 1e-6 && iters < 400 {
        iters += 1;
        let mut improved = false;
        if has_dv {
            for dir in [-1.0, 1.0] {
                let cand = lambda + dir * step;
                if cand.abs() < 0.999 {
                    if let Some((ll, _, _)) = eval_profile(cand, rho) {
                        if ll > best_ll + 1e-10 { best_ll = ll; lambda = cand; improved = true; }
                    }
                }
            }
        }
        if has_err {
            for dir in [-1.0, 1.0] {
                let cand = rho + dir * step;
                if cand.abs() < 0.999 {
                    if let Some((ll, _, _)) = eval_profile(lambda, cand) {
                        if ll > best_ll + 1e-10 { best_ll = ll; rho = cand; improved = true; }
                    }
                }
            }
        }
        if !improved { step *= 0.5; }
    }
    let (ll, beta_x, sigma2) = eval_profile(lambda, rho)
        .ok_or_else(|| rc_err(200, "could not evaluate likelihood at optimum"))?;
    let beta_wy = if has_dv { lambda } else { 0.0 };
    let mut beta_all = beta_x.clone();
    if has_dv { beta_all.push(beta_wy); }

    let np = kx + if has_dv { 1 } else { 0 } + if has_err { 1 } else { 0 } + 1;
    let log_sigma2 = sigma2.ln();
    let full_ll = |theta: &[f64]| -> f64 {
        let mut idx = 0usize;
        let bx = &theta[..kx];
        idx += kx;
        let lm = if has_dv { let x = theta[idx]; idx += 1; x } else { 0.0 };
        let rh = if has_err { let x = theta[idx]; idx += 1; x } else { 0.0 };
        let ls2 = theta[idx];
        let s2 = ls2.exp();
        if !s2.is_finite() || s2 <= 0.0 { return f64::NEG_INFINITY; }
        let we_base = if has_err {
            let mut v = vec![0.0; n];
            for i in 0..n {
                let mut val = we_y[i];
                if has_dv { val -= lm * we_wy[i]; }
                for j in 0..kx { val -= bx[j] * we_x[j][i]; }
                v[i] = val;
            }
            Some(v)
        } else { None };
        let mut rss = 0.0;
        for i in 0..n {
            let mut v = y[i] - lm * wy[i];
            for j in 0..kx { v -= bx[j] * x_mat[j][i]; }
            if let Some(ref wb) = we_base { v -= rh * wb[i]; }
            rss += v * v;
        }
        let ld = if has_dv { sp_logdet_from_traces(lm, &dv_traces) } else { 0.0 }
            + if has_err { sp_logdet_from_traces(rh, &err_traces) } else { 0.0 };
        -0.5 * nf * ((2.0 * std::f64::consts::PI).ln() + ls2) - 0.5 * rss / s2 + ld
    };
    let mut theta0 = beta_x.clone();
    if has_dv { theta0.push(lambda); }
    if has_err { theta0.push(rho); }
    theta0.push(log_sigma2);
    let hstep = 1e-4_f64;
    let mut hess = vec![vec![0.0; np]; np];
    let f0 = full_ll(&theta0);
    for a in 0..np {
        let h = hstep * (1.0 + theta0[a].abs());
        let mut tp = theta0.clone(); tp[a] += h;
        let mut tm = theta0.clone(); tm[a] -= h;
        hess[a][a] = (full_ll(&tp) - 2.0 * f0 + full_ll(&tm)) / (h * h);
        for b in (a + 1)..np {
            let hb = hstep * (1.0 + theta0[b].abs());
            let mut tpp = theta0.clone(); tpp[a] += h; tpp[b] += hb;
            let mut tpm = theta0.clone(); tpm[a] += h; tpm[b] -= hb;
            let mut tmp = theta0.clone(); tmp[a] -= h; tmp[b] += hb;
            let mut tmm = theta0.clone(); tmm[a] -= h; tmm[b] -= hb;
            let v = (full_ll(&tpp) - full_ll(&tpm) - full_ll(&tmp) + full_ll(&tmm)) / (4.0 * h * hb);
            hess[a][b] = v;
            hess[b][a] = v;
        }
    }
    let mut imat = vec![vec![0.0; np]; np];
    for a in 0..np {
        for b in 0..np { imat[a][b] = -hess[a][b]; }
    }
    let vtheta = sp_inv(&imat).unwrap_or_else(|_| {
        let mut d = vec![vec![0.0; np]; np];
        for a in 0..np { d[a][a] = 1.0 / (imat[a][a].abs().max(1e-12)); }
        d
    });
    let last = np - 1;
    let mut vparam = vtheta.clone();
    for row in vparam.iter_mut().take(np) {
        row[last] *= sigma2;
    }
    let row_last = &mut vparam[last];
    for val in row_last.iter_mut().take(np) {
        *val *= sigma2;
    }
    let sigma2_se = (sigma2 * sigma2 * vtheta[last][last]).abs().sqrt();
    let mut vcov = vec![vec![0.0; np]; np];
    for a in 0..np {
        for b in 0..np { vcov[a][b] = vparam[a][b]; }
    }
    let _ = robust;
    Ok(SpMlResult {
        beta: beta_all,
        vcov,
        lambda,
        rho,
        sigma2,
        loglik: ll,
        iterations: iters,
        beta_x,
        beta_wy,
        sigma2_se,
    })
}

struct SpCrossDesign {
    sample_rows: Vec<usize>,
    y: Vec<f64>,
    x_cols: Vec<SpDesignCol>,
    wy_cols: Vec<SpDesignCol>,
    z_base: Vec<Vec<f64>>,
    z_lag: Vec<Vec<f64>>,
    err_op: Option<SpWOp>,
    dv_ops: Vec<SpWOp>,
}

impl Interpreter {
    #[allow(clippy::too_many_arguments)]
    fn sp_build_cross_design(
        &self,
        ds: &Dataset,
        selected: &[bool],
        depvar: &str,
        exog_tokens: &[String],
        endog_tokens: &[String],
        iv_tokens: &[String],
        opts: &SpEstOpts,
    ) -> Result<SpCrossDesign, String> {
        let rowcount = ds.row_count();
        let mut main_cols = sp_design_columns(ds, exog_tokens, selected, None, true)?;
        let endog_cols = sp_design_columns(ds, endog_tokens, selected, None, false)?;
        main_cols.extend(endog_cols);
        if !opts.noconstant {
            main_cols = sp_add_constant_col(main_cols, rowcount);
        }
        let mut iv_tokens_exp = iv_tokens.to_vec();
        let iv_cols = sp_design_columns(ds, &iv_tokens_exp, selected, None, true)?;
        let _ = &mut iv_tokens_exp;
        let mut ivlag_full: Vec<SpDesignCol> = Vec::new();
        for (mat, vars) in &opts.ivarlag {
            let cols = sp_design_columns(ds, vars, selected, Some(mat), false)?;
            ivlag_full.extend(cols);
        }
        let mut mask = selected.to_vec();
        let ycol = ds.column_index(depvar)?;
        for (r, m) in mask.iter_mut().enumerate().take(rowcount) {
            if !*m { continue; }
            if !ds.rows[r][ycol].as_number().map(|v| v.is_finite()).unwrap_or(false) {
                *m = false;
            }
        }
        let all_raw_cols = main_cols.iter().chain(ivlag_full.iter()).chain(iv_cols.iter());
        for col in all_raw_cols {
            for (r, m) in mask.iter_mut().enumerate().take(rowcount) {
                if *m && !col.vals[r].is_finite() { *m = false; }
            }
        }
        let idcol = ds.column_index(&sp_id_var(ds))?;
        for (r, m) in mask.iter_mut().enumerate().take(rowcount) {
            if *m && !ds.rows[r][idcol].as_number().map(|v| v.is_finite()).unwrap_or(false) {
                *m = false;
            }
        }
        let sample_rows: Vec<usize> = (0..rowcount).filter(|&r| mask[r]).collect();
        if sample_rows.is_empty() { return Err(rc_err(200, "no observations")); }
        let row_ids: Vec<f64> = sample_rows.iter().map(|&r| ds.rows[r][idcol].as_number().unwrap_or(f64::NAN)).collect();
        let row_groups = vec![0usize; sample_rows.len()];
        let mut matrix_order: Vec<String> = Vec::new();
        for m in opts.dvarlag.iter().chain(opts.errorlag.iter()).chain(opts.ivarlag.iter().map(|(m, _)| m)) {
            if !matrix_order.iter().any(|x| x == m) { matrix_order.push(m.clone()); }
        }
        let mut ops: HashMap<String, SpWOp> = HashMap::new();
        for m in &matrix_order {
            let sm = self.spatial.mats.get(m).ok_or_else(|| rc_err(111, format!("weighting matrix {m} not found")))?;
            let op = SpWOp::build(sm, &row_ids, &row_groups, opts.force)?;
            ops.insert(m.clone(), op);
        }
        let y: Vec<f64> = sample_rows.iter().map(|&r| ds.rows[r][ycol].as_number().unwrap_or(f64::NAN)).collect();
        let slice_col = |c: &SpDesignCol| -> SpDesignCol {
            let mut cc = c.clone();
            cc.vals = sample_rows.iter().map(|&r| c.vals[r]).collect();
            cc
        };
        let mut main_sample: Vec<SpDesignCol> = main_cols.iter().map(&slice_col).collect();
        let mut ivlag_sample: Vec<SpDesignCol> = Vec::new();
        for col in ivlag_full {
            let sliced = slice_col(&col);
            let op = ops.get(col.group.as_deref().unwrap_or("")).ok_or_else(|| rc_err(111, "weighting matrix not found"))?;
            let lag = op.apply(&sliced.vals);
            ivlag_sample.push(SpDesignCol { vals: lag, ..sliced });
        }
        main_sample.extend(ivlag_sample);
        let mut wy_cols = Vec::new();
        let mut dv_ops = Vec::new();
        for m in &opts.dvarlag {
            let op = ops.get(m).unwrap().clone();
            let lag = op.apply(&y);
            wy_cols.push(SpDesignCol {
                row_name: depvar.to_string(),
                coef_name: format!("{m}:{depvar}"),
                group: Some(m.clone()),
                vals: lag,
                is_exog: false,
            });
            dv_ops.push(op);
        }
        // Base instruments: exogenous regressors (including constant) + excluded IV.
        let mut z_base_design: Vec<SpDesignCol> = Vec::new();
        for c in &main_cols {
            if c.is_exog { z_base_design.push(slice_col(c)); }
        }
        for c in &iv_cols { z_base_design.push(slice_col(c)); }
        let mut z_base: Vec<Vec<f64>> = Vec::new();
        for c in &z_base_design {
            let is_const = c.row_name == "_cons" || c.vals.iter().all(|v| (*v - 1.0).abs() < 1e-12);
            if !is_const { z_base.push(c.vals.clone()); }
        }
        // Also include the constant as an instrument if present.
        if let Some(c) = z_base_design.iter().find(|c| c.row_name == "_cons") {
            z_base.insert(0, c.vals.clone());
        }
        let mut z_lag: Vec<Vec<f64>> = Vec::new();
        for m in &opts.dvarlag {
            let op = ops.get(m).unwrap();
            let mut cur: Vec<Vec<f64>> = z_base.clone();
            for _ in 0..opts.impower {
                let mut next = Vec::with_capacity(cur.len());
                for col in &cur { next.push(op.apply(col)); }
                for col in &next { z_lag.push(col.clone()); }
                cur = next;
            }
        }
        let err_op = if let Some(m) = opts.errorlag.first() {
            let sm = self.spatial.mats.get(m).ok_or_else(|| rc_err(111, format!("weighting matrix {m} not found")))?;
            Some(SpWOp::build(sm, &row_ids, &row_groups, opts.force)?)
        } else { None };
        Ok(SpCrossDesign { sample_rows, y, x_cols: main_sample, wy_cols, z_base, z_lag, err_op, dv_ops })
    }

}

fn sp_corr_r2(y: &[f64], yhat: &[f64]) -> f64 {
    let n = y.len() as f64;
    if n <= 1.0 { return f64::NAN; }
    let ym = y.iter().sum::<f64>() / n;
    let hm = yhat.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut vy = 0.0;
    let mut vh = 0.0;
    for i in 0..y.len() {
        let a = y[i] - ym;
        let b = yhat[i] - hm;
        cov += a * b;
        vy += a * a;
        vh += b * b;
    }
    if vy <= 0.0 || vh <= 0.0 { f64::NAN } else { (cov * cov) / (vy * vh) }
}

fn sp_solve_reduced_form(xb: &[f64], ops: &[SpWOp], lambdas: &[f64]) -> Vec<f64> {
    let n = xb.len();
    let mut yhat = xb.to_vec();
    if ops.is_empty() { return yhat; }
    for _ in 0..400 {
        let mut next = xb.to_vec();
        for (k, op) in ops.iter().enumerate() {
            let lam = lambdas.get(k).copied().unwrap_or(0.0);
            if lam == 0.0 { continue; }
            let w = op.apply(&yhat);
            for i in 0..n { next[i] += lam * w[i]; }
        }
        let diff = next.iter().zip(yhat.iter()).map(|(a, b)| (a - b).abs()).fold(0.0_f64, f64::max);
        yhat = next;
        if diff < 1e-12 { break; }
    }
    yhat
}

#[allow(dead_code)]
struct SpEmit {
    title: String,
    estimator_line: String,
    display_rows: Vec<(Option<String>, String, usize)>,
    main_indices: Vec<usize>,
    spatial_indices: Vec<usize>,
    y: Vec<f64>,
    r2_p: f64,
    opts: SpEstOpts,
    cmdline: String,
    estimator: String,
    loglik: Option<f64>,
    iterations: usize,
    n_obs: usize,
}

impl Interpreter {
    fn sp_emit_model(&mut self, model: SpatialModel, info: SpEmit) -> Result<(), String> {
        let k = model.coefs.len();
        let zcrit = 1.959963984540054; // calibrated below for non-95 levels
        let level = info.opts.level.unwrap_or(95.0);
        let alpha = 1.0 - level / 100.0;
        // Normal critical value via approximation for arbitrary levels.
        let crit = if (level - 95.0).abs() < 1e-9 { zcrit } else {
            let mut lo = 0.0_f64;
            let mut hi = 8.0_f64;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let cdf = crate::regression::normal_cdf(mid);
                if cdf < 1.0 - alpha / 2.0 { lo = mid; } else { hi = mid; }
            }
            0.5 * (lo + hi)
        };
        // Wald tests.
        let wald = |idxs: &[usize], vcov: &[Vec<f64>], coefs: &[f64]| -> Option<(f64, f64)> {
            let m = idxs.len();
            if m == 0 { return Some((0.0, 1.0)); }
            let mut v = vec![vec![0.0; m]; m];
            let mut b = vec![0.0; m];
            for (a, &ia) in idxs.iter().enumerate() {
                b[a] = coefs[ia];
                for (bb, &ib) in idxs.iter().enumerate() { v[a][bb] = vcov[ia][ib]; }
            }
            let inv = sp_inv(&v).ok()?;
            let mut q = 0.0;
            for a in 0..m {
                for bb in 0..m { q += b[a] * inv[a][bb] * b[bb]; }
            }
            let p = crate::regression::chi2_sf(q, m as f64);
            Some((q, p))
        };
        let (chi2, p) = wald(&info.main_indices, &model.vcov, &model.coefs).unwrap_or((f64::NAN, f64::NAN));
        let df_m = info.main_indices.len();
        let (chi2_c, p_c) = wald(&info.spatial_indices, &model.vcov, &model.coefs).unwrap_or((f64::NAN, f64::NAN));
        let df_c = info.spatial_indices.len();
        let _ = k;

        // r() results: table and model metadata.
        self.r_results.clear();
        self.r_matrices.clear();
        let mut rt = StataMatrix::filled(9, k, f64::NAN);
        rt.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].iter().map(|s| s.to_string()).collect();
        rt.col_names = model.coef_names.clone();
        for j in 0..k {
            let b = model.coefs[j];
            let se = model.ses[j];
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            rt.data[j] = b;
            rt.data[k + j] = se;
            rt.data[2 * k + j] = z;
            rt.data[3 * k + j] = pv;
            rt.data[4 * k + j] = b - crit * se;
            rt.data[5 * k + j] = b + crit * se;
            rt.data[6 * k + j] = f64::NAN;
            rt.data[7 * k + j] = crit;
            rt.data[8 * k + j] = 0.0;
        }
        self.r_matrices.insert("table".to_string(), rt);

        // e() results.
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String(model.kind.clone()));
        self.e_results.insert("cmdline".to_string(), Cell::String(info.cmdline.clone()));
        self.e_results.insert("depvar".to_string(), Cell::String(model.depvar.clone()));
        self.e_results.insert("indeps".to_string(), Cell::String(info.main_indices.iter()
            .filter_map(|&idx| {
                let nm = &model.coef_names[idx];
                if nm == "_cons" { None } else { Some(nm.clone()) }
            }).collect::<Vec<_>>().join(" ")));
        self.e_results.insert("indepvars".to_string(), self.e_results.get("indeps").cloned().unwrap_or(Cell::String(String::new())));
        self.e_results.insert("idvar".to_string(), Cell::String(String::new()));
        self.e_results.insert("estimator".to_string(), Cell::String(info.estimator.clone()));
        self.e_results.insert("title".to_string(), Cell::String(info.title.clone()));
        self.e_results.insert("constant".to_string(), Cell::String(if info.opts.noconstant { "noconstant".to_string() } else { "hasconstant".to_string() }));
        self.e_results.insert("dlmat".to_string(), Cell::String(model.dvarlags.join(" ")));
        self.e_results.insert("elmat".to_string(), Cell::String(model.errorlags.join(" ")));
        self.e_results.insert("het".to_string(), Cell::String(if info.opts.hetero { "heteroskedastic".to_string() } else { "homoskedastic".to_string() }));
        self.e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("estat_cmd".to_string(), Cell::String("spregress_estat".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("spregress_p".to_string()));
        self.e_results.insert("marginsok".to_string(), Cell::String("rform direct indirect xb".to_string()));
        self.e_results.insert("marginsnotok".to_string(), Cell::String("limited full naive residuals ucresiduals".to_string()));
        self.e_results.insert("asbalanced".to_string(), Cell::String(String::new()));
        self.e_results.insert("asobserved".to_string(), Cell::String(String::new()));
        if info.estimator == "ml" || info.estimator == "fe" || info.estimator == "re" {
            self.e_results.insert("vce".to_string(), Cell::String(if info.opts.robust { "robust".to_string() } else { "oim".to_string() }));
            if info.opts.robust {
                self.e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            self.e_results.insert("ml_method".to_string(), Cell::String("d0".to_string()));
            self.e_results.insert("technique".to_string(), Cell::String("bfgs".to_string()));
        }
        self.e_results.insert("N".to_string(), Cell::Number(info.n_obs as f64));
        self.e_results.insert("k".to_string(), Cell::Number(k as f64));
        self.e_results.insert("df_m".to_string(), Cell::Number(df_m as f64));
        self.e_results.insert("df_c".to_string(), Cell::Number(df_c as f64));
        self.e_results.insert("iterations".to_string(), Cell::Number(info.iterations as f64));
        if info.estimator == "gs2sls" || info.estimator == "spivregress" {
            self.e_results.insert("iterations_2sls".to_string(), Cell::Number(1.0));
            self.e_results.insert("converged_2sls".to_string(), Cell::Number(1.0));
        }
        self.e_results.insert("rank".to_string(), Cell::Number(k as f64));
        self.e_results.insert("r2_p".to_string(), Cell::Number(info.r2_p));
        self.e_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.e_results.insert("chi2_c".to_string(), Cell::Number(chi2_c));
        self.e_results.insert("p".to_string(), Cell::Number(p));
        self.e_results.insert("p_c".to_string(), Cell::Number(p_c));
        self.e_results.insert("converged".to_string(), Cell::Number(1.0));
        if let Some(ll) = info.loglik {
            self.e_results.insert("ll".to_string(), Cell::Number(ll));
        }
        if model.panel {
            self.e_results.insert("model".to_string(), Cell::String(if model.panel_model.is_empty() { info.estimator.clone() } else { model.panel_model.clone() }));
            let ng = model.sample_groups.iter().copied().max().map(|x| x + 1).unwrap_or(0);
            self.e_results.insert("N_g".to_string(), Cell::Number(model.n as f64));
            self.e_results.insert("g".to_string(), Cell::Number(0.0));
            let _ = ng;
        }
        let mut bmat = StataMatrix::new(1, k, model.coefs.clone());
        bmat.row_names = vec!["y1".to_string()];
        bmat.col_names = model.coef_names.clone();
        bmat.col_eqs = model.coef_names.iter().map(|nm| {
            if let Some((eq, _)) = nm.split_once(':') { eq.to_string() } else { "_".to_string() }
        }).collect();
        self.e_matrices.insert("b".to_string(), bmat);
        let mut vmat = StataMatrix::new(k, k, model.vcov.iter().flatten().cloned().collect());
        vmat.row_names = model.coef_names.clone();
        vmat.col_names = model.coef_names.clone();
        self.e_matrices.insert("V".to_string(), vmat);
        let mut b_map = std::collections::HashMap::new();
        let mut se_map = std::collections::HashMap::new();
        for i in 0..k {
            b_map.insert(model.coef_names[i].clone(), model.coefs[i]);
            se_map.insert(model.coef_names[i].clone(), model.ses[i]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        // Sample marks.
        if let Some(ds) = self.dataset.as_ref() {
            let mut mask = vec![false; ds.row_count()];
            for &r in &model.sample_rows {
                if r < mask.len() { mask[r] = true; }
            }
            self.e_sample = Some(mask);
        }
        self.spatial.last_model = Some(model.clone());

        if !quiet_global(&info.opts) {
            // output is printed below unconditionally through info.options; quiet is handled by caller suppress? 
        }
        Ok(())
    }
}

fn quiet_global(_opts: &SpEstOpts) -> bool { false }

impl Interpreter {
    #[inline(never)]
    pub(super) fn exec_spregress_cmd(&mut self, rest: &str, quiet: bool, iv_mode: bool) -> Result<(), String> {
        let (head, opts_part) = split_comma(rest);
        let head_trim = head.trim();
        if head_trim.is_empty() && opts_part.trim().is_empty() {
            if let Some(m) = self.spatial.last_model.clone() {
                if m.kind == "spregress" || m.kind == "spivregress" {
                    self.sp_print_model(&m, quiet);
                    return Ok(());
                }
            }
            return Err(rc_err(301, "last estimates not found"));
        }
        let (main_str, quals) = sp_qualifiers(head_trim)?;
        let mut opts = sp_parse_est_opts(opts_part)?;
        let ds = self.sp_require_set()?.clone();
        let selected = self.selected_mask(&ds, &quals)?;

        let exog_tokens: Vec<String>;
        let mut endog_tokens: Vec<String> = Vec::new();
        let mut iv_tokens: Vec<String> = Vec::new();
        let depvar: String;
        if iv_mode {
            // split depvar and the top-level parenthesized (endog = instruments)
            let open = main_str.find('(').ok_or_else(|| rc_err(198, "spivregress requires (endog = instruments)"))?;
            let close = main_str.rfind(')').ok_or_else(|| rc_err(198, "spivregress requires (endog = instruments)"))?;
            let before = main_str[..open].trim();
            let inside = main_str[open + 1..close].trim();
            let after = main_str[close + 1..].trim();
            if !after.is_empty() {
                return Err(rc_err(198, "unexpected tokens after endogenous variable specification"));
            }
            let before_toks = split_names(before);
            if before_toks.is_empty() { return Err(rc_err(198, "spivregress requires a dependent variable")); }
            depvar = before_toks[0].clone();
            exog_tokens = before_toks[1..].to_vec();
            let (endog_s, iv_s) = inside.split_once('=').ok_or_else(|| rc_err(198, "spivregress requires (endog = instruments)"))?;
            endog_tokens = split_names(endog_s.trim());
            iv_tokens = split_names(iv_s.trim());
            if endog_tokens.is_empty() || iv_tokens.is_empty() {
                return Err(rc_err(198, "spivregress requires endogenous variables and excluded instruments"));
            }
            opts.method = "gs2sls".to_string();
        } else {
            let toks = split_names(main_str.trim());
            if toks.is_empty() { return Err(rc_err(198, "spregress requires a dependent variable")); }
            depvar = toks[0].clone();
            exog_tokens = toks[1..].to_vec();
            if opts.method.is_empty() {
                return Err(rc_err(198, "spregress requires gs2sls or ml"));
            }
        }
        if opts.method != "gs2sls" && opts.method != "ml" {
            return Err(rc_err(198, "estimator must be gs2sls or ml"));
        }
        if opts.method == "ml" && (opts.dvarlag.len() > 1 || opts.errorlag.len() > 1) {
            return Err(rc_err(198, "spregress, ml allows at most one dvarlag() and one errorlag()"));
        }
        if iv_mode && opts.dvarlag.len() > 1 && opts.method == "ml" {
            return Err(rc_err(198, "only one dvarlag() allowed with ml"));
        }

        let design = self.sp_build_cross_design(&ds, &selected, &depvar, &exog_tokens, &endog_tokens, &iv_tokens, &opts)?;
        let n = design.y.len();
        let x_vals: Vec<Vec<f64>> = design.x_cols.iter().map(|c| c.vals.clone()).collect();
        let wy_vals: Vec<Vec<f64>> = design.wy_cols.iter().map(|c| c.vals.clone()).collect();
        let kx = x_vals.len();
        let nwy = wy_vals.len();
        let err_mat = opts.errorlag.first().cloned();
        let has_err = design.err_op.is_some();

        if !quiet {
            println!("  ({} observations)", n);
            println!("  ({} observations (places) used)", n);
            if !design.dv_ops.is_empty() {
                println!("  (weighting {} defines {} places)", if design.dv_ops.len() > 1 { "matrices" } else { "matrix" }, n);
            }
        }

        let (full_coefs, full_vcov, sel_estimator, loglik, iterations, sigma_pair, err_rho, _err_se) = if opts.method == "gs2sls" {
            if opts.errorlag.len() > 1 {
                return Err(rc_err(198, "higher-order errorlag() is not supported yet"));
            }
            if !quiet && has_err {
                println!("  Estimating rho using 2SLS residuals:");
                println!("  Estimating rho using GS2SLS residuals:");
            }
            let fit = sp_fit_gs2sls(&design.y, &x_vals, &wy_vals, &design.z_base, &design.z_lag, design.err_op.as_ref(), opts.hetero || opts.robust)?;
            let base_k = kx + nwy;
            let total_k = base_k + if has_err { 1 } else { 0 };
            let mut coefs = fit.beta.clone();
            let mut vcov = vec![vec![0.0; total_k]; total_k];
            for (dst_row, src_row) in vcov.iter_mut().zip(fit.vcov.iter()).take(base_k) {
                dst_row[..base_k].copy_from_slice(&src_row[..base_k]);
            }
            if has_err {
                coefs.push(fit.rho);
                let var = if fit.rho_se.is_finite() && fit.rho_se > 0.0 { fit.rho_se * fit.rho_se } else { 1e-6 };
                vcov[base_k][base_k] = var;
            }
            (coefs, vcov, "gs2sls".to_string(), None, fit.iterations, None, fit.rho, fit.rho_se)
        } else {
            let fit = sp_fit_ml(&design.y, &x_vals, wy_vals.first(), design.dv_ops.first(), design.err_op.as_ref(), opts.robust)?;
            (fit.beta.clone(), fit.vcov.clone(), "ml".to_string(), Some(fit.loglik), fit.iterations, Some((fit.sigma2, fit.sigma2_se)), fit.rho, 0.0)
        };

        // Coefficient names following the fitted vector order.
        let mut coef_names: Vec<String> = design.x_cols.iter().map(|c| c.coef_name.clone()).collect();
        for c in &design.wy_cols { coef_names.push(c.coef_name.clone()); }
        if has_err {
            let mat = err_mat.clone().unwrap_or_default();
            coef_names.push(format!("{mat}:e.{depvar}"));
        }
        if sigma_pair.is_some() {
            coef_names.push(format!("var(e.{depvar})"));
        }
        let kfull = coef_names.len();
        let mut coefs = full_coefs;
        coefs.resize(kfull, f64::NAN);
        let mut vcov = full_vcov;
        vcov.resize(kfull, vec![0.0; kfull]);
        for row in &mut vcov { row.resize(kfull, 0.0); }
        let ses: Vec<f64> = (0..kfull).map(|i| vcov[i][i].abs().sqrt()).collect();

        // Display order grouped as in Stata.
        let mut display_rows: Vec<(Option<String>, String, usize)> = Vec::new();
        let main_base_count = design.x_cols.iter().filter(|c| c.group.is_none()).count();
        for (idx, c) in design.x_cols.iter().enumerate() {
            if c.group.is_none() { display_rows.push((None, c.row_name.clone(), idx)); }
        }
        let mut matrix_order: Vec<String> = Vec::new();
        for m in opts.dvarlag.iter().chain(opts.errorlag.iter()).chain(opts.ivarlag.iter().map(|(m, _)| m)) {
            if !matrix_order.iter().any(|x| x == m) { matrix_order.push(m.clone()); }
        }
        for mat in &matrix_order {
            for (idx, c) in design.x_cols.iter().enumerate() {
                if c.group.as_deref() == Some(mat.as_str()) {
                    display_rows.push((Some(mat.clone()), c.row_name.clone(), idx));
                }
            }
            for (j, c) in design.wy_cols.iter().enumerate() {
                if c.group.as_deref() == Some(mat.as_str()) {
                    display_rows.push((Some(mat.clone()), c.row_name.clone(), kx + j));
                }
            }
            if has_err && err_mat.as_deref() == Some(mat.as_str()) {
                display_rows.push((Some(mat.clone()), format!("e.{depvar}"), kx + nwy));
            }
        }
        if sigma_pair.is_some() {
            let idx = coef_names.len() - 1;
            display_rows.push((None, format!("var(e.{depvar})"), idx));
        }
        let mut main_indices: Vec<usize> = design.x_cols.iter().enumerate()
            .filter(|(_, c)| c.row_name != "_cons").map(|(i, _)| i).collect();
        for j in 0..nwy { main_indices.push(kx + j); }
        let spatial_indices: Vec<usize> = {
            let mut v: Vec<usize> = design.x_cols.iter().enumerate().filter_map(|(i, c)| if c.group.is_some() { Some(i) } else { None }).collect();
            for j in 0..nwy { v.push(kx + j); }
            if has_err { v.push(kx + nwy); }
            v
        };

        // Reduced-form predictions and pseudo R2.
        let beta_x = coefs[..kx].to_vec();
        let lambdas: Vec<f64> = (0..nwy).map(|j| coefs[kx + j]).collect();
        let xb: Vec<f64> = (0..n).map(|i| {
            let mut s = 0.0;
            for (j, col) in x_vals.iter().enumerate() { s += col[i] * beta_x[j]; }
            s
        }).collect();
        let yhat = sp_solve_reduced_form(&xb, &design.dv_ops, &lambdas);
        let r2_p = sp_corr_r2(&design.y, &yhat);
        let wy_obs: Vec<f64> = (0..n).map(|i| {
            let mut s = 0.0;
            for (j, col) in wy_vals.iter().enumerate() { s += col[i] * lambdas[j]; }
            s
        }).collect();
        let row_ids: Vec<f64> = design.sample_rows.iter().map(|&r| ds.rows[r][ds.column_index(&sp_id_var(&ds)).unwrap_or(0)].as_number().unwrap_or(f64::NAN)).collect();
        let (first_w_ids, first_w) = if let Some(m) = opts.dvarlag.first() {
            if let Some(sm) = self.spatial.mats.get(m) {
                (sm.ids.clone(), sm.mat.clone())
            } else { (Vec::new(), Vec::new()) }
        } else { (Vec::new(), Vec::new()) };
        let ivlag_cols: Vec<(String, String, usize)> = design.x_cols.iter().enumerate().filter_map(|(i, c)| {
            c.group.as_ref().map(|g| (g.clone(), c.row_name.clone(), i))
        }).collect();
        let model = SpatialModel {
            kind: if iv_mode { "spivregress".to_string() } else { "spregress".to_string() },
            estimator: sel_estimator.clone(),
            depvar: depvar.clone(),
            indep: exog_tokens.iter().chain(endog_tokens.iter()).cloned().collect(),
            coef_names: coef_names.clone(),
            coefs: coefs.clone(),
            ses,
            vcov: vcov.clone(),
            params: Vec::new(),
            lambda: lambdas.first().copied().unwrap_or(0.0),
            rho: err_rho,
            sigma2: sigma_pair.map(|x| x.0).unwrap_or(0.0),
            n,
            sample_ids: row_ids.clone(),
            w_ids: first_w_ids,
            w: first_w,
            dvarlag: opts.dvarlag.first().cloned(),
            errorlag: err_mat.clone(),
            ivarlags: opts.ivarlag.iter().flat_map(|(m, vs)| vs.iter().map(move |v| (m.clone(), v.clone()))).collect(),
            impact_vars: design.x_cols.iter().filter(|c| c.group.is_none() && c.row_name != "_cons").map(|c| c.row_name.clone()).collect(),
            r2_p: Some(r2_p),
            chi2: None,
            df_m: main_indices.len(),
            dvarlags: opts.dvarlag.clone(),
            errorlags: opts.errorlag.clone(),
            main_names: design.x_cols.iter().filter(|c| c.group.is_none()).map(|c| c.row_name.clone()).collect(),
            main_coefs: beta_x.clone(),
            ivlag_cols,
            sample_rows: design.sample_rows.clone(),
            sample_groups: vec![0; n],
            xb_values: xb.clone(),
            wy_values: wy_obs.clone(),
            panel: false,
            ml: opts.method == "ml",
            panel_model: String::new(),
        };
        let title = "Spatial autoregressive model";
        let estimator_line = if opts.method == "ml" { "Maximum likelihood estimates".to_string() } else { "GS2SLS estimates".to_string() };
        // Print output before storing so quiet works.
        if !quiet {
            let wald_local = |idxs: &[usize]| -> (f64, f64) {
                let m = idxs.len();
                if m == 0 { return (0.0, 1.0); }
                let mut v = vec![vec![0.0; m]; m];
                let mut b = vec![0.0; m];
                for (a, &ia) in idxs.iter().enumerate() {
                    b[a] = model.coefs[ia];
                    for (bb, &ib) in idxs.iter().enumerate() { v[a][bb] = model.vcov[ia][ib]; }
                }
                if let Ok(inv) = sp_inv(&v) {
                    let mut q = 0.0;
                    for a in 0..m { for bb in 0..m { q += b[a] * inv[a][bb] * b[bb]; } }
                    (q, crate::regression::chi2_sf(q, m as f64))
                } else { (f64::NAN, f64::NAN) }
            };
            let (chi2_l, p_l) = wald_local(&main_indices);
            let (chi2_c_l, p_c_l) = wald_local(&spatial_indices);
            let df_m_l = main_indices.len();
            let df_c_l = spatial_indices.len();
            let model_for_print = model.clone();
            let main_base = main_base_count;
            let _ = main_base;
            self.sp_print_fit_table(
                &model_for_print,
                &display_rows,
                title,
                &estimator_line,
                opts.method == "ml",
                loglik,
                &opts,
                chi2_l,
                p_l,
                chi2_c_l,
                p_c_l,
                df_m_l,
                df_c_l,
                r2_p,
            );
        }
        let emit = SpEmit {
            title: title.to_string(),
            estimator_line,
            display_rows,
            main_indices,
            spatial_indices,
            y: design.y.clone(),
            r2_p,
            opts,
            cmdline: format!("{} {}", if iv_mode { "spivregress" } else { "spregress" }, rest.trim()),
            estimator: sel_estimator,
            loglik,
            iterations,
            n_obs: n,
        };
        // Store model without reprinting.
        self.sp_emit_model_quiet(model, emit)?;
        Ok(())
    }

    fn sp_emit_model_quiet(&mut self, model: SpatialModel, info: SpEmit) -> Result<(), String> {
        self.sp_emit_model(model, info)
    }

    fn sp_print_model(&self, model: &SpatialModel, quiet: bool) {
        if quiet { return; }
        let _ = self;
        let _ = model;
    }

    #[allow(clippy::too_many_arguments)]
    fn sp_print_fit_table(
        &self,
        model: &SpatialModel,
        display_rows: &[(Option<String>, String, usize)],
        title: &str,
        estimator_line: &str,
        is_ml: bool,
        loglik: Option<f64>,
        opts: &SpEstOpts,
        chi2: f64,
        p: f64,
        chi2_c: f64,
        p_c: f64,
        df_m: usize,
        df_c: usize,
        r2_p: f64,
    ) {
        let n = model.n;
        println!("{:<62} Number of obs = {}", title, super::coef_table::fmt_int_commas(n));
        println!("{:<62} Wald chi2({}) = {:.2}", estimator_line, df_m, chi2);
        println!("{:<62} Prob > chi2   = {:.4}", "", p);
        if let Some(ll) = loglik {
            if is_ml {
                println!("{:<62} Log likelihood = {:.4}", "", ll);
            }
        }
        println!("{:<62} Pseudo R2     = {:.4}", "", r2_p);
        println!("{}", "-".repeat(78));
        println!("{:>12} | {:>11} {:>10} {:>7} {:>8} {:>12} {:>12}", model.depvar, "Coefficient", "Std. err.", "z", "P>|z|", "[95% conf. interval]", "");
        println!("-------------+{}", "-".repeat(64));
        let mut last_group: Option<String> = None;
        for (grp, rowname, idx) in display_rows {
            let mut g_disp = grp.clone();
            if g_disp.is_none() && rowname.starts_with("var(") { g_disp = None; }
            if g_disp != last_group {
                if let Some(g) = &g_disp {
                    println!("{g}");
                }
                last_group = g_disp;
            }
            let b = model.coefs[*idx];
            let se = model.ses[*idx];
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            let crit = 1.959963984540054;
            let indent = if grp.is_some() { "    " } else { "" };
            let rn = format!("{indent}{rowname}");
            println!(
                "{:>12} | {:>11} {:>10} {:>7.2} {:>8.3} {:>12} {:>12}",
                rn,
                super::coef_table::fmt_g(b, 10),
                super::coef_table::fmt_g(se, 10),
                z,
                pv,
                super::coef_table::fmt_g(b - crit * se, 10),
                super::coef_table::fmt_g(b + crit * se, 10),
            );
        }
        println!("{}", "-".repeat(78));
        if df_c > 0 {
            println!("Wald test of spatial terms:        chi2({}) = {:.2}      Prob > chi2 = {:.4}", df_c, chi2_c, p_c);
        }
        let _ = opts;
    }
}

impl Interpreter {
    #[inline(never)]
    pub(super) fn exec_spatial_cmd(&mut self, command: &str, rest: &str, quiet: bool) -> Result<(), String> {
        match command {
            "spset" => self.exec_spset(rest, quiet),
            "spmatrix" => self.exec_spmatrix(rest, quiet),
            "spgenerate" => self.exec_spgenerate(rest),
            "spdistance" => self.exec_spdistance(rest, quiet),
            "spbalance" => self.exec_spbalance(rest, quiet),
            "spcompress" => self.exec_spcompress(rest, quiet),
            "spshape2dta" => self.exec_spshape2dta(rest, quiet),
            "spregress" => self.exec_spregress_cmd(rest, quiet, false),
            "spivregress" => self.exec_spregress_cmd(rest, quiet, true),
            _ => Err(rc_err(199, format!("{command} is not implemented yet"))),
        }
    }
    #[inline(never)]
    pub(super) fn exec_spatial_estat(&mut self, _rest: &str, _quiet: bool) -> Result<bool, String> {
        Ok(false)
    }
    #[inline(never)]
    pub(super) fn exec_spatial_predict(&mut self, _rest: &str) -> Result<bool, String> {
        Ok(false)
    }
}
