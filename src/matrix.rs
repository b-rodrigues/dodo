//! Stata `[P] matrix` engine (named matrices with row/column stripes, slicing, and algebra).

use std::collections::HashMap;

use dta::stata::missing_value::MissingValue;

use crate::dataset::Cell;
use crate::mata::{ext_missing, is_miss, MISSING};
use crate::regression::FittedRegression;

/// Returns true if a `StataMatrix` entry represents Stata `.` or `.a`..`.z`
/// (accepting both legacy `f64::NAN` and Stata's IEEE-754 missing bit patterns).
#[inline]
pub fn is_mat_missing(x: f64) -> bool {
    is_miss(x)
}

/// Convert a Stata `Cell` into a `StataMatrix` f64 preserving `.` and `.a`..`.z`.
#[inline]
pub fn cell_to_mat_f64(cell: &Cell) -> f64 {
    match cell {
        Cell::Number(x) => *x,
        Cell::Missing => MISSING,
        Cell::ExtendedMissing(mv) => ext_missing(mv.code()),
        Cell::String(_) => MISSING,
    }
}

/// Convert a `StataMatrix` f64 back into a Stata `Cell`, decoding `.` and `.a`..`.z`.
#[inline]
pub fn mat_f64_to_cell(x: f64) -> Cell {
    if !is_mat_missing(x) {
        return Cell::Number(x);
    }
    if !x.is_nan() && x >= MISSING {
        let code = ((x.to_bits().wrapping_sub(0x7fe0_0000_0000_0000)) >> 40) as u8;
        if (1..=26).contains(&code) {
            if let Ok(mv) = MissingValue::try_from(0x65u8 + code) {
                return Cell::from_missing_value(mv);
            }
        }
    }
    Cell::Missing
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StataMatrix {
    pub rows: usize,
    pub cols: usize,
    /// Row-major values (`f64::NAN` represents Stata missing `.`).
    pub data: Vec<f64>,
    pub row_names: Vec<String>,
    pub row_eqs: Vec<String>,
    pub col_names: Vec<String>,
    pub col_eqs: Vec<String>,
}

impl StataMatrix {
    pub fn empty() -> Self {
        Self {
            rows: 0,
            cols: 0,
            data: Vec::new(),
            row_names: Vec::new(),
            row_eqs: Vec::new(),
            col_names: Vec::new(),
            col_eqs: Vec::new(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.rows == 0 || self.cols == 0
    }

    pub fn filled(rows: usize, cols: usize, val: f64) -> Self {
        Self::new(rows, cols, vec![val; rows * cols])
    }

    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        Self {
            rows,
            cols,
            data,
            row_names: (1..=rows).map(|i| format!("r{i}")).collect(),
            row_eqs: vec!["_".to_string(); rows],
            col_names: (1..=cols).map(|j| format!("c{j}")).collect(),
            col_eqs: vec!["_".to_string(); cols],
        }
    }

    pub fn identity(n: usize) -> Self {
        let mut m = Self::filled(n, n, 0.0);
        for i in 0..n {
            m.set(i, i, 1.0);
        }
        m
    }

    pub fn from_vec_row(data: Vec<f64>, col_eqs: Vec<String>, col_names: Vec<String>) -> Self {
        let k = data.len();
        Self {
            rows: 1,
            cols: k,
            data,
            row_names: vec!["y1".to_string()],
            row_eqs: vec![String::new()],
            col_names,
            col_eqs,
        }
    }

    pub fn from_regression_b(reg: &FittedRegression) -> Self {
        let pnames = reg.param_names();
        let k = pnames.len();
        Self {
            rows: 1,
            cols: k,
            data: reg.coefs.clone(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: pnames,
            col_eqs: vec!["_".to_string(); k],
        }
    }

    pub fn from_regression_v(reg: &FittedRegression) -> Self {
        let pnames = reg.param_names();
        let k = pnames.len();
        let mut data = vec![0.0; k * k];
        for r in 0..k {
            for c in 0..k {
                data[r * k + c] = reg
                    .vcov
                    .get(r)
                    .and_then(|row| row.get(c))
                    .copied()
                    .unwrap_or(0.0);
            }
        }
        Self {
            rows: k,
            cols: k,
            data,
            row_names: pnames.clone(),
            row_eqs: vec!["_".to_string(); k],
            col_names: pnames,
            col_eqs: vec!["_".to_string(); k],
        }
    }

    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.cols + c]
    }

    pub fn set(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.cols + c] = val;
    }

    pub fn transpose(&self) -> Self {
        let mut data = vec![0.0; self.rows * self.cols];
        for r in 0..self.rows {
            for c in 0..self.cols {
                data[c * self.rows + r] = self.get(r, c);
            }
        }
        Self {
            rows: self.cols,
            cols: self.rows,
            data,
            row_names: self.col_names.clone(),
            row_eqs: self.col_eqs.clone(),
            col_names: self.row_names.clone(),
            col_eqs: self.row_eqs.clone(),
        }
    }

    pub(crate) fn has_default_col_names(&self) -> bool {
        self.col_names.len() == self.cols
            && (1..=self.cols)
                .all(|j| self.col_names.get(j - 1).is_some_and(|s| s == &format!("c{j}")))
    }

    fn has_default_row_names(&self) -> bool {
        self.row_names.len() == self.rows
            && (1..=self.rows)
                .all(|i| self.row_names.get(i - 1).is_some_and(|s| s == &format!("r{i}")))
    }

    pub fn hcat(a: &Self, b: &Self) -> Result<Self, String> {
        if a.is_empty() {
            return Ok(b.clone());
        }
        if b.is_empty() {
            return Ok(a.clone());
        }
        if a.rows != b.rows {
            return Err(format!(
                "conformability error in horizontal concatenation: {}x{} vs {}x{}",
                a.rows, a.cols, b.rows, b.cols
            ));
        }
        let rows = a.rows;
        let cols = a.cols + b.cols;
        let mut data = vec![0.0; rows * cols];
        for r in 0..rows {
            for c in 0..a.cols {
                data[r * cols + c] = a.get(r, c);
            }
            for c in 0..b.cols {
                data[r * cols + a.cols + c] = b.get(r, c);
            }
        }
        let mut col_names = a.col_names.clone();
        col_names.extend(b.col_names.iter().cloned());
        if a.has_default_col_names() && b.has_default_col_names() && cols > 1 {
            col_names = (1..=cols).map(|j| format!("c{j}")).collect();
        }
        let mut col_eqs = a.col_eqs.clone();
        col_eqs.extend(b.col_eqs.iter().cloned());
        Ok(Self {
            rows,
            cols,
            data,
            row_names: a.row_names.clone(),
            row_eqs: a.row_eqs.clone(),
            col_names,
            col_eqs,
        })
    }

    pub fn kron(a: &Self, b: &Self) -> Self {
        let rows = a.rows * b.rows;
        let cols = a.cols * b.cols;
        let mut data = vec![0.0; rows * cols];
        for i1 in 0..a.rows {
            for j1 in 0..a.cols {
                let av = a.get(i1, j1);
                for i2 in 0..b.rows {
                    for j2 in 0..b.cols {
                        data[(i1 * b.rows + i2) * cols + (j1 * b.cols + j2)] = av * b.get(i2, j2);
                    }
                }
            }
        }
        Self {
            rows,
            cols,
            data,
            row_names: (1..=rows).map(|i| format!("r{i}")).collect(),
            row_eqs: vec!["_".to_string(); rows],
            col_names: (1..=cols).map(|i| format!("c{i}")).collect(),
            col_eqs: vec!["_".to_string(); cols],
        }
    }

    pub fn vcat(a: &Self, b: &Self) -> Result<Self, String> {
        if a.is_empty() {
            return Ok(b.clone());
        }
        if b.is_empty() {
            return Ok(a.clone());
        }
        if a.cols != b.cols {
            return Err(format!(
                "conformability error in vertical concatenation: {}x{} vs {}x{}",
                a.rows, a.cols, b.rows, b.cols
            ));
        }
        let rows = a.rows + b.rows;
        let cols = a.cols;
        let mut data = a.data.clone();
        data.extend_from_slice(&b.data);
        let mut row_names = a.row_names.clone();
        row_names.extend(b.row_names.iter().cloned());
        if a.has_default_row_names() && b.has_default_row_names() && rows > 1 {
            row_names = (1..=rows).map(|i| format!("r{i}")).collect();
        }
        let mut row_eqs = a.row_eqs.clone();
        row_eqs.extend(b.row_eqs.iter().cloned());
        Ok(Self {
            rows,
            cols,
            data,
            row_names,
            row_eqs,
            col_names: a.col_names.clone(),
            col_eqs: a.col_eqs.clone(),
        })
    }

    pub fn slice(&self, r_start: usize, r_end: usize, c_start: usize, c_end: usize) -> Result<Self, String> {
        if r_start > r_end || r_end >= self.rows || c_start > c_end || c_end >= self.cols {
            return Err(format!(
                "matrix subscript out of range: [{r_start}..{r_end}, {c_start}..{c_end}] for {}x{}",
                self.rows, self.cols
            ));
        }
        let rows = r_end - r_start + 1;
        let cols = c_end - c_start + 1;
        let mut data = vec![0.0; rows * cols];
        for r in 0..rows {
            for c in 0..cols {
                data[r * cols + c] = self.get(r_start + r, c_start + c);
            }
        }
        let slice_names = |src: &[String], start: usize, end: usize, prefix: &str| -> Vec<String> {
            (start..=end)
                .map(|i| src.get(i).cloned().unwrap_or_else(|| format!("{prefix}{}", i + 1)))
                .collect()
        };
        let slice_eqs = |src: &[String], start: usize, end: usize| -> Vec<String> {
            (start..=end)
                .map(|i| src.get(i).cloned().unwrap_or_else(|| "_".to_string()))
                .collect()
        };
        Ok(Self {
            rows,
            cols,
            data,
            row_names: slice_names(&self.row_names, r_start, r_end, "r"),
            row_eqs: slice_eqs(&self.row_eqs, r_start, r_end),
            col_names: slice_names(&self.col_names, c_start, c_end, "c"),
            col_eqs: slice_eqs(&self.col_eqs, c_start, c_end),
        })
    }

    pub fn vecdiag(&self) -> Result<Self, String> {
        if self.rows != self.cols {
            return Err("vecdiag() requires a square matrix".to_string());
        }
        let n = self.rows;
        let data: Vec<f64> = (0..n).map(|i| self.get(i, i)).collect();
        Ok(Self {
            rows: 1,
            cols: n,
            data,
            row_names: vec!["r1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: self.col_names.clone(),
            col_eqs: self.col_eqs.clone(),
        })
    }

    pub fn diag(&self) -> Result<Self, String> {
        if self.rows == 0 || self.cols == 0 {
            return Err("diag() requires a non-empty row or column vector".to_string());
        }
        if self.rows != 1 && self.cols != 1 {
            return Err("diag() requires a row or column vector".to_string());
        }
        let n = self.rows.max(self.cols);
        let mut m = Self::filled(n, n, 0.0);
        for i in 0..n {
            m.set(i, i, self.data[i]);
        }
        if self.rows == 1 {
            m.row_names = self.col_names.clone();
            m.row_eqs = self.col_eqs.clone();
            m.col_names = self.col_names.clone();
            m.col_eqs = self.col_eqs.clone();
        } else {
            m.row_names = self.row_names.clone();
            m.row_eqs = self.row_eqs.clone();
            m.col_names = self.row_names.clone();
            m.col_eqs = self.row_eqs.clone();
        }
        Ok(m)
    }

    pub fn diag0cnt(&self) -> usize {
        let n = self.rows.min(self.cols);
        (0..n).filter(|&i| self.get(i, i) == 0.0).count()
    }

    pub fn syminv(&self) -> Result<Self, String> {
        if self.rows != self.cols {
            return Err("syminv() requires a square matrix".to_string());
        }
        let n = self.rows;
        // Gauss-Jordan sweep with singularity zeroing (matching Stata's syminv).
        let mut aug = vec![vec![0.0; 2 * n]; n];
        for (r, row) in aug.iter_mut().enumerate() {
            for (c, cell) in row.iter_mut().enumerate().take(n) {
                *cell = self.get(r, c);
            }
            row[n + r] = 1.0;
        }
        let mut active = vec![true; n];
        for i in 0..n {
            let pivot = aug[i][i];
            if !pivot.is_finite() || pivot.abs() < 1e-12 {
                active[i] = false;
                continue;
            }
            for cell in &mut aug[i] {
                *cell /= pivot;
            }
            for r in 0..n {
                if r == i {
                    continue;
                }
                let factor = aug[r][i];
                if factor == 0.0 {
                    continue;
                }
                let pivot_row = aug[i].clone();
                for (cell, &pcell) in aug[r].iter_mut().zip(pivot_row.iter()) {
                    *cell -= factor * pcell;
                }
            }
        }
        let mut data = vec![0.0; n * n];
        for r in 0..n {
            if !active[r] {
                continue;
            }
            for c in 0..n {
                if !active[c] {
                    continue;
                }
                data[r * n + c] = aug[r][n + c];
            }
        }
        Ok(Self {
            rows: n,
            cols: n,
            data,
            row_names: self.col_names.clone(),
            row_eqs: self.col_eqs.clone(),
            col_names: self.row_names.clone(),
            col_eqs: self.row_eqs.clone(),
        })
    }

    pub fn matmul(a: &Self, b: &Self) -> Result<Self, String> {
        if a.cols != b.rows {
            return Err(format!(
                "conformability error in matrix multiplication: {}x{} * {}x{}",
                a.rows, a.cols, b.rows, b.cols
            ));
        }
        let mut data = vec![0.0; a.rows * b.cols];
        for r in 0..a.rows {
            for c in 0..b.cols {
                let mut sum = 0.0;
                let mut has_miss = false;
                for k in 0..a.cols {
                    let av = a.get(r, k);
                    let bv = b.get(k, c);
                    if is_mat_missing(av) || is_mat_missing(bv) {
                        has_miss = true;
                        break;
                    }
                    sum += av * bv;
                }
                data[r * b.cols + c] = if has_miss { MISSING } else { sum };
            }
        }
        Ok(Self {
            rows: a.rows,
            cols: b.cols,
            data,
            row_names: a.row_names.clone(),
            row_eqs: a.row_eqs.clone(),
            col_names: b.col_names.clone(),
            col_eqs: b.col_eqs.clone(),
        })
    }

    pub fn add_sub(a: &Self, b: &Self, sub: bool) -> Result<Self, String> {
        if a.rows != b.rows || a.cols != b.cols {
            return Err(format!(
                "conformability error in matrix {}: {}x{} vs {}x{}",
                if sub { "subtraction" } else { "addition" },
                a.rows,
                a.cols,
                b.rows,
                b.cols
            ));
        }
        let data: Vec<f64> = a
            .data
            .iter()
            .zip(b.data.iter())
            .map(|(&x, &y)| {
                if is_mat_missing(x) || is_mat_missing(y) {
                    MISSING
                } else if sub {
                    x - y
                } else {
                    x + y
                }
            })
            .collect();
        Ok(Self {
            rows: a.rows,
            cols: a.cols,
            data,
            row_names: a.row_names.clone(),
            row_eqs: a.row_eqs.clone(),
            col_names: a.col_names.clone(),
            col_eqs: a.col_eqs.clone(),
        })
    }

    pub fn scale(&self, factor: f64) -> Self {
        let mut out = self.clone();
        let miss_f = is_mat_missing(factor);
        for v in &mut out.data {
            if miss_f || is_mat_missing(*v) {
                *v = MISSING;
            } else {
                *v *= factor;
            }
        }
        out
    }

    pub fn set_row_names(&mut self, specs: &[String]) {
        let (eqs, names) = parse_stripe_specs(specs, self.rows, &self.row_eqs);
        self.row_eqs = eqs;
        self.row_names = names;
    }

    pub fn set_col_names(&mut self, specs: &[String]) {
        let (eqs, names) = parse_stripe_specs(specs, self.cols, &self.col_eqs);
        self.col_eqs = eqs;
        self.col_names = names;
    }

    pub fn set_row_eqs(&mut self, specs: &[String]) {
        self.row_eqs = expand_eq_specs(specs, self.rows);
    }

    pub fn set_col_eqs(&mut self, specs: &[String]) {
        self.col_eqs = expand_eq_specs(specs, self.cols);
    }

    pub fn rownumb(&self, target: &str) -> Option<usize> {
        lookup_stripe(&self.row_eqs, &self.row_names, target)
    }

    pub fn colnumb(&self, target: &str) -> Option<usize> {
        lookup_stripe(&self.col_eqs, &self.col_names, target)
    }

    pub fn row_fullnames(&self) -> Vec<String> {
        format_fullnames(&self.row_eqs, &self.row_names)
    }

    pub fn col_fullnames(&self) -> Vec<String> {
        format_fullnames(&self.col_eqs, &self.col_names)
    }

    /// Stata `[P] mat_capp`: column-append `a` and `b` by matching row stripes `(row_eq, row_name)`.
    pub fn capp(a: &Self, b: &Self, miss_val: f64, cons_last: bool) -> Self {
        let mut combined_rows: Vec<(String, String)> = Vec::new();
        for i in 0..a.rows {
            let key = (a.row_eqs[i].clone(), a.row_names[i].clone());
            if !combined_rows.contains(&key) {
                combined_rows.push(key);
            }
        }
        for i in 0..b.rows {
            let key = (b.row_eqs[i].clone(), b.row_names[i].clone());
            if !combined_rows.contains(&key) {
                combined_rows.push(key);
            }
        }
        if cons_last {
            let (non_cons, cons): (Vec<_>, Vec<_>) = combined_rows
                .into_iter()
                .partition(|(_, nm)| nm != "_cons");
            combined_rows = non_cons;
            combined_rows.extend(cons);
        }
        let rows = combined_rows.len();
        let cols = a.cols + b.cols;
        let mut data = vec![miss_val; rows * cols];
        for (r, (eq, nm)) in combined_rows.iter().enumerate() {
            if let Some(ai) = (0..a.rows).find(|&i| &a.row_eqs[i] == eq && &a.row_names[i] == nm) {
                for c in 0..a.cols {
                    data[r * cols + c] = a.get(ai, c);
                }
            }
            if let Some(bi) = (0..b.rows).find(|&i| &b.row_eqs[i] == eq && &b.row_names[i] == nm) {
                for c in 0..b.cols {
                    data[r * cols + a.cols + c] = b.get(bi, c);
                }
            }
        }
        let mut col_names = a.col_names.clone();
        col_names.extend(b.col_names.iter().cloned());
        if a.has_default_col_names() && b.has_default_col_names() && cols > 1 {
            col_names = (1..=cols).map(|j| format!("c{j}")).collect();
        }
        let mut col_eqs = a.col_eqs.clone();
        col_eqs.extend(b.col_eqs.iter().cloned());
        let row_eqs = combined_rows.iter().map(|(e, _)| e.clone()).collect();
        let row_names = combined_rows.iter().map(|(_, n)| n.clone()).collect();
        Self {
            rows,
            cols,
            data,
            row_names,
            row_eqs,
            col_names,
            col_eqs,
        }
    }
}

fn format_fullnames(eqs: &[String], names: &[String]) -> Vec<String> {
    eqs.iter()
        .zip(names.iter())
        .map(|(eq, nm)| {
            if eq == "_" || eq.is_empty() {
                nm.clone()
            } else {
                format!("{eq}:{nm}")
            }
        })
        .collect()
}

fn lookup_stripe(eqs: &[String], names: &[String], target: &str) -> Option<usize> {
    let trimmed = target.trim();
    if let Some((want_eq, want_nm)) = trimmed.split_once(':') {
        let want_eq = if want_eq.is_empty() { "_" } else { want_eq };
        for i in 0..names.len() {
            if eqs[i] == want_eq && (want_nm.is_empty() || names[i] == want_nm) {
                return Some(i);
            }
        }
        None
    } else {
        names.iter().position(|n| n == trimmed)
    }
}

fn parse_stripe_specs(specs: &[String], len: usize, existing_eqs: &[String]) -> (Vec<String>, Vec<String>) {
    let mut eqs = existing_eqs.to_vec();
    eqs.resize(len, "_".to_string());
    let mut names = vec![String::new(); len];
    let mut cur_eq: Option<String> = None;
    for i in 0..len {
        let raw = specs
            .get(i)
            .or_else(|| specs.last())
            .map(String::as_str)
            .unwrap_or("_");
        if let Some((eq, nm)) = raw.split_once(':') {
            let eq_s = if eq.is_empty() { "_" } else { eq }.to_string();
            cur_eq = Some(eq_s.clone());
            eqs[i] = eq_s;
            names[i] = nm.to_string();
        } else {
            if let Some(ref eq_s) = cur_eq {
                eqs[i] = eq_s.clone();
            }
            names[i] = raw.to_string();
        }
    }
    (eqs, names)
}

fn expand_eq_specs(specs: &[String], len: usize) -> Vec<String> {
    if specs.is_empty() {
        return vec!["_".to_string(); len];
    }
    (0..len)
        .map(|i| {
            let raw = specs
                .get(i)
                .or_else(|| specs.last())
                .map(String::as_str)
                .unwrap_or("_");
            let trimmed = raw.trim_end_matches(':');
            if trimmed.is_empty() {
                "_".to_string()
            } else {
                trimmed.to_string()
            }
        })
        .collect()
}

/// Resolve a matrix reference (`name`, `e(b)`, `e(V)`, `r(name)`, `e(name)`).
pub fn resolve_matrix<'a>(
    name: &str,
    matrices: &'a HashMap<String, StataMatrix>,
    r_matrices: &'a HashMap<String, StataMatrix>,
    e_matrices: &'a HashMap<String, StataMatrix>,
    last_regression: Option<&FittedRegression>,
) -> Option<StataMatrix> {
    let trimmed = name.trim();
    if let Some(inner) = trimmed.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
        return r_matrices.get(inner.trim()).cloned();
    }
    if let Some(inner) = trimmed.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
        let key = inner.trim();
        if let Some(m) = e_matrices.get(key) {
            return Some(m.clone());
        }
        if let Some(reg) = last_regression {
            if key == "b" {
                return Some(StataMatrix::from_regression_b(reg));
            }
            if key == "V" {
                return Some(StataMatrix::from_regression_v(reg));
            }
        }
        return None;
    }
    matrices.get(trimmed).cloned()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrix_ops_concat_slice_and_syminv() {
        let a = StataMatrix::filled(2, 2, 3.0);
        let b = StataMatrix::identity(2);
        let h = StataMatrix::hcat(&a, &b).unwrap();
        assert_eq!((h.rows, h.cols), (2, 4));
        assert_eq!(h.get(0, 0), 3.0);
        assert_eq!(h.get(0, 2), 1.0);
        assert_eq!(h.get(0, 3), 0.0);

        let s = h.slice(0, 1, 2, 3).unwrap();
        assert_eq!((s.rows, s.cols), (2, 2));
        assert_eq!(s.get(1, 1), 1.0);

        let inv = StataMatrix::identity(3).syminv().unwrap();
        assert_eq!(inv.diag0cnt(), 0);
        assert!((inv.get(2, 2) - 1.0).abs() < 1e-12);
    }
}
