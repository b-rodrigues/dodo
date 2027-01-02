use std::collections::{BTreeMap, HashMap};

use crate::dataset::{Cell, Dataset};


mod math;
mod design;
mod linear;
mod panel;
mod discrete;
mod counts_censored;
mod survival_svy;
mod causal;
#[cfg(test)]
mod tests;

pub use self::math::*;
pub use self::design::*;
pub use self::linear::*;
pub use self::panel::*;
pub use self::discrete::*;
pub use self::counts_censored::*;
pub use self::survival_svy::*;
pub use self::causal::*;

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum VceMode {
    Ols,
    Oim,
    Robust,
    Hc2,
    Hc3,
    Cluster(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ModelKind {
    Ols,
    Areg,
    Logit,
    Probit,
    Cloglog,
    Poisson,
    Nbreg,
    Tobit,
    Heckman,
    Stcox,
    Mixed,
    Clogit,
    Ologit,
    Oprobit,
    Mlogit,
    IvRegress,
    Rreg,
    Qreg,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[allow(clippy::enum_variant_names)]
pub enum WeightKind {
    AWeight,
    FWeight,
    PWeight,
    IWeight,
}

#[derive(Debug, Clone, Copy)]
pub struct WeightSpec {
    pub kind: WeightKind,
    pub col: usize,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum DesignTerm {
    Continuous(usize),
    Indicator { col: usize, level: f64 },
    Product(Vec<DesignTerm>),
}

impl DesignTerm {
    pub fn eval(&self, row: &[Cell]) -> Option<f64> {
        match self {
            DesignTerm::Continuous(col) => row.get(*col).and_then(Cell::as_number),
            DesignTerm::Indicator { col, level } => {
                let v = row.get(*col).and_then(Cell::as_number)?;
                Some(if (v - *level).abs() == 0.0 { 1.0 } else { 0.0 })
            }
            DesignTerm::Product(parts) => {
                let mut prod = 1.0;
                for part in parts {
                    prod *= part.eval(row)?;
                }
                Some(prod)
            }
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FittedRegression {
    pub kind: ModelKind,
    pub depvar_col: usize,
    pub depvar_name: String,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub noconstant: bool,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub df_m: usize,
    pub df_r: usize,
    pub df_a: Option<usize>,
    pub absvar: Option<String>,
    pub mss: f64,
    pub rss: f64,
    pub r2: f64,
    pub r2_a: f64,
    pub rmse: f64,
    pub f_stat: Option<f64>,
    pub ll: Option<f64>,
    pub ll_0: Option<f64>,
    pub chi2: Option<f64>,
    pub r2_p: Option<f64>,
    pub rank: usize,
    pub vce: VceMode,
    pub n_clust: Option<usize>,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub categories: Vec<f64>,
    pub base_outcome: Option<f64>,
    #[serde(skip)]
    pub extra_e: HashMap<String, Cell>,
}

impl FittedRegression {
    pub fn param_names(&self) -> Vec<String> {
        if self.term_names.len() == self.coefs.len()
            || matches!(
                self.kind,
                ModelKind::Mlogit
                    | ModelKind::Ologit
                    | ModelKind::Oprobit
                    | ModelKind::Nbreg
                    | ModelKind::Tobit
                    | ModelKind::Heckman
                    | ModelKind::Stcox
                    | ModelKind::Mixed
                    | ModelKind::Clogit
            )
        {
            return self.term_names.clone();
        }
        let mut names = self.term_names.clone();
        if !self.noconstant {
            names.push("_cons".to_string());
        }
        names
    }

    pub fn predict_xb(&self, dataset: &Dataset, row: usize) -> Option<f64> {
        let cells = dataset.rows.get(row)?;
        let mut pred = 0.0;
        for (idx, term) in self.terms.iter().enumerate() {
            let x = term.eval(cells)?;
            pred += x * self.coefs[idx];
        }
        if !self.noconstant
            && !matches!(
                self.kind,
                ModelKind::Ologit
                    | ModelKind::Oprobit
                    | ModelKind::Mlogit
                    | ModelKind::Stcox
                    | ModelKind::Clogit
            )
        {
            pred += *self.coefs.get(self.terms.len()).unwrap_or(&0.0);
        }
        if let Some(ocol) = self.offset_col {
            let ov = cells.get(ocol).and_then(Cell::as_number)?;
            if self.offset_is_log {
                if ov <= 0.0 {
                    return None;
                }
                pred += ov.ln();
            } else {
                pred += ov;
            }
        }
        Some(pred)
    }

    /// Standard error of the linear prediction `xb`: `sqrt(x' * V * x)`.
    pub fn predict_stdp(&self, dataset: &Dataset, row: usize) -> Option<f64> {
        let cells = dataset.rows.get(row)?;
        let mut x = Vec::with_capacity(self.terms.len() + 1);
        for term in &self.terms {
            x.push(term.eval(cells)?);
        }
        let has_cons_in_v = !self.noconstant
            && !matches!(
                self.kind,
                ModelKind::Ologit
                    | ModelKind::Oprobit
                    | ModelKind::Mlogit
                    | ModelKind::Stcox
                    | ModelKind::Clogit
            );
        if has_cons_in_v {
            x.push(1.0);
        }
        let k = x.len();
        if self.vcov.len() < k {
            return None;
        }
        let mut var = 0.0;
        for i in 0..k {
            if self.vcov[i].len() < k {
                return None;
            }
            for j in 0..k {
                var += x[i] * self.vcov[i][j] * x[j];
            }
        }
        if var.is_finite() {
            Some(var.max(0.0).sqrt())
        } else {
            None
        }
    }

    pub fn predict_pr(&self, dataset: &Dataset, row: usize) -> Option<f64> {
        let eta = self.predict_xb(dataset, row)?;
        match self.kind {
            ModelKind::Logit | ModelKind::Clogit => Some(logistic(eta)),
            ModelKind::Probit => Some(normal_cdf(eta)),
            ModelKind::Cloglog => Some(1.0 - (-eta.clamp(-30.0, 10.0).exp()).exp()),
            ModelKind::Poisson | ModelKind::Nbreg | ModelKind::Stcox => Some(eta.exp()),
            ModelKind::Ologit => {
                let p_x = self.terms.len();
                let cut1 = *self.coefs.get(p_x)?;
                Some(logistic(cut1 - eta))
            }
            ModelKind::Oprobit => {
                let p_x = self.terms.len();
                let cut1 = *self.coefs.get(p_x)?;
                Some(normal_cdf(cut1 - eta))
            }
            ModelKind::Mlogit => {
                // Default probability of first category
                self.predict_mlogit_prob(dataset, row, *self.categories.first()?)
            }
            ModelKind::Ols
            | ModelKind::Areg
            | ModelKind::IvRegress
            | ModelKind::Rreg
            | ModelKind::Qreg
            | ModelKind::Tobit
            | ModelKind::Heckman
            | ModelKind::Mixed => Some(eta),
        }
    }

    pub fn predict_ologit_prob(&self, dataset: &Dataset, row: usize, outcome: f64) -> Option<f64> {
        let eta = self.predict_xb(dataset, row)?;
        let k = self.categories.iter().position(|&c| (c - outcome).abs() < 1e-9)?;
        let p_x = self.terms.len();
        let n_cats = self.categories.len();
        let cdf = |z: f64| {
            if self.kind == ModelKind::Oprobit {
                normal_cdf(z)
            } else {
                logistic(z)
            }
        };
        let f_u = if k + 1 < n_cats {
            cdf(self.coefs[p_x + k] - eta)
        } else {
            1.0
        };
        let f_l = if k > 0 {
            cdf(self.coefs[p_x + k - 1] - eta)
        } else {
            0.0
        };
        Some((f_u - f_l).max(0.0))
    }

    pub fn predict_mlogit_prob(&self, dataset: &Dataset, row: usize, outcome: f64) -> Option<f64> {
        let cells = dataset.rows.get(row)?;
        let base = self.base_outcome?;
        let non_base: Vec<f64> = self
            .categories
            .iter()
            .copied()
            .filter(|&c| (c - base).abs() >= 1e-9)
            .collect();
        let k_per_eq = self.terms.len() + if self.noconstant { 0 } else { 1 };
        let mut x_vals = Vec::with_capacity(k_per_eq);
        for term in &self.terms {
            x_vals.push(term.eval(cells)?);
        }
        if !self.noconstant {
            x_vals.push(1.0);
        }
        let mut etas = Vec::with_capacity(non_base.len());
        let mut max_eta = 0.0_f64;
        for m in 0..non_base.len() {
            let mut e = 0.0;
            for (j, &xv) in x_vals.iter().enumerate() {
                e += xv * self.coefs[m * k_per_eq + j];
            }
            if e > max_eta {
                max_eta = e;
            }
            etas.push(e);
        }
        let base_exp = (-max_eta).exp();
        let sum_exp: f64 = base_exp + etas.iter().map(|&e| (e - max_eta).exp()).sum::<f64>();
        if (outcome - base).abs() < 1e-9 {
            return Some(base_exp / sum_exp);
        }
        let m_idx = non_base.iter().position(|&c| (c - outcome).abs() < 1e-9)?;
        Some((etas[m_idx] - max_eta).exp() / sum_exp)
    }

    pub fn predict_residual(&self, dataset: &Dataset, row: usize) -> Option<f64> {
        let y = dataset.rows.get(row)?.get(self.depvar_col)?.as_number()?;
        let xb = self.predict_xb(dataset, row)?;
        Some(y - xb)
    }

    pub fn to_e_results(&self) -> HashMap<String, Cell> {
        let mut map = HashMap::new();
        map.insert("N".to_string(), Cell::Number(self.n_obs as f64));
        map.insert("df_m".to_string(), Cell::Number(self.df_m as f64));
        map.insert("rank".to_string(), Cell::Number(self.rank as f64));
        map.insert("depvar".to_string(), Cell::String(self.depvar_name.clone()));
        map.insert("properties".to_string(), Cell::String("b V".to_string()));

        match self.kind {
            ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg | ModelKind::Qreg => {
                if self.df_r > 0 {
                    map.insert("df_r".to_string(), Cell::Number(self.df_r as f64));
                }
                map.insert("mss".to_string(), Cell::Number(self.mss));
                map.insert("rss".to_string(), Cell::Number(self.rss));
                map.insert("r2".to_string(), Cell::Number(self.r2));
                map.insert(
                    "r2_a".to_string(),
                    if self.r2_a.is_finite() {
                        Cell::Number(self.r2_a)
                    } else {
                        Cell::Missing
                    },
                );
                map.insert("rmse".to_string(), Cell::Number(self.rmse));
                if let Some(f) = self.f_stat {
                    map.insert("F".to_string(), Cell::Number(f));
                }
                match self.kind {
                    ModelKind::Areg => {
                        map.insert("cmd".to_string(), Cell::String("areg".to_string()));
                        if let Some(df_a) = self.df_a {
                            map.insert("df_a".to_string(), Cell::Number(df_a as f64));
                        }
                        if let Some(ref absvar) = self.absvar {
                            map.insert("absvar".to_string(), Cell::String(absvar.clone()));
                        }
                    }
                    ModelKind::IvRegress => {
                        map.insert("cmd".to_string(), Cell::String("ivregress".to_string()));
                        map.insert("estimator".to_string(), Cell::String("2sls".to_string()));
                    }
                    ModelKind::Rreg => {
                        map.insert("cmd".to_string(), Cell::String("rreg".to_string()));
                    }
                    ModelKind::Qreg => {
                        map.insert("cmd".to_string(), Cell::String("qreg".to_string()));
                    }
                    _ => {
                        map.insert("cmd".to_string(), Cell::String("regress".to_string()));
                        map.insert("model".to_string(), Cell::String("ols".to_string()));
                    }
                }
            }
            ModelKind::Logit
            | ModelKind::Probit
            | ModelKind::Cloglog
            | ModelKind::Poisson
            | ModelKind::Nbreg
            | ModelKind::Tobit
            | ModelKind::Heckman
            | ModelKind::Stcox
            | ModelKind::Mixed
            | ModelKind::Clogit
            | ModelKind::Ologit
            | ModelKind::Oprobit
            | ModelKind::Mlogit => {
                let cmd = match self.kind {
                    ModelKind::Logit => "logit",
                    ModelKind::Probit => "probit",
                    ModelKind::Cloglog => "cloglog",
                    ModelKind::Poisson => "poisson",
                    ModelKind::Nbreg => "nbreg",
                    ModelKind::Tobit => "tobit",
                    ModelKind::Heckman => "heckman",
                    ModelKind::Stcox => "stcox",
                    ModelKind::Mixed => "mixed",
                    ModelKind::Clogit => "clogit",
                    ModelKind::Ologit => "ologit",
                    ModelKind::Oprobit => "oprobit",
                    ModelKind::Mlogit => "mlogit",
                    _ => unreachable!(),
                };
                map.insert("cmd".to_string(), Cell::String(cmd.to_string()));
                map.insert("converged".to_string(), Cell::Number(1.0));
                map.insert("k".to_string(), Cell::Number(self.coefs.len() as f64));
                if self.df_r > 0 {
                    map.insert("df_r".to_string(), Cell::Number(self.df_r as f64));
                }
                if let Some(ll) = self.ll {
                    map.insert("ll".to_string(), Cell::Number(ll));
                }
                if let Some(ll_0) = self.ll_0 {
                    map.insert("ll_0".to_string(), Cell::Number(ll_0));
                }
                if let Some(chi2) = self.chi2 {
                    map.insert("chi2".to_string(), Cell::Number(chi2));
                    if self.df_m > 0 {
                        map.insert("p".to_string(), Cell::Number(chi2_sf(chi2, self.df_m as f64)));
                    }
                }
                if let Some(r2_p) = self.r2_p {
                    map.insert("r2_p".to_string(), Cell::Number(r2_p));
                }
                if matches!(self.kind, ModelKind::Ologit | ModelKind::Oprobit) {
                    map.insert("k_cat".to_string(), Cell::Number(self.categories.len() as f64));
                    map.insert(
                        "k_aux".to_string(),
                        Cell::Number(self.categories.len().saturating_sub(1) as f64),
                    );
                }
                if self.kind == ModelKind::Mlogit {
                    map.insert("k_out".to_string(), Cell::Number(self.categories.len() as f64));
                    map.insert(
                        "k_eq".to_string(),
                        Cell::Number(self.categories.len().saturating_sub(1) as f64),
                    );
                    if let Some(base) = self.base_outcome {
                        map.insert("baseout".to_string(), Cell::Number(base));
                        if let Some(pos) = self.categories.iter().position(|&c| (c - base).abs() < 1e-9) {
                            map.insert("ibaseout".to_string(), Cell::Number((pos + 1) as f64));
                        }
                    }
                }
            }
        }

        match &self.vce {
            VceMode::Ols => {
                map.insert("vce".to_string(), Cell::String("ols".to_string()));
            }
            VceMode::Oim => {
                map.insert("vce".to_string(), Cell::String("oim".to_string()));
            }
            VceMode::Robust => {
                map.insert("vce".to_string(), Cell::String("robust".to_string()));
                map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            VceMode::Hc2 => {
                map.insert("vce".to_string(), Cell::String("hc2".to_string()));
                map.insert("vcetype".to_string(), Cell::String("Robust HC2".to_string()));
            }
            VceMode::Hc3 => {
                map.insert("vce".to_string(), Cell::String("hc3".to_string()));
                map.insert("vcetype".to_string(), Cell::String("Robust HC3".to_string()));
            }
            VceMode::Cluster(cvar) => {
                map.insert("vce".to_string(), Cell::String("cluster".to_string()));
                map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
                map.insert("clustvar".to_string(), Cell::String(cvar.clone()));
                if let Some(g) = self.n_clust {
                    map.insert("N_clust".to_string(), Cell::Number(g as f64));
                }
            }
        }
        for (k, v) in &self.extra_e {
            map.insert(k.clone(), v.clone());
        }
        map
    }

    pub fn coef_map(&self) -> HashMap<String, f64> {
        let names = self.param_names();
        let first_eq = names.iter().find_map(|n| {
            let (eq, _) = n.split_once(':')?;
            (!eq.is_empty() && !eq.starts_with('/')).then(|| eq.to_string())
        });
        let mut map = HashMap::new();
        for (idx, name) in names.into_iter().enumerate() {
            if let Some(&val) = self.coefs.get(idx) {
                if let (Some(feq), Some((eq, bare))) = (&first_eq, name.split_once(':')) {
                    if eq == feq {
                        map.entry(bare.to_string()).or_insert(val);
                    }
                }
                map.insert(name, val);
            }
        }
        map
    }

    pub fn se_map(&self) -> HashMap<String, f64> {
        let names = self.param_names();
        let first_eq = names.iter().find_map(|n| {
            let (eq, _) = n.split_once(':')?;
            (!eq.is_empty() && !eq.starts_with('/')).then(|| eq.to_string())
        });
        let mut map = HashMap::new();
        for (idx, name) in names.into_iter().enumerate() {
            if let Some(&val) = self.ses.get(idx) {
                if let (Some(feq), Some((eq, bare))) = (&first_eq, name.split_once(':')) {
                    if eq == feq {
                        map.entry(bare.to_string()).or_insert(val);
                    }
                }
                map.insert(name, val);
            }
        }
        map
    }
}
