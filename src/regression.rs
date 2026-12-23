use std::collections::{BTreeSet, HashMap};

use crate::dataset::{Cell, Dataset};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VceMode {
    Ols,
    Oim,
    Robust,
    Hc2,
    Hc3,
    Cluster(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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

#[derive(Debug, Clone)]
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

#[derive(Debug, Clone)]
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
    pub extra_e: HashMap<String, Cell>,
}

impl FittedRegression {
    pub fn param_names(&self) -> Vec<String> {
        if matches!(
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
        ) {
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
                    | ModelKind::Nbreg
                    | ModelKind::Tobit
                    | ModelKind::Heckman
                    | ModelKind::Stcox
                    | ModelKind::Mixed
                    | ModelKind::Clogit
            )
        {
            pred += *self.coefs.last().unwrap_or(&0.0);
        } else if !self.noconstant
            && matches!(
                self.kind,
                ModelKind::Nbreg | ModelKind::Tobit | ModelKind::Heckman | ModelKind::Mixed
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

        match self.kind {
            ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg | ModelKind::Qreg => {
                if self.df_r > 0 {
                    map.insert("df_r".to_string(), Cell::Number(self.df_r as f64));
                }
                map.insert("mss".to_string(), Cell::Number(self.mss));
                map.insert("rss".to_string(), Cell::Number(self.rss));
                map.insert("r2".to_string(), Cell::Number(self.r2));
                map.insert("r2_a".to_string(), Cell::Number(self.r2_a));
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
        let mut map = HashMap::new();
        for (idx, name) in self.param_names().into_iter().enumerate() {
            if let Some(&val) = self.coefs.get(idx) {
                map.insert(name, val);
            }
        }
        map
    }

    pub fn se_map(&self) -> HashMap<String, f64> {
        let mut map = HashMap::new();
        for (idx, name) in self.param_names().into_iter().enumerate() {
            if let Some(&val) = self.ses.get(idx) {
                map.insert(name, val);
            }
        }
        map
    }
}

pub fn fit_ols(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    weight: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let effective_vce = match (&weight, vce) {
        (Some(WeightSpec { kind: WeightKind::PWeight, .. }), VceMode::Ols) => VceMode::Robust,
        (_, v) => v,
    };
    let cluster_cols: Vec<usize> = match &effective_vce {
        VceMode::Cluster(cvar) => {
            let mut cols = Vec::new();
            for name in cvar.split_whitespace() {
                cols.push(dataset.column_index(name)?);
            }
            cols
        }
        _ => Vec::new(),
    };

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut raw_weights = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() {
            continue;
        }
        if cluster_cols.iter().any(|&ccol| row[ccol].is_missing()) {
            continue;
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        let w = if let Some(ws) = weight {
            let Some(wv) = row[ws.col].as_number() else {
                continue;
            };
            if wv <= 0.0 {
                return Err("weights must be strictly positive".to_string());
            }
            if ws.kind == WeightKind::FWeight && (wv.fract()).abs() > 1e-12 {
                return Err("fweight must be positive integers".to_string());
            }
            wv
        } else {
            1.0
        };
        est_rows.push(row_idx);
        raw_weights.push(w);
        sample_mask[row_idx] = true;
    }

    let n_rows = est_rows.len();
    if n_rows == 0 {
        return Err("no observations".to_string());
    }

    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = expand_rhs_token(dataset, token, &est_rows)?;
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("regress requires at least one regressor or constant".to_string());
    }

    // Normalize weights according to weight kind.
    let (eff_n, norm_w): (usize, Vec<f64>) = match weight.map(|w| w.kind) {
        None => (n_rows, vec![1.0; n_rows]),
        Some(WeightKind::AWeight) => {
            let sum_w: f64 = raw_weights.iter().sum();
            let scale = (n_rows as f64) / sum_w;
            (n_rows, raw_weights.iter().map(|&w| w * scale).collect())
        }
        Some(WeightKind::FWeight) => {
            let sum_w: f64 = raw_weights.iter().sum();
            (sum_w.round() as usize, raw_weights.clone())
        }
        Some(WeightKind::PWeight) | Some(WeightKind::IWeight) => (n_rows, raw_weights.clone()),
    };

    if eff_n < p {
        return Err(format!("insufficient observations ({eff_n}) for {p} parameters"));
    }

    // Build unweighted design matrix A and response y, and sqrt(w)-scaled versions for QR.
    let mut a = vec![vec![0.0_f64; p]; n_rows];
    let mut y = vec![0.0_f64; n_rows];
    let mut a_w = vec![vec![0.0_f64; p]; n_rows];
    let mut y_w = vec![0.0_f64; n_rows];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        let sw = norm_w[i].sqrt();
        y[i] = row[depvar_col].as_number().unwrap();
        y_w[i] = y[i] * sw;
        for (j, term) in terms.iter().enumerate() {
            let xij = term.eval(row).unwrap();
            a[i][j] = xij;
            a_w[i][j] = xij * sw;
        }
        if !noconstant {
            a[i][p - 1] = 1.0;
            a_w[i][p - 1] = sw;
        }
    }

    let (coefs, r_mat, rank) = solve_ols_qr(a_w, y_w);

    let sum_w: f64 = norm_w.iter().sum();
    let y_mean = y.iter().zip(&norm_w).map(|(&yi, &wi)| yi * wi).sum::<f64>() / sum_w;
    let mut rss = 0.0;
    let mut tss = 0.0;
    let mut resids = Vec::with_capacity(n_rows);
    for i in 0..n_rows {
        let mut xb = 0.0;
        for j in 0..p {
            xb += a[i][j] * coefs[j];
        }
        let resid = y[i] - xb;
        resids.push(resid);
        rss += norm_w[i] * resid * resid;
        if noconstant {
            tss += norm_w[i] * y[i] * y[i];
        } else {
            let dy = y[i] - y_mean;
            tss += norm_w[i] * dy * dy;
        }
    }
    let mss = (tss - rss).max(0.0);
    let df_m = if noconstant { rank } else { rank.saturating_sub(1) };
    let df_r = eff_n.saturating_sub(rank);
    let r2 = if tss > 0.0 { mss / tss } else { 0.0 };
    let r2_a = if df_r > 0 {
        let denom_df = if noconstant { eff_n } else { eff_n.saturating_sub(1) };
        if denom_df > 0 {
            1.0 - (1.0 - r2) * (denom_df as f64) / (df_r as f64)
        } else {
            r2
        }
    } else {
        f64::NAN
    };
    let rmse = if df_r > 0 {
        (rss / (df_r as f64)).sqrt()
    } else {
        0.0
    };
    let f_stat = if df_m > 0 && df_r > 0 && rss > 0.0 {
        Some((mss / (df_m as f64)) / (rss / (df_r as f64)))
    } else {
        None
    };

    let (vcov, ses, n_clust) = match &effective_vce {
        VceMode::Ols | VceMode::Oim => {
            let xtx_inv = compute_xtx_inv(&r_mat, p);
            let s2 = rmse * rmse;
            let vcov = scale_matrix(&xtx_inv, s2);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, None)
        }
        VceMode::Robust => {
            let scale = if df_r > 0 {
                (eff_n as f64) / (df_r as f64)
            } else {
                1.0
            };
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n_rows {
                let we = norm_w[i] * resids[i];
                let w2e2 = we * we;
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += w2e2 * a[i][j] * a[i][k];
                    }
                }
            }
            let bread = compute_xtx_inv(&r_mat, p);
            let vcov = sandwich_matrix(&bread, &meat, scale);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, None)
        }
        VceMode::Hc2 | VceMode::Hc3 => {
            let is_hc3 = matches!(effective_vce, VceMode::Hc3);
            let bread = compute_xtx_inv(&r_mat, p);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n_rows {
                let mut h_i = 0.0;
                for j in 0..p {
                    let mut bj = 0.0;
                    for k in 0..p {
                        bj += bread[j][k] * a[i][k];
                    }
                    h_i += a[i][j] * bj;
                }
                h_i *= norm_w[i];
                let denom = (1.0 - h_i).max(1e-12);
                let we = norm_w[i] * resids[i];
                let factor = if is_hc3 {
                    (we * we) / (denom * denom)
                } else {
                    (we * we) / denom
                };
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += factor * a[i][j] * a[i][k];
                    }
                }
            }
            let vcov = sandwich_matrix(&bread, &meat, 1.0);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, None)
        }
        VceMode::Cluster(_) => {
            let k_cl = cluster_cols.len();
            if k_cl == 0 || k_cl > 6 {
                return Err("vce(cluster) supports 1 to 6 cluster variables".to_string());
            }
            let bread = compute_xtx_inv(&r_mat, p);
            let mut total_meat = vec![vec![0.0; p]; p];
            let mut min_g = usize::MAX;
            for mask_bits in 1usize..(1usize << k_cl) {
                let subset: Vec<usize> = (0..k_cl)
                    .filter(|&b| (mask_bits & (1usize << b)) != 0)
                    .map(|b| cluster_cols[b])
                    .collect();
                let sign = if subset.len() % 2 == 1 { 1.0 } else { -1.0 };
                let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
                for (i, &row_idx) in est_rows.iter().enumerate() {
                    let ckey = if subset.len() == 1 {
                        cell_key_string(&dataset.rows[row_idx][subset[0]])
                    } else {
                        subset
                            .iter()
                            .map(|&c| cell_key_string(&dataset.rows[row_idx][c]))
                            .collect::<Vec<_>>()
                            .join("\x1f")
                    };
                    let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                    let we = norm_w[i] * resids[i];
                    for j in 0..p {
                        score[j] += we * a[i][j];
                    }
                }
                let g = cluster_scores.len();
                if g < 2 {
                    return Err("vce(cluster) requires at least 2 clusters".to_string());
                }
                if subset.len() == 1 {
                    min_g = min_g.min(g);
                }
                let scale = if df_r > 0 {
                    ((g as f64) / ((g - 1) as f64)) * (((eff_n - 1) as f64) / (df_r as f64))
                } else {
                    1.0
                };
                for u in cluster_scores.values() {
                    for j in 0..p {
                        for k in 0..p {
                            total_meat[j][k] += sign * scale * u[j] * u[k];
                        }
                    }
                }
            }
            let vcov = sandwich_matrix(&bread, &total_meat, 1.0);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, Some(min_g))
        }
    };

    let reported_df_r = match n_clust {
        Some(g) if g >= 2 => g - 1,
        _ => df_r,
    };

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: eff_n,
        df_m,
        df_r: reported_df_r,
        df_a: None,
        absvar: None,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce: effective_vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

pub fn fit_areg(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    absorb_var: &str,
    mask: &[bool],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    fit_areg_inner(dataset, depvar, rhs_tokens, absorb_var, mask, vce, false)
}

pub fn fit_xtreg_fe(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    mask: &[bool],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let eff_vce = match vce {
        VceMode::Robust => VceMode::Cluster(panel_var.to_string()),
        other => other,
    };
    fit_areg_inner(dataset, depvar, rhs_tokens, panel_var, mask, eff_vce, true)
}

/// Random-effects GLS panel regression (`xtreg ..., re`) following Stata's default
/// Swamy-Arora / Baltagi-Chang variance component estimator.
pub fn fit_xtreg_re(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    mask: &[bool],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let eff_vce = match vce {
        VceMode::Robust => VceMode::Cluster(panel_var.to_string()),
        other => other,
    };
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let panel_col = dataset.column_index(panel_var)?;
    let cluster_col = match &eff_vce {
        VceMode::Cluster(name) => Some(dataset.column_index(name)?),
        _ => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut g_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if cells[panel_col].is_missing() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(k);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        sample_mask[r] = true;
        est_rows.push(r);
        y_raw.push(yv);
        x_raw.push(xrow);
        g_keys.push(cell_key_string(&cells[panel_col]));
    }
    let n = est_rows.len();
    let p = k + 1;
    if n <= p {
        return Err("insufficient observations for xtreg, re".to_string());
    }

    // Group observations by panel
    let mut panel_map: HashMap<String, Vec<usize>> = HashMap::new();
    let mut panel_order: Vec<String> = Vec::new();
    for (i, gk) in g_keys.iter().enumerate() {
        if !panel_map.contains_key(gk) {
            panel_order.push(gk.clone());
        }
        panel_map.entry(gk.clone()).or_default().push(i);
    }
    let n_g = panel_order.len();

    // Panel means
    let mut y_bar_g: HashMap<String, f64> = HashMap::with_capacity(n_g);
    let mut x_bar_g: HashMap<String, Vec<f64>> = HashMap::with_capacity(n_g);
    let mut t_g: HashMap<String, usize> = HashMap::with_capacity(n_g);
    let mut sum_inv_t = 0.0;
    for gk in &panel_order {
        let idxs = &panel_map[gk];
        let ti = idxs.len();
        t_g.insert(gk.clone(), ti);
        sum_inv_t += 1.0 / (ti as f64);
        let mut sy = 0.0;
        let mut sx = vec![0.0; k];
        for &i in idxs {
            sy += y_raw[i];
            for j in 0..k {
                sx[j] += x_raw[i][j];
            }
        }
        y_bar_g.insert(gk.clone(), sy / (ti as f64));
        for v in &mut sx {
            *v /= ti as f64;
        }
        x_bar_g.insert(gk.clone(), sx);
    }
    let t_bar_h = (n_g as f64) / sum_inv_t;

    // 1. Within (FE) regression -> sigma_e^2
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k]; n];
    for i in 0..n {
        let gk = &g_keys[i];
        y_dm[i] = y_raw[i] - y_bar_g[gk];
        let xb = &x_bar_g[gk];
        for j in 0..k {
            x_dm[i][j] = x_raw[i][j] - xb[j];
        }
    }
    let (beta_w, _, rank_w) = solve_ols_qr(x_dm.clone(), y_dm.clone());
    let mut rss_w = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..k).map(|j| x_dm[i][j] * beta_w[j]).sum();
        let e = y_dm[i] - yhat;
        rss_w += e * e;
    }
    let df_w = n.saturating_sub(n_g + rank_w).max(1) as f64;
    let sigma_e2 = rss_w / df_w;

    // 2. Between regression on group means -> sigma_b^2
    let mut y_b = Vec::with_capacity(n_g);
    let mut x_b = Vec::with_capacity(n_g);
    for gk in &panel_order {
        y_b.push(y_bar_g[gk]);
        let mut row = x_bar_g[gk].clone();
        row.push(1.0);
        x_b.push(row);
    }
    let (beta_b, _, rank_b) = solve_ols_qr(x_b.clone(), y_b.clone());
    let mut rss_b = 0.0;
    for i in 0..n_g {
        let yhat: f64 = (0..p).map(|j| x_b[i][j] * beta_b[j]).sum();
        let e = y_b[i] - yhat;
        rss_b += e * e;
    }
    let df_b = n_g.saturating_sub(rank_b).max(1) as f64;
    let sigma_b2 = rss_b / df_b;
    let sigma_u2 = (sigma_b2 - sigma_e2 / t_bar_h).max(0.0);

    // 3. Quasi-demeaning transform (GLS)
    let mut y_gls = vec![0.0; n];
    let mut x_gls = vec![vec![0.0; p]; n];
    for i in 0..n {
        let gk = &g_keys[i];
        let ti = t_g[gk] as f64;
        let denom = ti * sigma_u2 + sigma_e2;
        let theta = if denom > 0.0 {
            1.0 - (sigma_e2 / denom).sqrt()
        } else {
            0.0
        };
        y_gls[i] = y_raw[i] - theta * y_bar_g[gk];
        let xb = &x_bar_g[gk];
        for j in 0..k {
            x_gls[i][j] = x_raw[i][j] - theta * xb[j];
        }
        x_gls[i][k] = 1.0 - theta;
    }

    let (coefs, r_mat, rank) = solve_ols_qr(x_gls.clone(), y_gls.clone());
    let mut resids_gls = vec![0.0; n];
    let mut rss_gls = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..p).map(|j| x_gls[i][j] * coefs[j]).sum();
        let e = y_gls[i] - yhat;
        resids_gls[i] = e;
        rss_gls += e * e;
    }

    let (vcov, n_clust) = match &eff_vce {
        VceMode::Ols | VceMode::Oim => {
            let s2_gls = rss_gls / (n.saturating_sub(rank).max(1) as f64);
            let xtx_inv = compute_xtx_inv(&r_mat, p);
            (scale_matrix(&xtx_inv, s2_gls), None)
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / (n.saturating_sub(rank).max(1) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let e2 = resids_gls[i] * resids_gls[i];
                for j in 0..p {
                    for l in 0..p {
                        meat[j][l] += e2 * x_gls[i][j] * x_gls[i][l];
                    }
                }
            }
            let bread = compute_xtx_inv(&r_mat, p);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    score[j] += resids_gls[i] * x_gls[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for l in 0..p {
                        meat[j][l] += u[j] * u[l];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            let bread = compute_xtx_inv(&r_mat, p);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    // Compute R2 within, between, overall (squared correlation)
    let corr_sq = |a: &[f64], b: &[f64]| -> f64 {
        let m = a.len() as f64;
        if m < 2.0 {
            return 0.0;
        }
        let ma = a.iter().sum::<f64>() / m;
        let mb = b.iter().sum::<f64>() / m;
        let mut sxy = 0.0;
        let mut sxx = 0.0;
        let mut syy = 0.0;
        for i in 0..a.len() {
            let da = a[i] - ma;
            let db = b[i] - mb;
            sxy += da * db;
            sxx += da * da;
            syy += db * db;
        }
        if sxx > 0.0 && syy > 0.0 {
            (sxy * sxy) / (sxx * syy)
        } else {
            0.0
        }
    };
    let xb_all: Vec<f64> = (0..n)
        .map(|i| (0..k).map(|j| x_raw[i][j] * coefs[j]).sum::<f64>() + coefs[k])
        .collect();
    let xb_dm: Vec<f64> = (0..n)
        .map(|i| (0..k).map(|j| x_dm[i][j] * coefs[j]).sum::<f64>())
        .collect();
    let xb_grp: Vec<f64> = panel_order
        .iter()
        .map(|gk| {
            let xb = &x_bar_g[gk];
            (0..k).map(|j| xb[j] * coefs[j]).sum::<f64>() + coefs[k]
        })
        .collect();
    let r2_w = corr_sq(&xb_dm, &y_dm);
    let r2_b = corr_sq(&xb_grp, &y_b);
    let r2_o = corr_sq(&xb_all, &y_raw);

    let df_m = rank.saturating_sub(1);
    let chi2 = if df_m > 0 {
        let mut r_ident: Vec<Vec<f64>> = Vec::new();
        for i in 0..k {
            if vcov[i][i] > 1e-30 {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                r_ident.push(row);
            }
        }
        let q_zero = vec![0.0; r_ident.len()];
        if !r_ident.is_empty() {
            wald_stat(&coefs, &vcov, &r_ident, &q_zero).ok()
        } else {
            None
        }
    } else {
        None
    };

    let sigma_u = sigma_u2.sqrt();
    let sigma_e = sigma_e2.sqrt();
    let rho = if sigma_u2 + sigma_e2 > 0.0 {
        sigma_u2 / (sigma_u2 + sigma_e2)
    } else {
        0.0
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("sigma_u".to_string(), Cell::Number(sigma_u));
    extra_e.insert("sigma_e".to_string(), Cell::Number(sigma_e));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("r2_w".to_string(), Cell::Number(r2_w));
    extra_e.insert("r2_b".to_string(), Cell::Number(r2_b));
    extra_e.insert("r2_o".to_string(), Cell::Number(r2_o));
    if let Some(c2) = chi2 {
        extra_e.insert("chi2".to_string(), Cell::Number(c2));
    }

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m,
        df_r: n.saturating_sub(rank),
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: rss_gls,
        r2: r2_o,
        r2_a: r2_o,
        rmse: sigma_e,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2,
        r2_p: None,
        rank,
        vce: eff_vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Jacobi eigendecomposition of a symmetric `p x p` matrix.
/// Returns `(eigenvalues, eigenvectors_as_columns)` sorted in descending eigenvalue order.
#[allow(clippy::needless_range_loop)]
pub fn jacobi_eigen_symmetric(a_in: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let p = a_in.len();
    let mut a = a_in.to_vec();
    let mut v = vec![vec![0.0; p]; p];
    for (i, row) in v.iter_mut().enumerate().take(p) {
        row[i] = 1.0;
    }
    for _ in 0..100 * p.max(1) * p.max(1) {
        let mut max_off = 0.0;
        let mut ip = 0;
        let mut iq = 0;
        for i in 0..p {
            for j in (i + 1)..p {
                let val = a[i][j].abs();
                if val > max_off {
                    max_off = val;
                    ip = i;
                    iq = j;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        let app = a[ip][ip];
        let aqq = a[iq][iq];
        let apq = a[ip][iq];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;
        for k in 0..p {
            if k != ip && k != iq {
                let akp = a[k][ip];
                let akq = a[k][iq];
                a[k][ip] = c * akp - s * akq;
                a[ip][k] = a[k][ip];
                a[k][iq] = s * akp + c * akq;
                a[iq][k] = a[k][iq];
            }
        }
        a[ip][ip] = app - t * apq;
        a[iq][iq] = aqq + t * apq;
        a[ip][iq] = 0.0;
        a[iq][ip] = 0.0;
        for row in v.iter_mut().take(p) {
            let vip = row[ip];
            let viq = row[iq];
            row[ip] = c * vip - s * viq;
            row[iq] = s * vip + c * viq;
        }
    }
    let mut order: Vec<usize> = (0..p).collect();
    order.sort_by(|&i, &j| a[j][j].total_cmp(&a[i][i]));
    let evals: Vec<f64> = order.iter().map(|&i| a[i][i]).collect();
    let mut evecs = vec![vec![0.0; p]; p];
    for (col_new, &col_old) in order.iter().enumerate() {
        for r in 0..p {
            evecs[r][col_new] = v[r][col_old];
        }
    }
    (evals, evecs)
}

/// Random-intercept mixed-effects logistic regression (`melogit depvar indepvars || group:`)
/// via 15-point Gauss-Hermite quadrature and BFGS / Newton-Raphson MLE.
#[allow(clippy::needless_range_loop)]
pub fn fit_melogit(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    group_var: &str,
    mask: &[bool],
    vce: VceMode,
) -> Result<(FittedRegression, usize, f64, f64), String> {
    // 15-point physicists' Gauss-Hermite nodes x_q and weights w_q (integral of f(x) exp(-x^2) dx)
    // Transformed to standard normal: z_q = sqrt(2) * x_q, weight = w_q / sqrt(pi)
    const GH_NODES: [f64; 15] = [
        -4.499990707309391,
        -3.669950373404453,
        -2.967166927905603,
        -2.325732486173858,
        -1.719992575186489,
        -1.136115585210921,
        -0.565069583255576,
        0.0,
        0.565069583255576,
        1.136115585210921,
        1.719992575186489,
        2.325732486173858,
        2.967166927905603,
        3.669950373404453,
        4.499990707309391,
    ];
    const GH_WEIGHTS: [f64; 15] = [
        1.522475804253517e-9,
        1.059115547711067e-6,
        1.000044412324999e-4,
        2.778068842912776e-3,
        3.078003387254608e-2,
        1.584889157959357e-1,
        4.120286874988986e-1,
        5.641003087264175e-1,
        4.120286874988986e-1,
        1.584889157959357e-1,
        3.078003387254608e-2,
        2.778068842912776e-3,
        1.000044412324999e-4,
        1.059115547711067e-6,
        1.522475804253517e-9,
    ];
    let inv_sqrt_pi = 1.0 / std::f64::consts::PI.sqrt();
    let sqrt2 = std::f64::consts::SQRT_2;
    let z_nodes: Vec<f64> = GH_NODES.iter().map(|&x| sqrt2 * x).collect();
    let log_w: Vec<f64> = GH_WEIGHTS.iter().map(|&w| (w * inv_sqrt_pi).ln()).collect();

    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let grp_col = dataset.column_index(group_var)?;
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();
    let p_fe = k + 1;

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_all: Vec<f64> = Vec::new();
    let mut x_all: Vec<Vec<f64>> = Vec::new();
    let mut g_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if cells[grp_col].is_missing() {
            continue;
        }
        let mut xrow = Vec::with_capacity(p_fe);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        xrow.push(1.0);
        sample_mask[r] = true;
        y_all.push(if yv != 0.0 { 1.0 } else { 0.0 });
        x_all.push(xrow);
        g_keys.push(cell_key_string(&cells[grp_col]));
    }
    let n = y_all.len();
    if n <= p_fe {
        return Err("insufficient observations for melogit".to_string());
    }
    let mut group_map: HashMap<String, Vec<usize>> = HashMap::new();
    let mut group_order: Vec<String> = Vec::new();
    for (i, gk) in g_keys.iter().enumerate() {
        if !group_map.contains_key(gk) {
            group_order.push(gk.clone());
        }
        group_map.entry(gk.clone()).or_default().push(i);
    }
    let groups: Vec<Vec<usize>> = group_order.iter().map(|gk| group_map[gk].clone()).collect();
    let n_g = groups.len();

    // Initialize fixed effects from standard logit
    let init_logit = fit_binary_mle(
        dataset,
        depvar,
        rhs_tokens,
        mask,
        false,
        VceMode::Oim,
        ModelKind::Logit,
        None,
    )?;
    let n_par = p_fe + 1; // [beta_0..beta_{p_fe-1}, ln_sigma_u]
    let mut theta = Vec::with_capacity(n_par);
    theta.extend_from_slice(&init_logit.coefs);
    theta.push((-0.5_f64).ln().max(-1.0)); // initial ln(sigma_u) ~ -0.7 (sigma_u ~ 0.5)

    // Evaluate per-group log-likelihood and gradient analytically
    let eval_ll_grad = |th: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let beta = &th[..p_fe];
        let ln_sig = th[p_fe].clamp(-12.0, 5.0);
        let sig = ln_sig.exp();
        let mut total_ll = 0.0;
        let mut total_g = vec![0.0; n_par];
        let mut group_scores = Vec::with_capacity(n_g);
        let q_n = z_nodes.len();
        for g_idxs in &groups {
            let mut log_terms = vec![0.0; q_n];
            let mut d_beta_q = vec![vec![0.0; p_fe]; q_n];
            let mut d_lnsig_q = vec![0.0; q_n];
            let mut max_lt = f64::NEG_INFINITY;
            for q in 0..q_n {
                let u = sig * z_nodes[q];
                let mut lp = log_w[q];
                for &i in g_idxs {
                    let eta: f64 = (0..p_fe).map(|j| x_all[i][j] * beta[j]).sum::<f64>() + u;
                    let prob = if eta >= 0.0 {
                        1.0 / (1.0 + (-eta).exp())
                    } else {
                        let e = eta.exp();
                        e / (1.0 + e)
                    };
                    // log(prob) or log(1 - prob) stably
                    lp += if y_all[i] > 0.5 {
                        if eta >= 0.0 {
                            -(-eta).exp().ln_1p()
                        } else {
                            eta - eta.exp().ln_1p()
                        }
                    } else if eta >= 0.0 {
                        -eta - (-eta).exp().ln_1p()
                    } else {
                        -eta.exp().ln_1p()
                    };
                    let resid = y_all[i] - prob;
                    for j in 0..p_fe {
                        d_beta_q[q][j] += resid * x_all[i][j];
                    }
                    d_lnsig_q[q] += resid * u;
                }
                log_terms[q] = lp;
                if lp > max_lt {
                    max_lt = lp;
                }
            }
            let mut sum_exp = 0.0;
            let mut post_w = vec![0.0; q_n];
            for q in 0..q_n {
                let w = (log_terms[q] - max_lt).exp();
                post_w[q] = w;
                sum_exp += w;
            }
            let ll_g = max_lt + sum_exp.ln();
            total_ll += ll_g;
            let mut sc = vec![0.0; n_par];
            for q in 0..q_n {
                let pw = post_w[q] / sum_exp;
                for j in 0..p_fe {
                    sc[j] += pw * d_beta_q[q][j];
                }
                sc[p_fe] += pw * d_lnsig_q[q];
            }
            for j in 0..n_par {
                total_g[j] += sc[j];
            }
            group_scores.push(sc);
        }
        (total_ll, total_g, group_scores)
    };

    // Maximize via BFGS with backtracking line search
    let mut h_inv = vec![vec![0.0; n_par]; n_par];
    for i in 0..n_par {
        h_inv[i][i] = 1.0;
    }
    let (mut cur_ll, mut cur_g, _) = eval_ll_grad(&theta);
    for _iter in 0..120 {
        let g_norm = cur_g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if g_norm < 1e-6 {
            break;
        }
        let mut dir = vec![0.0; n_par];
        for i in 0..n_par {
            for j in 0..n_par {
                dir[i] += h_inv[i][j] * cur_g[j];
            }
        }
        let slope: f64 = (0..n_par).map(|i| dir[i] * cur_g[i]).sum();
        if slope <= 0.0 {
            for i in 0..n_par {
                dir[i] = cur_g[i];
                for j in 0..n_par {
                    h_inv[i][j] = if i == j { 1.0 } else { 0.0 };
                }
            }
        }
        let mut step = 1.0;
        let mut next_theta = theta.clone();
        let mut next_ll = cur_ll;
        let mut next_g = cur_g.clone();
        let mut accepted = false;
        for _ls in 0..25 {
            for i in 0..n_par {
                next_theta[i] = theta[i] + step * dir[i];
            }
            let (ll_try, g_try, _) = eval_ll_grad(&next_theta);
            if ll_try.is_finite() && ll_try >= cur_ll + 1e-4 * step * slope.max(0.0) {
                next_ll = ll_try;
                next_g = g_try;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
        let s_vec: Vec<f64> = (0..n_par).map(|i| next_theta[i] - theta[i]).collect();
        let y_vec: Vec<f64> = (0..n_par).map(|i| cur_g[i] - next_g[i]).collect();
        let sy: f64 = (0..n_par).map(|i| s_vec[i] * y_vec[i]).sum();
        if sy > 1e-12 {
            let rho_b = 1.0 / sy;
            let mut hy = vec![0.0; n_par];
            for i in 0..n_par {
                for j in 0..n_par {
                    hy[i] += h_inv[i][j] * y_vec[j];
                }
            }
            let yhy: f64 = (0..n_par).map(|i| y_vec[i] * hy[i]).sum();
            for i in 0..n_par {
                for j in 0..n_par {
                    h_inv[i][j] += (sy + yhy) * rho_b * rho_b * s_vec[i] * s_vec[j]
                        - rho_b * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                }
            }
        }
        let delta_ll = (next_ll - cur_ll).abs();
        theta = next_theta;
        cur_ll = next_ll;
        cur_g = next_g;
        if delta_ll < 1e-10 {
            break;
        }
    }

    // Compute exact OIM Hessian via central differences of analytical gradient
    let mut neg_hess = vec![vec![0.0; n_par]; n_par];
    for j in 0..n_par {
        let eps = 1e-5 * theta[j].abs().max(1.0);
        let mut tp = theta.clone();
        tp[j] += eps;
        let (_, gp, _) = eval_ll_grad(&tp);
        let mut tm = theta.clone();
        tm[j] -= eps;
        let (_, gm, _) = eval_ll_grad(&tm);
        for i in 0..n_par {
            neg_hess[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
        }
    }
    for i in 0..n_par {
        for j in (i + 1)..n_par {
            let avg = 0.5 * (neg_hess[i][j] + neg_hess[j][i]);
            neg_hess[i][j] = avg;
            neg_hess[j][i] = avg;
        }
    }
    let bread_full = invert_matrix(&neg_hess)
        .map_err(|_| "melogit: singular Hessian at optimum".to_string())?;
    let (_, _, group_scores) = eval_ll_grad(&theta);
    let vcov_full = match &vce {
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let mut meat = vec![vec![0.0; n_par]; n_par];
            for sc in &group_scores {
                for i in 0..n_par {
                    for j in 0..n_par {
                        meat[i][j] += sc[i] * sc[j];
                    }
                }
            }
            let scale = (n_g as f64) / ((n_g.saturating_sub(1).max(1)) as f64);
            sandwich_matrix(&bread_full, &meat, scale)
        }
        _ => bread_full,
    };

    let coefs_fe = theta[..p_fe].to_vec();
    let mut vcov_fe = vec![vec![0.0; p_fe]; p_fe];
    for i in 0..p_fe {
        for j in 0..p_fe {
            vcov_fe[i][j] = vcov_full[i][j];
        }
    }
    let ses_fe = diag_sqrt(&vcov_fe);
    let sigma_u = theta[p_fe].exp();
    let var_u = sigma_u * sigma_u;
    // Delta-method SE of var_u = exp(2 * ln_sig): 2 * var_u * se(ln_sig)
    let se_var_u = 2.0 * var_u * vcov_full[p_fe][p_fe].max(0.0).sqrt();

    let chi2 = if k > 0 {
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p_fe];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        wald_stat(&coefs_fe, &vcov_fe, &r_ident, &q_zero).ok()
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("sigma_u".to_string(), Cell::Number(sigma_u));
    extra_e.insert("var_u".to_string(), Cell::Number(var_u));
    extra_e.insert("se_var_u".to_string(), Cell::Number(se_var_u));

    let fitted = FittedRegression {
        kind: ModelKind::Logit,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: coefs_fe,
        ses: ses_fe,
        vcov: vcov_fe,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: k,
        df_r: n.saturating_sub(p_fe),
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(cur_ll),
        ll_0: init_logit.ll,
        chi2,
        r2_p: None,
        rank: p_fe,
        vce,
        n_clust: Some(n_g),
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_g, var_u, se_var_u))
}

/// Survey-weighted Taylor-linearized OLS regression (`svy: regress`) following
/// Stata `[SVY] svy: regress` (stratified PSU cluster-robust linearization).
#[allow(clippy::needless_range_loop)]
#[allow(clippy::too_many_arguments)]
pub fn fit_svy_regress(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    subpop_mask: Option<&[bool]>,
    psu_var: Option<&str>,
    strata_var: Option<&str>,
    pweight_var: Option<&str>,
) -> Result<(FittedRegression, usize, usize, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let psu_col = match psu_var {
        Some(v) if v != "_n" => Some(dataset.column_index(v)?),
        _ => None,
    };
    let strata_col = match strata_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let pw_col = match pweight_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| {
            let in_sub = subpop_mask.map(|sm| sm[i]).unwrap_or(true);
            if s && in_sub {
                Some(i)
            } else {
                None
            }
        })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();
    let p = k + 1;

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut w_raw: Vec<f64> = Vec::new();
    let mut in_sub_raw: Vec<bool> = Vec::new();
    let mut strat_keys: Vec<String> = Vec::new();
    let mut psu_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let wv = if let Some(wc) = pw_col {
            match cells[wc].as_number() {
                Some(w) if w > 0.0 => w,
                _ => continue,
            }
        } else {
            1.0
        };
        if let Some(sc) = strata_col {
            if cells[sc].is_missing() {
                continue;
            }
        }
        if let Some(pc) = psu_col {
            if cells[pc].is_missing() {
                continue;
            }
        }
        let is_sub = subpop_mask.map(|sm| sm[r]).unwrap_or(true);
        let (yv, xrow) = if is_sub {
            let Some(yv) = cells[depvar_col].as_number() else {
                continue;
            };
            let mut xrow = Vec::with_capacity(p);
            let mut ok = true;
            for term in &terms {
                if let Some(xv) = term.eval(cells) {
                    xrow.push(xv);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            xrow.push(1.0);
            (yv, xrow)
        } else {
            (0.0, vec![0.0; p])
        };
        sample_mask[r] = true;
        y_raw.push(yv);
        x_raw.push(xrow);
        w_raw.push(wv);
        in_sub_raw.push(is_sub);
        strat_keys.push(
            strata_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| "1".to_string()),
        );
        psu_keys.push(
            psu_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| r.to_string()),
        );
    }
    let n = y_raw.len();
    let n_sub = in_sub_raw.iter().filter(|&&b| b).count();
    if n_sub <= p {
        return Err("insufficient observations for svy: regress".to_string());
    }
    let pop_size: f64 = w_raw.iter().sum();
    let subpop_size: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i])
        .sum();

    // WLS via sqrt(w) scaling on subpopulation rows
    let mut x_w = Vec::with_capacity(n_sub);
    let mut y_w = Vec::with_capacity(n_sub);
    for i in 0..n {
        if !in_sub_raw[i] {
            continue;
        }
        let sw = w_raw[i].sqrt();
        y_w.push(y_raw[i] * sw);
        x_w.push(x_raw[i].iter().map(|&v| v * sw).collect::<Vec<f64>>());
    }
    let (coefs, r_mat, rank) = solve_ols_qr(x_w, y_w);
    let bread = compute_xtx_inv(&r_mat, p);

    let y_mean_w: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i] * y_raw[i])
        .sum::<f64>()
        / subpop_size;
    let mut rss_w = 0.0;
    let mut tss_w = 0.0;
    let mut resids = vec![0.0; n];
    for i in 0..n {
        if !in_sub_raw[i] {
            continue;
        }
        let yhat: f64 = (0..p).map(|j| x_raw[i][j] * coefs[j]).sum();
        let e = y_raw[i] - yhat;
        resids[i] = e;
        rss_w += w_raw[i] * e * e;
        tss_w += w_raw[i] * (y_raw[i] - y_mean_w).powi(2);
    }
    let r2 = if tss_w > 0.0 { 1.0 - rss_w / tss_w } else { 0.0 };

    // Taylor-linearized stratified PSU variance (all strata/PSUs retained; zero score outside subpop)
    let mut strata_psus: HashMap<String, HashMap<String, Vec<f64>>> = HashMap::new();
    for i in 0..n {
        let psu_map = strata_psus.entry(strat_keys[i].clone()).or_default();
        let z = psu_map
            .entry(psu_keys[i].clone())
            .or_insert_with(|| vec![0.0; p]);
        if in_sub_raw[i] {
            let we = w_raw[i] * resids[i];
            for j in 0..p {
                z[j] += we * x_raw[i][j];
            }
        }
    }
    let n_strata = strata_psus.len();
    let n_psu: usize = strata_psus.values().map(|m| m.len()).sum();
    let df_r = n_psu.saturating_sub(n_strata).max(1);

    let mut meat = vec![vec![0.0; p]; p];
    for psu_map in strata_psus.values() {
        let n_h = psu_map.len();
        if n_h < 2 {
            continue;
        }
        let mut z_bar = vec![0.0; p];
        for z in psu_map.values() {
            for j in 0..p {
                z_bar[j] += z[j];
            }
        }
        for v in &mut z_bar {
            *v /= n_h as f64;
        }
        let mult = (n_h as f64) / ((n_h - 1) as f64);
        for z in psu_map.values() {
            for a in 0..p {
                let da = z[a] - z_bar[a];
                for b in 0..p {
                    meat[a][b] += mult * da * (z[b] - z_bar[b]);
                }
            }
        }
    }
    let vcov = sandwich_matrix(&bread, &meat, 1.0);
    let ses = diag_sqrt(&vcov);

    let df_m = rank.saturating_sub(1);
    let f_stat = if df_m > 0 {
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        // Stata svy adjusted Wald F = (df_r - df_m + 1) / (df_r * df_m) * W
        wald_stat(&coefs, &vcov, &r_ident, &q_zero).ok().map(|w| {
            let num = (df_r as f64) - (df_m as f64) + 1.0;
            if num > 0.0 {
                w * num / ((df_r as f64) * (df_m as f64))
            } else {
                w / (df_m as f64)
            }
        })
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
    extra_e.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
    extra_e.insert("N_pop".to_string(), Cell::Number(pop_size));
    extra_e.insert("df_r".to_string(), Cell::Number(df_r as f64));
    if let Some(f) = f_stat {
        extra_e.insert("F".to_string(), Cell::Number(f));
    }
    if subpop_mask.is_some() {
        extra_e.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
        extra_e.insert("N_subpop".to_string(), Cell::Number(subpop_size));
    }

    let fitted = FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: tss_w - rss_w,
        rss: rss_w,
        r2,
        r2_a: r2,
        rmse: (rss_w / subpop_size).sqrt(),
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce: VceMode::Robust,
        n_clust: Some(n_psu),
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_strata, n_psu, pop_size))
}

#[allow(clippy::too_many_arguments)]
pub fn fit_svy_mle(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    subpop_mask: Option<&[bool]>,
    kind: ModelKind,
    psu_var: Option<&str>,
    strata_var: Option<&str>,
    pweight_var: Option<&str>,
) -> Result<(FittedRegression, usize, usize, f64, usize, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let psu_col = match psu_var {
        Some(v) if v != "_n" => Some(dataset.column_index(v)?),
        _ => None,
    };
    let strata_col = match strata_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let pw_col = match pweight_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| {
            let in_sub = subpop_mask.map(|sm| sm[i]).unwrap_or(true);
            if s && in_sub {
                Some(i)
            } else {
                None
            }
        })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();
    let p = k + 1;

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut w_raw: Vec<f64> = Vec::new();
    let mut in_sub_raw: Vec<bool> = Vec::new();
    let mut strat_keys: Vec<String> = Vec::new();
    let mut psu_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let wv = if let Some(wc) = pw_col {
            match cells[wc].as_number() {
                Some(w) if w > 0.0 => w,
                _ => continue,
            }
        } else {
            1.0
        };
        if let Some(sc) = strata_col {
            if cells[sc].is_missing() {
                continue;
            }
        }
        if let Some(pc) = psu_col {
            if cells[pc].is_missing() {
                continue;
            }
        }
        let is_sub = subpop_mask.map(|sm| sm[r]).unwrap_or(true);
        let (yv, xrow) = if is_sub {
            let Some(raw_y) = cells[depvar_col].as_number() else {
                continue;
            };
            let yv = match kind {
                ModelKind::Logit | ModelKind::Probit => {
                    if raw_y != 0.0 { 1.0 } else { 0.0 }
                }
                ModelKind::Poisson => {
                    if raw_y < 0.0 {
                        continue;
                    }
                    raw_y
                }
                _ => raw_y,
            };
            let mut xrow = Vec::with_capacity(p);
            let mut ok = true;
            for term in &terms {
                if let Some(xv) = term.eval(cells) {
                    xrow.push(xv);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            xrow.push(1.0);
            (yv, xrow)
        } else {
            (0.0, vec![0.0; p])
        };
        sample_mask[r] = true;
        y_raw.push(yv);
        x_raw.push(xrow);
        w_raw.push(wv);
        in_sub_raw.push(is_sub);
        strat_keys.push(
            strata_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| "1".to_string()),
        );
        psu_keys.push(
            psu_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| r.to_string()),
        );
    }

    let n = y_raw.len();
    let n_sub = in_sub_raw.iter().filter(|&&b| b).count();
    if n_sub <= p {
        return Err("insufficient observations for svy estimation".to_string());
    }
    let pop_size: f64 = w_raw.iter().sum();
    let subpop_size: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i])
        .sum();

    let mut beta = vec![0.0; p];
    // Initialize intercept to weighted mean link
    let ybar_w: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i] * y_raw[i])
        .sum::<f64>()
        / subpop_size;
    beta[p - 1] = match kind {
        ModelKind::Logit => {
            let c = ybar_w.clamp(1e-6, 1.0 - 1e-6);
            (c / (1.0 - c)).ln()
        }
        ModelKind::Probit => 0.0,
        ModelKind::Poisson => ybar_w.max(1e-6).ln(),
        _ => 0.0,
    };

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            if !in_sub_raw[i] {
                continue;
            }
            let eta: f64 = (0..p).map(|j| x_raw[i][j] * b[j]).sum();
            let y = y_raw[i];
            let w = w_raw[i];
            match kind {
                ModelKind::Logit => {
                    let prob = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                    let pc = prob.clamp(1e-15, 1.0 - 1e-15);
                    ll += w * (y * pc.ln() + (1.0 - y) * (1.0 - pc).ln());
                }
                ModelKind::Probit => {
                    let prob = normal_cdf(eta.clamp(-8.0, 8.0)).clamp(1e-15, 1.0 - 1e-15);
                    ll += w * (y * prob.ln() + (1.0 - y) * (1.0 - prob).ln());
                }
                ModelKind::Poisson => {
                    let ec = eta.clamp(-30.0, 30.0);
                    ll += w * (y * ec - ec.exp());
                }
                _ => {}
            }
        }
        ll
    };

    let mut cur_ll = eval_ll(&beta);
    for _iter in 0..50 {
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for i in 0..n {
            if !in_sub_raw[i] {
                continue;
            }
            let eta: f64 = (0..p).map(|j| x_raw[i][j] * beta[j]).sum();
            let y = y_raw[i];
            let w = w_raw[i];
            let (u, h_w) = match kind {
                ModelKind::Logit => {
                    let prob = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                    (w * (y - prob), w * (prob * (1.0 - prob)).max(1e-12))
                }
                ModelKind::Probit => {
                    let ec = eta.clamp(-8.0, 8.0);
                    let prob = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(ec);
                    let (u_val, hw_val) = if y > 0.5 {
                        let r = phi / prob;
                        (w * r, w * (r * (ec + r)).max(1e-12))
                    } else {
                        let r = phi / (1.0 - prob);
                        (-w * r, w * (r * (-ec + r)).max(1e-12))
                    };
                    (u_val, hw_val)
                }
                ModelKind::Poisson => {
                    let mu = eta.clamp(-30.0, 30.0).exp();
                    (w * (y - mu), w * mu.max(1e-12))
                }
                _ => (0.0, 1.0),
            };
            for a in 0..p {
                grad[a] += u * x_raw[i][a];
                let hxa = h_w * x_raw[i][a];
                for b in 0..p {
                    hess[a][b] += hxa * x_raw[i][b];
                }
            }
        }
        let Ok(step) = solve_linear_system(&hess, &grad) else {
            break;
        };
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..20 {
            let cand: Vec<f64> = (0..p).map(|j| beta[j] + alpha * step[j]).collect();
            let cand_ll = eval_ll(&cand);
            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-10 {
                beta = cand;
                cur_ll = cand_ll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || max_step * alpha < 1e-11 {
            break;
        }
    }

    // Final OIM negative Hessian (bread = H^{-1}) and observation scores u_i
    let mut hess = vec![vec![0.0; p]; p];
    let mut scores = vec![0.0; n];
    for i in 0..n {
        if !in_sub_raw[i] {
            continue;
        }
        let eta: f64 = (0..p).map(|j| x_raw[i][j] * beta[j]).sum();
        let y = y_raw[i];
        let w = w_raw[i];
        let (u, h_w) = match kind {
            ModelKind::Logit => {
                let prob = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                (w * (y - prob), w * prob * (1.0 - prob))
            }
            ModelKind::Probit => {
                let ec = eta.clamp(-8.0, 8.0);
                let prob = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
                let phi = normal_pdf(ec);
                if y > 0.5 {
                    let r = phi / prob;
                    (w * r, w * r * (ec + r))
                } else {
                    let r = phi / (1.0 - prob);
                    (-w * r, w * r * (-ec + r))
                }
            }
            ModelKind::Poisson => {
                let mu = eta.clamp(-30.0, 30.0).exp();
                (w * (y - mu), w * mu)
            }
            _ => (0.0, 1.0),
        };
        scores[i] = u;
        for a in 0..p {
            let hxa = h_w * x_raw[i][a];
            for b in 0..p {
                hess[a][b] += hxa * x_raw[i][b];
            }
        }
    }
    let bread = invert_matrix(&hess)?;

    // Taylor-linearized stratified PSU variance
    let mut strata_psus: HashMap<String, HashMap<String, Vec<f64>>> = HashMap::new();
    for i in 0..n {
        let psu_map = strata_psus.entry(strat_keys[i].clone()).or_default();
        let z = psu_map
            .entry(psu_keys[i].clone())
            .or_insert_with(|| vec![0.0; p]);
        if in_sub_raw[i] {
            let u = scores[i];
            for j in 0..p {
                z[j] += u * x_raw[i][j];
            }
        }
    }
    let n_strata = strata_psus.len();
    let n_psu: usize = strata_psus.values().map(|m| m.len()).sum();
    let df_r = n_psu.saturating_sub(n_strata).max(1);

    let mut meat = vec![vec![0.0; p]; p];
    for psu_map in strata_psus.values() {
        let n_h = psu_map.len();
        if n_h < 2 {
            continue;
        }
        let mut z_bar = vec![0.0; p];
        for z in psu_map.values() {
            for j in 0..p {
                z_bar[j] += z[j];
            }
        }
        for v in &mut z_bar {
            *v /= n_h as f64;
        }
        let mult = (n_h as f64) / ((n_h - 1) as f64);
        for z in psu_map.values() {
            for a in 0..p {
                let da = z[a] - z_bar[a];
                for b in 0..p {
                    meat[a][b] += mult * da * (z[b] - z_bar[b]);
                }
            }
        }
    }
    let vcov = sandwich_matrix(&bread, &meat, 1.0);
    let ses = diag_sqrt(&vcov);

    let df_m = k;
    let f_stat = if df_m > 0 {
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        wald_stat(&beta, &vcov, &r_ident, &q_zero).ok().map(|w| {
            let num = (df_r as f64) - (df_m as f64) + 1.0;
            if num > 0.0 {
                w * num / ((df_r as f64) * (df_m as f64))
            } else {
                w / (df_m as f64)
            }
        })
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
    extra_e.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
    extra_e.insert("N_pop".to_string(), Cell::Number(pop_size));
    extra_e.insert("df_r".to_string(), Cell::Number(df_r as f64));
    if let Some(f) = f_stat {
        extra_e.insert("F".to_string(), Cell::Number(f));
    }
    if subpop_mask.is_some() {
        extra_e.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
        extra_e.insert("N_subpop".to_string(), Cell::Number(subpop_size));
    }

    let fitted = FittedRegression {
        kind,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: p,
        vce: VceMode::Robust,
        n_clust: Some(n_psu),
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_strata, n_psu, pop_size, n_sub, subpop_size))
}

fn fit_areg_inner(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    absorb_var: &str,
    mask: &[bool],
    vce: VceMode,
    is_xtreg: bool,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let abs_col = dataset.column_index(absorb_var)?;
    let abs_name = dataset.variables[abs_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() || row[abs_col].is_missing() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if row[ccol].is_missing() {
                continue;
            }
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = expand_rhs_token(dataset, token, &est_rows)?;
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    let k = terms.len();
    if k == 0 {
        return Err("areg requires at least one independent variable".to_string());
    }

    // Group observations by absorbed variable.
    let mut abs_groups: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let key = cell_key_string(&dataset.rows[row_idx][abs_col]);
        abs_groups.entry(key).or_default().push(i);
    }
    let g_abs = abs_groups.len();
    let df_a = g_abs.saturating_sub(1);

    let mut x_raw = vec![vec![0.0_f64; k]; n];
    let mut y_raw = vec![0.0_f64; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y_raw[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            x_raw[i][j] = term.eval(row).unwrap();
        }
    }

    // Within-group demeaning.
    let mut x_dm = x_raw.clone();
    let mut y_dm = y_raw.clone();
    for members in abs_groups.values() {
        let m = members.len() as f64;
        let ym: f64 = members.iter().map(|&i| y_raw[i]).sum::<f64>() / m;
        for &i in members {
            y_dm[i] -= ym;
        }
        for j in 0..k {
            let xm: f64 = members.iter().map(|&i| x_raw[i][j]).sum::<f64>() / m;
            for &i in members {
                x_dm[i][j] -= xm;
            }
        }
    }

    let (beta_slopes, r_mat, rank_slopes) = solve_ols_qr(x_dm.clone(), y_dm.clone());

    let y_grand = y_raw.iter().sum::<f64>() / (n as f64);
    let mut x_grand = vec![0.0_f64; k];
    for j in 0..k {
        x_grand[j] = x_raw.iter().map(|row| row[j]).sum::<f64>() / (n as f64);
    }
    let mut cons = y_grand;
    for j in 0..k {
        cons -= beta_slopes[j] * x_grand[j];
    }

    let mut resids = Vec::with_capacity(n);
    let mut rss = 0.0;
    let mut tss = 0.0;
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..k {
            xb += x_dm[i][j] * beta_slopes[j];
        }
        let e = y_dm[i] - xb;
        resids.push(e);
        rss += e * e;
        let dy = y_raw[i] - y_grand;
        tss += dy * dy;
    }

    let df_r_ols = n.saturating_sub(rank_slopes + df_a + 1);
    if df_r_ols == 0 {
        return Err("insufficient degrees of freedom for areg".to_string());
    }
    let tss_within: f64 = y_dm.iter().map(|v| v * v).sum();
    let r2_within = if tss_within > 0.0 {
        (1.0 - rss / tss_within).max(0.0)
    } else {
        0.0
    };
    let mss = (tss - rss).max(0.0);
    let (r2, r2_a) = if is_xtreg {
        let df_w = n.saturating_sub(rank_slopes + 1).max(1) as f64;
        let r2_a_w = 1.0 - (1.0 - r2_within) * ((n - 1) as f64) / df_w;
        (r2_within, r2_a_w)
    } else {
        let r2_o = if tss > 0.0 { mss / tss } else { 0.0 };
        let r2_a_o = 1.0 - (1.0 - r2_o) * ((n - 1) as f64) / (df_r_ols as f64);
        (r2_o, r2_a_o)
    };
    let rmse = (rss / (df_r_ols as f64)).sqrt();

    let (vcov_slopes, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let xtx_inv = compute_xtx_inv(&r_mat, k);
            (scale_matrix(&xtx_inv, rmse * rmse), None)
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / (df_r_ols as f64);
            let mut meat = vec![vec![0.0; k]; k];
            for i in 0..n {
                let e2 = resids[i] * resids[i];
                for j in 0..k {
                    for l in 0..k {
                        meat[j][l] += e2 * x_dm[i][j] * x_dm[i][l];
                    }
                }
            }
            let bread = compute_xtx_inv(&r_mat, k);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; k]);
                for j in 0..k {
                    score[j] += resids[i] * x_dm[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; k]; k];
            for u in cluster_scores.values() {
                for j in 0..k {
                    for l in 0..k {
                        meat[j][l] += u[j] * u[l];
                    }
                }
            }
            let denom = if is_xtreg {
                n.saturating_sub(rank_slopes + 1).max(1) as f64
            } else {
                df_r_ols as f64
            };
            let scale = ((g as f64) / ((g - 1) as f64)) * (((n - 1) as f64) / denom);
            let bread = compute_xtx_inv(&r_mat, k);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let df_r = if let Some(g) = n_clust {
        g - 1
    } else {
        df_r_ols
    };

    // Embed slope vcov into (k+1)x(k+1) vcov including _cons (using Var(cons) = rss/(n*df_r) + x_grand' V_slopes x_grand).
    let p = k + 1;
    let mut vcov = vec![vec![0.0; p]; p];
    for j in 0..k {
        for l in 0..k {
            vcov[j][l] = vcov_slopes[j][l];
        }
    }
    let mut var_cons = if is_xtreg && matches!(vce, VceMode::Cluster(_)) {
        0.0
    } else {
        (rmse * rmse) / (n as f64)
    };
    for j in 0..k {
        let mut cov_j_cons = 0.0;
        for l in 0..k {
            cov_j_cons -= vcov_slopes[j][l] * x_grand[l];
            var_cons += x_grand[j] * vcov_slopes[j][l] * x_grand[l];
        }
        vcov[j][k] = cov_j_cons;
        vcov[k][j] = cov_j_cons;
    }
    vcov[k][k] = var_cons.max(0.0);

    let mut coefs = beta_slopes;
    coefs.push(cons);
    let ses = diag_sqrt(&vcov);

    let f_stat = if rank_slopes > 0 && rss > 0.0 {
        // Joint Wald F test of all non-absorbed slopes = 0.
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        wald_stat(&coefs, &vcov, &r_ident, &q_zero).ok().map(|w| w / (k as f64))
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    if is_xtreg {
        extra_e.insert("r2_w".to_string(), Cell::Number(r2_within));
        extra_e.insert("N_g".to_string(), Cell::Number((df_a + 1) as f64));
    }

    Ok(FittedRegression {
        kind: ModelKind::Areg,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: rank_slopes,
        df_r,
        df_a: Some(df_a),
        absvar: Some(abs_name),
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: rank_slopes + 1,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments)]
pub fn fit_binary_mle(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let wt_col = weights.map(|w| w.col);
    let wt_kind = weights.map(|w| w.kind);
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if row[ccol].is_missing() {
                continue;
            }
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        if let Some(wc) = wt_col {
            match row[wc].as_number() {
                Some(w) if w > 0.0 => {}
                _ => continue,
            }
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let wt: Vec<f64> = est_rows
        .iter()
        .map(|&r| wt_col.and_then(|c| dataset.rows[r][c].as_number()).unwrap_or(1.0))
        .collect();
    let n_w: f64 = wt.iter().sum();
    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = expand_rhs_token(dataset, token, &est_rows)?;
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("model requires at least one regressor or constant".to_string());
    }
    if n < p {
        return Err(format!("insufficient observations ({n}) for {p} parameters"));
    }

    let mut x = vec![vec![0.0_f64; p]; n];
    let mut y = vec![0.0_f64; n];
    let mut n_pos = 0usize;
    let mut n_pos_w = 0.0_f64;
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        let yv = row[depvar_col].as_number().unwrap();
        if yv != 0.0 {
            y[i] = 1.0;
            n_pos += 1;
            n_pos_w += wt[i];
        }
        for (j, term) in terms.iter().enumerate() {
            x[i][j] = term.eval(row).unwrap();
        }
        if !noconstant {
            x[i][p - 1] = 1.0;
        }
    }
    if n_pos == 0 || n_pos == n {
        return Err("outcome does not vary; remember: 0 = negative outcome, all other nonmissing values = positive outcome".to_string());
    }

    let p_bar = n_pos_w / n_w;
    let ll_0 = n_pos_w * p_bar.ln() + (n_w - n_pos_w) * (1.0 - p_bar).ln();

    // Newton-Raphson / Fisher scoring with step-halving.
    // Identify full-rank columns before Newton-Raphson (keeping _cons first so
    // redundant dummies are omitted rather than the intercept, matching Stata).
    let col_order: Vec<usize> = if !noconstant {
        let mut ord = Vec::with_capacity(p);
        ord.push(p - 1);
        ord.extend(0..(p - 1));
        ord
    } else {
        (0..p).collect()
    };
    let x_ordered: Vec<Vec<f64>> = x
        .iter()
        .map(|row| col_order.iter().map(|&c| row[c]).collect())
        .collect();
    let (_, r_coll, _) = solve_ols_qr(x_ordered, vec![0.0; n]);
    let mut active_cols: Vec<usize> = col_order
        .iter()
        .enumerate()
        .filter_map(|(pos, &orig_col)| {
            if r_coll[pos][pos] != 0.0 {
                Some(orig_col)
            } else {
                None
            }
        })
        .collect();
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    if k_act == 0 {
        return Err("all predictors are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let mut beta_sub = vec![0.0; k_act];
    if !noconstant {
        if let Some(cons_pos) = active_cols.iter().position(|&c| c == p - 1) {
            beta_sub[cons_pos] = match kind {
                ModelKind::Logit => (p_bar / (1.0 - p_bar)).ln(),
                ModelKind::Probit => normal_inv_cdf(p_bar),
                ModelKind::Cloglog => (-(1.0 - p_bar).ln()).ln(),
                _ => 0.0,
            };
        }
    }

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..k_act {
                eta += x_sub[i][j] * b[j];
            }
            let pr = match kind {
                ModelKind::Logit => logistic(eta),
                ModelKind::Probit => normal_cdf(eta),
                ModelKind::Cloglog => 1.0 - (-eta.clamp(-30.0, 10.0).exp()).exp(),
                _ => 0.5,
            }
            .clamp(1e-15, 1.0 - 1e-15);
            ll += wt[i] * (y[i] * pr.ln() + (1.0 - y[i]) * (1.0 - pr).ln());
        }
        ll
    };

    let mut current_ll = eval_ll(&beta_sub);
    let mut converged = false;
    let mut info_sub: Vec<Vec<f64>>;
    let mut row_scores = vec![0.0; n];

    for _iter in 0..100 {
        info_sub = vec![vec![0.0; k_act]; k_act];
        let mut grad = vec![0.0; k_act];
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..k_act {
                eta += x_sub[i][j] * beta_sub[j];
            }
            let (s_i, w_i) = match kind {
                ModelKind::Logit => {
                    let pr = logistic(eta).clamp(1e-15, 1.0 - 1e-15);
                    (y[i] - pr, pr * (1.0 - pr))
                }
                ModelKind::Probit => {
                    let pr = normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(eta);
                    let denom = (pr * (1.0 - pr)).max(1e-15);
                    ((y[i] - pr) * phi / denom, (phi * phi) / denom)
                }
                ModelKind::Cloglog => {
                    let e = eta.clamp(-30.0, 10.0).exp();
                    let om = (-e).exp();
                    let pr = (1.0 - om).clamp(1e-15, 1.0 - 1e-15);
                    if y[i] > 0.5 {
                        let s = e * om / pr;
                        let w = (e * om * (e - pr) / (pr * pr)).max(1e-12);
                        (s, w)
                    } else {
                        (-e, e.max(1e-12))
                    }
                }
                _ => (0.0, 1.0),
            };
            row_scores[i] = s_i;
            for j in 0..k_act {
                grad[j] += wt[i] * s_i * x_sub[i][j];
                let wx = wt[i] * w_i * x_sub[i][j];
                for k in j..k_act {
                    info_sub[j][k] += wx * x_sub[i][k];
                }
            }
        }
        #[allow(clippy::needless_range_loop)]
        for j in 0..k_act {
            for k in 0..j {
                info_sub[j][k] = info_sub[k][j];
            }
        }

        let step = solve_linear_system(&info_sub, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_beta = beta_sub.clone();
        let mut next_ll = current_ll;
        for _ in 0..25 {
            for j in 0..k_act {
                next_beta[j] = beta_sub[j] + alpha * step[j];
            }
            next_ll = eval_ll(&next_beta);
            if next_ll >= current_ll - 1e-12 {
                break;
            }
            alpha *= 0.5;
        }
        beta_sub = next_beta;
        let ll_diff = (next_ll - current_ll).abs();
        current_ll = next_ll;
        if max_step < 1e-9 && ll_diff < 1e-10 {
            converged = true;
            break;
        }
    }

    if !converged {
        return Err("maximum likelihood estimation did not converge".to_string());
    }

    // Recompute final Fisher information & observation scores at converged beta.
    info_sub = vec![vec![0.0; k_act]; k_act];
    for i in 0..n {
        let mut eta = 0.0;
        for j in 0..k_act {
            eta += x_sub[i][j] * beta_sub[j];
        }
        let (s_i, w_i) = match kind {
            ModelKind::Logit => {
                let pr = logistic(eta).clamp(1e-15, 1.0 - 1e-15);
                (y[i] - pr, pr * (1.0 - pr))
            }
            ModelKind::Probit => {
                let pr = normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                let phi = normal_pdf(eta);
                let denom = (pr * (1.0 - pr)).max(1e-15);
                ((y[i] - pr) * phi / denom, (phi * phi) / denom)
            }
            ModelKind::Cloglog => {
                let e = eta.clamp(-30.0, 10.0).exp();
                let om = (-e).exp();
                let pr = (1.0 - om).clamp(1e-15, 1.0 - 1e-15);
                if y[i] > 0.5 {
                    let s = e * om / pr;
                    let w = (e * om * (e - pr) / (pr * pr)).max(1e-12);
                    (s, w)
                } else {
                    (-e, e.max(1e-12))
                }
            }
            _ => (0.0, 1.0),
        };
        row_scores[i] = s_i;
        for j in 0..k_act {
            let wx = wt[i] * w_i * x_sub[i][j];
            for k in 0..k_act {
                info_sub[j][k] += wx * x_sub[i][k];
            }
        }
    }
    let bread_sub = invert_matrix(&info_sub)?;
    let mut beta = vec![0.0; p];
    let mut bread = vec![vec![0.0; p]; p];
    for (ai, &orig_i) in active_cols.iter().enumerate() {
        beta[orig_i] = beta_sub[ai];
        for (aj, &orig_j) in active_cols.iter().enumerate() {
            bread[orig_i][orig_j] = bread_sub[ai][aj];
        }
    }

    // pweights imply a robust (sandwich) variance, as in Stata
    let vce = if matches!(wt_kind, Some(WeightKind::PWeight)) && vce == VceMode::Oim { VceMode::Robust } else { vce };
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let n_scale = if matches!(wt_kind, Some(WeightKind::FWeight)) { n_w } else { n as f64 };
            let scale = n_scale / (n_scale - 1.0);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let wq = if matches!(wt_kind, Some(WeightKind::FWeight)) { wt[i] } else { wt[i] * wt[i] };
                let s2 = wq * row_scores[i] * row_scores[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += s2 * x[i][j] * x[i][k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    sc[j] += wt[i] * row_scores[i] * x[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };

    let ses = diag_sqrt(&vcov);
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };

    Ok(FittedRegression {
        kind,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: if matches!(wt_kind, Some(WeightKind::FWeight | WeightKind::IWeight)) { n_w.round() as usize } else { n },
        df_m: if noconstant { k_act } else { k_act.saturating_sub(1) },
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: k_act,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

pub struct LincomResult {
    pub estimate: f64,
    pub se: f64,
    pub stat: f64,
    pub is_t: bool,
    pub df: Option<usize>,
    pub p_value: f64,
    pub lb: f64,
    pub ub: f64,
    pub level: f64,
}

pub fn compute_lincom(
    reg: &FittedRegression,
    weights: &[f64],
    constant: f64,
    level: f64,
    eform: bool,
) -> Result<LincomResult, String> {
    let p = reg.coefs.len();
    if weights.len() != p {
        return Err("internal lincom dimension mismatch".to_string());
    }
    let mut est = constant;
    for (w, b) in weights.iter().zip(&reg.coefs) {
        est += w * b;
    }
    let mut var = 0.0;
    #[allow(clippy::needless_range_loop)]
    for j in 0..p {
        for k in 0..p {
            var += weights[j] * reg.vcov[j][k] * weights[k];
        }
    }
    let se = var.max(0.0).sqrt();
    let stat = if se > 0.0 { est / se } else { f64::NAN };
    let alpha = 1.0 - level / 100.0;
    let (is_t, df, p_value, crit) = match reg.kind {
        ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg
            if reg.df_r > 0 =>
        {
            let pval = t_two_sided_p(stat.abs(), reg.df_r as f64);
            let c = t_inv_two_sided(alpha, reg.df_r as f64);
            (true, Some(reg.df_r), pval, c)
        }
        _ => {
            let pval = 2.0 * (1.0 - normal_cdf(stat.abs()));
            let c = normal_inv_cdf(1.0 - alpha / 2.0);
            (false, None, pval, c)
        }
    };
    let (out_est, out_se, lb, ub) = if eform {
        let e = est.exp();
        (e, e * se, (est - crit * se).exp(), (est + crit * se).exp())
    } else {
        (est, se, est - crit * se, est + crit * se)
    };
    Ok(LincomResult {
        estimate: out_est,
        se: out_se,
        stat,
        is_t,
        df,
        p_value,
        lb,
        ub,
        level,
    })
}

pub struct WaldTestResult {
    pub stat: f64,
    pub is_f: bool,
    pub df: usize,
    pub df_r: Option<usize>,
    pub p_value: f64,
}

pub fn compute_wald_test(
    reg: &FittedRegression,
    r_mat: &[Vec<f64>],
    q_vec: &[f64],
) -> Result<WaldTestResult, String> {
    let m = r_mat.len();
    if m == 0 {
        return Err("test requires at least one constraint".to_string());
    }
    let w = wald_stat(&reg.coefs, &reg.vcov, r_mat, q_vec)?;
    match reg.kind {
        ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg
            if reg.df_r > 0 =>
        {
            let f_val = w / (m as f64);
            let p_val = f_sf(f_val, m as f64, reg.df_r as f64);
            Ok(WaldTestResult {
                stat: f_val,
                is_f: true,
                df: m,
                df_r: Some(reg.df_r),
                p_value: p_val,
            })
        }
        _ => {
            let p_val = chi2_sf(w, m as f64);
            Ok(WaldTestResult {
                stat: w,
                is_f: false,
                df: m,
                df_r: None,
                p_value: p_val,
            })
        }
    }
}

fn wald_stat(
    coefs: &[f64],
    vcov: &[Vec<f64>],
    r_mat: &[Vec<f64>],
    q_vec: &[f64],
) -> Result<f64, String> {
    let m = r_mat.len();
    let p = coefs.len();
    let mut diff = vec![0.0; m];
    for i in 0..m {
        let mut s = -q_vec[i];
        for j in 0..p {
            s += r_mat[i][j] * coefs[j];
        }
        diff[i] = s;
    }
    // M = R V R' (m x m)
    let mut rv = vec![vec![0.0; p]; m];
    for i in 0..m {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += r_mat[i][k] * vcov[k][j];
            }
            rv[i][j] = s;
        }
    }
    let mut rvr = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..p {
                s += rv[i][k] * r_mat[j][k];
            }
            rvr[i][j] = s;
        }
    }
    let sol = solve_linear_system(&rvr, &diff)?;
    let mut w = 0.0;
    for i in 0..m {
        w += diff[i] * sol[i];
    }
    Ok(w.max(0.0))
}

pub fn cell_key_string(cell: &Cell) -> String {
    match cell {
        Cell::Number(v) => format!("{v}"),
        Cell::String(s) => s.clone(),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(e) => e.to_string(),
    }
}

fn scale_matrix(m: &[Vec<f64>], s: f64) -> Vec<Vec<f64>> {
    m.iter()
        .map(|row| row.iter().map(|&v| v * s).collect())
        .collect()
}

fn diag_sqrt(m: &[Vec<f64>]) -> Vec<f64> {
    (0..m.len()).map(|i| m[i][i].max(0.0).sqrt()).collect()
}

fn sandwich_matrix(bread: &[Vec<f64>], meat: &[Vec<f64>], scale: f64) -> Vec<Vec<f64>> {
    let p = bread.len();
    let mut bm = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += bread[i][k] * meat[k][j];
            }
            bm[i][j] = s;
        }
    }
    let mut out = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += bm[i][k] * bread[k][j];
            }
            out[i][j] = scale * s;
        }
    }
    out
}

fn solve_linear_system(a: &[Vec<f64>], b: &[f64]) -> Result<Vec<f64>, String> {
    let n = a.len();
    let mut aug = vec![vec![0.0; n + 1]; n];
    for i in 0..n {
        for j in 0..n {
            aug[i][j] = a[i][j];
        }
        aug[i][n] = b[i];
    }
    for col in 0..n {
        let mut pivot = col;
        let mut max_val = aug[col][col].abs();
        for (r, row) in aug.iter().enumerate().skip(col + 1) {
            if row[col].abs() > max_val {
                max_val = row[col].abs();
                pivot = r;
            }
        }
        if max_val < 1e-14 {
            return Err("singular matrix in estimation/test".to_string());
        }
        aug.swap(col, pivot);
        let div = aug[col][col];
        for v in aug[col].iter_mut().skip(col) {
            *v /= div;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let factor = aug[r][col];
            if factor == 0.0 {
                continue;
            }
            #[allow(clippy::needless_range_loop)]
            for c in col..=n {
                aug[r][c] -= factor * aug[col][c];
            }
        }
    }
    Ok((0..n).map(|i| aug[i][n]).collect())
}

pub fn invert_matrix(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = a.len();
    let mut inv = vec![vec![0.0; n]; n];
    for col in 0..n {
        let mut e = vec![0.0; n];
        e[col] = 1.0;
        let sol = solve_linear_system(a, &e)?;
        for row in 0..n {
            inv[row][col] = sol[row];
        }
    }
    Ok(inv)
}

fn logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let ex = x.exp();
        ex / (1.0 + ex)
    }
}

fn normal_pdf(x: f64) -> f64 {
    const INV_SQRT_2PI: f64 = 0.3989422804014327;
    INV_SQRT_2PI * (-0.5 * x * x).exp()
}

pub fn normal_cdf(x: f64) -> f64 {
    // Double-precision standard normal CDF (~1e-15 absolute): Taylor series near
    // the centre and a continued fraction for the tails, instead of the ~1e-7
    // Abramowitz-Stegun approximation (Stata's normal(0) is exactly 0.5).
    if x.is_nan() {
        return f64::NAN;
    }
    let ax = x.abs();
    if ax > 38.0 {
        return if x > 0.0 { 1.0 } else { 0.0 };
    }
    if ax <= 3.0 {
        // Phi(a) = 1/2 + phi(a) * sum_{n>=0} a^(2n+1) / (1*3*5*...*(2n+1))
        let x2 = ax * ax;
        let mut term = ax;
        let mut sum = ax;
        let mut k = 1.0;
        for _ in 0..200 {
            k += 2.0;
            term *= x2 / k;
            sum += term;
            if term <= 1e-17 * sum {
                break;
            }
        }
        let upper = 0.5 + normal_pdf(ax) * sum;
        return if x >= 0.0 { upper } else { 1.0 - upper };
    }
    // Upper tail Q(a) = phi(a) / (a + 1/(a + 2/(a + 3/(a + ...))))
    let mut f = 0.0;
    for n in (1..=300).rev() {
        f = n as f64 / (ax + f);
    }
    let q = normal_pdf(ax) / (ax + f);
    if x > 0.0 {
        1.0 - q
    } else {
        q
    }
}

// Acklam's rational approximation for standard normal quantile.
pub fn normal_inv_cdf(p: f64) -> f64 {
    let p = p.clamp(1e-15, 1.0 - 1e-15);
    #[allow(clippy::excessive_precision)]
    const A: [f64; 6] = [
        -3.969683028665376e1,
        2.209460984245205e2,
        -2.759285104469687e2,
        1.383577518672690e2,
        -3.066479806614716e1,
        2.506628277459239e0,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e1,
        1.615858368580409e2,
        -1.556989798598866e2,
        6.680131188771972e1,
        -1.328068155288572e1,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-3,
        -3.223964580411365e-1,
        -2.400758277161838e0,
        -2.549732539343734e0,
        4.374664141464968e0,
        2.938163982698783e0,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-3,
        3.224671290700398e-1,
        2.445134137142996e0,
        3.754408661907416e0,
    ];
    let p_low = 0.02425;
    let p_high = 1.0 - p_low;
    if p < p_low {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= p_high {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

fn ln_gamma(z: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9).
    const COEFFS: [f64; 9] = [
        0.9999999999998099,
        676.5203681218851,
        -1259.1392167224028,
        771.3234287776531,
        -176.6150291621406,
        12.507343278686905,
        -0.13857109526572012,
        9.984369578019572e-6,
        1.5056327351493116e-7,
    ];
    if z < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * z).sin().ln() - ln_gamma(1.0 - z)
    } else {
        let zm = z - 1.0;
        let mut x = COEFFS[0];
        for (i, &c) in COEFFS.iter().enumerate().skip(1) {
            x += c / (zm + i as f64);
        }
        let t = zm + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (zm + 0.5) * t.ln() - t + x.ln()
    }
}

// Regularized incomplete beta I_x(a, b) via Lentz's continued fraction.
fn reg_incomplete_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(x, a, b) / a
    } else {
        1.0 - bt * betacf(1.0 - x, b, a) / b
    }
}

fn betacf(x: f64, a: f64, b: f64) -> f64 {
    const EPS: f64 = 3e-12;
    const FPMIN: f64 = 1e-30;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=200 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

pub fn t_two_sided_p(abs_t: f64, df: f64) -> f64 {
    if !abs_t.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    let x = df / (df + abs_t * abs_t);
    reg_incomplete_beta(x, 0.5 * df, 0.5)
}

pub fn t_inv_two_sided(alpha: f64, df: f64) -> f64 {
    // Bisection on t_two_sided_p(t, df) == alpha.
    let mut lo = 0.0_f64;
    let mut hi = normal_inv_cdf(1.0 - alpha / 2.0).max(2.0);
    while t_two_sided_p(hi, df) > alpha {
        hi *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if t_two_sided_p(mid, df) > alpha {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub fn f_sf(f: f64, d1: f64, d2: f64) -> f64 {
    if !f.is_finite() || f < 0.0 || d1 <= 0.0 || d2 <= 0.0 {
        return f64::NAN;
    }
    if f == 0.0 {
        return 1.0;
    }
    let x = d2 / (d2 + d1 * f);
    reg_incomplete_beta(x, 0.5 * d2, 0.5 * d1)
}

// Regularized upper incomplete gamma Q(a, x) for chi2 survival function.
pub fn chi2_sf(x: f64, df: f64) -> f64 {
    if !x.is_finite() || x < 0.0 || df <= 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return 1.0;
    }
    let a = 0.5 * df;
    let z = 0.5 * x;
    if z < a + 1.0 {
        // Series representation for P(a, z), return 1 - P.
        let mut ap = a;
        let mut sum = 1.0 / a;
        let mut del = sum;
        for _ in 0..200 {
            ap += 1.0;
            del *= z / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-12 {
                break;
            }
        }
        let p = sum * (-z + a * z.ln() - ln_gamma(a)).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Continued fraction for Q(a, z).
        const FPMIN: f64 = 1e-30;
        let mut b = z + 1.0 - a;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=200 {
            let an = -(i as f64) * ((i as f64) - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-12 {
                break;
            }
        }
        ((-z + a * z.ln() - ln_gamma(a)).exp() * h).clamp(0.0, 1.0)
    }
}

fn expand_wildcard_tokens(dataset: &Dataset, tokens: &[String]) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in tokens {
        if tok.contains('*') && !tok.contains('#') && !tok.contains('.') {
            let prefix = tok.trim_end_matches('*');
            for v in &dataset.variables {
                if v.name.starts_with(prefix) {
                    out.push(v.name.clone());
                }
            }
        } else {
            out.push(tok.clone());
        }
    }
    Ok(out)
}

fn collect_referenced_columns(
    dataset: &Dataset,
    rhs_tokens: &[String],
) -> Result<Vec<usize>, String> {
    let expanded = expand_wildcard_tokens(dataset, rhs_tokens)?;
    let mut cols = Vec::new();
    for token in &expanded {
        for part in token.split('#').filter(|s| !s.is_empty()) {
            let var_name = strip_factor_prefix(part).2;
            let idx = dataset.column_index(var_name)?;
            if !cols.contains(&idx) {
                cols.push(idx);
            }
        }
    }
    Ok(cols)
}

fn strip_factor_prefix(part: &str) -> (bool, Option<f64>, &str) {
    if let Some(rest) = part.strip_prefix("i.").or_else(|| part.strip_prefix("I.")) {
        (true, None, rest)
    } else if let Some(rest) = part.strip_prefix("c.").or_else(|| part.strip_prefix("C.")) {
        (false, None, rest)
    } else if let Some(rest) = part
        .strip_prefix("ib")
        .or_else(|| part.strip_prefix("IB"))
        .or_else(|| part.strip_prefix("iB"))
        .or_else(|| part.strip_prefix("Ib"))
    {
        if let Some(dot) = rest.find('.') {
            let base = rest[..dot].parse::<f64>().ok();
            return (true, base, &rest[dot + 1..]);
        }
        (false, None, part)
    } else {
        (false, None, part)
    }
}

fn expand_single_factor(
    dataset: &Dataset,
    part: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    // Support explicit single-level factor syntax: `2.race`, `0.foreign`, `1.urban`
    if let Some((lvl_str, var_str)) = part.split_once('.') {
        if !lvl_str.is_empty() && !var_str.is_empty() && !var_str.contains('.') {
            if let Ok(level) = lvl_str.parse::<f64>() {
                let col = dataset.column_index(var_str)?;
                let canon = dataset.variables[col].name.clone();
                let label = if level.fract() == 0.0 {
                    format!("{level:.0}.{canon}")
                } else {
                    format!("{level}.{canon}")
                };
                return Ok(vec![(label, DesignTerm::Indicator { col, level })]);
            }
        }
    }
    let (is_factor, base_opt, var_name) = strip_factor_prefix(part);
    let col = dataset.column_index(var_name)?;
    let canon = dataset.variables[col].name.clone();
    if !is_factor {
        return Ok(vec![(canon, DesignTerm::Continuous(col))]);
    }
    let mut level_bits: BTreeSet<u64> = BTreeSet::new();
    let mut levels: Vec<f64> = Vec::new();
    for &row_idx in est_rows {
        if let Some(val) = dataset.rows[row_idx][col].as_number() {
            let norm = if val == 0.0 { 0.0 } else { val };
            if level_bits.insert(norm.to_bits()) {
                levels.push(norm);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    let omit_level = base_opt.or_else(|| levels.first().copied());
    let mut out = Vec::new();
    for level in levels {
        if omit_level.is_some_and(|b| (level - b).abs() == 0.0) {
            continue;
        }
        let label = if level.fract() == 0.0 {
            format!("{level:.0}.{canon}")
        } else {
            format!("{level}.{canon}")
        };
        out.push((label, DesignTerm::Indicator { col, level }));
    }
    Ok(out)
}

fn expand_rhs_token(
    dataset: &Dataset,
    token: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    if token.contains('*') && !token.contains('#') && !token.contains('.') {
        let mut out = Vec::new();
        for name in expand_wildcard_tokens(dataset, &[token.to_string()])? {
            out.extend(expand_single_factor(dataset, &name, est_rows)?);
        }
        return Ok(out);
    }
    // In Stata [U] 11.4.3, unprefixed variables in # / ## interactions default to i. (factor).
    let as_interaction_part = |part: &str| -> String {
        if part.contains('.') {
            part.to_string()
        } else {
            format!("i.{part}")
        }
    };
    if token.contains("##") {
        let parts: Vec<&str> = token.split("##").collect();
        if parts.len() != 2 {
            return Err(format!("only two-way ## interactions are supported: {token}"));
        }
        let left = expand_single_factor(dataset, &as_interaction_part(parts[0]), est_rows)?;
        let right = expand_single_factor(dataset, &as_interaction_part(parts[1]), est_rows)?;
        let mut out = Vec::new();
        out.extend(left.clone());
        out.extend(right.clone());
        for (ln, lt) in &left {
            for (rn, rt) in &right {
                out.push((
                    format_interaction_name(&[(ln.as_str(), lt), (rn.as_str(), rt)]),
                    DesignTerm::Product(vec![lt.clone(), rt.clone()]),
                ));
            }
        }
        return Ok(out);
    }
    if token.contains('#') {
        let parts: Vec<&str> = token.split('#').collect();
        let mut acc: Vec<Vec<(String, DesignTerm)>> = vec![Vec::new()];
        for part in parts {
            let expanded = expand_single_factor(dataset, &as_interaction_part(part), est_rows)?;
            let mut next = Vec::new();
            for acc_pairs in &acc {
                for (en, et) in &expanded {
                    let mut combined = acc_pairs.clone();
                    combined.push((en.clone(), et.clone()));
                    next.push(combined);
                }
            }
            acc = next;
        }
        return Ok(acc
            .into_iter()
            .map(|pairs| {
                let refs: Vec<(&str, &DesignTerm)> =
                    pairs.iter().map(|(n, t)| (n.as_str(), t)).collect();
                let name = format_interaction_name(&refs);
                let terms: Vec<DesignTerm> = pairs.into_iter().map(|(_, t)| t).collect();
                (name, DesignTerm::Product(terms))
            })
            .collect());
    }
    expand_single_factor(dataset, token, est_rows)
}

fn format_interaction_name(parts: &[(&str, &DesignTerm)]) -> String {
    // Stata canonical interaction stripe order: factor indicators before continuous terms,
    // with `c.` prefix on continuous terms inside interactions (e.g. `1.cpoor#c.schooling`, `c.age#c.age`).
    let mut factors = Vec::new();
    let mut continuous = Vec::new();
    for (name, term) in parts {
        match term {
            DesignTerm::Continuous(_) => {
                if name.starts_with("c.") || name.starts_with("C.") {
                    continuous.push((*name).to_string());
                } else {
                    continuous.push(format!("c.{name}"));
                }
            }
            _ => factors.push((*name).to_string()),
        }
    }
    factors.extend(continuous);
    factors.join("#")
}

/// Householder QR least-squares solver for `min ||A b - y||_2` with
/// left-to-right rank tracking so linearly dependent columns are omitted
/// cleanly without corrupting subsequent columns.
pub fn solve_ols_qr(a: Vec<Vec<f64>>, mut y: Vec<f64>) -> (Vec<f64>, Vec<Vec<f64>>, usize) {
    let n = a.len();
    let p = a[0].len();

    // Pack into contiguous column-major storage for cache-friendly Householder updates.
    let mut cols = vec![0.0; p * n];
    let mut col_norms = vec![0.0; p];
    for (i, row) in a.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            cols[j * n + i] = val;
            col_norms[j] += val * val;
        }
    }
    for norm in &mut col_norms {
        *norm = norm.sqrt();
    }

    let mut kept_cols: Vec<usize> = Vec::with_capacity(p);
    let mut rank_row = 0usize;

    for (col, &col_norm) in col_norms.iter().enumerate() {
        if rank_row >= n {
            break;
        }
        let col_start = col * n;
        let col_slice = &cols[col_start + rank_row..col_start + n];
        let norm_sq: f64 = col_slice.iter().map(|&x| x * x).sum();
        let norm = norm_sq.sqrt();
        let tol = (1e-10 * col_norm).max(1e-14);
        if col_norm == 0.0 || norm <= tol {
            continue;
        }

        kept_cols.push(col);
        let head = cols[col_start + rank_row];
        let sign = if head >= 0.0 { 1.0 } else { -1.0 };
        let u0 = head + sign * norm;
        let mut v = col_slice.to_vec();
        v[0] = u0;
        let v_norm_sq: f64 = v.iter().map(|&x| x * x).sum();
        if v_norm_sq < 1e-30 {
            rank_row += 1;
            continue;
        }
        let beta = 2.0 / v_norm_sq;

        for j in col..p {
            let j_slice = &mut cols[j * n + rank_row..(j + 1) * n];
            let dot: f64 = v.iter().zip(j_slice.iter()).map(|(&vi, &ai)| vi * ai).sum();
            let scale = beta * dot;
            if scale != 0.0 {
                for (ai, &vi) in j_slice.iter_mut().zip(v.iter()) {
                    *ai -= scale * vi;
                }
            }
        }

        let y_slice = &mut y[rank_row..n];
        let dot_y: f64 = v.iter().zip(y_slice.iter()).map(|(&vi, &yi)| vi * yi).sum();
        let scale_y = beta * dot_y;
        if scale_y != 0.0 {
            for (yi, &vi) in y_slice.iter_mut().zip(v.iter()) {
                *yi -= scale_y * vi;
            }
        }
        rank_row += 1;
    }

    let rank = kept_cols.len();
    let mut r_mat = vec![vec![0.0; p]; p];
    for (ri, &ci) in kept_cols.iter().enumerate() {
        for &cj in &kept_cols[ri..] {
            r_mat[ci][cj] = cols[cj * n + ri];
        }
    }

    let mut coefs = vec![0.0; p];
    for ri in (0..rank).rev() {
        let ci = kept_cols[ri];
        let mut sum = y[ri];
        for &cj in &kept_cols[(ri + 1)..] {
            sum -= r_mat[ci][cj] * coefs[cj];
        }
        coefs[ci] = sum / r_mat[ci][ci];
    }

    (coefs, r_mat, rank)
}

pub fn compute_xtx_inv_pub(r_mat: &[Vec<f64>], p: usize) -> Vec<Vec<f64>> {
    compute_xtx_inv(r_mat, p)
}

pub fn t_inv_cdf(p: f64, df: f64) -> f64 {
    if (p - 0.5).abs() < 1e-15 {
        0.0
    } else if p > 0.5 {
        t_inv_two_sided(2.0 * (1.0 - p), df)
    } else {
        -t_inv_two_sided(2.0 * p, df)
    }
}

fn compute_xtx_inv(r_mat: &[Vec<f64>], p: usize) -> Vec<Vec<f64>> {
    let mut r_inv = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for col in 0..p {
        if r_mat[col][col] == 0.0 {
            continue;
        }
        for i in (0..=col).rev() {
            if r_mat[i][i] == 0.0 {
                continue;
            }
            let mut sum = if i == col { 1.0 } else { 0.0 };
            for j in (i + 1)..=col {
                sum -= r_mat[i][j] * r_inv[j][col];
            }
            r_inv[i][col] = sum / r_mat[i][i];
        }
    }
    let mut xtx_inv = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut sum = 0.0;
            for k in 0..p {
                sum += r_inv[i][k] * r_inv[j][k];
            }
            xtx_inv[i][j] = sum;
        }
    }
    xtx_inv
}

#[allow(clippy::too_many_arguments)]
pub fn fit_ivregress_2sls(
    dataset: &Dataset,
    depvar: &str,
    exog_tokens: &[String],
    endog_tokens: &[String],
    instr_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    small: bool,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut all_ref_tokens = Vec::new();
    all_ref_tokens.extend_from_slice(exog_tokens);
    all_ref_tokens.extend_from_slice(endog_tokens);
    all_ref_tokens.extend_from_slice(instr_tokens);
    let referenced_cols = collect_referenced_columns(dataset, &all_ref_tokens)?;

    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if row[ccol].is_missing() {
                continue;
            }
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    // Expand endog, exog, and excluded instruments.
    let mut endog_names = Vec::new();
    let mut endog_terms = Vec::new();
    for tok in endog_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !endog_names.contains(&name) {
                endog_names.push(name);
                endog_terms.push(term);
            }
        }
    }
    let mut exog_names = Vec::new();
    let mut exog_terms = Vec::new();
    for tok in exog_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !exog_names.contains(&name) && !endog_names.contains(&name) {
                exog_names.push(name);
                exog_terms.push(term);
            }
        }
    }
    let mut instr_names = Vec::new();
    let mut instr_terms = Vec::new();
    for tok in instr_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !instr_names.contains(&name) && !exog_names.contains(&name) {
                instr_names.push(name);
                instr_terms.push(term);
            }
        }
    }

    let k_endog = endog_terms.len();
    let k_exog = exog_terms.len();
    let k_instr = instr_terms.len();
    if k_endog == 0 || k_instr < k_endog {
        return Err("ivregress 2sls: equation not identified (need at least as many instruments as endogenous variables)".to_string());
    }

    let mut term_names = Vec::with_capacity(k_endog + k_exog);
    let mut terms = Vec::with_capacity(k_endog + k_exog);
    term_names.extend(endog_names);
    term_names.extend(exog_names);
    terms.extend(endog_terms.clone());
    terms.extend(exog_terms.clone());

    let p = terms.len() + if noconstant { 0 } else { 1 };
    let pz = k_exog + k_instr + if noconstant { 0 } else { 1 };
    if n < p.max(pz) {
        return Err(format!("insufficient observations ({n}) for 2SLS"));
    }

    // Build instrument matrix Z = [exog, instr, 1], original X = [endog, exog, 1], and y.
    let mut z_mat = vec![vec![0.0_f64; pz]; n];
    let mut x_orig = vec![vec![0.0_f64; p]; n];
    let mut y = vec![0.0_f64; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for j in 0..k_endog {
            x_orig[i][j] = endog_terms[j].eval(row).unwrap();
        }
        for j in 0..k_exog {
            let v = exog_terms[j].eval(row).unwrap();
            x_orig[i][k_endog + j] = v;
            z_mat[i][j] = v;
        }
        for j in 0..k_instr {
            z_mat[i][k_exog + j] = instr_terms[j].eval(row).unwrap();
        }
        if !noconstant {
            x_orig[i][p - 1] = 1.0;
            z_mat[i][pz - 1] = 1.0;
        }
    }

    // Stage 1: project each endogenous column onto Z.
    let mut x_hat = x_orig.clone();
    for j in 0..k_endog {
        let endog_col: Vec<f64> = (0..n).map(|i| x_orig[i][j]).collect();
        let (gamma, _, _) = solve_ols_qr(z_mat.clone(), endog_col);
        for i in 0..n {
            let mut pred = 0.0;
            for l in 0..pz {
                pred += z_mat[i][l] * gamma[l];
            }
            x_hat[i][j] = pred;
        }
    }

    // Stage 2: OLS of y on X_hat.
    let (coefs, r_mat, rank) = solve_ols_qr(x_hat.clone(), y.clone());

    // Residuals using ORIGINAL X (not X_hat)!
    let y_mean = y.iter().sum::<f64>() / (n as f64);
    let mut rss = 0.0;
    let mut tss = 0.0;
    let mut resids = Vec::with_capacity(n);
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..p {
            xb += x_orig[i][j] * coefs[j];
        }
        let e = y[i] - xb;
        resids.push(e);
        rss += e * e;
        if noconstant {
            tss += y[i] * y[i];
        } else {
            let dy = y[i] - y_mean;
            tss += dy * dy;
        }
    }
    let mss = (tss - rss).max(0.0);
    let df_m = if noconstant { rank } else { rank.saturating_sub(1) };
    let df_r_ols = n.saturating_sub(rank);
    let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
    let rmse = if small && df_r_ols > 0 {
        (rss / (df_r_ols as f64)).sqrt()
    } else {
        (rss / (n as f64)).sqrt()
    };
    let r2_a = if df_r_ols > 0 {
        1.0 - (1.0 - r2) * ((n - 1) as f64) / (df_r_ols as f64)
    } else {
        f64::NAN
    };

    let bread = compute_xtx_inv(&r_mat, p);
    let (vcov, n_clust, reported_df_r) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let s2 = rmse * rmse;
            (scale_matrix(&bread, s2), None, if small { df_r_ols } else { 0 })
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = if small && df_r_ols > 0 {
                (n as f64) / (df_r_ols as f64)
            } else {
                1.0
            };
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let e2 = resids[i] * resids[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += e2 * x_hat[i][j] * x_hat[i][k];
                    }
                }
            }
            (
                sandwich_matrix(&bread, &meat, scale),
                None,
                if small { df_r_ols } else { 0 },
            )
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    score[j] += resids[i] * x_hat[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let (scale, df_r_out) = if small && df_r_ols > 0 {
                (
                    ((g as f64) / ((g - 1) as f64)) * (((n - 1) as f64) / (df_r_ols as f64)),
                    g - 1,
                )
            } else {
                (1.0, 0)
            };
            (sandwich_matrix(&bread, &meat, scale), Some(g), df_r_out)
        }
    };
    let ses = diag_sqrt(&vcov);

    Ok(FittedRegression {
        kind: ModelKind::IvRegress,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m,
        df_r: reported_df_r,
        df_a: None,
        absvar: None,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

pub fn fit_rreg(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    tol: f64,
    max_iter: usize,
) -> Result<(FittedRegression, Vec<Cell>), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;

    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] || row[depvar_col].as_number().is_none() {
            continue;
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }
    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let mut terms = Vec::new();
    let mut term_names = Vec::new();
    for tok in rhs_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    let p = terms.len() + 1;
    if n <= p {
        return Err(format!("insufficient observations ({n}) for rreg"));
    }

    let mut x = vec![vec![0.0; p]; n];
    let mut y = vec![0.0; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            x[i][j] = term.eval(row).unwrap();
        }
        x[i][p - 1] = 1.0;
    }

    // Initial OLS and Cook's D screening (> 1 dropped).
    let (mut coefs, r_init, _) = solve_ols_qr(x.clone(), y.clone());
    let xtx_inv = compute_xtx_inv(&r_init, p);
    let mut resids: Vec<f64> = (0..n)
        .map(|i| y[i] - (0..p).map(|j| x[i][j] * coefs[j]).sum::<f64>())
        .collect();
    let s2_init = resids.iter().map(|e| e * e).sum::<f64>() / ((n - p) as f64);
    let mut active = vec![true; n];
    for i in 0..n {
        let mut hii = 0.0;
        for j in 0..p {
            for k in 0..p {
                hii += x[i][j] * xtx_inv[j][k] * x[i][k];
            }
        }
        let denom = (1.0 - hii).max(1e-12);
        let cook_d = (resids[i] * resids[i] / ((p as f64) * s2_init.max(1e-30))) * (hii / (denom * denom));
        if cook_d > 1.0 {
            active[i] = false;
            sample_mask[est_rows[i]] = false;
        }
    }

    let mut weights: Vec<f64> = active.iter().map(|&a| if a { 1.0 } else { 0.0 }).collect();
    let mad_scale = |r: &[f64], act: &[bool]| -> f64 {
        let mut active_r: Vec<f64> = r
            .iter()
            .zip(act)
            .filter_map(|(&e, &a)| if a { Some(e) } else { None })
            .collect();
        if active_r.is_empty() {
            return 1.0;
        }
        active_r.sort_by(|a, b| a.total_cmp(b));
        let m = active_r.len() / 2;
        let med_r = if active_r.len().is_multiple_of(2) {
            0.5 * (active_r[m - 1] + active_r[m])
        } else {
            active_r[m]
        };
        let mut abs_dev: Vec<f64> = active_r.iter().map(|&e| (e - med_r).abs()).collect();
        abs_dev.sort_by(|a, b| a.total_cmp(b));
        let med_dev = if abs_dev.len().is_multiple_of(2) {
            0.5 * (abs_dev[m - 1] + abs_dev[m])
        } else {
            abs_dev[m]
        };
        (med_dev / 0.6745).max(1e-12)
    };

    // Phase 1: Huber IRLS (c = 1.345), Phase 2: Tukey biweight IRLS (c = 4.685).
    let mut rank = p;
    for phase in 0..2 {
        for _ in 0..max_iter {
            let s = mad_scale(&resids, &active);
            let mut max_w_diff = 0.0_f64;
            for i in 0..n {
                if !active[i] {
                    weights[i] = 0.0;
                    continue;
                }
                let u = resids[i].abs() / s;
                let new_w = if phase == 0 {
                    if u <= 1.345 { 1.0 } else { 1.345 / u }
                } else if u < 4.685 {
                    let t = u / 4.685;
                    (1.0 - t * t).powi(2)
                } else {
                    0.0
                };
                max_w_diff = max_w_diff.max((new_w - weights[i]).abs());
                weights[i] = new_w;
            }
            let mut x_w = vec![vec![0.0; p]; n];
            let mut y_w = vec![0.0; n];
            for i in 0..n {
                let sw = weights[i].sqrt();
                y_w[i] = y[i] * sw;
                for j in 0..p {
                    x_w[i][j] = x[i][j] * sw;
                }
            }
            let (next_coefs, _, next_rank) = solve_ols_qr(x_w, y_w);
            coefs = next_coefs;
            rank = next_rank;
            for i in 0..n {
                resids[i] = y[i] - (0..p).map(|j| x[i][j] * coefs[j]).sum::<f64>();
            }
            if max_w_diff < tol {
                break;
            }
        }
    }

    let n_active = active.iter().filter(|&&a| a).count();
    let df_r = n_active.saturating_sub(rank);
    let df_m = rank.saturating_sub(1);
    let s_final = mad_scale(&resids, &active);
    let mut sum_psip = 0.0;
    let mut psi_vals = vec![0.0; n];
    for i in 0..n {
        if !active[i] {
            continue;
        }
        let u = resids[i] / (4.685 * s_final);
        if u.abs() < 1.0 {
            let one_minus_u2 = 1.0 - u * u;
            psi_vals[i] = resids[i] * one_minus_u2 * one_minus_u2;
            sum_psip += one_minus_u2 * (1.0 - 5.0 * u * u);
        }
    }
    // Street, Carroll, and Ruppert (1988) pseudovalues approach (Stata [R] rreg):
    // Regress pseudovalues y* = X*b + (K / a) * psi(e) on unweighted active X.
    let a_bar = (sum_psip / (n_active as f64)).max(1e-6);
    let k_corr = 1.0 + ((rank as f64) / (n_active as f64)) * (1.0 - a_bar) / a_bar;
    let scale_psi = k_corr / a_bar;
    let mut x_act = Vec::with_capacity(n_active);
    let mut y_pseudo = Vec::with_capacity(n_active);
    for i in 0..n {
        if !active[i] {
            continue;
        }
        let y_hat = y[i] - resids[i];
        x_act.push(x[i].clone());
        y_pseudo.push(y_hat + scale_psi * psi_vals[i]);
    }
    let (b_pseudo, r_unweighted, _) = solve_ols_qr(x_act.clone(), y_pseudo.clone());
    let rss_pseudo: f64 = (0..n_active)
        .map(|i| {
            let pred: f64 = (0..p).map(|j| x_act[i][j] * b_pseudo[j]).sum();
            let diff = y_pseudo[i] - pred;
            diff * diff
        })
        .sum();
    let s2_pseudo = rss_pseudo / (df_r.max(1) as f64);
    let xtx_inv_final = compute_xtx_inv(&r_unweighted, p);
    let vcov = scale_matrix(&xtx_inv_final, s2_pseudo);
    let ses = diag_sqrt(&vcov);
    let rss = resids
        .iter()
        .zip(&weights)
        .map(|(&e, &w)| w * e * e)
        .sum::<f64>();
    let rmse = s2_pseudo.max(0.0).sqrt();

    let mut genwt_cells = vec![Cell::Missing; dataset.row_count()];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        if active[i] {
            genwt_cells[row_idx] = Cell::Number(weights[i]);
        }
    }

    let fitted = FittedRegression {
        kind: ModelKind::Rreg,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n_active,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss,
        r2: 0.0,
        r2_a: 0.0,
        rmse,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    };
    Ok((fitted, genwt_cells))
}

/// Quantile (median) regression via iteratively reweighted least squares (Stata `[R] qreg`).
pub fn fit_qreg(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    quantile: f64,
) -> Result<FittedRegression, String> {
    if !(quantile > 0.0 && quantile < 1.0) {
        return Err(format!("qreg quantile must be between 0 and 1, got {quantile}"));
    }
    let depvar_col = dataset.column_index(depvar)?;
    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] || row[depvar_col].as_number().is_none() {
            continue;
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
    }
    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    let mut terms = Vec::new();
    let mut term_names = Vec::new();
    for tok in rhs_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    let p = terms.len() + 1;
    if n <= p {
        return Err(format!("insufficient observations ({n}) for qreg"));
    }
    let mut x = vec![vec![0.0; p]; n];
    let mut y = vec![0.0; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            x[i][j] = term.eval(row).unwrap();
        }
        x[i][p - 1] = 1.0;
    }

    let (mut coefs, r_unweighted, mut rank) = solve_ols_qr(x.clone(), y.clone());
    let mut resids: Vec<f64> = (0..n)
        .map(|i| y[i] - (0..p).map(|j| x[i][j] * coefs[j]).sum::<f64>())
        .collect();
    let y_scale = resids.iter().map(|e| e.abs()).sum::<f64>() / (n as f64);
    let eps = (1e-6 * y_scale).max(1e-10);

    for _ in 0..200 {
        let mut x_w = vec![vec![0.0; p]; n];
        let mut y_w = vec![0.0; n];
        for i in 0..n {
            let e = resids[i];
            let w = if e >= 0.0 {
                quantile / e.abs().max(eps)
            } else {
                (1.0 - quantile) / e.abs().max(eps)
            };
            let sw = w.sqrt();
            y_w[i] = y[i] * sw;
            for j in 0..p {
                x_w[i][j] = x[i][j] * sw;
            }
        }
        let (next_coefs, _, next_rank) = solve_ols_qr(x_w, y_w);
        let max_diff = coefs
            .iter()
            .zip(&next_coefs)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        coefs = next_coefs;
        rank = next_rank;
        for i in 0..n {
            resids[i] = y[i] - (0..p).map(|j| x[i][j] * coefs[j]).sum::<f64>();
        }
        if max_diff < 1e-8 {
            break;
        }
    }

    // Asymptotic IID variance: q*(1-q) / f_u(0)^2 * (X'X)^-1 using Hall-Sheather / Silverman density estimate.
    let mut sorted_r = resids.clone();
    sorted_r.sort_by(|a, b| a.total_cmp(b));
    let iqr = (sorted_r[(3 * n / 4).min(n - 1)] - sorted_r[n / 4]).abs();
    let sd_r = (resids.iter().map(|e| e * e).sum::<f64>() / ((n - p).max(1) as f64)).sqrt();
    let h = (0.9 * sd_r.min(iqr / 1.34).max(1e-6) * (n as f64).powf(-0.2)).max(1e-6);
    let f0 = (resids
        .iter()
        .map(|&e| {
            let u = e / h;
            (-0.5 * u * u).exp() / (2.0 * std::f64::consts::PI).sqrt()
        })
        .sum::<f64>()
        / ((n as f64) * h))
        .max(1e-6);
    let scale = quantile * (1.0 - quantile) / (f0 * f0);
    let xtx_inv = compute_xtx_inv(&r_unweighted, p);
    let vcov = scale_matrix(&xtx_inv, scale);
    let ses = diag_sqrt(&vcov);
    let df_r = n.saturating_sub(rank);
    let df_m = rank.saturating_sub(1);
    let sum_adev: f64 = resids
        .iter()
        .map(|&e| if e >= 0.0 { quantile * e } else { (quantile - 1.0) * e })
        .sum();
    let mut y_sorted = y.clone();
    y_sorted.sort_by(|a, b| a.total_cmp(b));
    let q_idx = ((quantile * (n as f64)).floor() as usize).min(n - 1);
    let y_q = y_sorted[q_idx];
    let sum_rdev: f64 = y
        .iter()
        .map(|&yv| {
            let e = yv - y_q;
            if e >= 0.0 { quantile * e } else { (quantile - 1.0) * e }
        })
        .sum();
    let pseudo_r2 = if sum_rdev > 0.0 {
        1.0 - sum_adev / sum_rdev
    } else {
        0.0
    };

    Ok(FittedRegression {
        kind: ModelKind::Qreg,
        depvar_col,
        depvar_name: depvar.to_string(),
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: sum_adev,
        r2: pseudo_r2,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: Some(pseudo_r2),
        rank,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

pub fn expand_rhs_design(
    dataset: &Dataset,
    rhs_tokens: &[String],
    est_rows: &[usize],
) -> Result<(Vec<String>, Vec<DesignTerm>), String> {
    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = expand_rhs_token(dataset, token, est_rows)?;
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    Ok((term_names, terms))
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_poisson_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("poisson requires at least one regressor or constant".to_string());
    }

    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv < 0.0 {
            return Err("poisson: depvar must be greater than or equal to zero".to_string());
        }
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        let ov = if let Some(ocol) = offset_col {
            let Some(raw) = cells[ocol].as_number() else {
                continue;
            };
            if offset_is_log {
                if raw <= 0.0 {
                    continue;
                }
                raw.ln()
            } else {
                raw
            }
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y.len();
    if n <= p {
        return Err("insufficient observations".to_string());
    }
    let sum_w: f64 = w_vec.iter().sum();
    let sum_wy: f64 = y.iter().zip(&w_vec).map(|(&yi, &wi)| wi * yi).sum();
    let sum_wexp: f64 = o_vec.iter().zip(&w_vec).map(|(&oi, &wi)| wi * oi.exp()).sum();
    let ln_fact: Vec<f64> = y.iter().map(|&yi| ln_gamma(yi + 1.0)).collect();

    let ll_0: f64 = if !noconstant {
        let rate0 = (sum_wy / sum_wexp.max(1e-15)).max(1e-15);
        let ln_r0 = rate0.ln();
        (0..n)
            .map(|i| w_vec[i] * (y[i] * (ln_r0 + o_vec[i]) - (ln_r0 + o_vec[i]).exp() - ln_fact[i]))
            .sum()
    } else {
        (0..n)
            .map(|i| w_vec[i] * (y[i] * o_vec[i] - o_vec[i].exp() - ln_fact[i]))
            .sum()
    };

    // Collinearity detection putting _cons first
    let mut qr_order: Vec<usize> = Vec::with_capacity(p);
    if !noconstant {
        qr_order.push(p - 1);
        qr_order.extend(0..(p - 1));
    } else {
        qr_order.extend(0..p);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    if k_act == 0 {
        return Err("poisson: all regressors are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let mut beta_sub = vec![0.0; k_act];
    if !noconstant {
        if let Some(pos) = active_cols.iter().position(|&c| c == p - 1) {
            beta_sub[pos] = (sum_wy / sum_wexp.max(1e-15)).max(1e-8).ln();
        }
    }

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_act {
                eta += x_sub[i][j] * b[j];
            }
            if eta > 50.0 {
                return f64::NEG_INFINITY;
            }
            ll += w_vec[i] * (y[i] * eta - eta.exp() - ln_fact[i]);
        }
        ll
    };

    let mut current_ll = eval_ll(&beta_sub);
    let mut converged = false;
    for _iter in 0..80 {
        let mut grad = vec![0.0; k_act];
        let mut hess = vec![vec![0.0; k_act]; k_act];
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_act {
                eta += x_sub[i][j] * beta_sub[j];
            }
            let mu = eta.clamp(-30.0, 30.0).exp();
            let s = w_vec[i] * (y[i] - mu);
            let h = w_vec[i] * mu;
            for j in 0..k_act {
                let xij = x_sub[i][j];
                grad[j] += s * xij;
                for k in j..k_act {
                    hess[j][k] += h * xij * x_sub[i][k];
                }
            }
        }
        for j in 0..k_act {
            for k in 0..j {
                hess[j][k] = hess[k][j];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_beta = beta_sub.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..k_act {
                next_beta[j] = beta_sub[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_beta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        beta_sub = next_beta;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || ll_diff < 1e-12 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err("poisson did not converge".to_string());
    }

    // Final negative Hessian and scores
    let mut hess_sub = vec![vec![0.0; k_act]; k_act];
    let mut row_scores = vec![0.0; n];
    for i in 0..n {
        let mut eta = o_vec[i];
        for j in 0..k_act {
            eta += x_sub[i][j] * beta_sub[j];
        }
        let mu = eta.clamp(-30.0, 30.0).exp();
        row_scores[i] = w_vec[i] * (y[i] - mu);
        let h = w_vec[i] * mu;
        for j in 0..k_act {
            for k in j..k_act {
                hess_sub[j][k] += h * x_sub[i][j] * x_sub[i][k];
            }
        }
    }
    for j in 0..k_act {
        for k in 0..j {
            hess_sub[j][k] = hess_sub[k][j];
        }
    }
    let bread_sub = invert_matrix(&hess_sub)?;

    let mut beta = vec![0.0; p];
    let mut bread = vec![vec![0.0; p]; p];
    for (ai, &orig_i) in active_cols.iter().enumerate() {
        beta[orig_i] = beta_sub[ai];
        for (aj, &orig_j) in active_cols.iter().enumerate() {
            bread[orig_i][orig_j] = bread_sub[ai][aj];
        }
    }

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let s2 = row_scores[i] * row_scores[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += s2 * x[i][j] * x[i][k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    sc[j] += row_scores[i] * x[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };

    let ses = diag_sqrt(&vcov);
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let effective_n = if matches!(weights.map(|w| w.kind), Some(WeightKind::FWeight)) {
        sum_w.round() as usize
    } else {
        n
    };

    Ok(FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: effective_n,
        df_m: if noconstant { k_act } else { k_act.saturating_sub(1) },
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: k_act,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_ologit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let p_x = terms.len();
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        let ov = if let Some(ocol) = offset_col {
            let Some(raw) = cells[ocol].as_number() else {
                continue;
            };
            raw
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p_x);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        x.push(xrow);
        y_raw.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y_raw.len();
    if n < 3 {
        return Err("insufficient observations".to_string());
    }

    // Collect distinct sorted categories
    let mut categories: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !categories.iter().any(|&c| (c - yv).abs() < 1e-9) {
            categories.push(yv);
        }
    }
    categories.sort_by(|a, b| a.total_cmp(b));
    let n_cats = categories.len();
    if n_cats < 2 {
        return Err("ologit: outcome does not vary".to_string());
    }
    let n_cuts = n_cats - 1;
    let y_idx: Vec<usize> = y_raw
        .iter()
        .map(|&yv| {
            categories
                .iter()
                .position(|&c| (c - yv).abs() < 1e-9)
                .unwrap()
        })
        .collect();

    // Null log-likelihood and empirical cutpoints
    let mut cat_w = vec![0.0; n_cats];
    let mut sum_w = 0.0;
    for i in 0..n {
        cat_w[y_idx[i]] += w_vec[i];
        sum_w += w_vec[i];
    }
    let ll_0: f64 = cat_w
        .iter()
        .filter(|&&cw| cw > 0.0)
        .map(|&cw| cw * (cw / sum_w).ln())
        .sum();

    // Collinearity detection on X with constant column first (so constant-collinear regressors are dropped)
    let mut active_x: Vec<usize> = Vec::new();
    if p_x > 0 {
        let a_qr: Vec<Vec<f64>> = x
            .iter()
            .map(|row| {
                let mut r = Vec::with_capacity(p_x + 1);
                r.push(1.0);
                r.extend_from_slice(row);
                r
            })
            .collect();
        let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
        for j in 0..p_x {
            let qr_col = j + 1;
            if qr_col < r_qr.len() && r_qr[qr_col][qr_col].abs() > 1e-10 {
                active_x.push(j);
            }
        }
    }
    let k_x = active_x.len();
    let d_act = k_x + n_cuts;

    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_x.iter().map(|&c| row[c]).collect())
        .collect();

    // Initialize theta = [0..0, empirical log-odds cutpoints]
    let mut theta = vec![0.0; d_act];
    let mut cum = 0.0;
    for c in 0..n_cuts {
        cum += cat_w[c] / sum_w;
        let cp = cum.clamp(1e-6, 1.0 - 1e-6);
        theta[k_x + c] = (cp / (1.0 - cp)).ln();
    }

    let eval_ll = |th: &[f64]| -> f64 {
        for c in 1..n_cuts {
            if th[k_x + c] <= th[k_x + c - 1] + 1e-12 {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * th[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts {
                logistic(th[k_x + k] - eta)
            } else {
                1.0
            };
            let f_l = if k > 0 {
                logistic(th[k_x + k - 1] - eta)
            } else {
                0.0
            };
            let prob = f_u - f_l;
            if prob <= 1e-15 {
                return f64::NEG_INFINITY;
            }
            ll += w_vec[i] * prob.ln();
        }
        ll
    };

    let mut current_ll = eval_ll(&theta);
    let mut converged = false;
    for _iter in 0..80 {
        let mut grad = vec![0.0; d_act];
        let mut hess = vec![vec![0.0; d_act]; d_act];
        for i in 0..n {
            let wi = w_vec[i];
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * theta[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts {
                logistic(theta[k_x + k] - eta)
            } else {
                1.0
            };
            let f_l = if k > 0 {
                logistic(theta[k_x + k - 1] - eta)
            } else {
                0.0
            };
            let prob = (f_u - f_l).max(1e-15);
            let d_u = if k < n_cuts { f_u * (1.0 - f_u) } else { 0.0 };
            let d_l = if k > 0 { f_l * (1.0 - f_l) } else { 0.0 };
            let dp_u = d_u * (1.0 - 2.0 * f_u);
            let dp_l = d_l * (1.0 - 2.0 * f_l);

            // Gradient: dl/d(eta) = F_u + F_l - 1
            let g_eta = wi * (f_u + f_l - 1.0);
            for j in 0..k_x {
                grad[j] += g_eta * x_sub[i][j];
            }
            if k < n_cuts {
                grad[k_x + k] += wi * (d_u / prob);
            }
            if k > 0 {
                grad[k_x + k - 1] -= wi * (d_l / prob);
            }

            // Negative Hessian
            let h_ee = wi * (d_u + d_l);
            for j in 0..k_x {
                let xij = x_sub[i][j];
                for m in j..k_x {
                    hess[j][m] += h_ee * xij * x_sub[i][m];
                }
                if k < n_cuts {
                    hess[j][k_x + k] -= wi * d_u * xij;
                }
                if k > 0 {
                    hess[j][k_x + k - 1] -= wi * d_l * xij;
                }
            }
            if k < n_cuts {
                hess[k_x + k][k_x + k] += wi * ((d_u * d_u) / (prob * prob) - dp_u / prob);
            }
            if k > 0 {
                hess[k_x + k - 1][k_x + k - 1] += wi * ((d_l * d_l) / (prob * prob) + dp_l / prob);
            }
            if k > 0 && k < n_cuts {
                let cross = -wi * (d_u * d_l) / (prob * prob);
                hess[k_x + k - 1][k_x + k] += cross;
            }
        }
        for j in 0..d_act {
            for m in 0..j {
                hess[j][m] = hess[m][j];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_theta = theta.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..d_act {
                next_theta[j] = theta[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_theta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        theta = next_theta;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || ll_diff < 1e-12 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err("ologit did not converge".to_string());
    }

    // Final negative Hessian and per-observation score vectors
    let mut hess_sub = vec![vec![0.0; d_act]; d_act];
    let mut obs_scores = vec![vec![0.0; d_act]; n];
    for i in 0..n {
        let wi = w_vec[i];
        let mut eta = o_vec[i];
        for j in 0..k_x {
            eta += x_sub[i][j] * theta[j];
        }
        let k = y_idx[i];
        let f_u = if k < n_cuts {
            logistic(theta[k_x + k] - eta)
        } else {
            1.0
        };
        let f_l = if k > 0 {
            logistic(theta[k_x + k - 1] - eta)
        } else {
            0.0
        };
        let prob = (f_u - f_l).max(1e-15);
        let d_u = if k < n_cuts { f_u * (1.0 - f_u) } else { 0.0 };
        let d_l = if k > 0 { f_l * (1.0 - f_l) } else { 0.0 };
        let dp_u = d_u * (1.0 - 2.0 * f_u);
        let dp_l = d_l * (1.0 - 2.0 * f_l);

        let g_eta = wi * (f_u + f_l - 1.0);
        for j in 0..k_x {
            obs_scores[i][j] = g_eta * x_sub[i][j];
        }
        if k < n_cuts {
            obs_scores[i][k_x + k] = wi * (d_u / prob);
        }
        if k > 0 {
            obs_scores[i][k_x + k - 1] = -wi * (d_l / prob);
        }

        let h_ee = wi * (d_u + d_l);
        for j in 0..k_x {
            let xij = x_sub[i][j];
            for m in j..k_x {
                hess_sub[j][m] += h_ee * xij * x_sub[i][m];
            }
            if k < n_cuts {
                hess_sub[j][k_x + k] -= wi * d_u * xij;
            }
            if k > 0 {
                hess_sub[j][k_x + k - 1] -= wi * d_l * xij;
            }
        }
        if k < n_cuts {
            hess_sub[k_x + k][k_x + k] += wi * ((d_u * d_u) / (prob * prob) - dp_u / prob);
        }
        if k > 0 {
            hess_sub[k_x + k - 1][k_x + k - 1] += wi * ((d_l * d_l) / (prob * prob) + dp_l / prob);
        }
        if k > 0 && k < n_cuts {
            hess_sub[k_x + k - 1][k_x + k] -= wi * (d_u * d_l) / (prob * prob);
        }
    }
    for j in 0..d_act {
        for m in 0..j {
            hess_sub[j][m] = hess_sub[m][j];
        }
    }
    let bread_sub = invert_matrix(&hess_sub)?;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for m in 0..d_act {
                        meat[j][m] += s[j] * s[m];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for m in 0..d_act {
                        meat[j][m] += u[j] * u[m];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    // Expand back to full p_x + n_cuts parameter vector
    let d_full = p_x + n_cuts;
    let mut full_map = Vec::with_capacity(d_act);
    for &c in &active_x {
        full_map.push(c);
    }
    for c in 0..n_cuts {
        full_map.push(p_x + c);
    }
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);

    let mut full_names = term_names;
    for c in 1..=n_cuts {
        full_names.push(format!("/cut{c}"));
    }

    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let effective_n = if matches!(weights.map(|w| w.kind), Some(WeightKind::FWeight)) {
        sum_w.round() as usize
    } else {
        n
    };

    Ok(FittedRegression {
        kind: ModelKind::Ologit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: effective_n,
        df_m: k_x,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col,
        offset_is_log: false,
        categories,
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_mlogit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    base_outcome_opt: Option<f64>,
    vce: VceMode,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let k_per_eq = terms.len() + if noconstant { 0 } else { 1 };
    if k_per_eq == 0 {
        return Err("mlogit requires at least one regressor or constant".to_string());
    }

    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(k_per_eq);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y_raw.push(yv);
        w_vec.push(wv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y_raw.len();
    if n < 3 {
        return Err("insufficient observations".to_string());
    }

    let mut categories: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !categories.iter().any(|&c| (c - yv).abs() < 1e-9) {
            categories.push(yv);
        }
    }
    categories.sort_by(|a, b| a.total_cmp(b));
    let n_cats = categories.len();
    if n_cats < 2 {
        return Err("mlogit: outcome does not vary".to_string());
    }

    let mut cat_w = vec![0.0; n_cats];
    let mut sum_w = 0.0;
    for i in 0..n {
        let pos = categories
            .iter()
            .position(|&c| (c - y_raw[i]).abs() < 1e-9)
            .unwrap();
        cat_w[pos] += w_vec[i];
        sum_w += w_vec[i];
    }

    let base_idx = if let Some(req) = base_outcome_opt {
        categories
            .iter()
            .position(|&c| (c - req).abs() < 1e-9)
            .ok_or_else(|| format!("baseoutcome({req}) not found in {depvar_name}"))?
    } else {
        // Default: most frequent outcome (tie-break smallest value)
        let mut best_idx = 0;
        let mut best_w = cat_w[0];
        for (idx, &cw) in cat_w.iter().enumerate().skip(1) {
            if cw > best_w {
                best_w = cw;
                best_idx = idx;
            }
        }
        best_idx
    };
    let base_outcome = categories[base_idx];
    let non_base: Vec<f64> = categories
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != base_idx)
        .map(|(_, &c)| c)
        .collect();
    let n_eq = non_base.len();

    // Map each observation to Some(eq_idx) if non-base, None if base
    let y_eq: Vec<Option<usize>> = y_raw
        .iter()
        .map(|&yv| {
            if (yv - base_outcome).abs() < 1e-9 {
                None
            } else {
                non_base.iter().position(|&c| (c - yv).abs() < 1e-9)
            }
        })
        .collect();

    let ll_0: f64 = if !noconstant {
        cat_w
            .iter()
            .filter(|&&cw| cw > 0.0)
            .map(|&cw| cw * (cw / sum_w).ln())
            .sum()
    } else {
        -sum_w * (n_cats as f64).ln()
    };

    // Collinearity detection on X putting _cons first
    let mut qr_order: Vec<usize> = Vec::with_capacity(k_per_eq);
    if !noconstant {
        qr_order.push(k_per_eq - 1);
        qr_order.extend(0..(k_per_eq - 1));
    } else {
        qr_order.extend(0..k_per_eq);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    if k_act == 0 {
        return Err("mlogit: all regressors are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let d_act = n_eq * k_act;
    let mut beta_sub = vec![0.0; d_act];
    if !noconstant {
        if let Some(cpos) = active_cols.iter().position(|&c| c == k_per_eq - 1) {
            let base_w = cat_w[base_idx].max(1e-12);
            for (m, &cat_val) in non_base.iter().enumerate() {
                let cidx = categories
                    .iter()
                    .position(|&c| (c - cat_val).abs() < 1e-9)
                    .unwrap();
                beta_sub[m * k_act + cpos] = (cat_w[cidx].max(1e-12) / base_w).ln();
            }
        }
    }

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        let mut etas = vec![0.0; n_eq];
        for i in 0..n {
            let mut max_eta = 0.0_f64;
            for m in 0..n_eq {
                let mut e = 0.0;
                for j in 0..k_act {
                    e += x_sub[i][j] * b[m * k_act + j];
                }
                if e > max_eta {
                    max_eta = e;
                }
                etas[m] = e;
            }
            let mut denom = (-max_eta).exp();
            for m in 0..n_eq {
                denom += (etas[m] - max_eta).exp();
            }
            let log_denom = max_eta + denom.ln();
            let chosen_eta = match y_eq[i] {
                Some(m) => etas[m],
                None => 0.0,
            };
            ll += w_vec[i] * (chosen_eta - log_denom);
        }
        ll
    };

    let mut current_ll = eval_ll(&beta_sub);
    let mut converged = false;
    let mut probs = vec![0.0; n_eq];
    for _iter in 0..80 {
        let mut grad = vec![0.0; d_act];
        let mut hess = vec![vec![0.0; d_act]; d_act];
        for i in 0..n {
            let wi = w_vec[i];
            let mut max_eta = 0.0_f64;
            for m in 0..n_eq {
                let mut e = 0.0;
                for j in 0..k_act {
                    e += x_sub[i][j] * beta_sub[m * k_act + j];
                }
                if e > max_eta {
                    max_eta = e;
                }
                probs[m] = e;
            }
            let mut denom = (-max_eta).exp();
            for m in 0..n_eq {
                let ex = (probs[m] - max_eta).exp();
                probs[m] = ex;
                denom += ex;
            }
            for m in 0..n_eq {
                probs[m] /= denom;
            }
            for m in 0..n_eq {
                let ind = if y_eq[i] == Some(m) { 1.0 } else { 0.0 };
                let s = wi * (ind - probs[m]);
                let m_off = m * k_act;
                for j in 0..k_act {
                    grad[m_off + j] += s * x_sub[i][j];
                }
                for l in m..n_eq {
                    let h_ml = wi * probs[m] * (if m == l { 1.0 } else { 0.0 } - probs[l]);
                    let l_off = l * k_act;
                    for j in 0..k_act {
                        let xij = x_sub[i][j];
                        for k in 0..k_act {
                            hess[m_off + j][l_off + k] += h_ml * xij * x_sub[i][k];
                        }
                    }
                }
            }
        }
        for r in 0..d_act {
            for c in 0..r {
                hess[r][c] = hess[c][r];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_beta = beta_sub.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..d_act {
                next_beta[j] = beta_sub[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_beta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        beta_sub = next_beta;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || ll_diff < 1e-12 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err("mlogit did not converge".to_string());
    }

    // Final negative Hessian and per-observation scores
    let mut hess_sub = vec![vec![0.0; d_act]; d_act];
    let mut obs_scores = vec![vec![0.0; d_act]; n];
    for i in 0..n {
        let wi = w_vec[i];
        let mut max_eta = 0.0_f64;
        for m in 0..n_eq {
            let mut e = 0.0;
            for j in 0..k_act {
                e += x_sub[i][j] * beta_sub[m * k_act + j];
            }
            if e > max_eta {
                max_eta = e;
            }
            probs[m] = e;
        }
        let mut denom = (-max_eta).exp();
        for m in 0..n_eq {
            let ex = (probs[m] - max_eta).exp();
            probs[m] = ex;
            denom += ex;
        }
        for m in 0..n_eq {
            probs[m] /= denom;
        }
        for m in 0..n_eq {
            let ind = if y_eq[i] == Some(m) { 1.0 } else { 0.0 };
            let s = wi * (ind - probs[m]);
            let m_off = m * k_act;
            for j in 0..k_act {
                obs_scores[i][m_off + j] = s * x_sub[i][j];
            }
            for l in m..n_eq {
                let h_ml = wi * probs[m] * (if m == l { 1.0 } else { 0.0 } - probs[l]);
                let l_off = l * k_act;
                for j in 0..k_act {
                    let xij = x_sub[i][j];
                    for k in 0..k_act {
                        hess_sub[m_off + j][l_off + k] += h_ml * xij * x_sub[i][k];
                    }
                }
            }
        }
    }
    for r in 0..d_act {
        for c in 0..r {
            hess_sub[r][c] = hess_sub[c][r];
        }
    }
    let bread_sub = invert_matrix(&hess_sub)?;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    // Expand back to full n_eq * k_per_eq
    let d_full = n_eq * k_per_eq;
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for m in 0..n_eq {
        for (ai, &orig_i) in active_cols.iter().enumerate() {
            let sub_i = m * k_act + ai;
            let full_i = m * k_per_eq + orig_i;
            coefs[full_i] = beta_sub[sub_i];
            for l in 0..n_eq {
                for (aj, &orig_j) in active_cols.iter().enumerate() {
                    let sub_j = l * k_act + aj;
                    let full_j = l * k_per_eq + orig_j;
                    vcov[full_i][full_j] = vcov_sub[sub_i][sub_j];
                }
            }
        }
    }
    let ses = diag_sqrt(&vcov);

    let mut eq_term_names = Vec::with_capacity(d_full);
    for &cat_val in &non_base {
        let cat_lbl = if (cat_val - cat_val.round()).abs() < 1e-9 {
            format!("{}", cat_val.round() as i64)
        } else {
            format!("{cat_val}")
        };
        for t in &term_names {
            eq_term_names.push(format!("{cat_lbl}:{t}"));
        }
        if !noconstant {
            eq_term_names.push(format!("{cat_lbl}:_cons"));
        }
    }

    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let effective_n = if matches!(weights.map(|w| w.kind), Some(WeightKind::FWeight)) {
        sum_w.round() as usize
    } else {
        n
    };
    let df_per_eq = if noconstant {
        k_act
    } else {
        k_act.saturating_sub(1)
    };

    Ok(FittedRegression {
        kind: ModelKind::Mlogit,
        depvar_col,
        depvar_name,
        term_names: eq_term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: effective_n,
        df_m: n_eq * df_per_eq,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories,
        base_outcome: Some(base_outcome),
        extra_e: HashMap::new(),
    })
}

/// Digamma function psi(x) = d/dx ln(Gamma(x)), accurate to ~1e-14 for x > 0.
fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 7.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result
        + x.ln()
        - 0.5 * inv
        - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 / 240.0)))
}

/// Numerically stable log(Phi(z)) = ln(normal_cdf(z)) for all finite z.
fn ln_normal_cdf(z: f64) -> f64 {
    if z > -6.0 {
        normal_cdf(z).max(1e-300).ln()
    } else {
        // Asymptotic expansion: Phi(z) ≈ phi(z) / |z| * (1 - 1/z^2 + 3/z^4 - 15/z^6)
        let inv_z2 = 1.0 / (z * z);
        let series = 1.0 - inv_z2 + 3.0 * inv_z2 * inv_z2 - 15.0 * inv_z2 * inv_z2 * inv_z2;
        -0.5 * (2.0 * std::f64::consts::PI).ln() - 0.5 * z * z - (-z).ln() + series.max(1e-12).ln()
    }
}

/// Numerically stable inverse Mills ratio phi(z) / Phi(z) for all finite z.
fn inv_mills(z: f64) -> f64 {
    if z > -6.0 {
        normal_pdf(z) / normal_cdf(z).max(1e-300)
    } else {
        // Asymptotic: phi(z)/Phi(z) ≈ -z - 1/z + 2/z^3
        -z - 1.0 / z + 2.0 / (z * z * z)
    }
}

type MleOptResult = (Vec<f64>, f64, Vec<Vec<f64>>);

/// Generic damped Newton-Raphson optimizer using exact analytical gradient +
/// central-difference Jacobian of the analytical gradient (accurate to ~1e-10).
#[allow(clippy::needless_range_loop)]
fn optimize_mle_nr<F, G>(
    init: Vec<f64>,
    eval_ll: &F,
    eval_grad: &G,
    max_iter: usize,
) -> Result<MleOptResult, String>
where
    F: Fn(&[f64]) -> f64,
    G: Fn(&[f64]) -> Vec<f64>,
{
    let d = init.len();
    let mut theta = init;
    let mut current_ll = eval_ll(&theta);
    if !current_ll.is_finite() {
        return Err("MLE initialization failed: non-finite log-likelihood".to_string());
    }

    let compute_neg_hess = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut h = vec![vec![0.0; d]; d];
        let mut t_plus = th.to_vec();
        let mut t_minus = th.to_vec();
        for j in 0..d {
            let eps = 1e-6 * th[j].abs().max(1.0);
            t_plus[j] = th[j] + eps;
            t_minus[j] = th[j] - eps;
            let gp = eval_grad(&t_plus);
            let gm = eval_grad(&t_minus);
            t_plus[j] = th[j];
            t_minus[j] = th[j];
            for i in 0..d {
                h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
            }
        }
        // Symmetrize
        for i in 0..d {
            for j in (i + 1)..d {
                let avg = 0.5 * (h[i][j] + h[j][i]);
                h[i][j] = avg;
                h[j][i] = avg;
            }
        }
        h
    };

    for _iter in 0..max_iter {
        let grad = eval_grad(&theta);
        let grad_norm = grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if grad_norm < 1e-9 {
            let neg_h = compute_neg_hess(&theta);
            return Ok((theta, current_ll, neg_h));
        }
        let neg_h = compute_neg_hess(&theta);
        // Solve with Levenberg-Marquardt damping if Hessian is not positive definite along grad
        let mut step = None;
        let mut damp = 0.0_f64;
        for _ in 0..10 {
            let mut h_try = neg_h.clone();
            if damp > 0.0 {
                for j in 0..d {
                    h_try[j][j] += damp * h_try[j][j].abs().max(1.0);
                }
            }
            if let Ok(s) = solve_linear_system(&h_try, &grad) {
                let directional: f64 = s.iter().zip(&grad).map(|(a, b)| a * b).sum();
                if directional > 0.0 && s.iter().all(|v| v.is_finite()) {
                    step = Some(s);
                    break;
                }
            }
            damp = if damp == 0.0 { 1e-4 } else { damp * 10.0 };
        }
        let step = step.unwrap_or_else(|| {
            let scale = 1.0 / grad_norm.max(1.0);
            grad.iter().map(|&g| g * scale).collect()
        });
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_theta = theta.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-8 {
            for j in 0..d {
                next_theta[j] = theta[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_theta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        theta = next_theta;
        current_ll = next_ll;
        if max_step * alpha < 1e-9 || (ll_diff < 1e-12 && grad_norm < 1e-5) {
            break;
        }
    }
    let neg_h = compute_neg_hess(&theta);
    Ok((theta, current_ll, neg_h))
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_nbreg_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    // First fit Poisson model for warm start and LR test of alpha = 0
    let pois = fit_poisson_mle(
        dataset,
        depvar_col,
        depvar_name.clone(),
        term_names.clone(),
        terms.clone(),
        row_indices,
        noconstant,
        VceMode::Oim,
        weights,
        offset_col,
        offset_is_log,
    )?;

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv < 0.0 {
            return Err("nbreg: depvar must be greater than or equal to zero".to_string());
        }
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        let ov = if let Some(ocol) = offset_col {
            let Some(raw) = cells[ocol].as_number() else {
                continue;
            };
            if offset_is_log {
                if raw <= 0.0 {
                    continue;
                }
                raw.ln()
            } else {
                raw
            }
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y.len();
    if n <= p + 1 {
        return Err("insufficient observations".to_string());
    }
    let ln_fact: Vec<f64> = y.iter().map(|&yi| ln_gamma(yi + 1.0)).collect();

    // Active columns (collinearity removal, _cons first)
    let mut qr_order: Vec<usize> = Vec::with_capacity(p);
    if !noconstant {
        qr_order.push(p - 1);
        qr_order.extend(0..(p - 1));
    } else {
        qr_order.extend(0..p);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let eval_nb2_ll = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> f64 {
        let lnalpha = th[k_b];
        if !(-20.0..=15.0).contains(&lnalpha) {
            return f64::NEG_INFINITY;
        }
        let alpha = lnalpha.exp();
        let r = 1.0 / alpha;
        let lg_r = ln_gamma(r);
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            if !(-30.0..=30.0).contains(&eta) {
                return f64::NEG_INFINITY;
            }
            let mu = eta.exp();
            let p_r = r / (r + mu);
            let p_m = mu / (r + mu);
            ll += w_vec[i]
                * (ln_gamma(y[i] + r) - lg_r - ln_fact[i] + r * p_r.ln() + y[i] * p_m.ln());
        }
        ll
    };

    let eval_nb2_scores = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> Vec<Vec<f64>> {
        let lnalpha = th[k_b];
        let alpha = lnalpha.exp();
        let r = 1.0 / alpha;
        let psi_r = digamma(r);
        let mut scores = vec![vec![0.0; k_b + 1]; n];
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            let mu = eta.clamp(-30.0, 30.0).exp();
            let d_eta = w_vec[i] * (y[i] - mu) / (1.0 + alpha * mu);
            for j in 0..k_b {
                scores[i][j] = d_eta * x_use[i][j];
            }
            let d_lna = -w_vec[i]
                * r
                * (digamma(y[i] + r) - psi_r + (r / (r + mu)).ln() + 1.0
                    - (y[i] + r) / (r + mu));
            scores[i][k_b] = d_lna;
        }
        scores
    };

    // Constant-only NB2 model for ll_0
    let x_const = vec![vec![1.0]; n];
    let sum_w: f64 = w_vec.iter().sum();
    let sum_wy: f64 = y.iter().zip(&w_vec).map(|(&yi, &wi)| wi * yi).sum();
    let sum_wo: f64 = o_vec.iter().zip(&w_vec).map(|(&oi, &wi)| wi * oi.exp()).sum();
    let init0 = vec![(sum_wy / sum_wo.max(1e-12)).max(1e-8).ln(), 0.0];
    let (_, ll_0, _) = optimize_mle_nr(
        init0,
        &|th| eval_nb2_ll(th, &x_const, 1),
        &|th| {
            let sc = eval_nb2_scores(th, &x_const, 1);
            let mut g = vec![0.0; 2];
            for row in &sc {
                g[0] += row[0];
                g[1] += row[1];
            }
            g
        },
        60,
    )?;

    // Full NB2 model initialized from Poisson coefficients
    let mut init_full = Vec::with_capacity(k_act + 1);
    for &c in &active_cols {
        init_full.push(pois.coefs[c]);
    }
    init_full.push(0.0); // lnalpha = 0 => alpha = 1
    let (theta_sub, current_ll, neg_h_sub) = optimize_mle_nr(
        init_full,
        &|th| eval_nb2_ll(th, &x_sub, k_act),
        &|th| {
            let sc = eval_nb2_scores(th, &x_sub, k_act);
            let mut g = vec![0.0; k_act + 1];
            for row in &sc {
                for j in 0..=k_act {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread_sub = invert_matrix(&neg_h_sub)?;
    let obs_scores = eval_nb2_scores(&theta_sub, &x_sub, k_act);
    let d_act = k_act + 1;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    // Expand to full p + 1 vector: [terms..., (_cons), /lnalpha]
    let d_full = p + 1;
    let mut full_map = active_cols.clone();
    full_map.push(p);
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta_sub[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/lnalpha".to_string());

    let alpha = theta_sub[k_act].exp();
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let ll_c = pois.ll.unwrap_or(0.0);
    let chi2_c = (2.0 * (current_ll - ll_c)).max(0.0);
    let mut extra_e = HashMap::new();
    extra_e.insert("alpha".to_string(), Cell::Number(alpha));
    extra_e.insert("ll_c".to_string(), Cell::Number(ll_c));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    let effective_n = if matches!(weights.map(|w| w.kind), Some(WeightKind::FWeight)) {
        sum_w.round() as usize
    } else {
        n
    };

    Ok(FittedRegression {
        kind: ModelKind::Nbreg,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: effective_n,
        df_m: if noconstant { k_act } else { k_act.saturating_sub(1) },
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_tobit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    ll_limit: Option<f64>,
    ul_limit: Option<f64>,
    vce: VceMode,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        w_vec.push(wv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y.len();
    if n <= p + 1 {
        return Err("insufficient observations".to_string());
    }

    let mut n_lc = 0usize;
    let mut n_rc = 0usize;
    let mut n_unc = 0usize;
    // Censored status: -1 = left, 0 = uncensored, 1 = right
    let cens: Vec<i8> = y
        .iter()
        .map(|&yv| {
            if let Some(l) = ll_limit {
                if yv <= l {
                    n_lc += 1;
                    return -1;
                }
            }
            if let Some(u) = ul_limit {
                if yv >= u {
                    n_rc += 1;
                    return 1;
                }
            }
            n_unc += 1;
            0
        })
        .collect();

    // Active columns
    let mut qr_order: Vec<usize> = Vec::with_capacity(p);
    if !noconstant {
        qr_order.push(p - 1);
        qr_order.extend(0..(p - 1));
    } else {
        qr_order.extend(0..p);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let eval_tobit_ll = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> f64 {
        let sigma = th[k_b];
        if !sigma.is_finite() || sigma <= 1e-8 {
            return f64::NEG_INFINITY;
        }
        let ln_sig = sigma.ln();
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            let li = match cens[i] {
                -1 => ln_normal_cdf((ll_limit.unwrap() - eta) / sigma),
                1 => ln_normal_cdf((eta - ul_limit.unwrap()) / sigma),
                _ => {
                    let z = (y[i] - eta) / sigma;
                    -half_ln_2pi - ln_sig - 0.5 * z * z
                }
            };
            ll += w_vec[i] * li;
        }
        ll
    };

    let eval_tobit_scores = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> Vec<Vec<f64>> {
        let sigma = th[k_b];
        let mut scores = vec![vec![0.0; k_b + 1]; n];
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            let (d_eta, d_sig) = match cens[i] {
                -1 => {
                    let a = (ll_limit.unwrap() - eta) / sigma;
                    let m = inv_mills(a);
                    (-m / sigma, -m * a / sigma)
                }
                1 => {
                    let b = (eta - ul_limit.unwrap()) / sigma;
                    let m = inv_mills(b);
                    (m / sigma, -m * b / sigma)
                }
                _ => {
                    let z = (y[i] - eta) / sigma;
                    (z / sigma, (z * z - 1.0) / sigma)
                }
            };
            for j in 0..k_b {
                scores[i][j] = w_vec[i] * d_eta * x_use[i][j];
            }
            scores[i][k_b] = w_vec[i] * d_sig;
        }
        scores
    };

    // Constant-only model for ll_0
    let y_mean: f64 = y.iter().sum::<f64>() / (n as f64);
    let y_sd: f64 = (y.iter().map(|&v| (v - y_mean).powi(2)).sum::<f64>() / (n as f64))
        .sqrt()
        .max(1e-3);
    let x_const = vec![vec![1.0]; n];
    let (_, ll_0, _) = optimize_mle_nr(
        vec![y_mean, y_sd],
        &|th| eval_tobit_ll(th, &x_const, 1),
        &|th| {
            let sc = eval_tobit_scores(th, &x_const, 1);
            let mut g = vec![0.0; 2];
            for row in &sc {
                g[0] += row[0];
                g[1] += row[1];
            }
            g
        },
        60,
    )?;

    // OLS warm start for full model
    let (ols_b, _, _) = solve_ols_qr(x_sub.clone(), y.clone());
    let mut rss = 0.0;
    for i in 0..n {
        let pred: f64 = x_sub[i].iter().zip(&ols_b).map(|(a, b)| a * b).sum();
        rss += (y[i] - pred).powi(2);
    }
    let init_sig = (rss / (n as f64)).sqrt().max(1e-3);
    let mut init_full = ols_b;
    init_full.push(init_sig);

    let (theta_sub, current_ll, neg_h_sub) = optimize_mle_nr(
        init_full,
        &|th| eval_tobit_ll(th, &x_sub, k_act),
        &|th| {
            let sc = eval_tobit_scores(th, &x_sub, k_act);
            let mut g = vec![0.0; k_act + 1];
            for row in &sc {
                for j in 0..=k_act {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread_sub = invert_matrix(&neg_h_sub)?;
    let obs_scores = eval_tobit_scores(&theta_sub, &x_sub, k_act);
    let d_act = k_act + 1;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    let d_full = p + 1;
    let mut full_map = active_cols.clone();
    full_map.push(p);
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta_sub[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/sigma".to_string());

    let df_m = if noconstant { k_act } else { k_act.saturating_sub(1) };
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("N_unc".to_string(), Cell::Number(n_unc as f64));
    extra_e.insert("N_lc".to_string(), Cell::Number(n_lc as f64));
    extra_e.insert("N_rc".to_string(), Cell::Number(n_rc as f64));

    Ok(FittedRegression {
        kind: ModelKind::Tobit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m,
        df_r: n.saturating_sub(df_m),
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_heckman(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    sel_depvar_col: Option<usize>,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    twostep: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len() + if noconstant { 0 } else { 1 };
    let pz = z_terms.len() + 1;

    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<Option<f64>> = Vec::new();
    let mut sel_flags: Vec<bool> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut zrow = Vec::with_capacity(pz);
        let mut z_ok = true;
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zrow.push(v);
            } else {
                z_ok = false;
                break;
            }
        }
        if !z_ok {
            continue;
        }
        zrow.push(1.0);

        let y_opt = cells[depvar_col].as_number();
        let is_selected = if let Some(scol) = sel_depvar_col {
            match cells[scol].as_number() {
                Some(v) => v != 0.0 && y_opt.is_some(),
                None => continue,
            }
        } else {
            y_opt.is_some()
        };

        let mut xrow = vec![0.0; px];
        if is_selected {
            let mut x_ok = true;
            for (j, t) in x_terms.iter().enumerate() {
                if let Some(v) = t.eval(cells) {
                    xrow[j] = v;
                } else {
                    x_ok = false;
                    break;
                }
            }
            if !x_ok {
                continue;
            }
            if !noconstant {
                xrow[px - 1] = 1.0;
            }
        }

        x_rows.push(xrow);
        z_rows.push(zrow);
        y_vals.push(if is_selected { y_opt } else { None });
        sel_flags.push(is_selected);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_sel = sel_flags.iter().filter(|&&s| s).count();
    let n_nonsel = n - n_sel;
    if n_sel <= px || n_nonsel == 0 {
        return Err("heckman: insufficient selected or nonselected observations".to_string());
    }

    // Step 1: First-stage Probit of sel_flags on z_rows
    let eval_probit_ll = |g: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
            ll += if sel_flags[i] {
                ln_normal_cdf(zg)
            } else {
                ln_normal_cdf(-zg)
            };
        }
        ll
    };
    let eval_probit_grad = |g: &[f64]| -> Vec<f64> {
        let mut grad = vec![0.0; pz];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
            let s = if sel_flags[i] {
                inv_mills(zg)
            } else {
                -inv_mills(-zg)
            };
            for j in 0..pz {
                grad[j] += s * z_rows[i][j];
            }
        }
        grad
    };
    let p_bar = (n_sel as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let mut init_g = vec![0.0; pz];
    init_g[pz - 1] = normal_inv_cdf(p_bar);
    let (gamma_hat, _, neg_h_g) = optimize_mle_nr(init_g, &eval_probit_ll, &eval_probit_grad, 60)?;
    let v_gamma = invert_matrix(&neg_h_g)?;

    // Step 2: Inverse Mills ratio on selected observations + OLS on [X, lambda]
    let mut w_mat: Vec<Vec<f64>> = Vec::with_capacity(n_sel);
    let mut y_sel: Vec<f64> = Vec::with_capacity(n_sel);
    let mut z_sel: Vec<Vec<f64>> = Vec::with_capacity(n_sel);
    let mut delta_sel: Vec<f64> = Vec::with_capacity(n_sel);
    for i in 0..n {
        if !sel_flags[i] {
            continue;
        }
        let zg: f64 = z_rows[i].iter().zip(&gamma_hat).map(|(a, b)| a * b).sum();
        let lam = inv_mills(zg);
        let delta = lam * (lam + zg);
        let mut wrow = x_rows[i].clone();
        wrow.push(lam);
        w_mat.push(wrow);
        y_sel.push(y_vals[i].unwrap());
        z_sel.push(z_rows[i].clone());
        delta_sel.push(delta);
    }

    let (b_twostep, _, _) = solve_ols_qr(w_mat.clone(), y_sel.clone());
    let beta_ts = b_twostep[..px].to_vec();
    let lambda_ts = b_twostep[px];
    let mut rss_ts = 0.0;
    for i in 0..n_sel {
        let pred: f64 = w_mat[i].iter().zip(&b_twostep).map(|(a, b)| a * b).sum();
        rss_ts += (y_sel[i] - pred).powi(2);
    }
    let mean_delta = delta_sel.iter().sum::<f64>() / (n_sel as f64);
    let sigma2_ts = (rss_ts / (n_sel as f64) + lambda_ts * lambda_ts * mean_delta).max(1e-8);
    let sigma_ts = sigma2_ts.sqrt();
    let rho_ts = (lambda_ts / sigma_ts).clamp(-0.99, 0.99);

    if twostep {
        // Exact Heckman (1979) two-step VCE for [beta, lambda]
        let pw = px + 1;
        let mut wtw = vec![vec![0.0; pw]; pw];
        let mut w_imrd_w = vec![vec![0.0; pw]; pw];
        let mut w_d_z = vec![vec![0.0; pz]; pw];
        let rho2 = rho_ts * rho_ts;
        for i in 0..n_sel {
            let d_i = delta_sel[i];
            let factor = 1.0 - rho2 * d_i;
            for j in 0..pw {
                for k in 0..pw {
                    wtw[j][k] += w_mat[i][j] * w_mat[i][k];
                    w_imrd_w[j][k] += factor * w_mat[i][j] * w_mat[i][k];
                }
                for l in 0..pz {
                    w_d_z[j][l] += d_i * w_mat[i][j] * z_sel[i][l];
                }
            }
        }
        let wtw_inv = invert_matrix(&wtw)?;
        // Q = rho^2 * (W' D Z) * V_gamma * (Z' D W)
        let mut tmp_q = vec![vec![0.0; pz]; pw];
        for j in 0..pw {
            for l in 0..pz {
                let mut s = 0.0;
                for m in 0..pz {
                    s += w_d_z[j][m] * v_gamma[m][l];
                }
                tmp_q[j][l] = s;
            }
        }
        let mut mid = w_imrd_w;
        for j in 0..pw {
            for k in 0..pw {
                let mut qjk = 0.0;
                for l in 0..pz {
                    qjk += tmp_q[j][l] * w_d_z[k][l];
                }
                mid[j][k] += rho2 * qjk;
            }
        }
        let v_w = sandwich_matrix(&wtw_inv, &mid, sigma2_ts);

        // Assemble full parameter vector: [beta..., select:gamma..., mills:lambda]
        let d_full = px + pz + 1;
        let mut coefs = Vec::with_capacity(d_full);
        coefs.extend_from_slice(&beta_ts);
        coefs.extend_from_slice(&gamma_hat);
        coefs.push(lambda_ts);

        let mut vcov = vec![vec![0.0; d_full]; d_full];
        for j in 0..px {
            for k in 0..px {
                vcov[j][k] = v_w[j][k];
            }
            vcov[j][px + pz] = v_w[j][px];
            vcov[px + pz][j] = v_w[px][j];
        }
        vcov[px + pz][px + pz] = v_w[px][px];
        for j in 0..pz {
            for k in 0..pz {
                vcov[px + j][px + k] = v_gamma[j][k];
            }
        }
        let ses = diag_sqrt(&vcov);

        let mut full_names = x_term_names;
        if !noconstant {
            full_names.push("_cons".to_string());
        }
        for zname in &z_term_names {
            full_names.push(format!("select:{zname}"));
        }
        full_names.push("select:_cons".to_string());
        full_names.push("mills:lambda".to_string());

        let mut extra_e = HashMap::new();
        extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
        extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
        extra_e.insert("rho".to_string(), Cell::Number(rho_ts));
        extra_e.insert("sigma".to_string(), Cell::Number(sigma_ts));
        extra_e.insert("lambda".to_string(), Cell::Number(lambda_ts));
        extra_e.insert("method".to_string(), Cell::String("twostep".to_string()));

        return Ok(FittedRegression {
            kind: ModelKind::Heckman,
            depvar_col,
            depvar_name,
            term_names: full_names,
            terms: x_terms,
            coefs,
            ses,
            vcov,
            noconstant,
            sample_mask,
            n_obs: n,
            df_m: if noconstant { px } else { px.saturating_sub(1) },
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: px + pz + 1,
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        });
    }

    // Full MLE: theta = [beta (px), gamma (pz), athrho, lnsigma]
    let d_mle = px + pz + 2;
    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let eval_heck_ll = |th: &[f64]| -> f64 {
        let athrho = th[px + pz];
        let lnsig = th[px + pz + 1];
        if athrho.abs() > 12.0 || !(-15.0..=15.0).contains(&lnsig) {
            return f64::NEG_INFINITY;
        }
        let rho = athrho.tanh();
        let sigma = lnsig.exp();
        let denom = (1.0 - rho * rho).max(1e-12).sqrt();
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let u = (y_vals[i].unwrap() - xb) / sigma;
                let v = (zg + rho * u) / denom;
                ll += -half_ln_2pi - lnsig - 0.5 * u * u + ln_normal_cdf(v);
            } else {
                ll += ln_normal_cdf(-zg);
            }
        }
        ll
    };

    let eval_heck_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let athrho = th[px + pz];
        let lnsig = th[px + pz + 1];
        let rho = athrho.tanh();
        let sigma = lnsig.exp();
        let one_m_r2 = (1.0 - rho * rho).max(1e-12);
        let denom = one_m_r2.sqrt();
        // d(rho)/d(athrho) = 1 - rho^2
        let mut scores = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let u = (y_vals[i].unwrap() - xb) / sigma;
                let v = (zg + rho * u) / denom;
                let m = inv_mills(v);
                // dl/d(xb) = u/sigma - m * rho / (sigma * denom)
                let d_xb = (u - m * rho / denom) / sigma;
                for j in 0..px {
                    scores[i][j] = d_xb * x_rows[i][j];
                }
                // dl/d(zg) = m / denom
                let d_zg = m / denom;
                for j in 0..pz {
                    scores[i][px + j] = d_zg * z_rows[i][j];
                }
                // dv/d(rho) = (u + rho * zg) / (1 - rho^2)^(3/2), times d(rho)/d(athrho) = (1 - rho^2)
                // => dv/d(athrho) = (u + rho * zg) / denom
                scores[i][px + pz] = m * (u + rho * zg) / denom;
                // du/d(lnsig) = -u => dl/d(lnsig) = -1 + u^2 - m * rho * u / denom
                scores[i][px + pz + 1] = -1.0 + u * u - m * rho * u / denom;
            } else {
                let m_neg = inv_mills(-zg);
                for j in 0..pz {
                    scores[i][px + j] = -m_neg * z_rows[i][j];
                }
            }
        }
        scores
    };

    let mut init_mle = Vec::with_capacity(d_mle);
    init_mle.extend_from_slice(&beta_ts);
    init_mle.extend_from_slice(&gamma_hat);
    init_mle.push(rho_ts.clamp(-0.95, 0.95).atanh());
    init_mle.push(sigma_ts.ln());

    let (theta_mle, current_ll, neg_h) = optimize_mle_nr(
        init_mle,
        &eval_heck_ll,
        &|th| {
            let sc = eval_heck_scores(th);
            let mut g = vec![0.0; d_mle];
            for row in &sc {
                for j in 0..d_mle {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_scores = eval_heck_scores(&theta_mle);

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for s in &obs_scores {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cluster_scores.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = x_term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    for zname in &z_term_names {
        full_names.push(format!("select:{zname}"));
    }
    full_names.push("select:_cons".to_string());
    full_names.push("/athrho".to_string());
    full_names.push("/lnsigma".to_string());

    let rho = theta_mle[px + pz].tanh();
    let sigma = theta_mle[px + pz + 1].exp();
    let lambda = rho * sigma;

    // Wald chi2 for outcome slopes = 0
    let k_slopes = if noconstant { px } else { px.saturating_sub(1) };
    let chi2_opt = if k_slopes > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; k_slopes];
        for j in 0..k_slopes {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&theta_mle, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
    extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("sigma".to_string(), Cell::Number(sigma));
    extra_e.insert("lambda".to_string(), Cell::Number(lambda));
    extra_e.insert("method".to_string(), Cell::String("ml".to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Heckman,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta_mle,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: k_slopes,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: None,
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_stcox(
    dataset: &Dataset,
    t_col: usize,
    t0_col: Option<usize>,
    d_col: usize,
    st_col: Option<usize>,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    efron: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len();
    if p == 0 {
        return Err("stcox requires at least one covariate".to_string());
    }

    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut t_vec: Vec<f64> = Vec::new();
    let mut t0_vec: Vec<f64> = Vec::new();
    let mut d_vec: Vec<bool> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        if let Some(sc) = st_col {
            if cells[sc].as_number().unwrap_or(0.0) == 0.0 {
                continue;
            }
        }
        let Some(tv) = cells[t_col].as_number() else {
            continue;
        };
        let t0v = if let Some(c0) = t0_col {
            cells[c0].as_number().unwrap_or(0.0)
        } else {
            0.0
        };
        if tv <= t0v {
            continue;
        }
        let Some(dv) = cells[d_col].as_number() else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        x.push(xrow);
        t_vec.push(tv);
        t0_vec.push(t0v);
        d_vec.push(dv != 0.0);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_fail = d_vec.iter().filter(|&&f| f).count();
    if n < 2 || n_fail == 0 {
        return Err("stcox: insufficient observations or no failures".to_string());
    }
    let total_risk: f64 = t_vec.iter().zip(&t0_vec).map(|(t, t0)| t - t0).sum();

    let mut fail_times: Vec<f64> = Vec::new();
    for i in 0..n {
        if d_vec[i] && !fail_times.iter().any(|&ft| (ft - t_vec[i]).abs() < 1e-12) {
            fail_times.push(t_vec[i]);
        }
    }
    fail_times.sort_by(|a, b| a.total_cmp(b));

    let mut events_at: Vec<Vec<usize>> = Vec::with_capacity(fail_times.len());
    let mut risk_at: Vec<Vec<usize>> = Vec::with_capacity(fail_times.len());
    for &ft in &fail_times {
        let ev: Vec<usize> = (0..n)
            .filter(|&i| d_vec[i] && (t_vec[i] - ft).abs() < 1e-12)
            .collect();
        let rk: Vec<usize> = (0..n)
            .filter(|&i| t0_vec[i] < ft && t_vec[i] >= ft - 1e-12)
            .collect();
        events_at.push(ev);
        risk_at.push(rk);
    }

    let eval_cox_ll = |b: &[f64]| -> f64 {
        let mut ex = vec![0.0; n];
        let mut eta = vec![0.0; n];
        for i in 0..n {
            let mut e = 0.0;
            for j in 0..p {
                e += x[i][j] * b[j];
            }
            if e.abs() > 40.0 {
                return f64::NEG_INFINITY;
            }
            eta[i] = e;
            ex[i] = e.exp();
        }
        let mut ll = 0.0;
        for k in 0..fail_times.len() {
            let ev = &events_at[k];
            let rk = &risk_at[k];
            let dk = ev.len();
            let sum_r: f64 = rk.iter().map(|&i| ex[i]).sum();
            let sum_d: f64 = ev.iter().map(|&i| ex[i]).sum();
            for &i in ev {
                ll += eta[i];
            }
            if !efron || dk == 1 {
                ll -= (dk as f64) * sum_r.ln();
            } else {
                for l in 0..dk {
                    let denom = sum_r - ((l as f64) / (dk as f64)) * sum_d;
                    if denom <= 0.0 {
                        return f64::NEG_INFINITY;
                    }
                    ll -= denom.ln();
                }
            }
        }
        ll
    };

    let eval_cox_grad_hess = |b: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>) {
        let mut ex = vec![0.0; n];
        for i in 0..n {
            let mut e = 0.0;
            for j in 0..p {
                e += x[i][j] * b[j];
            }
            ex[i] = e.clamp(-40.0, 40.0).exp();
        }
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for k in 0..fail_times.len() {
            let ev = &events_at[k];
            let rk = &risk_at[k];
            let dk = ev.len();

            let mut s0_r = 0.0;
            let mut s1_r = vec![0.0; p];
            let mut s2_r = vec![vec![0.0; p]; p];
            for &i in rk {
                let w = ex[i];
                s0_r += w;
                for j in 0..p {
                    let wx = w * x[i][j];
                    s1_r[j] += wx;
                    for m in j..p {
                        s2_r[j][m] += wx * x[i][m];
                    }
                }
            }
            for &i in ev {
                for j in 0..p {
                    grad[j] += x[i][j];
                }
            }
            if !efron || dk == 1 {
                let d_f = dk as f64;
                for j in 0..p {
                    let xbar_j = s1_r[j] / s0_r;
                    grad[j] -= d_f * xbar_j;
                    for m in j..p {
                        let xbar_m = s1_r[m] / s0_r;
                        hess[j][m] += d_f * (s2_r[j][m] / s0_r - xbar_j * xbar_m);
                    }
                }
            } else {
                let mut s0_d = 0.0;
                let mut s1_d = vec![0.0; p];
                let mut s2_d = vec![vec![0.0; p]; p];
                for &i in ev {
                    let w = ex[i];
                    s0_d += w;
                    for j in 0..p {
                        let wx = w * x[i][j];
                        s1_d[j] += wx;
                        for m in j..p {
                            s2_d[j][m] += wx * x[i][m];
                        }
                    }
                }
                for l in 0..dk {
                    let frac = (l as f64) / (dk as f64);
                    let s0 = s0_r - frac * s0_d;
                    for j in 0..p {
                        let xbar_j = (s1_r[j] - frac * s1_d[j]) / s0;
                        grad[j] -= xbar_j;
                        for m in j..p {
                            let xbar_m = (s1_r[m] - frac * s1_d[m]) / s0;
                            let s2_jm = s2_r[j][m] - frac * s2_d[j][m];
                            hess[j][m] += s2_jm / s0 - xbar_j * xbar_m;
                        }
                    }
                }
            }
        }
        for j in 0..p {
            for m in 0..j {
                hess[j][m] = hess[m][j];
            }
        }
        (grad, hess)
    };

    let ll_0 = eval_cox_ll(&vec![0.0; p]);
    let mut beta = vec![0.0; p];
    let mut current_ll = ll_0;
    for _iter in 0..60 {
        let (grad, hess) = eval_cox_grad_hess(&beta);
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut next_b = beta.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..p {
                next_b[j] = beta[j] + alpha * step[j];
            }
            let cand = eval_cox_ll(&next_b);
            if cand.is_finite() && cand >= current_ll - 1e-12 {
                next_ll = cand;
                break;
            }
            alpha *= 0.5;
        }
        let diff = (next_ll - current_ll).abs();
        beta = next_b;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || diff < 1e-12 {
            break;
        }
    }

    let (_, final_hess) = eval_cox_grad_hess(&beta);
    let bread = invert_matrix(&final_hess)?;

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let ex: Vec<f64> = (0..n)
                .map(|i| {
                    x[i].iter()
                        .zip(&beta)
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                        .clamp(-40.0, 40.0)
                        .exp()
                })
                .collect();
            let mut score_res = vec![vec![0.0; p]; n];
            for k in 0..fail_times.len() {
                let ev = &events_at[k];
                let rk = &risk_at[k];
                let dk = ev.len() as f64;
                let mut s0 = 0.0;
                let mut s1 = vec![0.0; p];
                for &i in rk {
                    s0 += ex[i];
                    for j in 0..p {
                        s1[j] += ex[i] * x[i][j];
                    }
                }
                let xbar: Vec<f64> = s1.iter().map(|&v| v / s0).collect();
                for &i in ev {
                    for j in 0..p {
                        score_res[i][j] += x[i][j] - xbar[j];
                    }
                }
                for &i in rk {
                    let dh = dk * ex[i] / s0;
                    for j in 0..p {
                        score_res[i][j] -= dh * (x[i][j] - xbar[j]);
                    }
                }
            }
            if matches!(vce, VceMode::Robust) {
                let mut meat = vec![vec![0.0; p]; p];
                for s in &score_res {
                    for j in 0..p {
                        for m in 0..p {
                            meat[j][m] += s[j] * s[m];
                        }
                    }
                }
                (sandwich_matrix(&bread, &meat, 1.0), None)
            } else {
                let ccol = cluster_col.unwrap();
                let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
                for (i, &row_idx) in est_rows.iter().enumerate() {
                    let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                    let sc = cscores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                    for j in 0..p {
                        sc[j] += score_res[i][j];
                    }
                }
                let g = cscores.len();
                let mut meat = vec![vec![0.0; p]; p];
                for u in cscores.values() {
                    for j in 0..p {
                        for m in 0..p {
                            meat[j][m] += u[j] * u[m];
                        }
                    }
                }
                let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
                (sandwich_matrix(&bread, &meat, scale), Some(g))
            }
        }
    };

    let ses = diag_sqrt(&vcov);
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let mut extra_e = HashMap::new();
    extra_e.insert("N_fail".to_string(), Cell::Number(n_fail as f64));
    extra_e.insert("risk".to_string(), Cell::Number(total_risk));
    extra_e.insert(
        "ties".to_string(),
        Cell::String(if efron { "efron" } else { "breslow" }.to_string()),
    );

    Ok(FittedRegression {
        kind: ModelKind::Stcox,
        depvar_col: t_col,
        depvar_name: "_t".to_string(),
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: p,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: None,
        rank: p,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Linear mixed-effects model (`[ME] mixed`) via exact profiled ML or REML.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_mixed(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    group_col: usize,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    re_noconstant: bool,
    reml: bool,
) -> Result<FittedRegression, String> {
    let p = x_terms.len() + if noconstant { 0 } else { 1 };
    let q = z_terms.len() + if re_noconstant { 0 } else { 1 };
    if q == 0 {
        return Err("mixed requires at least one random effect".to_string());
    }

    let mut group_order: Vec<String> = Vec::new();
    let mut group_map: HashMap<String, usize> = HashMap::new();
    let mut gx: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut gz: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut gy: Vec<Vec<f64>> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    let mut n_total = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if cells[group_col].is_missing() {
            continue;
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        let mut zrow = Vec::with_capacity(q);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !re_noconstant {
            zrow.push(1.0);
        }

        let gkey = cell_key_string(&cells[group_col]);
        let gidx = if let Some(&idx) = group_map.get(&gkey) {
            idx
        } else {
            let idx = group_order.len();
            group_order.push(gkey.clone());
            group_map.insert(gkey, idx);
            gx.push(Vec::new());
            gz.push(Vec::new());
            gy.push(Vec::new());
            idx
        };
        gx[gidx].push(xrow);
        gz[gidx].push(zrow);
        gy[gidx].push(yv);
        sample_mask[row_idx] = true;
        n_total += 1;
    }

    let n_groups = group_order.len();
    if n_groups < 2 || n_total <= p + q {
        return Err("mixed: insufficient observations or groups".to_string());
    }

    let mut g_xtx: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_groups);
    let mut g_xtz: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_groups);
    let mut g_ztz: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_groups);
    let mut g_xty: Vec<Vec<f64>> = Vec::with_capacity(n_groups);
    let mut g_zty: Vec<Vec<f64>> = Vec::with_capacity(n_groups);
    let mut g_yty: Vec<f64> = Vec::with_capacity(n_groups);
    let mut g_ng: Vec<usize> = Vec::with_capacity(n_groups);

    for g in 0..n_groups {
        let ng = gy[g].len();
        g_ng.push(ng);
        let mut xtx = vec![vec![0.0; p]; p];
        let mut xtz = vec![vec![0.0; q]; p];
        let mut ztz = vec![vec![0.0; q]; q];
        let mut xty = vec![0.0; p];
        let mut zty = vec![0.0; q];
        let mut yty = 0.0;
        for i in 0..ng {
            let yi = gy[g][i];
            yty += yi * yi;
            for a in 0..p {
                let xa = gx[g][i][a];
                xty[a] += xa * yi;
                for b in 0..p {
                    xtx[a][b] += xa * gx[g][i][b];
                }
                for c in 0..q {
                    xtz[a][c] += xa * gz[g][i][c];
                }
            }
            for c in 0..q {
                let zc = gz[g][i][c];
                zty[c] += zc * yi;
                for d in 0..q {
                    ztz[c][d] += zc * gz[g][i][d];
                }
            }
        }
        g_xtx.push(xtx);
        g_xtz.push(xtz);
        g_ztz.push(ztz);
        g_xty.push(xty);
        g_zty.push(zty);
        g_yty.push(yty);
    }

    let log_det_spd = |mat: &[Vec<f64>]| -> Option<f64> {
        let m = mat.len();
        let mut l = vec![vec![0.0; m]; m];
        let mut ld = 0.0;
        for i in 0..m {
            for j in 0..=i {
                let mut s = mat[i][j];
                for k in 0..j {
                    s -= l[i][k] * l[j][k];
                }
                if i == j {
                    if s <= 1e-18 || !s.is_finite() {
                        return None;
                    }
                    let d = s.sqrt();
                    l[i][j] = d;
                    ld += 2.0 * d.ln();
                } else {
                    l[i][j] = s / l[j][j];
                }
            }
        }
        Some(ld)
    };

    let d_psi = q + 1;
    let eval_profile = |psi: &[f64]| -> Option<(f64, Vec<f64>, Vec<Vec<f64>>)> {
        for &v in psi {
            if !(-12.0..=12.0).contains(&v) {
                return None;
            }
        }
        let s2_e = (2.0 * psi[q]).exp();
        let inv_s2_e = 1.0 / s2_e;
        let ln_s2_e = 2.0 * psi[q];
        let d_inv_diag: Vec<f64> = (0..q).map(|j| (-2.0 * psi[j]).exp()).collect();
        let ln_det_d: f64 = (0..q).map(|j| 2.0 * psi[j]).sum();

        let mut xt_vinv_x = vec![vec![0.0; p]; p];
        let mut xt_vinv_y = vec![0.0; p];
        let mut total_log_det_v = 0.0;
        let mut m_invs: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_groups);

        for g in 0..n_groups {
            let mut m_g = vec![vec![0.0; q]; q];
            for a in 0..q {
                for b in 0..q {
                    m_g[a][b] = inv_s2_e * g_ztz[g][a][b];
                }
                m_g[a][a] += d_inv_diag[a];
            }
            let ld_m = log_det_spd(&m_g)?;
            total_log_det_v += (g_ng[g] as f64) * ln_s2_e + ln_det_d + ld_m;
            let m_inv = invert_matrix(&m_g).ok()?;

            let mut xtz_minv = vec![vec![0.0; q]; p];
            for a in 0..p {
                for b in 0..q {
                    let mut s = 0.0;
                    for c in 0..q {
                        s += g_xtz[g][a][c] * m_inv[c][b];
                    }
                    xtz_minv[a][b] = s;
                }
            }
            for a in 0..p {
                let mut quad_y = 0.0;
                for c in 0..q {
                    quad_y += xtz_minv[a][c] * g_zty[g][c];
                }
                xt_vinv_y[a] += inv_s2_e * g_xty[g][a] - inv_s2_e * inv_s2_e * quad_y;
                for b in 0..p {
                    let mut quad_x = 0.0;
                    for c in 0..q {
                        quad_x += xtz_minv[a][c] * g_xtz[g][b][c];
                    }
                    xt_vinv_x[a][b] += inv_s2_e * g_xtx[g][a][b] - inv_s2_e * inv_s2_e * quad_x;
                }
            }
            m_invs.push(m_inv);
        }

        let v_beta = invert_matrix(&xt_vinv_x).ok()?;
        let mut beta = vec![0.0; p];
        for a in 0..p {
            let mut s = 0.0;
            for b in 0..p {
                s += v_beta[a][b] * xt_vinv_y[b];
            }
            beta[a] = s;
        }

        let mut total_quad = 0.0;
        for g in 0..n_groups {
            let mut rtr = g_yty[g];
            for a in 0..p {
                rtr -= 2.0 * beta[a] * g_xty[g][a];
                for b in 0..p {
                    rtr += beta[a] * g_xtx[g][a][b] * beta[b];
                }
            }
            let mut ztr = g_zty[g].clone();
            for c in 0..q {
                for a in 0..p {
                    ztr[c] -= g_xtz[g][a][c] * beta[a];
                }
            }
            let mut ztr_minv_ztr = 0.0;
            for c in 0..q {
                for d in 0..q {
                    ztr_minv_ztr += ztr[c] * m_invs[g][c][d] * ztr[d];
                }
            }
            total_quad += inv_s2_e * rtr - inv_s2_e * inv_s2_e * ztr_minv_ztr;
        }

        let two_pi = 2.0 * std::f64::consts::PI;
        let mut ll = -0.5 * (n_total as f64) * two_pi.ln() - 0.5 * total_log_det_v - 0.5 * total_quad;
        if reml {
            let ld_xvx = log_det_spd(&xt_vinv_x)?;
            ll += 0.5 * (p as f64) * two_pi.ln() - 0.5 * ld_xvx;
        }
        Some((ll, beta, v_beta))
    };

    let mut all_x = Vec::with_capacity(n_total);
    let mut all_y = Vec::with_capacity(n_total);
    for g in 0..n_groups {
        all_x.extend(gx[g].iter().cloned());
        all_y.extend(gy[g].iter().copied());
    }
    let (ols_b, _, _) = solve_ols_qr(all_x.clone(), all_y.clone());
    let mut rss = 0.0;
    for i in 0..n_total {
        let pred: f64 = all_x[i].iter().zip(&ols_b).map(|(a, b)| a * b).sum();
        rss += (all_y[i] - pred).powi(2);
    }
    let sd0 = (rss / (n_total as f64)).sqrt().max(1e-2);
    let init_psi = vec![(0.5 * sd0).ln(); d_psi];

    let eval_ll_only = |psi: &[f64]| -> f64 {
        eval_profile(psi).map(|(ll, _, _)| ll).unwrap_or(f64::NEG_INFINITY)
    };
    let eval_grad_num = |psi: &[f64]| -> Vec<f64> {
        let mut g = vec![0.0; d_psi];
        let mut tp = psi.to_vec();
        let mut tm = psi.to_vec();
        for j in 0..d_psi {
            let eps = 1e-5 * psi[j].abs().max(1.0);
            tp[j] = psi[j] + eps;
            tm[j] = psi[j] - eps;
            g[j] = (eval_ll_only(&tp) - eval_ll_only(&tm)) / (2.0 * eps);
            tp[j] = psi[j];
            tm[j] = psi[j];
        }
        g
    };

    let (psi_hat, current_ll, neg_h_psi) =
        optimize_mle_nr(init_psi, &eval_ll_only, &eval_grad_num, 80)?;
    let (_, beta_hat, v_beta) = eval_profile(&psi_hat)
        .ok_or_else(|| "mixed: failed to evaluate final estimates".to_string())?;
    let v_psi = invert_matrix(&neg_h_psi).unwrap_or_else(|_| vec![vec![0.0; d_psi]; d_psi]);

    let d_full = p + d_psi;
    let mut coefs = beta_hat;
    coefs.extend_from_slice(&psi_hat);
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for a in 0..p {
        for b in 0..p {
            vcov[a][b] = v_beta[a][b];
        }
    }
    for a in 0..d_psi {
        for b in 0..d_psi {
            vcov[p + a][p + b] = v_psi[a][b];
        }
    }
    let ses = diag_sqrt(&vcov);

    let mut full_names = x_term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    for j in 0..q {
        let re_lbl = if j < z_term_names.len() {
            format!("/lns_{}", z_term_names[j])
        } else {
            "/lns_cons".to_string()
        };
        full_names.push(re_lbl);
    }
    full_names.push("/lnsig_e".to_string());

    let k_slopes = if noconstant { p } else { p.saturating_sub(1) };
    let chi2_opt = if k_slopes > 0 {
        let mut r_mat = vec![vec![0.0; d_full]; k_slopes];
        for j in 0..k_slopes {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&coefs, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_groups as f64));
    extra_e.insert(
        "method".to_string(),
        Cell::String(if reml { "REML" } else { "ML" }.to_string()),
    );
    let var_res = (2.0 * psi_hat[q]).exp();
    extra_e.insert("var_res".to_string(), Cell::Number(var_res));
    if !re_noconstant {
        let var_cons = (2.0 * psi_hat[q - 1]).exp();
        extra_e.insert("var_cons".to_string(), Cell::Number(var_cons));
    }

    Ok(FittedRegression {
        kind: ModelKind::Mixed,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n_total,
        df_m: k_slopes,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: None,
        chi2: chi2_opt,
        r2_p: None,
        rank: p + d_psi,
        vce: VceMode::Oim,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_oprobit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p_x = terms.len();
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        let ov = offset_col
            .and_then(|c| cells[c].as_number())
            .unwrap_or(0.0);
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p_x);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        x.push(xrow);
        y_raw.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y_raw.len();
    if n < 3 {
        return Err("insufficient observations".to_string());
    }
    let mut categories: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !categories.iter().any(|&c| (c - yv).abs() < 1e-9) {
            categories.push(yv);
        }
    }
    categories.sort_by(|a, b| a.total_cmp(b));
    let n_cats = categories.len();
    if n_cats < 2 {
        return Err("oprobit: outcome does not vary".to_string());
    }
    let n_cuts = n_cats - 1;
    let y_idx: Vec<usize> = y_raw
        .iter()
        .map(|&yv| categories.iter().position(|&c| (c - yv).abs() < 1e-9).unwrap())
        .collect();

    let mut cat_w = vec![0.0; n_cats];
    let mut sum_w = 0.0;
    for i in 0..n {
        cat_w[y_idx[i]] += w_vec[i];
        sum_w += w_vec[i];
    }
    let ll_0: f64 = cat_w
        .iter()
        .filter(|&&cw| cw > 0.0)
        .map(|&cw| cw * (cw / sum_w).ln())
        .sum();

    let mut active_x: Vec<usize> = Vec::new();
    if p_x > 0 {
        let a_qr: Vec<Vec<f64>> = x
            .iter()
            .map(|row| {
                let mut r = Vec::with_capacity(p_x + 1);
                r.push(1.0);
                r.extend_from_slice(row);
                r
            })
            .collect();
        let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
        for j in 0..p_x {
            let qr_col = j + 1;
            if qr_col < r_qr.len() && r_qr[qr_col][qr_col].abs() > 1e-10 {
                active_x.push(j);
            }
        }
    }
    let k_x = active_x.len();
    let d_act = k_x + n_cuts;
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_x.iter().map(|&c| row[c]).collect())
        .collect();

    let mut init = vec![0.0; d_act];
    let mut cum = 0.0;
    for c in 0..n_cuts {
        cum += cat_w[c] / sum_w;
        init[k_x + c] = normal_inv_cdf(cum.clamp(1e-6, 1.0 - 1e-6));
    }

    let eval_ll = |th: &[f64]| -> f64 {
        for c in 1..n_cuts {
            if th[k_x + c] <= th[k_x + c - 1] + 1e-12 {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * th[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts { normal_cdf(th[k_x + k] - eta) } else { 1.0 };
            let f_l = if k > 0 { normal_cdf(th[k_x + k - 1] - eta) } else { 0.0 };
            let pr = f_u - f_l;
            if pr <= 1e-15 {
                return f64::NEG_INFINITY;
            }
            ll += w_vec[i] * pr.ln();
        }
        ll
    };

    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut scores = vec![vec![0.0; d_act]; n];
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * th[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts { normal_cdf(th[k_x + k] - eta) } else { 1.0 };
            let f_l = if k > 0 { normal_cdf(th[k_x + k - 1] - eta) } else { 0.0 };
            let pr = (f_u - f_l).max(1e-15);
            let d_u = if k < n_cuts { normal_pdf(th[k_x + k] - eta) } else { 0.0 };
            let d_l = if k > 0 { normal_pdf(th[k_x + k - 1] - eta) } else { 0.0 };
            let g_eta = w_vec[i] * (d_l - d_u) / pr;
            for j in 0..k_x {
                scores[i][j] = g_eta * x_sub[i][j];
            }
            if k < n_cuts {
                scores[i][k_x + k] = w_vec[i] * d_u / pr;
            }
            if k > 0 {
                scores[i][k_x + k - 1] = -w_vec[i] * d_l / pr;
            }
        }
        scores
    };

    let (theta_sub, current_ll, neg_h_sub) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_act];
            for row in &sc {
                for j in 0..d_act {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread_sub = invert_matrix(&neg_h_sub)?;
    let obs_scores = eval_scores(&theta_sub);

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for m in 0..d_act {
                        meat[j][m] += s[j] * s[m];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for m in 0..d_act {
                        meat[j][m] += u[j] * u[m];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    let d_full = p_x + n_cuts;
    let mut full_map = active_x.clone();
    for c in 0..n_cuts {
        full_map.push(p_x + c);
    }
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta_sub[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut full_names = term_names;
    for c in 1..=n_cuts {
        full_names.push(format!("/cut{c}"));
    }
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 { 1.0 - current_ll / ll_0 } else { 0.0 };

    Ok(FittedRegression {
        kind: ModelKind::Oprobit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: k_x,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col,
        offset_is_log: false,
        categories,
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

/// Gamma GLM with log link (`glm y x, family(gamma) link(log)`), exact IRLS/MLE.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_glm_gamma_log(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv <= 0.0 {
            return Err("glm family(gamma): depvar must be strictly positive".to_string());
        }
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }
    let n = y.len();
    if n <= p {
        return Err("insufficient observations".to_string());
    }

    // Gamma log-link IRLS: score = sum ((y - mu)/mu) * x = 0, Fisher info = sum x x'
    // Note: score and Fisher info are independent of dispersion phi!
    let mut beta = vec![0.0; p];
    if !noconstant {
        let ybar = y.iter().sum::<f64>() / (n as f64);
        beta[p - 1] = ybar.ln();
    }
    let mut xtx = vec![vec![0.0; p]; p];
    for i in 0..n {
        for j in 0..p {
            for k in 0..p {
                xtx[j][k] += x[i][j] * x[i][k];
            }
        }
    }
    let xtx_inv = invert_matrix(&xtx)?;

    for _iter in 0..60 {
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for i in 0..n {
            let eta: f64 = x[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
            let mu = eta.clamp(-30.0, 30.0).exp();
            let ratio = y[i] / mu;
            let s = ratio - 1.0;
            for j in 0..p {
                grad[j] += s * x[i][j];
                for k in j..p {
                    hess[j][k] += ratio * x[i][j] * x[i][k];
                }
            }
        }
        for j in 0..p {
            for k in 0..j {
                hess[j][k] = hess[k][j];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        for j in 0..p {
            beta[j] += step[j];
        }
        if max_step < 1e-11 {
            break;
        }
    }

    // Pearson dispersion phi = (1 / (n - p)) * sum ((y - mu) / mu)^2
    let mut pearson = 0.0;
    let mut dev = 0.0;
    let mut resid = vec![0.0; n];
    for i in 0..n {
        let eta: f64 = x[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
        let mu = eta.clamp(-30.0, 30.0).exp();
        let r = (y[i] - mu) / mu;
        resid[i] = r;
        pearson += r * r;
        dev += 2.0 * ((y[i] - mu) / mu - (y[i] / mu).ln());
    }
    let phi = pearson / ((n - p) as f64);

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let mut v = xtx_inv.clone();
            for row in &mut v {
                for val in row.iter_mut() {
                    *val *= phi;
                }
            }
            (v, None)
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let s2 = resid[i] * resid[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += s2 * x[i][j] * x[i][k];
                    }
                }
            }
            (sandwich_matrix(&xtx_inv, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cscores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    sc[j] += resid[i] * x[i][j];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; p]; p];
            for u in cscores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&xtx_inv, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("glm".to_string()));
    extra_e.insert("phi".to_string(), Cell::Number(phi));
    extra_e.insert("deviance".to_string(), Cell::Number(dev));

    Ok(FittedRegression {
        kind: ModelKind::Poisson, // exp(eta) link for predict
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: if noconstant { p } else { p.saturating_sub(1) },
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: p,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Conditional (fixed-effects) logistic regression (`[R] clogit`) using the exact
/// Krailo–Pike / Gail recursive denominator algorithm and analytical 1st/2nd derivatives.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_clogit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    group_col: usize,
    group_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    offset_col: Option<usize>,
    weight: Option<(WeightKind, usize)>,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_full = terms.len();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    struct GroupObs {
        row_idx: usize,
        y: bool,
        x: Vec<f64>,
        offset: f64,
        weight: f64,
        cluster_key: String,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups_map: HashMap<String, Vec<GroupObs>> = HashMap::new();

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let gcell = match cells.get(group_col) {
            Some(c) if !c.is_missing() => c,
            _ => continue,
        };
        let offset = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => v,
                None => continue,
            }
        } else {
            0.0
        };
        let w = if let Some((wkind, wc)) = weight {
            match cells.get(wc).and_then(Cell::as_number) {
                Some(v) if v > 0.0 => {
                    if wkind == WeightKind::FWeight && (v - v.round()).abs() > 1e-9 {
                        return Err("frequency weights must be integers".to_string());
                    }
                    v
                }
                _ => continue,
            }
        } else {
            1.0
        };
        let cluster_key = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            cell_key_string(gcell)
        };
        let mut xrow = Vec::with_capacity(p_full);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let gkey = cell_key_string(gcell);
        if !groups_map.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        groups_map.entry(gkey).or_default().push(GroupObs {
            row_idx,
            y: yv != 0.0,
            x: xrow,
            offset,
            weight: w,
            cluster_key,
        });
    }

    struct KeptGroup {
        obs: Vec<GroupObs>,
        k1: usize,
        weight: f64,
        cluster_key: String,
    }
    let mut kept_groups: Vec<KeptGroup> = Vec::new();
    let mut n_drop: usize = 0;
    let mut n_group_drop: usize = 0;
    let mut has_multiple_pos = false;
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_obs_eff: f64 = 0.0;
    let is_fweight = matches!(weight, Some((WeightKind::FWeight, _)));

    for gkey in &group_order {
        let obs = groups_map.remove(gkey).unwrap_or_default();
        if obs.is_empty() {
            continue;
        }
        let w0 = obs[0].weight;
        if weight.is_some() && obs.iter().any(|o| (o.weight - w0).abs() > 1e-9) {
            return Err("weights must be constant within group()".to_string());
        }
        let k1 = obs.iter().filter(|o| o.y).count();
        if k1 == 0 || k1 == obs.len() {
            n_group_drop += 1;
            n_drop += obs.len();
            continue;
        }
        if k1 > 1 {
            has_multiple_pos = true;
        }
        for o in &obs {
            sample_mask[o.row_idx] = true;
        }
        n_obs_eff += if is_fweight {
            (obs.len() as f64) * w0
        } else {
            obs.len() as f64
        };
        let ckey = obs[0].cluster_key.clone();
        kept_groups.push(KeptGroup {
            obs,
            k1,
            weight: w0,
            cluster_key: ckey,
        });
    }

    if kept_groups.is_empty() {
        return Err(
            "no observations (all groups have all positive or all negative outcomes)".to_string(),
        );
    }

    let mut active_cols: Vec<usize> = Vec::new();
    for j in 0..p_full {
        let mut varies = false;
        for g in &kept_groups {
            let x0 = g.obs[0].x[j];
            if g.obs.iter().any(|o| (o.x[j] - x0).abs() > 1e-12) {
                varies = true;
                break;
            }
        }
        if varies {
            active_cols.push(j);
        }
    }
    let p = active_cols.len();

    type ClogitEval = (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let eval_clogit = |beta: &[f64]| -> ClogitEval {
        let mut total_ll = 0.0;
        let mut total_grad = vec![0.0; p];
        let mut total_info = vec![vec![0.0; p]; p];
        let mut group_scores = Vec::with_capacity(kept_groups.len());

        for g in &kept_groups {
            let t_len = g.obs.len();
            let k1 = g.k1;
            let k2 = t_len - k1;
            let flip = k1 > k2;
            let k = if flip { k2 } else { k1 };
            let sign = if flip { -1.0 } else { 1.0 };

            let mut etas = Vec::with_capacity(t_len);
            let mut ys = Vec::with_capacity(t_len);
            let mut xs = Vec::with_capacity(t_len);
            for o in &g.obs {
                let mut eta = o.offset;
                let mut x_act = Vec::with_capacity(p);
                for (a, &col) in active_cols.iter().enumerate() {
                    let xv = o.x[col];
                    eta += xv * beta[a];
                    x_act.push(sign * xv);
                }
                etas.push(sign * eta);
                ys.push(if flip { !o.y } else { o.y });
                xs.push(x_act);
            }
            let eta_mean = etas.iter().sum::<f64>() / (t_len as f64);
            let mut num_eta = 0.0;
            let mut sum_x_y = vec![0.0; p];
            for t in 0..t_len {
                etas[t] -= eta_mean;
                if ys[t] {
                    num_eta += etas[t];
                    for a in 0..p {
                        sum_x_y[a] += xs[t][a];
                    }
                }
            }

            let mut f = vec![0.0; k + 1];
            let mut df = vec![vec![0.0; p]; k + 1];
            let mut d2f = vec![vec![vec![0.0; p]; p]; k + 1];
            f[0] = 1.0;
            let mut log_scale = 0.0;

            for t in 0..t_len {
                let e = etas[t].exp();
                let xt = &xs[t];
                let s_max = (t + 1).min(k);
                for s in (1..=s_max).rev() {
                    let f_prev = f[s - 1];
                    f[s] += e * f_prev;
                    for a in 0..p {
                        let g_prev_a = df[s - 1][a];
                        let xa = xt[a];
                        df[s][a] += e * (g_prev_a + f_prev * xa);
                        for b in a..p {
                            let xb = xt[b];
                            let val = e
                                * (d2f[s - 1][a][b]
                                    + g_prev_a * xb
                                    + df[s - 1][b] * xa
                                    + f_prev * xa * xb);
                            d2f[s][a][b] += val;
                            if b != a {
                                d2f[s][b][a] = d2f[s][a][b];
                            }
                        }
                    }
                }
                let max_f = f.iter().copied().fold(0.0_f64, f64::max);
                if max_f > 1e100 {
                    let inv = 1.0 / max_f;
                    log_scale += max_f.ln();
                    for s in 0..=k {
                        f[s] *= inv;
                        for a in 0..p {
                            df[s][a] *= inv;
                            for b in 0..p {
                                d2f[s][a][b] *= inv;
                            }
                        }
                    }
                }
            }

            let fk = f[k];
            let ll_i = num_eta - (log_scale + fk.ln());
            total_ll += g.weight * ll_i;

            let mut mu = vec![0.0; p];
            let mut sc = vec![0.0; p];
            for a in 0..p {
                mu[a] = df[k][a] / fk;
                sc[a] = sum_x_y[a] - mu[a];
                total_grad[a] += g.weight * sc[a];
            }
            for a in 0..p {
                for b in a..p {
                    let info_ab = d2f[k][a][b] / fk - mu[a] * mu[b];
                    total_info[a][b] += g.weight * info_ab;
                    if b != a {
                        total_info[b][a] = total_info[a][b];
                    }
                }
            }
            group_scores.push(sc);
        }

        (total_ll, total_grad, total_info, group_scores)
    };

    let mut beta_act = vec![0.0; p];
    let (ll_0, _, _, _) = eval_clogit(&beta_act);

    if p > 0 {
        for _ in 0..100 {
            let (cur_ll, grad, info, _) = eval_clogit(&beta_act);
            let grad_norm = grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max);
            if grad_norm < 1e-10 {
                break;
            }
            let Ok(inv_info) = invert_matrix(&info) else {
                break;
            };
            let mut step = vec![0.0; p];
            for a in 0..p {
                for b in 0..p {
                    step[a] += inv_info[a][b] * grad[b];
                }
            }
            let max_step = step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max);
            if max_step < 1e-11 {
                break;
            }
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..p).map(|a| beta_act[a] + alpha * step[a]).collect();
                let (cand_ll, _, _, _) = eval_clogit(&cand);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    beta_act = cand;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
    }

    let (ll, _, final_info, group_scores) = eval_clogit(&beta_act);
    let bread = if p > 0 {
        invert_matrix(&final_info)
            .map_err(|_| "clogit information matrix is singular".to_string())?
    } else {
        Vec::new()
    };

    let (vcov_act, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread.clone(), None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (gi, g) in kept_groups.iter().enumerate() {
                let sc = cscores
                    .entry(g.cluster_key.clone())
                    .or_insert_with(|| vec![0.0; p]);
                for a in 0..p {
                    sc[a] += g.weight * group_scores[gi][a];
                }
            }
            let m = cscores.len();
            let mut meat = vec![vec![0.0; p]; p];
            for u in cscores.values() {
                for a in 0..p {
                    for b in 0..p {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (m as f64) / ((m.saturating_sub(1).max(1)) as f64);
            let nc = if matches!(vce, VceMode::Cluster(_)) {
                Some(m)
            } else {
                None
            };
            (sandwich_matrix(&bread, &meat, scale), nc)
        }
    };

    let mut coefs = vec![0.0; p_full];
    let mut vcov = vec![vec![0.0; p_full]; p_full];
    for (a, &ca) in active_cols.iter().enumerate() {
        coefs[ca] = beta_act[a];
        for (b, &cb) in active_cols.iter().enumerate() {
            vcov[ca][cb] = vcov_act[a][b];
        }
    }
    let ses = diag_sqrt(&vcov);

    let (chi2, chi2type) = if p == 0 {
        (0.0, "LR")
    } else if matches!(vce, VceMode::Ols | VceMode::Oim) {
        ((2.0 * (ll - ll_0)).max(0.0), "LR")
    } else {
        let w = if let Ok(vinv) = invert_matrix(&vcov_act) {
            let mut q = 0.0;
            for a in 0..p {
                for b in 0..p {
                    q += beta_act[a] * vinv[a][b] * beta_act[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        };
        (w, "Wald")
    };
    let r2_p = if ll_0.abs() > 1e-15 {
        Some(1.0 - ll / ll_0)
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("group".to_string(), Cell::String(group_name));
    extra_e.insert("N_drop".to_string(), Cell::Number(n_drop as f64));
    extra_e.insert("N_group_drop".to_string(), Cell::Number(n_group_drop as f64));
    extra_e.insert("chi2type".to_string(), Cell::String(chi2type.to_string()));
    if has_multiple_pos {
        extra_e.insert("multiple".to_string(), Cell::String("multiple".to_string()));
    }

    Ok(FittedRegression {
        kind: ModelKind::Clogit,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n_obs_eff.round() as usize,
        df_m: p,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p,
        rank: p,
        vce,
        n_clust,
        offset_col,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// OLS with Newey–West (1987) HAC standard errors (`[TS] newey`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_newey(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    time_col: usize,
    panel_col: Option<usize>,
    lag: usize,
    noconstant: bool,
    weight: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    // First fit standard OLS with vce(robust) to get exact beta, (X'X)^-1, residuals, and sample
    let mut ols = fit_ols(
        dataset,
        depvar,
        rhs_tokens,
        mask,
        noconstant,
        VceMode::Robust,
        weight,
    )?;

    let k = ols.coefs.len();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut resids: Vec<f64> = Vec::new();
    let mut w_vals: Vec<f64> = Vec::new();
    let mut times: Vec<i64> = Vec::new();
    let mut panels: Vec<String> = Vec::new();

    for (row_idx, &in_sample) in ols.sample_mask.iter().enumerate() {
        if !in_sample {
            continue;
        }
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(ols.depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let Some(tv) = cells.get(time_col).and_then(Cell::as_number) else {
            continue;
        };
        let pkey = match panel_col {
            Some(pc) => cell_key_string(&cells[pc]),
            None => String::new(),
        };
        let w = match weight {
            Some(WeightSpec { col, .. }) => cells.get(col).and_then(Cell::as_number).unwrap_or(1.0),
            None => 1.0,
        };
        let mut xrow = Vec::with_capacity(k);
        for term in &ols.terms {
            xrow.push(term.eval(cells).unwrap_or(0.0));
        }
        if !noconstant {
            xrow.push(1.0);
        }
        let yhat: f64 = xrow.iter().zip(&ols.coefs).map(|(x, b)| x * b).sum();
        est_rows.push(row_idx);
        x_rows.push(xrow);
        resids.push(yv - yhat);
        w_vals.push(w);
        times.push(tv.round() as i64);
        panels.push(pkey);
    }

    let n = est_rows.len();
    if n <= ols.rank {
        return Err("newey: insufficient observations".to_string());
    }

    // Normalize aweights to mean 1 if provided
    if weight.is_some() {
        let w_mean = w_vals.iter().sum::<f64>() / (n as f64);
        if w_mean > 0.0 {
            for w in &mut w_vals {
                *w /= w_mean;
            }
        }
    }

    // Active (non-omitted) columns: columns with nonzero diagonal in ols.vcov
    let active: Vec<usize> = (0..k).filter(|&j| ols.vcov[j][j] > 0.0).collect();
    let p = active.len();

    // Compute (X' W X)^-1 on active columns
    let mut xtx = vec![vec![0.0; p]; p];
    for i in 0..n {
        let wi = w_vals[i];
        for a in 0..p {
            let xa = x_rows[i][active[a]];
            for b in a..p {
                xtx[a][b] += wi * xa * x_rows[i][active[b]];
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            xtx[a][b] = xtx[b][a];
        }
    }
    let bread = invert_matrix(&xtx).map_err(|_| "newey: singular X'X matrix".to_string())?;

    // Compute Newey-West meat: S_0 + sum_{l=1..lag} (1 - l/(lag+1)) sum_t (u_t u_{t-l}' + u_{t-l} u_t')
    // where u_t = w_t * e_t * x_t
    let mut meat = vec![vec![0.0; p]; p];
    let mut time_lookup: HashMap<(String, i64), usize> = HashMap::with_capacity(n);
    for i in 0..n {
        time_lookup.insert((panels[i].clone(), times[i]), i);
        let u_scale = w_vals[i] * resids[i];
        for a in 0..p {
            let ua = u_scale * x_rows[i][active[a]];
            for b in a..p {
                meat[a][b] += ua * (u_scale * x_rows[i][active[b]]);
            }
        }
    }
    for l in 1..=lag {
        let bartlett = 1.0 - (l as f64) / ((lag + 1) as f64);
        for i in 0..n {
            if let Some(&prev) = time_lookup.get(&(panels[i].clone(), times[i] - (l as i64))) {
                let ut_s = w_vals[i] * resids[i];
                let up_s = w_vals[prev] * resids[prev];
                for a in 0..p {
                    let uta = ut_s * x_rows[i][active[a]];
                    let upa = up_s * x_rows[prev][active[a]];
                    for b in a..p {
                        let utb = ut_s * x_rows[i][active[b]];
                        let upb = up_s * x_rows[prev][active[b]];
                        meat[a][b] += bartlett * (uta * upb + upa * utb);
                    }
                }
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            meat[a][b] = meat[b][a];
        }
    }

    let df_r = n - p;
    let scale = (n as f64) / (df_r as f64);
    let vcov_act = sandwich_matrix(&bread, &meat, scale);

    let mut vcov_full = vec![vec![0.0; k]; k];
    for (a, &ca) in active.iter().enumerate() {
        for (b, &cb) in active.iter().enumerate() {
            vcov_full[ca][cb] = vcov_act[a][b];
        }
    }
    ols.ses = diag_sqrt(&vcov_full);
    ols.vcov = vcov_full;

    // Recompute model F statistic using the Newey-West VCE on non-constant active slopes
    let slope_idx: Vec<usize> = active
        .iter()
        .copied()
        .filter(|&j| noconstant || j + 1 < k)
        .collect();
    let df_m = slope_idx.len();
    ols.df_m = df_m;
    ols.df_r = df_r;
    if df_m > 0 {
        let mut vs = vec![vec![0.0; df_m]; df_m];
        let mut bs = vec![0.0; df_m];
        for (a, &ca) in slope_idx.iter().enumerate() {
            bs[a] = ols.coefs[ca];
            for (b, &cb) in slope_idx.iter().enumerate() {
                vs[a][b] = ols.vcov[ca][cb];
            }
        }
        if let Ok(vsinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..df_m {
                for b in 0..df_m {
                    q += bs[a] * vsinv[a][b] * bs[b];
                }
            }
            ols.f_stat = Some((q / (df_m as f64)).max(0.0));
        }
    }
    ols.extra_e
        .insert("cmd".to_string(), Cell::String("newey".to_string()));
    ols.extra_e
        .insert("lag".to_string(), Cell::Number(lag as f64));
    ols.extra_e
        .insert("vcetype".to_string(), Cell::String("Newey-West".to_string()));
    Ok(ols)
}

/// Conditional fixed-effects Poisson regression (`[XT] xtpoisson, fe`, Hausman-Hall-Griliches 1984).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_xtpoisson_fe(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    group_col: usize,
    group_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    offset_col: Option<usize>,
    offset_is_log: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_full = terms.len();
    struct Obs {
        row_idx: usize,
        y: f64,
        x: Vec<f64>,
        offset: f64,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups_map: HashMap<String, Vec<Obs>> = HashMap::new();

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let gcell = match cells.get(group_col) {
            Some(c) if !c.is_missing() => c,
            _ => continue,
        };
        let offset = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => {
                    if offset_is_log {
                        if v <= 0.0 {
                            continue;
                        }
                        v.ln()
                    } else {
                        v
                    }
                }
                None => continue,
            }
        } else {
            0.0
        };
        let mut xrow = Vec::with_capacity(p_full);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let gkey = cell_key_string(gcell);
        if !groups_map.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        groups_map.entry(gkey).or_default().push(Obs {
            row_idx,
            y: yv,
            x: xrow,
            offset,
        });
    }

    let mut kept_groups: Vec<Vec<Obs>> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_obs = 0usize;
    let mut g_min = usize::MAX;
    let mut g_max = 0usize;

    for gkey in &group_order {
        let obs = groups_map.remove(gkey).unwrap_or_default();
        let sum_y: f64 = obs.iter().map(|o| o.y).sum();
        if obs.len() <= 1 || sum_y <= 0.0 {
            continue;
        }
        for o in &obs {
            sample_mask[o.row_idx] = true;
        }
        n_obs += obs.len();
        g_min = g_min.min(obs.len());
        g_max = g_max.max(obs.len());
        kept_groups.push(obs);
    }
    if kept_groups.is_empty() {
        return Err("xtpoisson, fe: no observations (all groups have 1 obs or all-zero outcomes)".to_string());
    }

    let mut active_cols: Vec<usize> = Vec::new();
    for j in 0..p_full {
        let varies = kept_groups.iter().any(|g| {
            let x0 = g[0].x[j];
            g.iter().any(|o| (o.x[j] - x0).abs() > 1e-12)
        });
        if varies {
            active_cols.push(j);
        }
    }
    let p = active_cols.len();

    type XtPoisEval = (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let eval_fe = |beta: &[f64]| -> XtPoisEval {
        let mut total_ll = 0.0;
        let mut total_grad = vec![0.0; p];
        let mut total_info = vec![vec![0.0; p]; p];
        let mut group_scores = Vec::with_capacity(kept_groups.len());

        for g in &kept_groups {
            let sum_y: f64 = g.iter().map(|o| o.y).sum();
            let mut etas: Vec<f64> = Vec::with_capacity(g.len());
            for o in g {
                let mut eta = o.offset;
                for (a, &col) in active_cols.iter().enumerate() {
                    eta += o.x[col] * beta[a];
                }
                etas.push(eta);
            }
            let max_eta = etas.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let exps: Vec<f64> = etas.iter().map(|&e| (e - max_eta).exp()).collect();
            let sum_exp: f64 = exps.iter().sum();
            let log_denom = max_eta + sum_exp.ln();

            let mut ll_i = ln_gamma(sum_y + 1.0);
            let mut xbar = vec![0.0; p];
            let mut sc = vec![0.0; p];
            for (t, o) in g.iter().enumerate() {
                let pt = exps[t] / sum_exp;
                ll_i += o.y * (etas[t] - log_denom) - ln_gamma(o.y + 1.0);
                for (a, &col) in active_cols.iter().enumerate() {
                    let xa = o.x[col];
                    xbar[a] += pt * xa;
                    sc[a] += (o.y - sum_y * pt) * xa;
                }
            }
            total_ll += ll_i;
            for a in 0..p {
                total_grad[a] += sc[a];
            }
            for (t, o) in g.iter().enumerate() {
                let pt = exps[t] / sum_exp;
                for a in 0..p {
                    let da = o.x[active_cols[a]] - xbar[a];
                    for b in a..p {
                        let db = o.x[active_cols[b]] - xbar[b];
                        total_info[a][b] += sum_y * pt * da * db;
                    }
                }
            }
            group_scores.push(sc);
        }
        for a in 0..p {
            for b in 0..a {
                total_info[a][b] = total_info[b][a];
            }
        }
        (total_ll, total_grad, total_info, group_scores)
    };

    let mut beta_act = vec![0.0; p];
    let (ll_0, _, _, _) = eval_fe(&beta_act);
    if p > 0 {
        for _ in 0..100 {
            let (cur_ll, grad, info, _) = eval_fe(&beta_act);
            if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-10 {
                break;
            }
            let Ok(inv_info) = invert_matrix(&info) else {
                break;
            };
            let mut step = vec![0.0; p];
            for a in 0..p {
                for b in 0..p {
                    step[a] += inv_info[a][b] * grad[b];
                }
            }
            if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-11 {
                break;
            }
            let mut alpha = 1.0;
            let mut ok = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..p).map(|a| beta_act[a] + alpha * step[a]).collect();
                let (cand_ll, _, _, _) = eval_fe(&cand);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    beta_act = cand;
                    ok = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !ok {
                break;
            }
        }
    }

    let (ll, _, final_info, group_scores) = eval_fe(&beta_act);
    let bread = if p > 0 {
        invert_matrix(&final_info)
            .map_err(|_| "xtpoisson, fe: singular information matrix".to_string())?
    } else {
        Vec::new()
    };
    let vcov_act = match &vce {
        VceMode::Ols | VceMode::Oim => bread.clone(),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let m = kept_groups.len();
            let mut meat = vec![vec![0.0; p]; p];
            for sc in &group_scores {
                for a in 0..p {
                    for b in 0..p {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (m as f64) / ((m.saturating_sub(1).max(1)) as f64);
            sandwich_matrix(&bread, &meat, scale)
        }
    };

    let mut coefs = vec![0.0; p_full];
    let mut vcov = vec![vec![0.0; p_full]; p_full];
    for (a, &ca) in active_cols.iter().enumerate() {
        coefs[ca] = beta_act[a];
        for (b, &cb) in active_cols.iter().enumerate() {
            vcov[ca][cb] = vcov_act[a][b];
        }
    }
    let ses = diag_sqrt(&vcov);

    let chi2 = if p > 0 {
        if let Ok(vinv) = invert_matrix(&vcov_act) {
            let mut q = 0.0;
            for a in 0..p {
                for b in 0..p {
                    q += beta_act[a] * vinv[a][b] * beta_act[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let n_g = kept_groups.len();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("xtpoisson".to_string()));
    extra_e.insert("model".to_string(), Cell::String("fe".to_string()));
    extra_e.insert("ivar".to_string(), Cell::String(group_name));
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("g_min".to_string(), Cell::Number(g_min as f64));
    extra_e.insert(
        "g_avg".to_string(),
        Cell::Number((n_obs as f64) / (n_g as f64)),
    );
    extra_e.insert("g_max".to_string(), Cell::Number(g_max as f64));
    extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs,
        df_m: p,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: None,
        rank: p,
        vce,
        n_clust: None,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Gamma random-effects Poisson regression (`[XT] xtpoisson, re`, Hausman-Hall-Griliches 1984).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_xtpoisson_re(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    group_col: usize,
    group_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    let p_x = terms.len();
    let p_beta = if noconstant { p_x } else { p_x + 1 };
    let k_total = p_beta + 1; // beta + /lnalpha

    struct Obs {
        y: f64,
        x: Vec<f64>,
        offset: f64,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups_map: HashMap<String, Vec<Obs>> = HashMap::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_obs = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let gcell = match cells.get(group_col) {
            Some(c) if !c.is_missing() => c,
            _ => continue,
        };
        let offset = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => {
                    if offset_is_log {
                        if v <= 0.0 {
                            continue;
                        }
                        v.ln()
                    } else {
                        v
                    }
                }
                None => continue,
            }
        } else {
            0.0
        };
        let mut xrow = Vec::with_capacity(p_beta);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        sample_mask[row_idx] = true;
        n_obs += 1;
        let gkey = cell_key_string(gcell);
        if !groups_map.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        groups_map.entry(gkey).or_default().push(Obs {
            y: yv,
            x: xrow,
            offset,
        });
    }

    let kept_groups: Vec<Vec<Obs>> = group_order
        .into_iter()
        .filter_map(|k| groups_map.remove(&k))
        .filter(|g| !g.is_empty())
        .collect();
    if kept_groups.is_empty() {
        return Err("xtpoisson, re: no observations".to_string());
    }
    let g_min = kept_groups.iter().map(Vec::len).min().unwrap_or(0);
    let g_max = kept_groups.iter().map(Vec::len).max().unwrap_or(0);

    // Initialize beta from pooled Poisson MLE
    let pooled = fit_poisson_mle(
        dataset,
        depvar_col,
        depvar_name.clone(),
        term_names.clone(),
        terms.clone(),
        row_indices,
        noconstant,
        VceMode::Oim,
        None,
        offset_col,
        offset_is_log,
    )?;

    let eval_ll = |params: &[f64]| -> f64 {
        let beta = &params[..p_beta];
        let lnalpha = params[p_beta].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let mut ll = 0.0;
        for g in &kept_groups {
            let mut sum_y = 0.0;
            let mut sum_mu = 0.0;
            let mut sum_y_eta = 0.0;
            let mut sum_lg_y = 0.0;
            for o in g {
                let mut eta = o.offset;
                for j in 0..p_beta {
                    eta += o.x[j] * beta[j];
                }
                let mu = eta.clamp(-50.0, 50.0).exp();
                sum_y += o.y;
                sum_mu += mu;
                sum_y_eta += o.y * eta;
                sum_lg_y += ln_gamma(o.y + 1.0);
            }
            ll += ln_gamma(sum_y + theta) - ln_gamma(theta) - sum_lg_y
                + theta * theta.ln()
                - (sum_y + theta) * (theta + sum_mu).ln()
                + sum_y_eta;
        }
        ll
    };

    let eval_grad = |params: &[f64]| -> Vec<f64> {
        let beta = &params[..p_beta];
        let lnalpha = params[p_beta].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let mut grad = vec![0.0; k_total];
        for g in &kept_groups {
            let mut sum_y = 0.0;
            let mut sum_mu = 0.0;
            let mut sum_mu_x = vec![0.0; p_beta];
            let mut sum_y_x = vec![0.0; p_beta];
            for o in g {
                let mut eta = o.offset;
                for j in 0..p_beta {
                    eta += o.x[j] * beta[j];
                }
                let mu = eta.clamp(-50.0, 50.0).exp();
                sum_y += o.y;
                sum_mu += mu;
                for j in 0..p_beta {
                    sum_mu_x[j] += mu * o.x[j];
                    sum_y_x[j] += o.y * o.x[j];
                }
            }
            let ratio = (sum_y + theta) / (theta + sum_mu);
            for j in 0..p_beta {
                grad[j] += sum_y_x[j] - ratio * sum_mu_x[j];
            }
            let d_dtheta = digamma(sum_y + theta) - digamma(theta)
                + theta.ln()
                + 1.0
                - (theta + sum_mu).ln()
                - ratio;
            grad[p_beta] += -theta * d_dtheta;
        }
        grad
    };

    let eval_neg_hess = |params: &[f64]| -> Vec<Vec<f64>> {
        let eps = 1e-5;
        let mut h = vec![vec![0.0; k_total]; k_total];
        for j in 0..k_total {
            let mut p_plus = params.to_vec();
            let mut p_minus = params.to_vec();
            p_plus[j] += eps;
            p_minus[j] -= eps;
            let g_plus = eval_grad(&p_plus);
            let g_minus = eval_grad(&p_minus);
            for i in 0..k_total {
                h[i][j] = -(g_plus[i] - g_minus[i]) / (2.0 * eps);
            }
        }
        for i in 0..k_total {
            for j in (i + 1)..k_total {
                let avg = 0.5 * (h[i][j] + h[j][i]);
                h[i][j] = avg;
                h[j][i] = avg;
            }
        }
        h
    };

    let mut params = pooled.coefs.clone();
    params.push(-1.0); // initial lnalpha

    for _ in 0..80 {
        let cur_ll = eval_ll(&params);
        let grad = eval_grad(&params);
        if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
            break;
        }
        let mut info = eval_neg_hess(&params);
        // Damped Newton-Raphson for stability when concave/non-concave near boundary
        let mut lambda = 1e-8;
        let mut step = vec![0.0; k_total];
        let mut solved = false;
        for _ in 0..10 {
            let mut reg_info = info.clone();
            for i in 0..k_total {
                reg_info[i][i] += lambda;
            }
            if let Ok(inv) = invert_matrix(&reg_info) {
                let mut cand_step = vec![0.0; k_total];
                let mut dot = 0.0;
                for i in 0..k_total {
                    for j in 0..k_total {
                        cand_step[i] += inv[i][j] * grad[j];
                    }
                    dot += cand_step[i] * grad[i];
                }
                if dot > 0.0 {
                    step = cand_step;
                    solved = true;
                    break;
                }
            }
            lambda *= 10.0;
            let _ = &mut info;
        }
        if !solved {
            // Gradient ascent fallback
            let gn: f64 = grad.iter().map(|g| g * g).sum::<f64>().sqrt();
            if gn > 0.0 {
                for i in 0..k_total {
                    step[i] = grad[i] / gn;
                }
            } else {
                break;
            }
        }
        if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-10 {
            break;
        }
        let mut alpha_step = 1.0;
        let mut accepted = false;
        for _ in 0..30 {
            let cand: Vec<f64> = (0..k_total)
                .map(|i| params[i] + alpha_step * step[i])
                .collect();
            let cand_ll = eval_ll(&cand);
            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                params = cand;
                accepted = true;
                break;
            }
            alpha_step *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let ll = eval_ll(&params);
    let info = eval_neg_hess(&params);
    let vcov = invert_matrix(&info)
        .map_err(|_| "xtpoisson, re: singular information matrix".to_string())?;
    let ses = diag_sqrt(&vcov);

    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/lnalpha".to_string());

    let df_m = p_x;
    let chi2 = if df_m > 0 {
        let mut vs = vec![vec![0.0; df_m]; df_m];
        for a in 0..df_m {
            for b in 0..df_m {
                vs[a][b] = vcov[a][b];
            }
        }
        if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..df_m {
                for b in 0..df_m {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let lnalpha = params[p_beta];
    let alpha = lnalpha.exp();
    let n_g = kept_groups.len();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("xtpoisson".to_string()));
    extra_e.insert("model".to_string(), Cell::String("re".to_string()));
    extra_e.insert("ivar".to_string(), Cell::String(group_name));
    extra_e.insert("alpha".to_string(), Cell::Number(alpha));
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("g_min".to_string(), Cell::Number(g_min as f64));
    extra_e.insert(
        "g_avg".to_string(),
        Cell::Number((n_obs as f64) / (n_g as f64)),
    );
    extra_e.insert("g_max".to_string(), Cell::Number(g_max as f64));
    extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
    if let Some(ll_c) = pooled.ll {
        extra_e.insert("ll_c".to_string(), Cell::Number(ll_c));
        extra_e.insert(
            "chi2_c".to_string(),
            Cell::Number((2.0 * (ll - ll_c)).max(0.0)),
        );
    }

    Ok(FittedRegression {
        kind: ModelKind::Nbreg, // shares (beta..., _cons, /lnalpha) param layout
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs: params,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs,
        df_m,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0: pooled.ll,
        chi2: Some(chi2),
        r2_p: None,
        rank: k_total,
        vce: VceMode::Oim,
        n_clust: None,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Prais–Winsten and Cochrane–Orcutt AR(1) GLS regression (`[TS] prais`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_prais(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    time_col: usize,
    corc: bool,
    twostep: bool,
    noconstant: bool,
    rhotype: &str,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_x = terms.len();
    let k = if noconstant { p_x } else { p_x + 1 };

    let mut obs: Vec<(i64, usize, f64, Vec<f64>)> = Vec::new();
    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let Some(tv) = cells.get(time_col).and_then(Cell::as_number) else {
            continue;
        };
        let mut xrow = Vec::with_capacity(k);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        obs.push((tv.round() as i64, row_idx, yv, xrow));
    }
    obs.sort_by_key(|o| o.0);
    let n_orig = obs.len();
    if n_orig <= k + 1 {
        return Err("prais: insufficient observations".to_string());
    }

    let solve_normal = |xmat: &[Vec<f64>], yvec: &[f64]| -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
        let m = xmat.len();
        let mut xtx = vec![vec![0.0; k]; k];
        let mut xty = vec![0.0; k];
        for i in 0..m {
            let yi = yvec[i];
            for a in 0..k {
                let xa = xmat[i][a];
                xty[a] += xa * yi;
                for b in a..k {
                    xtx[a][b] += xa * xmat[i][b];
                }
            }
        }
        for a in 0..k {
            for b in 0..a {
                xtx[a][b] = xtx[b][a];
            }
        }
        let inv = invert_matrix(&xtx).map_err(|_| "prais: singular X'X matrix".to_string())?;
        let mut beta = vec![0.0; k];
        for a in 0..k {
            for b in 0..k {
                beta[a] += inv[a][b] * xty[b];
            }
        }
        Ok((beta, inv))
    };

    let y_orig: Vec<f64> = obs.iter().map(|o| o.2).collect();
    let x_orig: Vec<Vec<f64>> = obs.iter().map(|o| o.3.clone()).collect();

    let dw_stat = |res: &[f64]| -> f64 {
        let num: f64 = res.windows(2).map(|w| (w[1] - w[0]).powi(2)).sum();
        let den: f64 = res.iter().map(|r| r * r).sum();
        if den > 0.0 {
            num / den
        } else {
            0.0
        }
    };

    // Iteration 0: OLS on untransformed data
    let (mut beta, _) = solve_normal(&x_orig, &y_orig)?;
    let mut u: Vec<f64> = (0..n_orig)
        .map(|i| {
            let yhat: f64 = x_orig[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
            y_orig[i] - yhat
        })
        .collect();
    let dw_0 = dw_stat(&u);

    let est_rho = |res: &[f64]| -> f64 {
        let m = res.len();
        match rhotype {
            "freg" => {
                let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
                let den: f64 = (1..m).map(|t| res[t] * res[t]).sum();
                if den > 0.0 { num / den } else { 0.0 }
            }
            "tscorr" => {
                let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
                let den: f64 = res.iter().map(|r| r * r).sum();
                if den > 0.0 { num / den } else { 0.0 }
            }
            "dw" => 1.0 - 0.5 * dw_stat(res),
            _ => {
                // default "regress": u_t = rho * u_{t-1} + e_t
                let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
                let den: f64 = (0..(m - 1)).map(|t| res[t] * res[t]).sum();
                if den > 0.0 { num / den } else { 0.0 }
            }
        }
    };

    let mut rho = 0.0;
    let max_iter = if twostep { 1 } else { 100 };
    let mut x_tr: Vec<Vec<f64>> = Vec::new();
    let mut y_tr: Vec<f64> = Vec::new();
    let mut xtx_inv = vec![vec![0.0; k]; k];

    for _ in 0..max_iter {
        let new_rho = est_rho(&u).clamp(-0.999999, 0.999999);
        let diff = (new_rho - rho).abs();
        rho = new_rho;

        x_tr.clear();
        y_tr.clear();
        if !corc {
            let s = (1.0 - rho * rho).max(0.0).sqrt();
            y_tr.push(s * y_orig[0]);
            x_tr.push(x_orig[0].iter().map(|&v| s * v).collect());
        }
        for t in 1..n_orig {
            y_tr.push(y_orig[t] - rho * y_orig[t - 1]);
            x_tr.push(
                (0..k)
                    .map(|j| x_orig[t][j] - rho * x_orig[t - 1][j])
                    .collect(),
            );
        }

        let (new_beta, inv) = solve_normal(&x_tr, &y_tr)?;
        beta = new_beta;
        xtx_inv = inv;

        // Recompute untransformed residuals u_t = y_t - X_t beta
        for i in 0..n_orig {
            let yhat: f64 = x_orig[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
            u[i] = y_orig[i] - yhat;
        }
        if diff < 1e-8 {
            break;
        }
    }

    let n_eff = y_tr.len();
    let df_m = if noconstant { k } else { k.saturating_sub(1) };
    let df_r = n_eff.saturating_sub(k);
    let e_tr: Vec<f64> = (0..n_eff)
        .map(|i| {
            let yhat: f64 = x_tr[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
            y_tr[i] - yhat
        })
        .collect();
    let rss: f64 = e_tr.iter().map(|r| r * r).sum();
    let y_mean = y_tr.iter().sum::<f64>() / (n_eff as f64);
    let tss: f64 = if noconstant {
        y_tr.iter().map(|&y| y * y).sum()
    } else {
        y_tr.iter().map(|&y| (y - y_mean).powi(2)).sum()
    };
    let mss = (tss - rss).max(0.0);
    let r2 = if tss > 0.0 { mss / tss } else { 0.0 };
    let r2_a = if df_r > 0 && n_eff > 1 {
        1.0 - (1.0 - r2) * ((n_eff - 1) as f64) / (df_r as f64)
    } else {
        r2
    };
    let s2 = if df_r > 0 { rss / (df_r as f64) } else { 0.0 };
    let rmse = s2.sqrt();
    let dw = dw_stat(&e_tr);

    let vcov = match vce {
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k]; k];
            for i in 0..n_eff {
                let ei2 = e_tr[i] * e_tr[i];
                for a in 0..k {
                    for b in 0..k {
                        meat[a][b] += ei2 * x_tr[i][a] * x_tr[i][b];
                    }
                }
            }
            let scale = (n_eff as f64) / (df_r.max(1) as f64);
            sandwich_matrix(&xtx_inv, &meat, scale)
        }
        _ => xtx_inv
            .iter()
            .map(|row| row.iter().map(|&v| v * s2).collect())
            .collect(),
    };
    let ses = diag_sqrt(&vcov);
    let f_stat = if df_m > 0 && df_r > 0 && s2 > 0.0 {
        Some((mss / (df_m as f64)) / s2)
    } else {
        None
    };

    let mut sample_mask = vec![false; dataset.rows.len()];
    let start_i = if corc { 1 } else { 0 };
    for o in obs.iter().skip(start_i) {
        sample_mask[o.1] = true;
    }

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("prais".to_string()));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("dw_0".to_string(), Cell::Number(dw_0));
    extra_e.insert("dw".to_string(), Cell::Number(dw));

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n_eff,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: k,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Equation specification for `[R] sureg`.
pub struct SuregEqSpec {
    pub eq_name: String,
    pub depvar_col: usize,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub noconstant: bool,
}

/// Zellner's Seemingly Unrelated Regressions (`[R] sureg`, FGLS & iterated `isure`).
pub type SuregResult = (FittedRegression, Vec<Vec<f64>>, f64, usize);

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_sureg(
    dataset: &Dataset,
    equations: Vec<SuregEqSpec>,
    row_indices: &[usize],
    isure: bool,
    dfk: bool,
    dfk2: bool,
    small: bool,
) -> Result<SuregResult, String> {
    let m = equations.len();
    if m == 0 {
        return Err("sureg requires at least one equation".to_string());
    }

    // Build common nonmissing estimation sample across all equations
    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_eqs: Vec<Vec<f64>> = vec![Vec::new(); m];
    let mut x_eqs: Vec<Vec<Vec<f64>>> = vec![Vec::new(); m];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let mut row_ys = Vec::with_capacity(m);
        let mut row_xs = Vec::with_capacity(m);
        let mut ok = true;
        for eq in &equations {
            let Some(yv) = cells.get(eq.depvar_col).and_then(Cell::as_number) else {
                ok = false;
                break;
            };
            let mut xrow = Vec::with_capacity(eq.terms.len() + usize::from(!eq.noconstant));
            for term in &eq.terms {
                if let Some(xv) = term.eval(cells) {
                    xrow.push(xv);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
            if !eq.noconstant {
                xrow.push(1.0);
            }
            row_ys.push(yv);
            row_xs.push(xrow);
        }
        if ok {
            est_rows.push(row_idx);
            for eq_i in 0..m {
                y_eqs[eq_i].push(row_ys[eq_i]);
                x_eqs[eq_i].push(row_xs[eq_i].clone());
            }
        }
    }

    let n = est_rows.len();
    let k_eq: Vec<usize> = equations
        .iter()
        .map(|eq| eq.terms.len() + usize::from(!eq.noconstant))
        .collect();
    let k_total: usize = k_eq.iter().sum();
    if n <= k_eq.iter().copied().max().unwrap_or(0) {
        return Err("sureg: insufficient observations".to_string());
    }

    let mut eq_offsets: Vec<usize> = Vec::with_capacity(m);
    let mut off = 0usize;
    for &ki in &k_eq {
        eq_offsets.push(off);
        off += ki;
    }

    // Step 1: OLS each equation separately to get initial residuals
    let mut resids: Vec<Vec<f64>> = vec![vec![0.0; n]; m];
    let mut beta_all = vec![0.0; k_total];
    for eq_i in 0..m {
        let ki = k_eq[eq_i];
        let mut xtx = vec![vec![0.0; ki]; ki];
        let mut xty = vec![0.0; ki];
        for r in 0..n {
            let yr = y_eqs[eq_i][r];
            for a in 0..ki {
                let xa = x_eqs[eq_i][r][a];
                xty[a] += xa * yr;
                for b in a..ki {
                    xtx[a][b] += xa * x_eqs[eq_i][r][b];
                }
            }
        }
        for a in 0..ki {
            for b in 0..a {
                xtx[a][b] = xtx[b][a];
            }
        }
        let inv = invert_matrix(&xtx).map_err(|_| format!("sureg: singular X'X in equation {}", equations[eq_i].eq_name))?;
        let mut b_i = vec![0.0; ki];
        for a in 0..ki {
            for b in 0..ki {
                b_i[a] += inv[a][b] * xty[b];
            }
            beta_all[eq_offsets[eq_i] + a] = b_i[a];
        }
        for r in 0..n {
            let yhat: f64 = x_eqs[eq_i][r].iter().zip(&b_i).map(|(x, b)| x * b).sum();
            resids[eq_i][r] = y_eqs[eq_i][r] - yhat;
        }
    }

    // Precompute cross-equation X_i' X_j and X_i' y_j
    let mut xtx_blocks: Vec<Vec<Vec<Vec<f64>>>> = vec![vec![Vec::new(); m]; m];
    let mut xty_blocks: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); m]; m];
    for i in 0..m {
        for j in 0..m {
            let ki = k_eq[i];
            let kj = k_eq[j];
            let mut blk = vec![vec![0.0; kj]; ki];
            let mut rhs = vec![0.0; ki];
            for r in 0..n {
                let yj = y_eqs[j][r];
                for a in 0..ki {
                    let xa = x_eqs[i][r][a];
                    rhs[a] += xa * yj;
                    for b in 0..kj {
                        blk[a][b] += xa * x_eqs[j][r][b];
                    }
                }
            }
            xtx_blocks[i][j] = blk;
            xty_blocks[i][j] = rhs;
        }
    }

    let mean_df: f64 = k_eq.iter().map(|&ki| (n - ki) as f64).sum::<f64>() / (m as f64);
    let max_iter = if isure { 200 } else { 1 };
    let mut sigma = vec![vec![0.0; m]; m];
    let mut vcov = vec![vec![0.0; k_total]; k_total];

    for _ in 0..max_iter {
        for i in 0..m {
            for j in i..m {
                let dot: f64 = (0..n).map(|r| resids[i][r] * resids[j][r]).sum();
                let div = if dfk {
                    (((n - k_eq[i]) as f64) * ((n - k_eq[j]) as f64)).sqrt()
                } else if dfk2 {
                    mean_df
                } else {
                    n as f64
                };
                sigma[i][j] = dot / div;
                sigma[j][i] = sigma[i][j];
            }
        }
        let sigma_inv = invert_matrix(&sigma)
            .map_err(|_| "sureg: residual covariance matrix Sigma is singular".to_string())?;

        // Assemble full normal equations A * beta = rhs
        let mut a_mat = vec![vec![0.0; k_total]; k_total];
        let mut rhs_vec = vec![0.0; k_total];
        for i in 0..m {
            let oi = eq_offsets[i];
            let ki = k_eq[i];
            for j in 0..m {
                let oj = eq_offsets[j];
                let kj = k_eq[j];
                let sij = sigma_inv[i][j];
                for a in 0..ki {
                    rhs_vec[oi + a] += sij * xty_blocks[i][j][a];
                    for b in 0..kj {
                        a_mat[oi + a][oj + b] = sij * xtx_blocks[i][j][a][b];
                    }
                }
            }
        }
        let a_inv = invert_matrix(&a_mat)
            .map_err(|_| "sureg: normal equations matrix is singular".to_string())?;
        let mut new_beta = vec![0.0; k_total];
        for a in 0..k_total {
            for b in 0..k_total {
                new_beta[a] += a_inv[a][b] * rhs_vec[b];
            }
        }
        let max_diff = beta_all
            .iter()
            .zip(&new_beta)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        beta_all = new_beta;
        vcov = a_inv;

        // Update residuals
        for i in 0..m {
            let oi = eq_offsets[i];
            let ki = k_eq[i];
            for r in 0..n {
                let mut yhat = 0.0;
                for a in 0..ki {
                    yhat += x_eqs[i][r][a] * beta_all[oi + a];
                }
                resids[i][r] = y_eqs[i][r] - yhat;
            }
        }
        if max_diff < 1e-8 {
            break;
        }
    }

    // Breusch-Pagan test of independence uses the Sigma used in the GLS step
    // (first-stage OLS residuals for 1-step sure; converged Sigma for isure).
    let mut chi2_bp = 0.0;
    for i in 1..m {
        for j in 0..i {
            if sigma[i][i] > 0.0 && sigma[j][j] > 0.0 {
                let r_ij = sigma[i][j] / (sigma[i][i] * sigma[j][j]).sqrt();
                chi2_bp += (n as f64) * r_ij * r_ij;
            }
        }
    }
    let final_sigma = sigma;
    let df_bp = m * (m.saturating_sub(1)) / 2;

    let mut full_names = Vec::with_capacity(k_total);
    let mut eq_names = Vec::with_capacity(m);
    for eq in &equations {
        eq_names.push(eq.eq_name.clone());
        for tname in &eq.term_names {
            full_names.push(format!("{}:{tname}", eq.eq_name));
        }
        if !eq.noconstant {
            full_names.push(format!("{}:_cons", eq.eq_name));
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut sample_mask = vec![false; dataset.rows.len()];
    for &r in &est_rows {
        sample_mask[r] = true;
    }

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("sureg".to_string()));
    extra_e.insert(
        "method".to_string(),
        Cell::String(if isure { "isure" } else { "sure" }.to_string()),
    );
    extra_e.insert("eqnames".to_string(), Cell::String(eq_names.join(" ")));
    extra_e.insert("k_eq".to_string(), Cell::Number(m as f64));
    extra_e.insert("chi2_bp".to_string(), Cell::Number(chi2_bp));
    extra_e.insert("df_bp".to_string(), Cell::Number(df_bp as f64));
    if small {
        extra_e.insert("small".to_string(), Cell::String("small".to_string()));
    }

    let fitted = FittedRegression {
        kind: ModelKind::Mlogit, // uses full_names as-is (eq:var format)
        depvar_col: equations[0].depvar_col,
        depvar_name: eq_names.join(" "),
        term_names: full_names,
        terms: Vec::new(),
        coefs: beta_all,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: k_total.saturating_sub(m),
        df_r: if small { n.saturating_sub(k_eq[0]) } else { 0 },
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: k_total,
        vce: VceMode::Oim,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };

    Ok((fitted, final_sigma, chi2_bp, df_bp))
}

/// Zero-inflated Poisson regression (`[R] zip`, Lambert 1992).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_zip_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    count_names: Vec<String>,
    count_terms: Vec<DesignTerm>,
    count_nocons: bool,
    infl_names: Vec<String>,
    infl_terms: Vec<DesignTerm>,
    infl_nocons: bool,
    row_indices: &[usize],
    use_probit: bool,
    offset_col: Option<usize>,
    offset_is_log: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p1_x = count_terms.len();
    let p1 = p1_x + usize::from(!count_nocons);
    let p2_x = infl_terms.len();
    let p2 = p2_x + usize::from(!infl_nocons);
    let k_total = p1 + p2;

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut x1_mat: Vec<Vec<f64>> = Vec::new();
    let mut x2_mat: Vec<Vec<f64>> = Vec::new();
    let mut offsets: Vec<f64> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let off = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => {
                    if offset_is_log {
                        if v <= 0.0 {
                            continue;
                        }
                        v.ln()
                    } else {
                        v
                    }
                }
                None => continue,
            }
        } else {
            0.0
        };
        let ckey = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            String::new()
        };
        let mut r1 = Vec::with_capacity(p1);
        let mut ok = true;
        for term in &count_terms {
            if let Some(xv) = term.eval(cells) {
                r1.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !count_nocons {
            r1.push(1.0);
        }
        let mut r2 = Vec::with_capacity(p2);
        for term in &infl_terms {
            if let Some(xv) = term.eval(cells) {
                r2.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !infl_nocons {
            r2.push(1.0);
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
        y_vec.push(yv);
        x1_mat.push(r1);
        x2_mat.push(r2);
        offsets.push(off);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("zip: insufficient observations".to_string());
    }
    let n_zero = y_vec.iter().filter(|&&y| y == 0.0).count();
    let lg_y: Vec<f64> = y_vec.iter().map(|&y| ln_gamma(y + 1.0)).collect();

    let eval_zip_core = |params: &[f64],
                         x1: &[Vec<f64>],
                         k1: usize,
                         x2: &[Vec<f64>],
                         k2: usize|
     -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let kt = k1 + k2;
        let b1 = &params[..k1];
        let b2 = &params[k1..];
        let mut total_ll = 0.0;
        let mut grad = vec![0.0; kt];
        let mut scores = Vec::with_capacity(n);

        for i in 0..n {
            let mut eta1 = offsets[i];
            for j in 0..k1 {
                eta1 += x1[i][j] * b1[j];
            }
            eta1 = eta1.clamp(-40.0, 40.0);
            let lam = eta1.exp();

            let mut eta2 = 0.0;
            for j in 0..k2 {
                eta2 += x2[i][j] * b2[j];
            }
            eta2 = eta2.clamp(-30.0, 30.0);
            let (f_i, df_i) = if use_probit {
                let p = normal_cdf(eta2).clamp(1e-15, 1.0 - 1e-15);
                let pdf = (-0.5 * eta2 * eta2).exp() / (2.0 * std::f64::consts::PI).sqrt();
                (p, pdf)
            } else {
                let p = logistic(eta2).clamp(1e-15, 1.0 - 1e-15);
                (p, p * (1.0 - p))
            };

            let mut sc = vec![0.0; kt];
            if y_vec[i] == 0.0 {
                let e_ml = (-lam).exp();
                let p0 = (f_i + (1.0 - f_i) * e_ml).max(1e-300);
                total_ll += p0.ln();
                let d_eta1 = -(1.0 - f_i) * e_ml * lam / p0;
                let d_eta2 = (1.0 - e_ml) * df_i / p0;
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
            } else {
                total_ll += (1.0 - f_i).ln() - lam + y_vec[i] * eta1 - lg_y[i];
                let d_eta1 = y_vec[i] - lam;
                let d_eta2 = -df_i / (1.0 - f_i);
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
            }
            scores.push(sc);
        }
        (total_ll, grad, scores)
    };

    type ZipOptResult = (Vec<f64>, f64, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let optimize_zip = |init: Vec<f64>, x1: &[Vec<f64>], k1: usize, x2: &[Vec<f64>], k2: usize|
     -> ZipOptResult {
        let kt = k1 + k2;
        let mut params = init;
        let eps = 1e-5;
        let eval_neg_hess = |p: &[f64]| -> Vec<Vec<f64>> {
            let mut h = vec![vec![0.0; kt]; kt];
            for j in 0..kt {
                let mut pp = p.to_vec();
                let mut pm = p.to_vec();
                pp[j] += eps;
                pm[j] -= eps;
                let (_, gp, _) = eval_zip_core(&pp, x1, k1, x2, k2);
                let (_, gm, _) = eval_zip_core(&pm, x1, k1, x2, k2);
                for i in 0..kt {
                    h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
                }
            }
            for i in 0..kt {
                for j in (i + 1)..kt {
                    let avg = 0.5 * (h[i][j] + h[j][i]);
                    h[i][j] = avg;
                    h[j][i] = avg;
                }
            }
            h
        };

        for _ in 0..80 {
            let (cur_ll, grad, _) = eval_zip_core(&params, x1, k1, x2, k2);
            if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
                break;
            }
            let info = eval_neg_hess(&params);
            let mut lambda = 1e-8;
            let mut step = vec![0.0; kt];
            let mut solved = false;
            for _ in 0..10 {
                let mut reg_info = info.clone();
                for i in 0..kt {
                    reg_info[i][i] += lambda;
                }
                if let Ok(inv) = invert_matrix(&reg_info) {
                    let mut cand_step = vec![0.0; kt];
                    let mut dot = 0.0;
                    for i in 0..kt {
                        for j in 0..kt {
                            cand_step[i] += inv[i][j] * grad[j];
                        }
                        dot += cand_step[i] * grad[i];
                    }
                    if dot > 0.0 {
                        step = cand_step;
                        solved = true;
                        break;
                    }
                }
                lambda *= 10.0;
            }
            if !solved {
                break;
            }
            if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-10 {
                break;
            }
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..kt).map(|i| params[i] + alpha * step[i]).collect();
                let (cand_ll, _, _) = eval_zip_core(&cand, x1, k1, x2, k2);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    params = cand;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        let (ll, _, scores) = eval_zip_core(&params, x1, k1, x2, k2);
        let info = eval_neg_hess(&params);
        (params, ll, info, scores)
    };

    // Constant-only model (intercept-only count + full inflate()) per Stata [R] zip
    let mean_pos: f64 = {
        let pos: Vec<f64> = y_vec.iter().copied().filter(|&y| y > 0.0).collect();
        if pos.is_empty() {
            1.0
        } else {
            pos.iter().sum::<f64>() / (pos.len() as f64)
        }
    };
    let x1_null: Vec<Vec<f64>> = vec![vec![1.0]; n];
    let mut null_init = vec![mean_pos.ln()];
    null_init.extend(vec![0.0; p2]);
    let (null_params, ll_0, _, _) = optimize_zip(null_init, &x1_null, 1, &x2_mat, p2);

    // Full model initialized from null model
    let mut full_init = vec![0.0; k_total];
    if !count_nocons {
        full_init[p1 - 1] = null_params[0];
    }
    full_init[p1..(p1 + p2)].copy_from_slice(&null_params[1..(1 + p2)]);
    let (params, ll, final_info, obs_scores) =
        optimize_zip(full_init, &x1_mat, p1, &x2_mat, p2);

    let bread = invert_matrix(&final_info)
        .map_err(|_| "zip: singular information matrix".to_string())?;
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for sc in &obs_scores {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, sc) in obs_scores.iter().enumerate() {
                let entry = cscores
                    .entry(clusters[i].clone())
                    .or_insert_with(|| vec![0.0; k_total]);
                for a in 0..k_total {
                    entry[a] += sc[a];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for u in cscores.values() {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(k_total);
    for tname in &count_names {
        full_names.push(format!("{depvar_name}:{tname}"));
    }
    if !count_nocons {
        full_names.push(format!("{depvar_name}:_cons"));
    }
    for tname in &infl_names {
        full_names.push(format!("inflate:{tname}"));
    }
    if !infl_nocons {
        full_names.push("inflate:_cons".to_string());
    }

    let (chi2, chi2type) = if matches!(vce, VceMode::Ols | VceMode::Oim) && !count_nocons {
        ((2.0 * (ll - ll_0)).max(0.0), "LR")
    } else if p1_x > 0 {
        let mut vs = vec![vec![0.0; p1_x]; p1_x];
        for a in 0..p1_x {
            for b in 0..p1_x {
                vs[a][b] = vcov[a][b];
            }
        }
        let w = if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..p1_x {
                for b in 0..p1_x {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        };
        (w, "Wald")
    } else {
        (0.0, "LR")
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("zip".to_string()));
    extra_e.insert(
        "inflate".to_string(),
        Cell::String(if use_probit { "probit" } else { "logit" }.to_string()),
    );
    extra_e.insert("N_zero".to_string(), Cell::Number(n_zero as f64));
    extra_e.insert("chi2type".to_string(), Cell::String(chi2type.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Mlogit, // uses full_names as-is (eq:var format)
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: count_terms,
        coefs: params,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: p1_x,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: None,
        rank: k_total,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Truncated normal linear regression (`[R] truncreg`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_truncreg_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    ll_limit: Option<f64>,
    ul_limit: Option<f64>,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_x = terms.len();
    let p_beta = p_x + usize::from(!noconstant);
    let k_total = p_beta + 1; // beta + /sigma

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut x_mat: Vec<Vec<f64>> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_bf = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let ckey = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            String::new()
        };
        let mut xrow = Vec::with_capacity(p_beta);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        n_bf += 1;
        if let Some(lo) = ll_limit {
            if yv <= lo {
                continue;
            }
        }
        if let Some(hi) = ul_limit {
            if yv >= hi {
                continue;
            }
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
        y_vec.push(yv);
        x_mat.push(xrow);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("truncreg: insufficient observations after truncation".to_string());
    }

    // Initialize from OLS on the truncated sample
    let mut xtx = vec![vec![0.0; p_beta]; p_beta];
    let mut xty = vec![0.0; p_beta];
    for i in 0..n {
        for a in 0..p_beta {
            xty[a] += x_mat[i][a] * y_vec[i];
            for b in a..p_beta {
                xtx[a][b] += x_mat[i][a] * x_mat[i][b];
            }
        }
    }
    for a in 0..p_beta {
        for b in 0..a {
            xtx[a][b] = xtx[b][a];
        }
    }
    let inv_xtx = invert_matrix(&xtx).map_err(|_| "truncreg: singular X'X matrix".to_string())?;
    let mut init = vec![0.0; k_total];
    for a in 0..p_beta {
        for b in 0..p_beta {
            init[a] += inv_xtx[a][b] * xty[b];
        }
    }
    let mut rss0 = 0.0;
    for i in 0..n {
        let xb: f64 = x_mat[i].iter().zip(&init[..p_beta]).map(|(x, b)| x * b).sum();
        rss0 += (y_vec[i] - xb).powi(2);
    }
    init[p_beta] = (rss0 / (n as f64)).sqrt().max(1e-3);

    let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();

    let eval_trunc = |params: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let beta = &params[..p_beta];
        let sigma = params[p_beta];
        if sigma <= 1e-12 {
            return (f64::NEG_INFINITY, vec![0.0; k_total], Vec::new());
        }
        let mut total_ll = 0.0;
        let mut grad = vec![0.0; k_total];
        let mut scores = Vec::with_capacity(n);

        for i in 0..n {
            let mut xb = 0.0;
            for j in 0..p_beta {
                xb += x_mat[i][j] * beta[j];
            }
            let z = (y_vec[i] - xb) / sigma;
            let (phi_u, pdf_u, zu) = match ul_limit {
                Some(hi) => {
                    let u = (hi - xb) / sigma;
                    (normal_cdf(u), (-0.5 * u * u).exp() * inv_sqrt_2pi, u)
                }
                None => (1.0, 0.0, 0.0),
            };
            let (phi_l, pdf_l, zl) = match ll_limit {
                Some(lo) => {
                    let l = (lo - xb) / sigma;
                    (normal_cdf(l), (-0.5 * l * l).exp() * inv_sqrt_2pi, l)
                }
                None => (0.0, 0.0, 0.0),
            };
            let prob = (phi_u - phi_l).max(1e-300);
            total_ll += -half_ln_2pi - sigma.ln() - 0.5 * z * z - prob.ln();

            let d_xb = (z + (pdf_u - pdf_l) / prob) / sigma;
            let d_sig = (-1.0 + z * z + (zu * pdf_u - zl * pdf_l) / prob) / sigma;
            let mut sc = vec![0.0; k_total];
            for j in 0..p_beta {
                let g = d_xb * x_mat[i][j];
                grad[j] += g;
                sc[j] = g;
            }
            grad[p_beta] += d_sig;
            sc[p_beta] = d_sig;
            scores.push(sc);
        }
        (total_ll, grad, scores)
    };

    let eval_neg_hess = |params: &[f64]| -> Vec<Vec<f64>> {
        let mut h = vec![vec![0.0; k_total]; k_total];
        for j in 0..k_total {
            let eps = 1e-5 * params[j].abs().max(1.0);
            let mut pp = params.to_vec();
            let mut pm = params.to_vec();
            pp[j] += eps;
            pm[j] -= eps;
            let (_, gp, _) = eval_trunc(&pp);
            let (_, gm, _) = eval_trunc(&pm);
            for i in 0..k_total {
                h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
            }
        }
        for i in 0..k_total {
            for j in (i + 1)..k_total {
                let avg = 0.5 * (h[i][j] + h[j][i]);
                h[i][j] = avg;
                h[j][i] = avg;
            }
        }
        h
    };

    let mut params = init;
    for _ in 0..100 {
        let (cur_ll, grad, _) = eval_trunc(&params);
        if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
            break;
        }
        let info = eval_neg_hess(&params);
        let mut lambda = 1e-8;
        let mut step = vec![0.0; k_total];
        let mut solved = false;
        for _ in 0..12 {
            let mut reg_info = info.clone();
            for i in 0..k_total {
                reg_info[i][i] += lambda;
            }
            if let Ok(inv) = invert_matrix(&reg_info) {
                let mut cand_step = vec![0.0; k_total];
                let mut dot = 0.0;
                for i in 0..k_total {
                    for j in 0..k_total {
                        cand_step[i] += inv[i][j] * grad[j];
                    }
                    dot += cand_step[i] * grad[i];
                }
                if dot > 0.0 {
                    step = cand_step;
                    solved = true;
                    break;
                }
            }
            lambda *= 10.0;
        }
        if !solved {
            break;
        }
        let max_rel = step
            .iter()
            .zip(&params)
            .map(|(s, p)| s.abs() / p.abs().max(1.0))
            .fold(0.0_f64, f64::max);
        if max_rel < 1e-10 {
            break;
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..30 {
            let cand: Vec<f64> = (0..k_total).map(|i| params[i] + alpha * step[i]).collect();
            if cand[p_beta] > 1e-10 {
                let (cand_ll, _, _) = eval_trunc(&cand);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    params = cand;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let (ll, _, obs_scores) = eval_trunc(&params);
    let final_info = eval_neg_hess(&params);
    let bread = invert_matrix(&final_info)
        .map_err(|_| "truncreg: singular information matrix".to_string())?;
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for sc in &obs_scores {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, sc) in obs_scores.iter().enumerate() {
                let entry = cscores
                    .entry(clusters[i].clone())
                    .or_insert_with(|| vec![0.0; k_total]);
                for a in 0..k_total {
                    entry[a] += sc[a];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for u in cscores.values() {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/sigma".to_string());

    let chi2 = if p_x > 0 {
        let mut vs = vec![vec![0.0; p_x]; p_x];
        for a in 0..p_x {
            for b in 0..p_x {
                vs[a][b] = vcov[a][b];
            }
        }
        if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..p_x {
                for b in 0..p_x {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("truncreg".to_string()));
    extra_e.insert("N_bf".to_string(), Cell::Number(n_bf as f64));
    extra_e.insert("sigma".to_string(), Cell::Number(params[p_beta]));
    extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Tobit, // shares (beta..., _cons, /sigma) param layout
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs: params,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: p_x,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0: None,
        chi2: Some(chi2),
        r2_p: None,
        rank: k_total,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Zero-inflated negative binomial (NB2) regression (`[R] zinb`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_zinb_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    count_names: Vec<String>,
    count_terms: Vec<DesignTerm>,
    count_nocons: bool,
    infl_names: Vec<String>,
    infl_terms: Vec<DesignTerm>,
    infl_nocons: bool,
    row_indices: &[usize],
    use_probit: bool,
    offset_col: Option<usize>,
    offset_is_log: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p1_x = count_terms.len();
    let p1 = p1_x + usize::from(!count_nocons);
    let p2_x = infl_terms.len();
    let p2 = p2_x + usize::from(!infl_nocons);
    let k_total = p1 + p2 + 1; // count + inflate + /lnalpha

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut x1_mat: Vec<Vec<f64>> = Vec::new();
    let mut x2_mat: Vec<Vec<f64>> = Vec::new();
    let mut offsets: Vec<f64> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let off = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => {
                    if offset_is_log {
                        if v <= 0.0 {
                            continue;
                        }
                        v.ln()
                    } else {
                        v
                    }
                }
                None => continue,
            }
        } else {
            0.0
        };
        let ckey = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            String::new()
        };
        let mut r1 = Vec::with_capacity(p1);
        let mut ok = true;
        for term in &count_terms {
            if let Some(xv) = term.eval(cells) {
                r1.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !count_nocons {
            r1.push(1.0);
        }
        let mut r2 = Vec::with_capacity(p2);
        for term in &infl_terms {
            if let Some(xv) = term.eval(cells) {
                r2.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !infl_nocons {
            r2.push(1.0);
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
        y_vec.push(yv);
        x1_mat.push(r1);
        x2_mat.push(r2);
        offsets.push(off);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("zinb: insufficient observations".to_string());
    }
    let n_zero = y_vec.iter().filter(|&&y| y == 0.0).count();
    let lg_y: Vec<f64> = y_vec.iter().map(|&y| ln_gamma(y + 1.0)).collect();

    let eval_zinb_core = |params: &[f64],
                          x1: &[Vec<f64>],
                          k1: usize,
                          x2: &[Vec<f64>],
                          k2: usize|
     -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let kt = k1 + k2 + 1;
        let b1 = &params[..k1];
        let b2 = &params[k1..(k1 + k2)];
        let lnalpha = params[k1 + k2].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let lg_theta = ln_gamma(theta);
        let dg_theta = digamma(theta);

        let mut total_ll = 0.0;
        let mut grad = vec![0.0; kt];
        let mut scores = Vec::with_capacity(n);

        for i in 0..n {
            let mut eta1 = offsets[i];
            for j in 0..k1 {
                eta1 += x1[i][j] * b1[j];
            }
            eta1 = eta1.clamp(-40.0, 40.0);
            let lam = eta1.exp();

            let mut eta2 = 0.0;
            for j in 0..k2 {
                eta2 += x2[i][j] * b2[j];
            }
            eta2 = eta2.clamp(-30.0, 30.0);
            let (f_i, df_i) = if use_probit {
                let p = normal_cdf(eta2).clamp(1e-15, 1.0 - 1e-15);
                let pdf = (-0.5 * eta2 * eta2).exp() / (2.0 * std::f64::consts::PI).sqrt();
                (p, pdf)
            } else {
                let p = logistic(eta2).clamp(1e-15, 1.0 - 1e-15);
                (p, p * (1.0 - p))
            };

            let p_nb = theta / (theta + lam);
            let mut sc = vec![0.0; kt];
            if y_vec[i] == 0.0 {
                let q0 = (theta * p_nb.ln()).exp();
                let p0 = (f_i + (1.0 - f_i) * q0).max(1e-300);
                total_ll += p0.ln();
                let d_eta1 = -(1.0 - f_i) * q0 * theta * lam / ((theta + lam) * p0);
                let d_eta2 = (1.0 - q0) * df_i / p0;
                let dq0_dtheta = q0 * (p_nb.ln() + lam / (theta + lam));
                let d_lna = -(1.0 - f_i) * theta * dq0_dtheta / p0;
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
                grad[k1 + k2] += d_lna;
                sc[k1 + k2] = d_lna;
            } else {
                let y = y_vec[i];
                total_ll += (1.0 - f_i).ln() + ln_gamma(y + theta) - lg_theta - lg_y[i]
                    + theta * p_nb.ln()
                    + y * (lam / (theta + lam)).ln();
                let d_eta1 = theta * (y - lam) / (theta + lam);
                let d_eta2 = -df_i / (1.0 - f_i);
                let d_dtheta = digamma(y + theta) - dg_theta + p_nb.ln() + (lam - y) / (theta + lam);
                let d_lna = -theta * d_dtheta;
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
                grad[k1 + k2] += d_lna;
                sc[k1 + k2] = d_lna;
            }
            scores.push(sc);
        }
        (total_ll, grad, scores)
    };

    type ZinbOptResult = (Vec<f64>, f64, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let optimize_zinb = |init: Vec<f64>, x1: &[Vec<f64>], k1: usize, x2: &[Vec<f64>], k2: usize|
     -> ZinbOptResult {
        let kt = k1 + k2 + 1;
        let mut params = init;
        let eps = 1e-5;
        let eval_neg_hess = |p: &[f64]| -> Vec<Vec<f64>> {
            let mut h = vec![vec![0.0; kt]; kt];
            for j in 0..kt {
                let mut pp = p.to_vec();
                let mut pm = p.to_vec();
                pp[j] += eps;
                pm[j] -= eps;
                let (_, gp, _) = eval_zinb_core(&pp, x1, k1, x2, k2);
                let (_, gm, _) = eval_zinb_core(&pm, x1, k1, x2, k2);
                for i in 0..kt {
                    h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
                }
            }
            for i in 0..kt {
                for j in (i + 1)..kt {
                    let avg = 0.5 * (h[i][j] + h[j][i]);
                    h[i][j] = avg;
                    h[j][i] = avg;
                }
            }
            h
        };

        for _ in 0..100 {
            let (cur_ll, grad, _) = eval_zinb_core(&params, x1, k1, x2, k2);
            if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
                break;
            }
            let info = eval_neg_hess(&params);
            let mut lambda = 1e-8;
            let mut step = vec![0.0; kt];
            let mut solved = false;
            for _ in 0..12 {
                let mut reg_info = info.clone();
                for i in 0..kt {
                    reg_info[i][i] += lambda;
                }
                if let Ok(inv) = invert_matrix(&reg_info) {
                    let mut cand_step = vec![0.0; kt];
                    let mut dot = 0.0;
                    for i in 0..kt {
                        for j in 0..kt {
                            cand_step[i] += inv[i][j] * grad[j];
                        }
                        dot += cand_step[i] * grad[i];
                    }
                    if dot > 0.0 {
                        step = cand_step;
                        solved = true;
                        break;
                    }
                }
                lambda *= 10.0;
            }
            if !solved {
                break;
            }
            if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-10 {
                break;
            }
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..kt).map(|i| params[i] + alpha * step[i]).collect();
                let (cand_ll, _, _) = eval_zinb_core(&cand, x1, k1, x2, k2);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    params = cand;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        let (ll, _, scores) = eval_zinb_core(&params, x1, k1, x2, k2);
        let info = eval_neg_hess(&params);
        (params, ll, info, scores)
    };

    // Constant-only model (intercept-only count + full inflate() + /lnalpha)
    let mean_pos: f64 = {
        let pos: Vec<f64> = y_vec.iter().copied().filter(|&y| y > 0.0).collect();
        if pos.is_empty() {
            1.0
        } else {
            pos.iter().sum::<f64>() / (pos.len() as f64)
        }
    };
    let x1_null: Vec<Vec<f64>> = vec![vec![1.0]; n];
    let mut null_init = vec![mean_pos.ln()];
    null_init.extend(vec![0.0; p2]);
    null_init.push(0.0); // initial lnalpha = 0
    let (null_params, ll_0, _, _) = optimize_zinb(null_init, &x1_null, 1, &x2_mat, p2);

    let mut full_init = vec![0.0; k_total];
    if !count_nocons {
        full_init[p1 - 1] = null_params[0];
    }
    full_init[p1..(p1 + p2)].copy_from_slice(&null_params[1..(1 + p2)]);
    full_init[p1 + p2] = null_params[1 + p2];
    let (params, ll, final_info, obs_scores) =
        optimize_zinb(full_init, &x1_mat, p1, &x2_mat, p2);

    let bread = invert_matrix(&final_info)
        .map_err(|_| "zinb: singular information matrix".to_string())?;
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for sc in &obs_scores {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, sc) in obs_scores.iter().enumerate() {
                let entry = cscores
                    .entry(clusters[i].clone())
                    .or_insert_with(|| vec![0.0; k_total]);
                for a in 0..k_total {
                    entry[a] += sc[a];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for u in cscores.values() {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(k_total);
    for tname in &count_names {
        full_names.push(format!("{depvar_name}:{tname}"));
    }
    if !count_nocons {
        full_names.push(format!("{depvar_name}:_cons"));
    }
    for tname in &infl_names {
        full_names.push(format!("inflate:{tname}"));
    }
    if !infl_nocons {
        full_names.push("inflate:_cons".to_string());
    }
    full_names.push("/lnalpha".to_string());

    let (chi2, chi2type) = if matches!(vce, VceMode::Ols | VceMode::Oim) && !count_nocons {
        ((2.0 * (ll - ll_0)).max(0.0), "LR")
    } else if p1_x > 0 {
        let mut vs = vec![vec![0.0; p1_x]; p1_x];
        for a in 0..p1_x {
            for b in 0..p1_x {
                vs[a][b] = vcov[a][b];
            }
        }
        let w = if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..p1_x {
                for b in 0..p1_x {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        };
        (w, "Wald")
    } else {
        (0.0, "LR")
    };

    let alpha_val = params[p1 + p2].exp();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("zinb".to_string()));
    extra_e.insert(
        "inflate".to_string(),
        Cell::String(if use_probit { "probit" } else { "logit" }.to_string()),
    );
    extra_e.insert("N_zero".to_string(), Cell::Number(n_zero as f64));
    extra_e.insert("alpha".to_string(), Cell::Number(alpha_val));
    extra_e.insert("chi2type".to_string(), Cell::String(chi2type.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Mlogit, // uses full_names as-is (eq:var + /lnalpha format)
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: count_terms,
        coefs: params,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: p1_x,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: None,
        rank: k_total,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsMethod {
    Ra,
    Ipw,
    Aipw,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsStat {
    Ate,
    Atet,
    Pomeans,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsOutcomeModel {
    Linear,
    Logit,
    Probit,
    Poisson,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsTreatModel {
    Logit,
    Probit,
}

#[allow(dead_code)]
pub struct TeffectsResult {
    pub method: TeffectsMethod,
    pub stat: TeffectsStat,
    pub depvar: String,
    pub tvar: String,
    pub n_obs: usize,
    pub coef_names: Vec<String>,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
}

fn fit_glm_subset(
    x: &[Vec<f64>],
    y: &[f64],
    subset: &[usize],
    model: TeffectsOutcomeModel,
) -> Result<Vec<f64>, String> {
    let p = x[0].len();
    let n_sub = subset.len();
    if n_sub <= p {
        return Err("insufficient observations in treatment group".to_string());
    }
    if model == TeffectsOutcomeModel::Linear {
        let xs: Vec<Vec<f64>> = subset.iter().map(|&i| x[i].clone()).collect();
        let ys: Vec<f64> = subset.iter().map(|&i| y[i]).collect();
        let (b, _, _) = solve_ols_qr(xs, ys);
        return Ok(b);
    }
    let mut beta = vec![0.0; p];
    let ybar: f64 = subset.iter().map(|&i| y[i]).sum::<f64>() / (n_sub as f64);
    beta[p - 1] = match model {
        TeffectsOutcomeModel::Logit => {
            let c = ybar.clamp(1e-6, 1.0 - 1e-6);
            (c / (1.0 - c)).ln()
        }
        TeffectsOutcomeModel::Probit => 0.0,
        TeffectsOutcomeModel::Poisson => ybar.max(1e-6).ln(),
        TeffectsOutcomeModel::Linear => 0.0,
    };
    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for &i in subset {
            let eta: f64 = (0..p).map(|j| x[i][j] * b[j]).sum();
            let yi = y[i];
            match model {
                TeffectsOutcomeModel::Logit => {
                    let pr = (1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp())).clamp(1e-15, 1.0 - 1e-15);
                    ll += yi * pr.ln() + (1.0 - yi) * (1.0 - pr).ln();
                }
                TeffectsOutcomeModel::Probit => {
                    let pr = normal_cdf(eta.clamp(-8.0, 8.0)).clamp(1e-15, 1.0 - 1e-15);
                    ll += yi * pr.ln() + (1.0 - yi) * (1.0 - pr).ln();
                }
                TeffectsOutcomeModel::Poisson => {
                    let ec = eta.clamp(-30.0, 30.0);
                    ll += yi * ec - ec.exp();
                }
                TeffectsOutcomeModel::Linear => {}
            }
        }
        ll
    };
    let mut cur_ll = eval_ll(&beta);
    for _ in 0..50 {
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for &i in subset {
            let eta: f64 = (0..p).map(|j| x[i][j] * beta[j]).sum();
            let yi = y[i];
            let (u, hw) = match model {
                TeffectsOutcomeModel::Logit => {
                    let pr = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                    (yi - pr, (pr * (1.0 - pr)).max(1e-12))
                }
                TeffectsOutcomeModel::Probit => {
                    let ec = eta.clamp(-8.0, 8.0);
                    let pr = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(ec);
                    if yi > 0.5 {
                        let r = phi / pr;
                        (r, (r * (ec + r)).max(1e-12))
                    } else {
                        let r = phi / (1.0 - pr);
                        (-r, (r * (-ec + r)).max(1e-12))
                    }
                }
                TeffectsOutcomeModel::Poisson => {
                    let mu = eta.clamp(-30.0, 30.0).exp();
                    (yi - mu, mu.max(1e-12))
                }
                TeffectsOutcomeModel::Linear => (0.0, 1.0),
            };
            for a in 0..p {
                grad[a] += u * x[i][a];
                let hxa = hw * x[i][a];
                for b in 0..p {
                    hess[a][b] += hxa * x[i][b];
                }
            }
        }
        let Ok(step) = solve_linear_system(&hess, &grad) else {
            break;
        };
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..20 {
            let cand: Vec<f64> = (0..p).map(|j| beta[j] + alpha * step[j]).collect();
            let cand_ll = eval_ll(&cand);
            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-10 {
                beta = cand;
                cur_ll = cand_ll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || max_step * alpha < 1e-11 {
            break;
        }
    }
    Ok(beta)
}

fn eval_om_mean_and_score(y: f64, eta: f64, model: TeffectsOutcomeModel) -> (f64, f64) {
    match model {
        TeffectsOutcomeModel::Linear => (eta, y - eta),
        TeffectsOutcomeModel::Logit => {
            let pr = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
            (pr, y - pr)
        }
        TeffectsOutcomeModel::Probit => {
            let ec = eta.clamp(-8.0, 8.0);
            let pr = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
            let phi = normal_pdf(ec);
            let sc = if y > 0.5 { phi / pr } else { -phi / (1.0 - pr) };
            (pr, sc)
        }
        TeffectsOutcomeModel::Poisson => {
            let mu = eta.clamp(-30.0, 30.0).exp();
            (mu, y - mu)
        }
    }
}

fn eval_tm_prob_and_score(t: f64, eta: f64, model: TeffectsTreatModel) -> (f64, f64) {
    match model {
        TeffectsTreatModel::Logit => {
            let pr = (1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp())).clamp(1e-12, 1.0 - 1e-12);
            (pr, t - pr)
        }
        TeffectsTreatModel::Probit => {
            let ec = eta.clamp(-8.0, 8.0);
            let pr = normal_cdf(ec).clamp(1e-12, 1.0 - 1e-12);
            let phi = normal_pdf(ec);
            let sc = if t > 0.5 { phi / pr } else { -phi / (1.0 - pr) };
            (pr, sc)
        }
    }
}

/// Stacked estimating-equation (GMM / M-estimation) sandwich variance:
///   V = (1/N) * G^{-1} * S * (G^{-1})^T
/// where S = (1/N) sum s_i s_i^T and G = d/dtheta^T [(1/N) sum s_i(theta)].
fn m_estimation_vcov<F>(theta: &[f64], n: usize, eval_moments: F) -> Result<Vec<Vec<f64>>, String>
where
    F: Fn(&[f64]) -> Vec<Vec<f64>>,
{
    let m = theta.len();
    let s_mat = eval_moments(theta);
    let nf = n as f64;
    let mut s_cov = vec![vec![0.0; m]; m];
    for row in &s_mat {
        for a in 0..m {
            let ra = row[a];
            for b in 0..m {
                s_cov[a][b] += ra * row[b];
            }
        }
    }
    for row in &mut s_cov {
        for v in row {
            *v /= nf;
        }
    }

    // Central finite-difference Jacobian G of mean moment vector
    let mut g_mat = vec![vec![0.0; m]; m];
    for col in 0..m {
        let h = 1e-6 * theta[col].abs().max(1.0);
        let mut tp = theta.to_vec();
        let mut tm = theta.to_vec();
        tp[col] += h;
        tm[col] -= h;
        let sp = eval_moments(&tp);
        let sm = eval_moments(&tm);
        for row in 0..m {
            let mut sum_diff = 0.0;
            for i in 0..n {
                sum_diff += sp[i][row] - sm[i][row];
            }
            g_mat[row][col] = sum_diff / (2.0 * h * nf);
        }
    }

    let g_inv = invert_matrix(&g_mat)?;
    // V = (1/N) * G^{-1} * S * (G^{-1})^T
    let mut tmp = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..m {
                s += g_inv[i][k] * s_cov[k][j];
            }
            tmp[i][j] = s;
        }
    }
    let mut vcov = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..m {
                s += tmp[i][k] * g_inv[j][k];
            }
            vcov[i][j] = s / nf;
        }
    }
    Ok(vcov)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_teffects(
    dataset: &Dataset,
    method: TeffectsMethod,
    stat: TeffectsStat,
    ovar: &str,
    om_rhs: &[String],
    omodel: TeffectsOutcomeModel,
    tvar: &str,
    tm_rhs: &[String],
    tmodel: TeffectsTreatModel,
    mask: &[bool],
) -> Result<TeffectsResult, String> {
    let ovar_col = dataset.column_index(ovar)?;
    let ovar_name = dataset.variables[ovar_col].name.clone();
    let tvar_col = dataset.column_index(tvar)?;
    let tvar_name = dataset.variables[tvar_col].name.clone();

    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (_, om_terms) = if !om_rhs.is_empty() && method != TeffectsMethod::Ipw {
        expand_rhs_design(dataset, om_rhs, &sel_rows)?
    } else {
        (Vec::new(), Vec::new())
    };
    let (_, tm_terms) = if !tm_rhs.is_empty() && method != TeffectsMethod::Ra {
        expand_rhs_design(dataset, tm_rhs, &sel_rows)?
    } else {
        (Vec::new(), Vec::new())
    };
    let px = om_terms.len() + 1;
    let pz = tm_terms.len() + 1;

    let mut y_vec = Vec::new();
    let mut t_vec = Vec::new();
    let mut x_mat = Vec::new();
    let mut z_mat = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[ovar_col].as_number() else {
            continue;
        };
        let Some(tv_raw) = cells[tvar_col].as_number() else {
            continue;
        };
        let tv = if tv_raw != 0.0 { 1.0 } else { 0.0 };
        let mut xrow = Vec::with_capacity(px);
        let mut ok = true;
        for term in &om_terms {
            if let Some(v) = term.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        xrow.push(1.0);
        let mut zrow = Vec::with_capacity(pz);
        for term in &tm_terms {
            if let Some(v) = term.eval(cells) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        zrow.push(1.0);
        y_vec.push(yv);
        t_vec.push(tv);
        x_mat.push(xrow);
        z_mat.push(zrow);
    }
    let n = y_vec.len();
    if n < 4 {
        return Err("insufficient observations for teffects".to_string());
    }
    let idx0: Vec<usize> = (0..n).filter(|&i| t_vec[i] < 0.5).collect();
    let idx1: Vec<usize> = (0..n).filter(|&i| t_vec[i] > 0.5).collect();
    let all_idx: Vec<usize> = (0..n).collect();
    if idx0.is_empty() || idx1.is_empty() {
        return Err("treatment variable must have both 0 and 1 observations".to_string());
    }

    let tm_as_om = match tmodel {
        TeffectsTreatModel::Logit => TeffectsOutcomeModel::Logit,
        TeffectsTreatModel::Probit => TeffectsOutcomeModel::Probit,
    };

    let (theta_full, param_indices, coef_names, vcov_full) = match method {
        TeffectsMethod::Ra => {
            let b0 = fit_glm_subset(&x_mat, &y_vec, &idx0, omodel)?;
            let b1 = fit_glm_subset(&x_mat, &y_vec, &idx1, omodel)?;
            let m0: Vec<f64> = (0..n)
                .map(|i| {
                    let eta: f64 = (0..px).map(|j| x_mat[i][j] * b0[j]).sum();
                    eval_om_mean_and_score(y_vec[i], eta, omodel).0
                })
                .collect();
            let m1: Vec<f64> = (0..n)
                .map(|i| {
                    let eta: f64 = (0..px).map(|j| x_mat[i][j] * b1[j]).sum();
                    eval_om_mean_and_score(y_vec[i], eta, omodel).0
                })
                .collect();
            let (est_a, est_b) = match stat {
                TeffectsStat::Ate => {
                    let po0 = m0.iter().sum::<f64>() / (n as f64);
                    let po1 = m1.iter().sum::<f64>() / (n as f64);
                    (po1 - po0, po0)
                }
                TeffectsStat::Atet => {
                    let nt = idx1.len() as f64;
                    let po0 = idx1.iter().map(|&i| m0[i]).sum::<f64>() / nt;
                    let po1 = idx1.iter().map(|&i| m1[i]).sum::<f64>() / nt;
                    (po1 - po0, po0)
                }
                TeffectsStat::Pomeans => {
                    let po0 = m0.iter().sum::<f64>() / (n as f64);
                    let po1 = m1.iter().sum::<f64>() / (n as f64);
                    (po0, po1)
                }
            };
            let mut theta = Vec::with_capacity(2 * px + 2);
            theta.extend_from_slice(&b0);
            theta.extend_from_slice(&b1);
            theta.push(est_a);
            theta.push(est_b);
            let ia = 2 * px;
            let ib = 2 * px + 1;
            let vcov = m_estimation_vcov(&theta, n, |th| {
                let tb0 = &th[0..px];
                let tb1 = &th[px..2 * px];
                let pa = th[ia];
                let pb = th[ib];
                (0..n)
                    .map(|i| {
                        let mut s = vec![0.0; 2 * px + 2];
                        let eta0: f64 = (0..px).map(|j| x_mat[i][j] * tb0[j]).sum();
                        let eta1: f64 = (0..px).map(|j| x_mat[i][j] * tb1[j]).sum();
                        let (mu0, sc0) = eval_om_mean_and_score(y_vec[i], eta0, omodel);
                        let (mu1, sc1) = eval_om_mean_and_score(y_vec[i], eta1, omodel);
                        if t_vec[i] < 0.5 {
                            for j in 0..px {
                                s[j] = sc0 * x_mat[i][j];
                            }
                        } else {
                            for j in 0..px {
                                s[px + j] = sc1 * x_mat[i][j];
                            }
                        }
                        match stat {
                            TeffectsStat::Ate => {
                                s[ia] = (mu1 - mu0) - pa;
                                s[ib] = mu0 - pb;
                            }
                            TeffectsStat::Atet => {
                                s[ia] = t_vec[i] * ((mu1 - mu0) - pa);
                                s[ib] = t_vec[i] * (mu0 - pb);
                            }
                            TeffectsStat::Pomeans => {
                                s[ia] = mu0 - pa;
                                s[ib] = mu1 - pb;
                            }
                        }
                        s
                    })
                    .collect()
            })?;
            let names = match stat {
                TeffectsStat::Ate => vec![
                    format!("ATE:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Atet => vec![
                    format!("ATET:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Pomeans => vec![
                    format!("POmeans:0.{tvar_name}"),
                    format!("POmeans:1.{tvar_name}"),
                ],
            };
            (theta, vec![ia, ib], names, vcov)
        }
        TeffectsMethod::Ipw => {
            let gamma = fit_glm_subset(&z_mat, &t_vec, &all_idx, tm_as_om)?;
            let ps: Vec<f64> = (0..n)
                .map(|i| {
                    let eta: f64 = (0..pz).map(|j| z_mat[i][j] * gamma[j]).sum();
                    eval_tm_prob_and_score(t_vec[i], eta, tmodel).0
                })
                .collect();
            let (est_a, est_b) = match stat {
                TeffectsStat::Ate => {
                    let (mut n0, mut d0, mut n1, mut d1) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..n {
                        if t_vec[i] < 0.5 {
                            let w = 1.0 / (1.0 - ps[i]);
                            n0 += w * y_vec[i];
                            d0 += w;
                        } else {
                            let w = 1.0 / ps[i];
                            n1 += w * y_vec[i];
                            d1 += w;
                        }
                    }
                    let po0 = n0 / d0;
                    let po1 = n1 / d1;
                    (po1 - po0, po0)
                }
                TeffectsStat::Atet => {
                    let (mut n0, mut d0, mut n1, mut d1) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..n {
                        if t_vec[i] < 0.5 {
                            let w = ps[i] / (1.0 - ps[i]);
                            n0 += w * y_vec[i];
                            d0 += w;
                        } else {
                            n1 += y_vec[i];
                            d1 += 1.0;
                        }
                    }
                    let po0 = n0 / d0;
                    let po1 = n1 / d1;
                    (po1 - po0, po0)
                }
                TeffectsStat::Pomeans => {
                    let (mut n0, mut d0, mut n1, mut d1) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..n {
                        if t_vec[i] < 0.5 {
                            let w = 1.0 / (1.0 - ps[i]);
                            n0 += w * y_vec[i];
                            d0 += w;
                        } else {
                            let w = 1.0 / ps[i];
                            n1 += w * y_vec[i];
                            d1 += w;
                        }
                    }
                    (n0 / d0, n1 / d1)
                }
            };
            let mut theta = Vec::with_capacity(pz + 2);
            theta.extend_from_slice(&gamma);
            theta.push(est_a);
            theta.push(est_b);
            let ia = pz;
            let ib = pz + 1;
            let vcov = m_estimation_vcov(&theta, n, |th| {
                let tg = &th[0..pz];
                let pa = th[ia];
                let pb = th[ib];
                (0..n)
                    .map(|i| {
                        let mut s = vec![0.0; pz + 2];
                        let eta: f64 = (0..pz).map(|j| z_mat[i][j] * tg[j]).sum();
                        let (pr, sc) = eval_tm_prob_and_score(t_vec[i], eta, tmodel);
                        for j in 0..pz {
                            s[j] = sc * z_mat[i][j];
                        }
                        match stat {
                            TeffectsStat::Ate => {
                                s[ib] = ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - pb);
                                s[ia] = (t_vec[i] / pr) * (y_vec[i] - (pb + pa));
                            }
                            TeffectsStat::Atet => {
                                s[ib] = ((1.0 - t_vec[i]) * pr / (1.0 - pr)) * (y_vec[i] - pb);
                                s[ia] = t_vec[i] * (y_vec[i] - (pb + pa));
                            }
                            TeffectsStat::Pomeans => {
                                s[ia] = ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - pa);
                                s[ib] = (t_vec[i] / pr) * (y_vec[i] - pb);
                            }
                        }
                        s
                    })
                    .collect()
            })?;
            let names = match stat {
                TeffectsStat::Ate => vec![
                    format!("ATE:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Atet => vec![
                    format!("ATET:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Pomeans => vec![
                    format!("POmeans:0.{tvar_name}"),
                    format!("POmeans:1.{tvar_name}"),
                ],
            };
            (theta, vec![ia, ib], names, vcov)
        }
        TeffectsMethod::Aipw => {
            let gamma = fit_glm_subset(&z_mat, &t_vec, &all_idx, tm_as_om)?;
            let b0 = fit_glm_subset(&x_mat, &y_vec, &idx0, omodel)?;
            let b1 = fit_glm_subset(&x_mat, &y_vec, &idx1, omodel)?;
            let mut sum0 = 0.0;
            let mut sum1 = 0.0;
            for i in 0..n {
                let etaz: f64 = (0..pz).map(|j| z_mat[i][j] * gamma[j]).sum();
                let pr = eval_tm_prob_and_score(t_vec[i], etaz, tmodel).0;
                let eta0: f64 = (0..px).map(|j| x_mat[i][j] * b0[j]).sum();
                let eta1: f64 = (0..px).map(|j| x_mat[i][j] * b1[j]).sum();
                let m0 = eval_om_mean_and_score(y_vec[i], eta0, omodel).0;
                let m1 = eval_om_mean_and_score(y_vec[i], eta1, omodel).0;
                sum0 += ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - m0) + m0;
                sum1 += (t_vec[i] / pr) * (y_vec[i] - m1) + m1;
            }
            let po0 = sum0 / (n as f64);
            let po1 = sum1 / (n as f64);
            let (est_a, est_b) = match stat {
                TeffectsStat::Pomeans => (po0, po1),
                _ => (po1 - po0, po0),
            };
            let m_tot = pz + 2 * px + 2;
            let mut theta = Vec::with_capacity(m_tot);
            theta.extend_from_slice(&gamma);
            theta.extend_from_slice(&b0);
            theta.extend_from_slice(&b1);
            theta.push(est_a);
            theta.push(est_b);
            let ia = pz + 2 * px;
            let ib = pz + 2 * px + 1;
            let vcov = m_estimation_vcov(&theta, n, |th| {
                let tg = &th[0..pz];
                let tb0 = &th[pz..pz + px];
                let tb1 = &th[pz + px..pz + 2 * px];
                let pa = th[ia];
                let pb = th[ib];
                (0..n)
                    .map(|i| {
                        let mut s = vec![0.0; m_tot];
                        let etaz: f64 = (0..pz).map(|j| z_mat[i][j] * tg[j]).sum();
                        let (pr, scz) = eval_tm_prob_and_score(t_vec[i], etaz, tmodel);
                        for j in 0..pz {
                            s[j] = scz * z_mat[i][j];
                        }
                        let eta0: f64 = (0..px).map(|j| x_mat[i][j] * tb0[j]).sum();
                        let eta1: f64 = (0..px).map(|j| x_mat[i][j] * tb1[j]).sum();
                        let (mu0, sc0) = eval_om_mean_and_score(y_vec[i], eta0, omodel);
                        let (mu1, sc1) = eval_om_mean_and_score(y_vec[i], eta1, omodel);
                        if t_vec[i] < 0.5 {
                            for j in 0..px {
                                s[pz + j] = sc0 * x_mat[i][j];
                            }
                        } else {
                            for j in 0..px {
                                s[pz + px + j] = sc1 * x_mat[i][j];
                            }
                        }
                        let aipw0 = ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - mu0) + mu0;
                        let aipw1 = (t_vec[i] / pr) * (y_vec[i] - mu1) + mu1;
                        match stat {
                            TeffectsStat::Pomeans => {
                                s[ia] = aipw0 - pa;
                                s[ib] = aipw1 - pb;
                            }
                            _ => {
                                s[ia] = (aipw1 - aipw0) - pa;
                                s[ib] = aipw0 - pb;
                            }
                        }
                        s
                    })
                    .collect()
            })?;
            let names = match stat {
                TeffectsStat::Pomeans => vec![
                    format!("POmeans:0.{tvar_name}"),
                    format!("POmeans:1.{tvar_name}"),
                ],
                _ => vec![
                    format!("ATE:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
            };
            (theta, vec![ia, ib], names, vcov)
        }
    };

    let k_out = param_indices.len();
    let coefs: Vec<f64> = param_indices.iter().map(|&idx| theta_full[idx]).collect();
    let mut vcov_sub = vec![vec![0.0; k_out]; k_out];
    for a in 0..k_out {
        for b in 0..k_out {
            vcov_sub[a][b] = vcov_full[param_indices[a]][param_indices[b]];
        }
    }
    let ses = diag_sqrt(&vcov_sub);

    Ok(TeffectsResult {
        method,
        stat,
        depvar: ovar_name,
        tvar: tvar_name,
        n_obs: n,
        coef_names,
        coefs,
        ses,
        vcov: vcov_sub,
    })
}

pub fn fit_didregress(
    dataset: &Dataset,
    ovar: &str,
    covars: &[String],
    tvar: &str,
    group_var: &str,
    time_var: &str,
    mask: &[bool],
) -> Result<(FittedRegression, usize, usize), String> {
    // Two-way FE regression: ovar on tvar + covars + i.time_var, absorbing group_var,
    // clustered at group_var (Stata didregress / xtdidregress default).
    let mut rhs = Vec::with_capacity(covars.len() + 2);
    rhs.push(tvar.to_string());
    rhs.extend_from_slice(covars);
    rhs.push(format!("i.{time_var}"));

    let g_col = dataset.column_index(group_var)?;
    let t_col = dataset.column_index(tvar)?;
    let mut ctrl_groups = std::collections::HashSet::new();
    let mut trt_groups = std::collections::HashSet::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let gkey = cell_key_string(&dataset.rows[r][g_col]);
        if let Some(tv) = dataset.rows[r][t_col].as_number() {
            if tv != 0.0 {
                trt_groups.insert(gkey);
            } else {
                ctrl_groups.insert(gkey);
            }
        }
    }
    for tg in &trt_groups {
        ctrl_groups.remove(tg);
    }

    let fitted = fit_areg_inner(
        dataset,
        ovar,
        &rhs,
        group_var,
        mask,
        VceMode::Cluster(group_var.to_string()),
        false,
    )?;
    Ok((fitted, ctrl_groups.len(), trt_groups.len()))
}

fn ln_gamma_lanczos(z: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9), accurate to ~1e-15 for z > 0
    const P: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = P[0];
    for (i, &c) in P.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_mepoisson(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    group_var: &str,
    mask: &[bool],
    vce: VceMode,
    offset_var: Option<&str>,
    offset_is_log: bool,
) -> Result<(FittedRegression, usize, f64, f64), String> {
    const GH_NODES: [f64; 15] = [
        -4.499990707309391,
        -3.669950373404453,
        -2.967166927905603,
        -2.325732486173858,
        -1.719992575186489,
        -1.136115585210921,
        -0.565069583255576,
        0.0,
        0.565069583255576,
        1.136115585210921,
        1.719992575186489,
        2.325732486173858,
        2.967166927905603,
        3.669950373404453,
        4.499990707309391,
    ];
    const GH_WEIGHTS: [f64; 15] = [
        1.522475804253517e-9,
        1.059115547711067e-6,
        1.000044412324999e-4,
        2.778068842912776e-3,
        3.078003387254608e-2,
        1.584889157959357e-1,
        4.120286874988986e-1,
        5.641003087264175e-1,
        4.120286874988986e-1,
        1.584889157959357e-1,
        3.078003387254608e-2,
        2.778068842912776e-3,
        1.000044412324999e-4,
        1.059115547711067e-6,
        1.522475804253517e-9,
    ];
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let grp_col = dataset.column_index(group_var)?;
    let offset_col = match offset_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();
    let p_fe = k + 1;

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_all: Vec<f64> = Vec::new();
    let mut lgamma_y: Vec<f64> = Vec::new();
    let mut x_all: Vec<Vec<f64>> = Vec::new();
    let mut off_all: Vec<f64> = Vec::new();
    let mut g_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv < 0.0 || cells[grp_col].is_missing() {
            continue;
        }
        let off_v = if let Some(oc) = offset_col {
            let Some(ov) = cells[oc].as_number() else {
                continue;
            };
            if offset_is_log {
                if ov <= 0.0 {
                    continue;
                }
                ov.ln()
            } else {
                ov
            }
        } else {
            0.0
        };
        let mut xrow = Vec::with_capacity(p_fe);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        xrow.push(1.0);
        sample_mask[r] = true;
        y_all.push(yv);
        lgamma_y.push(ln_gamma_lanczos(yv + 1.0));
        x_all.push(xrow);
        off_all.push(off_v);
        g_keys.push(cell_key_string(&cells[grp_col]));
    }
    let n = y_all.len();
    if n <= p_fe {
        return Err("insufficient observations for mepoisson".to_string());
    }
    let mut group_map: HashMap<String, Vec<usize>> = HashMap::new();
    let mut group_order: Vec<String> = Vec::new();
    for (i, gk) in g_keys.iter().enumerate() {
        if !group_map.contains_key(gk) {
            group_order.push(gk.clone());
        }
        group_map.entry(gk.clone()).or_default().push(i);
    }
    let groups: Vec<Vec<usize>> = group_order.iter().map(|gk| group_map[gk].clone()).collect();
    let n_g = groups.len();

    // Initialize fixed effects from standard Poisson MLE
    let init_pois = fit_poisson_mle(
        dataset,
        depvar_col,
        depvar_name.clone(),
        term_names.clone(),
        terms.clone(),
        &sel_rows,
        false,
        VceMode::Oim,
        None,
        offset_col,
        offset_is_log,
    )?;
    let n_par = p_fe + 1;
    let mut theta = Vec::with_capacity(n_par);
    theta.extend_from_slice(&init_pois.coefs);
    theta.push(-0.7); // initial ln(sigma_u) ~ -0.7 (sigma_u ~ 0.5)

    let sqrt2 = std::f64::consts::SQRT_2;
    let log_sqrt_pi = 0.5 * std::f64::consts::PI.ln();

    let eval_ll_grad = |th: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let beta = &th[..p_fe];
        let ln_sig = th[p_fe].clamp(-12.0, 5.0);
        let sig = ln_sig.exp();
        let inv_sig2 = 1.0 / (sig * sig);
        let mut total_ll = 0.0;
        let mut total_g = vec![0.0; n_par];
        let mut group_scores = Vec::with_capacity(n_g);
        let q_n = GH_NODES.len();
        for g_idxs in &groups {
            let etas: Vec<f64> = g_idxs
                .iter()
                .map(|&i| (0..p_fe).map(|j| x_all[i][j] * beta[j]).sum::<f64>() + off_all[i])
                .collect();
            // Find posterior mode u_hat of f(u) = sum_i (y_i*(eta_i+u) - exp(eta_i+u)) - u^2/(2*sig^2)
            let mut u_hat = 0.0_f64;
            for _ in 0..12 {
                let mut g1 = -u_hat * inv_sig2;
                let mut g2 = -inv_sig2;
                for (k_i, &i) in g_idxs.iter().enumerate() {
                    let mu = (etas[k_i] + u_hat).clamp(-30.0, 30.0).exp();
                    g1 += y_all[i] - mu;
                    g2 -= mu;
                }
                let step = g1 / (-g2);
                u_hat += step;
                if step.abs() < 1e-12 {
                    break;
                }
            }
            let mut neg_h = inv_sig2;
            for (k_i, &_i) in g_idxs.iter().enumerate() {
                neg_h += (etas[k_i] + u_hat).clamp(-30.0, 30.0).exp();
            }
            let tau = (1.0 / neg_h).sqrt();
            let log_scale = tau.ln() - ln_sig - log_sqrt_pi;

            let mut log_terms = vec![0.0; q_n];
            let mut d_beta_q = vec![vec![0.0; p_fe]; q_n];
            let mut d_lnsig_q = vec![0.0; q_n];
            let mut max_lt = f64::NEG_INFINITY;
            for q in 0..q_n {
                let xq = GH_NODES[q];
                let u = u_hat + sqrt2 * tau * xq;
                let mut lp = GH_WEIGHTS[q].ln() + xq * xq + log_scale - 0.5 * u * u * inv_sig2;
                for (k_i, &i) in g_idxs.iter().enumerate() {
                    let ec = (etas[k_i] + u).clamp(-30.0, 30.0);
                    let mu = ec.exp();
                    lp += y_all[i] * ec - mu - lgamma_y[i];
                    let resid = y_all[i] - mu;
                    for j in 0..p_fe {
                        d_beta_q[q][j] += resid * x_all[i][j];
                    }
                }
                // d/d(ln_sig) of [-ln(sig) - u^2/(2*sig^2)] = u^2/sig^2 - 1
                d_lnsig_q[q] = u * u * inv_sig2 - 1.0;
                log_terms[q] = lp;
                if lp > max_lt {
                    max_lt = lp;
                }
            }
            let mut sum_exp = 0.0;
            let mut post_w = vec![0.0; q_n];
            for q in 0..q_n {
                let w = (log_terms[q] - max_lt).exp();
                post_w[q] = w;
                sum_exp += w;
            }
            let ll_g = max_lt + sum_exp.ln();
            total_ll += ll_g;
            let mut sc = vec![0.0; n_par];
            for q in 0..q_n {
                let pw = post_w[q] / sum_exp;
                for j in 0..p_fe {
                    sc[j] += pw * d_beta_q[q][j];
                }
                sc[p_fe] += pw * d_lnsig_q[q];
            }
            for j in 0..n_par {
                total_g[j] += sc[j];
            }
            group_scores.push(sc);
        }
        (total_ll, total_g, group_scores)
    };

    // BFGS optimization
    let mut h_inv = vec![vec![0.0; n_par]; n_par];
    for i in 0..n_par {
        h_inv[i][i] = 1.0;
    }
    let (mut cur_ll, mut cur_g, _) = eval_ll_grad(&theta);
    for _iter in 0..150 {
        let g_norm = cur_g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if g_norm < 1e-6 {
            break;
        }
        let mut dir = vec![0.0; n_par];
        for i in 0..n_par {
            for j in 0..n_par {
                dir[i] += h_inv[i][j] * cur_g[j];
            }
        }
        let slope: f64 = (0..n_par).map(|i| dir[i] * cur_g[i]).sum();
        if slope <= 0.0 {
            for i in 0..n_par {
                dir[i] = cur_g[i];
                for j in 0..n_par {
                    h_inv[i][j] = if i == j { 1.0 } else { 0.0 };
                }
            }
        }
        let mut step = 1.0;
        let mut next_theta = theta.clone();
        let mut next_ll = cur_ll;
        let mut next_g = cur_g.clone();
        let mut accepted = false;
        for _ls in 0..25 {
            for i in 0..n_par {
                next_theta[i] = theta[i] + step * dir[i];
            }
            let (ll_try, g_try, _) = eval_ll_grad(&next_theta);
            if ll_try.is_finite() && ll_try >= cur_ll + 1e-4 * step * slope.max(0.0) {
                next_ll = ll_try;
                next_g = g_try;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
        let s_vec: Vec<f64> = (0..n_par).map(|i| next_theta[i] - theta[i]).collect();
        let y_vec: Vec<f64> = (0..n_par).map(|i| cur_g[i] - next_g[i]).collect();
        let sy: f64 = (0..n_par).map(|i| s_vec[i] * y_vec[i]).sum();
        if sy > 1e-12 {
            let rho_b = 1.0 / sy;
            let mut hy = vec![0.0; n_par];
            for i in 0..n_par {
                for j in 0..n_par {
                    hy[i] += h_inv[i][j] * y_vec[j];
                }
            }
            let yhy: f64 = (0..n_par).map(|i| y_vec[i] * hy[i]).sum();
            for i in 0..n_par {
                for j in 0..n_par {
                    h_inv[i][j] += (sy + yhy) * rho_b * rho_b * s_vec[i] * s_vec[j]
                        - rho_b * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                }
            }
        }
        let delta_ll = (next_ll - cur_ll).abs();
        theta = next_theta;
        cur_ll = next_ll;
        cur_g = next_g;
        if delta_ll < 1e-11 {
            break;
        }
    }

    // OIM Hessian via central differences of analytical gradient
    let mut neg_hess = vec![vec![0.0; n_par]; n_par];
    for j in 0..n_par {
        let eps = 1e-5 * theta[j].abs().max(1.0);
        let mut tp = theta.clone();
        tp[j] += eps;
        let (_, gp, _) = eval_ll_grad(&tp);
        let mut tm = theta.clone();
        tm[j] -= eps;
        let (_, gm, _) = eval_ll_grad(&tm);
        for i in 0..n_par {
            neg_hess[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
        }
    }
    for i in 0..n_par {
        for j in (i + 1)..n_par {
            let avg = 0.5 * (neg_hess[i][j] + neg_hess[j][i]);
            neg_hess[i][j] = avg;
            neg_hess[j][i] = avg;
        }
    }
    let bread_full = invert_matrix(&neg_hess)
        .map_err(|_| "mepoisson: singular Hessian at optimum".to_string())?;
    let (_, _, group_scores) = eval_ll_grad(&theta);
    let vcov_full = match &vce {
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let mut meat = vec![vec![0.0; n_par]; n_par];
            for sc in &group_scores {
                for i in 0..n_par {
                    for j in 0..n_par {
                        meat[i][j] += sc[i] * sc[j];
                    }
                }
            }
            let scale = (n_g as f64) / ((n_g.saturating_sub(1).max(1)) as f64);
            sandwich_matrix(&bread_full, &meat, scale)
        }
        _ => bread_full,
    };

    let coefs_fe = theta[..p_fe].to_vec();
    let mut vcov_fe = vec![vec![0.0; p_fe]; p_fe];
    for i in 0..p_fe {
        for j in 0..p_fe {
            vcov_fe[i][j] = vcov_full[i][j];
        }
    }
    let ses_fe = diag_sqrt(&vcov_fe);
    let sigma_u = theta[p_fe].exp();
    let var_u = sigma_u * sigma_u;
    let se_var_u = 2.0 * var_u * vcov_full[p_fe][p_fe].max(0.0).sqrt();

    let chi2 = if k > 0 {
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p_fe];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        wald_stat(&coefs_fe, &vcov_fe, &r_ident, &q_zero).ok()
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("sigma_u".to_string(), Cell::Number(sigma_u));
    extra_e.insert("var_u".to_string(), Cell::Number(var_u));
    extra_e.insert("se_var_u".to_string(), Cell::Number(se_var_u));
    extra_e.insert("cmd".to_string(), Cell::String("mepoisson".to_string()));

    let fitted = FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: coefs_fe,
        ses: ses_fe,
        vcov: vcov_fe,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: k,
        df_r: n.saturating_sub(p_fe),
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(cur_ll),
        ll_0: init_pois.ll,
        chi2,
        r2_p: None,
        rank: p_fe,
        vce,
        n_clust: Some(n_g),
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_g, var_u, se_var_u))
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtivreg_fe(
    dataset: &Dataset,
    depvar: &str,
    exog_tokens: &[String],
    endog_tokens: &[String],
    instr_tokens: &[String],
    panel_var: &str,
    mask: &[bool],
) -> Result<(FittedRegression, usize, f64, f64, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let panel_col = dataset.column_index(panel_var)?;

    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();

    // Stata order: endogenous first, then exogenous, then _cons
    let (endog_names, endog_terms) = expand_rhs_design(dataset, endog_tokens, &sel_rows)?;
    let (exog_names, exog_terms) = if !exog_tokens.is_empty() {
        expand_rhs_design(dataset, exog_tokens, &sel_rows)?
    } else {
        (Vec::new(), Vec::new())
    };
    let (_, instr_terms) = expand_rhs_design(dataset, instr_tokens, &sel_rows)?;

    if instr_terms.len() < endog_terms.len() {
        return Err("equation not identified; must have at least as many instruments as endogenous variables".to_string());
    }

    let mut term_names = endog_names;
    term_names.extend(exog_names);
    let mut x_terms = endog_terms;
    x_terms.extend(exog_terms.iter().cloned());
    let mut z_terms = exog_terms;
    z_terms.extend(instr_terms);

    let k = x_terms.len();
    let m = z_terms.len();

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut z_raw: Vec<Vec<f64>> = Vec::new();
    let mut p_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if cells[panel_col].is_missing() {
            continue;
        }
        let mut xrow = Vec::with_capacity(k);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let mut zrow = Vec::with_capacity(m);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        sample_mask[r] = true;
        y_raw.push(yv);
        x_raw.push(xrow);
        z_raw.push(zrow);
        p_keys.push(cell_key_string(&cells[panel_col]));
    }
    let n = y_raw.len();
    let mut group_idx: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, pk) in p_keys.iter().enumerate() {
        group_idx.entry(pk.clone()).or_default().push(i);
    }
    let n_g = group_idx.len();
    let df_e = n.saturating_sub(n_g + k);
    if df_e == 0 {
        return Err("insufficient degrees of freedom for xtivreg, fe".to_string());
    }

    // Overall means
    let y_bar: f64 = y_raw.iter().sum::<f64>() / (n as f64);
    let mut x_bar = vec![0.0; k];
    for row in &x_raw {
        for j in 0..k {
            x_bar[j] += row[j];
        }
    }
    for v in &mut x_bar {
        *v /= n as f64;
    }

    // Within-panel demeaning
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k]; n];
    let mut z_dm = vec![vec![0.0; m]; n];
    let mut g_ybar = Vec::with_capacity(n_g);
    let mut g_xbar = Vec::with_capacity(n_g);
    for idxs in group_idx.values() {
        let ng = idxs.len() as f64;
        let gy: f64 = idxs.iter().map(|&i| y_raw[i]).sum::<f64>() / ng;
        let mut gx = vec![0.0; k];
        let mut gz = vec![0.0; m];
        for &i in idxs {
            for j in 0..k {
                gx[j] += x_raw[i][j];
            }
            for j in 0..m {
                gz[j] += z_raw[i][j];
            }
        }
        for v in &mut gx {
            *v /= ng;
        }
        for v in &mut gz {
            *v /= ng;
        }
        for &i in idxs {
            y_dm[i] = y_raw[i] - gy;
            for j in 0..k {
                x_dm[i][j] = x_raw[i][j] - gx[j];
            }
            for j in 0..m {
                z_dm[i][j] = z_raw[i][j] - gz[j];
            }
        }
        g_ybar.push(gy);
        g_xbar.push(gx);
    }

    // First stage: Z_dm' Z_dm, Z_dm' X_dm, Z_dm' y_dm
    let mut ztz = vec![vec![0.0; m]; m];
    let mut ztx = vec![vec![0.0; k]; m];
    let mut zty = vec![0.0; m];
    for i in 0..n {
        for a in 0..m {
            let za = z_dm[i][a];
            zty[a] += za * y_dm[i];
            for b in 0..m {
                ztz[a][b] += za * z_dm[i][b];
            }
            for b in 0..k {
                ztx[a][b] += za * x_dm[i][b];
            }
        }
    }
    let ztz_inv = invert_matrix(&ztz)
        .map_err(|_| "xtivreg, fe: singular instrument matrix Z'Z".to_string())?;

    // Compute B_2sls = (X' P_Z X)^{-1} (X' P_Z y)
    // First M = (Z'Z)^{-1} (Z'X)  [m x k]
    let mut m_mat = vec![vec![0.0; k]; m];
    for a in 0..m {
        for b in 0..k {
            let mut s = 0.0;
            for c in 0..m {
                s += ztz_inv[a][c] * ztx[c][b];
            }
            m_mat[a][b] = s;
        }
    }
    // H = X' P_Z X = (Z'X)' M  [k x k]
    let mut h_mat = vec![vec![0.0; k]; k];
    let mut rhs_2sls = vec![0.0; k];
    for a in 0..k {
        for b in 0..k {
            let mut s = 0.0;
            for c in 0..m {
                s += ztx[c][a] * m_mat[c][b];
            }
            h_mat[a][b] = s;
        }
        let mut sy = 0.0;
        for c in 0..m {
            sy += m_mat[c][a] * zty[c];
        }
        rhs_2sls[a] = sy;
    }
    let h_inv = invert_matrix(&h_mat)
        .map_err(|_| "xtivreg, fe: singular second-stage matrix".to_string())?;
    let mut beta_slopes = vec![0.0; k];
    for a in 0..k {
        let mut s = 0.0;
        for b in 0..k {
            s += h_inv[a][b] * rhs_2sls[b];
        }
        beta_slopes[a] = s;
    }

    // Intercept alpha = y_bar - x_bar' beta
    let alpha = y_bar - (0..k).map(|j| x_bar[j] * beta_slopes[j]).sum::<f64>();

    // Within residuals and sigma_e
    let mut rss = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..k).map(|j| x_dm[i][j] * beta_slopes[j]).sum();
        let e = y_dm[i] - yhat;
        rss += e * e;
    }
    let s2 = rss / (df_e as f64);
    let sigma_e = s2.sqrt();

    // Full (k+1) x (k+1) VCE including _cons:
    // Cov(beta, alpha) = -V_beta * x_bar; Var(alpha) = s2 / N + x_bar' V_beta x_bar
    let p = k + 1;
    let mut vcov = vec![vec![0.0; p]; p];
    for a in 0..k {
        for b in 0..k {
            vcov[a][b] = s2 * h_inv[a][b];
        }
    }
    let mut v_xbar = vec![0.0; k];
    for a in 0..k {
        let mut s = 0.0;
        for b in 0..k {
            s += vcov[a][b] * x_bar[b];
        }
        v_xbar[a] = s;
        vcov[a][k] = -s;
        vcov[k][a] = -s;
    }
    vcov[k][k] = s2 / (n as f64) + (0..k).map(|j| x_bar[j] * v_xbar[j]).sum::<f64>();

    let mut coefs = beta_slopes.clone();
    coefs.push(alpha);
    let ses = diag_sqrt(&vcov);

    // Group effects u_i = g_ybar - g_xbar' beta - alpha
    let u_vals: Vec<f64> = (0..n_g)
        .map(|g| g_ybar[g] - (0..k).map(|j| g_xbar[g][j] * beta_slopes[j]).sum::<f64>() - alpha)
        .collect();
    let u_mean = u_vals.iter().sum::<f64>() / (n_g as f64);
    let var_u = if n_g > 1 {
        u_vals.iter().map(|&u| (u - u_mean).powi(2)).sum::<f64>() / ((n_g - 1) as f64)
    } else {
        0.0
    };
    let sigma_u = var_u.sqrt();
    let rho = if var_u + s2 > 0.0 {
        var_u / (var_u + s2)
    } else {
        0.0
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("sigma_u".to_string(), Cell::Number(sigma_u));
    extra_e.insert("sigma_e".to_string(), Cell::Number(sigma_e));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("model".to_string(), Cell::String("fe".to_string()));
    extra_e.insert("cmd".to_string(), Cell::String("xtivreg".to_string()));

    let fitted = FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms: x_terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: k,
        df_r: df_e,
        df_a: Some(n_g.saturating_sub(1)),
        absvar: Some(panel_var.to_string()),
        mss: 0.0,
        rss,
        r2: 0.0,
        r2_a: 0.0,
        rmse: sigma_e,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: p,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_g, sigma_u, sigma_e, rho))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qr_solves_exact_linear_system() {
        let a = vec![
            vec![1.0, 1.0],
            vec![2.0, 1.0],
            vec![3.0, 1.0],
            vec![4.0, 1.0],
        ];
        let y = vec![5.0, 8.0, 11.0, 14.0];
        let (coefs, _, rank) = solve_ols_qr(a, y);
        assert_eq!(rank, 2);
        assert!((coefs[0] - 3.0).abs() < 1e-12);
        assert!((coefs[1] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn qr_omits_interleaved_collinear_columns_cleanly() {
        // Column 2 = col 0 + col 1 (collinear), followed by independent col 3 and constant col 4.
        // True model: y = 2*x1 - 1.5*x2 + 0*collinear + 4*x3 + 5
        let rows = [
            (1.0, 2.0, 0.5),
            (2.0, 1.0, 1.5),
            (3.0, 4.0, -1.0),
            (4.0, 2.0, 2.0),
            (5.0, 5.0, 0.0),
            (6.0, 1.0, -2.0),
        ];
        let a: Vec<Vec<f64>> = rows
            .iter()
            .map(|&(x1, x2, x3)| vec![x1, x2, x1 + x2, x3, 1.0])
            .collect();
        let y: Vec<f64> = rows
            .iter()
            .map(|&(x1, x2, x3)| 2.0 * x1 - 1.5 * x2 + 4.0 * x3 + 5.0)
            .collect();
        let (coefs, r_mat, rank) = solve_ols_qr(a, y);
        assert_eq!(rank, 4);
        assert!((coefs[0] - 2.0).abs() < 1e-11);
        assert!((coefs[1] - (-1.5)).abs() < 1e-11);
        assert_eq!(coefs[2], 0.0);
        assert!((coefs[3] - 4.0).abs() < 1e-11);
        assert!((coefs[4] - 5.0).abs() < 1e-11);

        let xtx_inv = compute_xtx_inv(&r_mat, 5);
        for (i, row) in xtx_inv.iter().enumerate() {
            assert_eq!(xtx_inv[2][i], 0.0);
            assert_eq!(row[2], 0.0);
        }
        assert!(xtx_inv[3][3] > 0.0);
        assert!(xtx_inv[4][4] > 0.0);
    }

    #[test]
    fn distribution_functions_match_known_quantiles() {
        assert!((normal_cdf(0.0) - 0.5).abs() < 1e-7);
        assert!((normal_cdf(1.95996398454) - 0.975).abs() < 1e-6);
        assert!((normal_inv_cdf(0.975) - 1.95996398454).abs() < 1e-6);
        // chi2(1) at 3.841459 has p ≈ 0.05
        assert!((chi2_sf(3.841459, 1.0) - 0.05).abs() < 1e-5);
        // t(10) at 2.228139 has two-sided p ≈ 0.05
        assert!((t_two_sided_p(2.228139, 10.0) - 0.05).abs() < 1e-5);
        assert!((t_inv_two_sided(0.05, 10.0) - 2.228139).abs() < 1e-4);
        // F(2, 20) at 3.492828 has p ≈ 0.05
        assert!((f_sf(3.492828, 2.0, 20.0) - 0.05).abs() < 1e-5);
    }
}
