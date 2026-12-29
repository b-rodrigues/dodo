//! Core Item Response Theory (IRT) and Differential Item Functioning (DIF) engine.
//!
//! Supports Stata 19 models:
//! - Binary: `1pl`, `2pl`, `3pl` (common guessing, `sepguessing`, `gsepguessing`)
//! - Ordinal: `grm`, `pcm`, `gpcm`, `rsm`
//! - Nominal: `nrm`
//! - Hybrid & multiple-group (`group()`) models with fixed/symbolic constraints (`cns()`)
//! - Quadrature: `mvaghermite` (default), `mcaghermite`, `ghermite`
//! - Analytical gradients, exact Louis missing-information Hessians, and `dnumerical`
//! - VCE: `oim`, `robust`, `cluster`, and stratified PSU `svy` sandwich
//! - Postestimation: `predict` (`latent` EAP/MAP + SE, `pr`, `xb`, `marginal`, `scores`)
//! - Curves: ICC/CCC/BCC, TCC (+ `scorelines` root solver), IIF, TIF (+ `se`)
//! - DIF: `diflogistic` (nested logistic LRTs) and `difmh` (MH chi2 + RBG common OR)

#![allow(clippy::needless_range_loop)]

use std::collections::{BTreeMap, HashMap};

use crate::errors::rc_err;
use crate::output::println;
use crate::regression::{
    chi2_sf, invert_matrix, normal_cdf, normal_inv_cdf, sandwich_matrix, solve_linear_system,
    t_inv_cdf, t_two_sided_p,
};

// ---------------------------------------------------------------------------
// Core enums and specifications
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IrtModelKind {
    OnePl,
    TwoPl,
    ThreePl,
    Grm,
    Nrm,
    Pcm,
    Gpcm,
    Rsm,
}

impl IrtModelKind {
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "1pl" => Some(Self::OnePl),
            "2pl" => Some(Self::TwoPl),
            "3pl" => Some(Self::ThreePl),
            "grm" => Some(Self::Grm),
            "nrm" => Some(Self::Nrm),
            "pcm" => Some(Self::Pcm),
            "gpcm" => Some(Self::Gpcm),
            "rsm" => Some(Self::Rsm),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::OnePl => "1pl",
            Self::TwoPl => "2pl",
            Self::ThreePl => "3pl",
            Self::Grm => "grm",
            Self::Nrm => "nrm",
            Self::Pcm => "pcm",
            Self::Gpcm => "gpcm",
            Self::Rsm => "rsm",
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            Self::OnePl => "One-parameter logistic model",
            Self::TwoPl => "Two-parameter logistic model",
            Self::ThreePl => "Three-parameter logistic model",
            Self::Grm => "Graded response model",
            Self::Nrm => "Nominal response model",
            Self::Pcm => "Partial credit model",
            Self::Gpcm => "Generalized partial credit model",
            Self::Rsm => "Rating scale model",
        }
    }

    pub fn family_str(self) -> &'static str {
        match self {
            Self::OnePl | Self::TwoPl | Self::ThreePl => "bernoulli",
            Self::Grm => "ordinal",
            Self::Nrm | Self::Pcm | Self::Gpcm | Self::Rsm => "multinomial",
        }
    }

    pub fn link_str(self) -> &'static str {
        "logit"
    }

    pub fn is_binary(self) -> bool {
        matches!(self, Self::OnePl | Self::TwoPl | Self::ThreePl)
    }
}

#[allow(clippy::enum_variant_names)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IrtIntMethod {
    MvagHermite,
    McagHermite,
    GHermite,
}

impl IrtIntMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::MvagHermite => "mvaghermite",
            Self::McagHermite => "mcaghermite",
            Self::GHermite => "ghermite",
        }
    }
}

#[derive(Debug, Clone)]
pub enum IrtStartValues {
    Zero,
    ConstantOnly,
    FixedOnly { iterate: Option<usize> },
    IvLoadings { iterate: Option<usize> },
}

#[derive(Debug, Clone)]
pub enum IrtConstraint {
    Fixed { param: String, value: f64 },
    Symbolic { param: String, symbol: String },
}

#[derive(Debug, Clone)]
pub struct IrtEquationSpec {
    pub group_value: Option<f64>,
    pub model: IrtModelKind,
    pub items: Vec<String>,
    pub constraints: Vec<IrtConstraint>,
    pub sepguessing: bool,
    pub gsepguessing: bool,
}

#[derive(Debug, Clone)]
pub struct IrtSvySpec {
    pub strata: Option<Vec<i64>>,
    pub psu: Option<Vec<i64>>,
    /// All distinct `(stratum, psu)` pairs in the full survey design frame (before `subpop()`).
    pub design_psus: Option<Vec<(i64, i64)>>,
}

#[derive(Debug, Clone)]
pub struct IrtFitOptions {
    pub is_hybrid: bool,
    pub equations: Vec<IrtEquationSpec>,
    pub groupvar: Option<String>,
    pub group_values: Vec<f64>,
    pub group_labels: Vec<String>,
    pub obs_group: Vec<usize>, // 0..G per obs
    #[allow(dead_code)]
    pub listwise: bool,
    pub intmethod: IrtIntMethod,
    pub intpoints: usize,
    pub startvalues: IrtStartValues,
    #[allow(dead_code)]
    pub noestimate: bool,
    pub dnumerical: bool,
    pub maxiter: usize,
    pub tolerance: f64,
    pub ltolerance: f64,
    pub nrtolerance: f64,
    pub log: bool,
    pub vce_mode: String, // "oim" | "robust" | "cluster" | "svy"
    pub cluster_ids: Option<Vec<i64>>,
    pub clustvar: Option<String>,
    pub svy: Option<IrtSvySpec>,
    pub weights: Vec<f64>,
    pub wtype: String,
    pub wexp: String,
    pub from_overrides: HashMap<(String, String), f64>,
    pub from_vec: Option<Vec<f64>>,
    /// Per observation (`n_obs`), per unique item name (`item_names`): `Some(raw_val)` or `None`.
    pub item_names: Vec<String>,
    pub raw_responses: Vec<Vec<Option<f64>>>,
    /// Original dataset row index for each included observation (`n_obs` entries).
    pub obs_rows: Vec<usize>,
    pub total_rows: usize,
    pub level: f64,
    pub quiet: bool,
    /// Optional fixed-effects iteration log output collected for printing.
    pub cmdline: String,
}

// ---------------------------------------------------------------------------
// Internal model layout
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct IrtItemMeta {
    pub name: String,
    pub categories: Vec<f64>,
    pub n_obs: usize,
}

/// Active item instance for a specific `(group_idx, item_idx)` pair.
#[derive(Debug, Clone)]
pub struct IrtInstance {
    pub eq_idx: usize,
    pub group_idx: usize,
    pub item_idx: usize,
    pub model: IrtModelKind,
    pub n_cats: usize,
    /// Slot indices inside full `psi` vector:
    /// - 1pl/2pl: alpha_slots=[a], beta_slots=[b], gamma_slot=None
    /// - 3pl: alpha_slots=[a], beta_slots=[b], gamma_slot=Some(g)
    /// - grm: alpha_slots=[a], beta_slots=[b1..b_{K-1}]
    /// - nrm: alpha_slots=[a1..a_{K-1}], beta_slots=[b1..b_{K-1}]
    /// - pcm/gpcm: alpha_slots=[a], beta_slots=[b1..b_{K-1}]
    /// - rsm: alpha_slots=[a], beta_slots=[b_item, delta_1..delta_{K-2}]
    pub alpha_slots: Vec<usize>,
    pub beta_slots: Vec<usize>,
    pub gamma_slot: Option<usize>,
    /// True if item instance was explicitly listed in a group-prefixed eq.
    #[allow(dead_code)]
    pub from_group_eq: bool,
    pub sepguessing: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SlotState {
    Free(usize),
    Fixed(f64),
}

#[derive(Debug, Clone)]
pub struct IrtParamSlot {
    pub eq: String,
    pub name: String,
    pub state: SlotState,
    /// True for `ln_var` internal slot (exposed as `var(Theta) = exp(ln_var)`).
    pub is_ln_var: bool,
    /// Parameter class matching Stata `e(b_pclass)`: 0=b, 1=var/aux.
    pub pclass: u8,
    /// Display description for constraints table.
    pub group_idx: Option<usize>,
    #[allow(dead_code)]
    pub item_idx: Option<usize>,
}

/// One row of the transformed IRT-metric report.
#[derive(Debug, Clone)]
pub struct IrtReportRow {
    pub eq_idx: usize,
    pub group_idx: usize,
    #[allow(dead_code)]
    pub item_idx: Option<usize>, // None for mean(Theta), var(Theta), or shared Discrim/Guess
    pub item_name: String,       // empty for shared/latent
    pub model: Option<IrtModelKind>,
    pub param_kind: IrtParamKind,
    pub cat_idx: Option<usize>,  // 1..K-1 for multi-param items
    pub label: String,           // e.g. "Discrim", "Diff", ">=1", "2 vs 1", "Guess", "mean(Theta)", "var(Theta)"
    pub coef_eq: String,
    pub coef_name: String,
    pub value: f64,
    pub se: f64,
    pub omit_z: bool,
    pub is_constrained: bool,
    pub is_omitted: bool,
    #[allow(dead_code)]
    pub is_shared: bool,
    pub is_var: bool,            // use log-scale CI for var(Theta)
    /// For sorting in estat report/greport.
    pub sort_a: f64,
    pub sort_b: f64,
    pub sort_c: f64,
    /// Index into full IRT-metric vector (if computed).
    pub irt_idx: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IrtParamKind {
    Discrim,
    Diff,
    Guess,
    MeanTheta,
    VarTheta,
}

#[derive(Debug, Clone)]
pub struct IrtFittedModel {
    pub cmdline: String,
    pub is_hybrid: bool,
    pub title: String,
    pub eq_models: Vec<IrtModelKind>,
    pub eq_items: Vec<Vec<String>>,
    pub eq_sepguess: Vec<bool>,
    #[allow(dead_code)]
    pub eq_group: Vec<Option<usize>>,
    pub items: Vec<IrtItemMeta>,
    pub groupvar: Option<String>,
    pub group_values: Vec<f64>,
    pub group_labels: Vec<String>,
    pub instances: Vec<IrtInstance>,
    /// Lookup `(group_idx, item_idx) -> instance index`.
    pub inst_lookup: HashMap<(usize, usize), usize>,
    pub group_mean_slots: Vec<usize>,
    pub group_lnvar_slots: Vec<usize>,
    pub slots: Vec<IrtParamSlot>,
    pub n_free: usize,
    /// Full slope-intercept vector (in internal metric: `ln_var` for latent variances).
    pub psi: Vec<f64>,
    /// Full slope-intercept covariance (internal metric, `P x P`).
    #[allow(dead_code)]
    pub v_psi: Vec<f64>,
    /// Model-based OIM covariance (internal metric, `P x P`).
    #[allow(dead_code)]
    pub v_psi_modelbased: Vec<f64>,
    /// Exposed `e(b)` vector (with `exp(ln_var)` for latent variances).
    pub eb: Vec<f64>,
    /// Exposed `e(V)` matrix (`P x P`, delta-transformed for `var(Theta)`).
    pub ev: Vec<f64>,
    /// Exposed `e(V_modelbased)` matrix (`P x P`).
    pub ev_modelbased: Vec<f64>,
    /// Free-parameter gradient at optimum.
    pub gradient_free: Vec<f64>,
    /// Constraint matrix `e(Cns)` (rows x (P+1)).
    pub cns_rows: Vec<Vec<f64>>,
    /// Human-readable constraint descriptions for `irt, estmetric`.
    pub constraint_lines: Vec<String>,
    /// IRT-metric parameter rows (all instances + latent means/vars).
    pub irt_names: Vec<(String, String)>, // (eq, name)
    pub irt_b: Vec<f64>,
    pub irt_v: Vec<f64>, // `M x M`
    pub irt_pclass: Vec<u8>,
    pub irt_rows: Vec<IrtReportRow>,
    pub ll: f64,
    pub n_obs: usize,
    pub n_groups: usize,
    pub n_group_obs: Vec<usize>,
    pub n_quad: usize,
    pub intmethod: IrtIntMethod,
    pub vce_mode: String,
    pub clustvar: Option<String>,
    pub n_clust: Option<usize>,
    pub n_strata: Option<usize>,
    pub n_psu: Option<usize>,
    pub df_r: Option<usize>,
    pub wtype: String,
    pub wexp: String,
    pub rank: usize,
    pub ic: usize,
    pub converged: bool,
    pub ilog: Vec<f64>,
    #[allow(dead_code)]
    pub fe_ilog: Vec<(f64, bool)>,
    #[allow(dead_code)]
    pub full_ilog: Vec<(f64, bool)>,
    pub sample_mask: Vec<bool>, // length = total_rows
    #[allow(dead_code)]
    pub obs_rows: Vec<usize>,
    #[allow(dead_code)]
    pub obs_group: Vec<usize>,
    /// Encoded responses `obs_idx -> item_idx -> Option<usize>` (0..n_cats-1).
    #[allow(dead_code)]
    pub obs_resp: Vec<Vec<Option<usize>>>,
    #[allow(dead_code)]
    pub obs_weights: Vec<f64>,
    pub level: f64,
    #[allow(dead_code)]
    pub noestimate: bool,
}

// ---------------------------------------------------------------------------
// Numerically stable helpers
// ---------------------------------------------------------------------------

#[inline]
fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn softplus(x: f64) -> f64 {
    if x > 35.0 {
        x
    } else if x < -35.0 {
        x.exp()
    } else {
        (1.0 + x.exp()).ln()
    }
}

#[inline]
fn log_sigmoid(x: f64) -> f64 {
    -softplus(-x)
}

#[inline]
fn logit(p: f64) -> f64 {
    let pc = p.clamp(1e-12, 1.0 - 1e-12);
    (pc / (1.0 - pc)).ln()
}

fn logsumexp(vals: &[f64]) -> f64 {
    let m = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !m.is_finite() {
        return f64::NEG_INFINITY;
    }
    let s: f64 = vals.iter().map(|&v| (v - m).exp()).sum();
    m + s.ln()
}

/// Standard-normal Gauss-Hermite nodes `x_q` and weights `w_q` such that
/// `int f(x) phi(x) dx ~ sum_q w_q f(x_q)`.
pub fn gauss_hermite_standard_normal(n: usize) -> (Vec<f64>, Vec<f64>) {
    let q = n.max(1);
    if q == 1 {
        return (vec![0.0], vec![1.0]);
    }
    // Golub-Welsch tridiagonal Jacobi matrix for probabilists' Hermite H_e(x):
    // off-diagonal J_{k, k+1} = sqrt(k + 1) directly gives N(0, 1) nodes and weights!
    let mut j = vec![vec![0.0; q]; q];
    for k in 0..q - 1 {
        let off = ((k + 1) as f64).sqrt();
        j[k][k + 1] = off;
        j[k + 1][k] = off;
    }
    let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(&j);
    let mut pairs: Vec<(f64, f64)> = (0..q)
        .map(|k| {
            let v0 = evecs[0][k];
            (evals[k], v0 * v0)
        })
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let nodes: Vec<f64> = pairs.iter().map(|p| p.0).collect();
    let weights: Vec<f64> = pairs.iter().map(|p| p.1).collect();
    (nodes, weights)
}

// ---------------------------------------------------------------------------
// Response pattern deduplication
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct UniquePattern {
    group_idx: usize,
    /// `(instance_idx, category_idx)` for all non-missing items in this observation.
    obs_items: Vec<(usize, usize)>,
    weight: f64,
    /// Adaptive quadrature parameters `(mu_u, s_u)`.
    adapt_mu: f64,
    adapt_sd: f64,
}

fn build_unique_patterns(
    obs_group: &[usize],
    obs_resp: &[Vec<Option<usize>>],
    obs_weights: &[f64],
    inst_lookup: &HashMap<(usize, usize), usize>,
) -> (Vec<UniquePattern>, Vec<usize>) {
    let mut map: HashMap<(usize, Vec<(usize, usize)>), usize> = HashMap::new();
    let mut patterns: Vec<UniquePattern> = Vec::new();
    let mut obs_to_pat = Vec::with_capacity(obs_group.len());

    for (r, &g) in obs_group.iter().enumerate() {
        let mut items = Vec::new();
        for (item_idx, cat_opt) in obs_resp[r].iter().enumerate() {
            if let (Some(&cat), Some(&inst_idx)) = (cat_opt.as_ref(), inst_lookup.get(&(g, item_idx)))
            {
                items.push((inst_idx, cat));
            }
        }
        items.sort_unstable_by_key(|p| p.0);
        let key = (g, items);
        if let Some(&pid) = map.get(&key) {
            patterns[pid].weight += obs_weights[r];
            obs_to_pat.push(pid);
        } else {
            let pid = patterns.len();
            let items_clone = key.1.clone();
            map.insert(key, pid);
            patterns.push(UniquePattern {
                group_idx: g,
                obs_items: items_clone,
                weight: obs_weights[r],
                adapt_mu: 0.0,
                adapt_sd: 1.0,
            });
            obs_to_pat.push(pid);
        }
    }
    (patterns, obs_to_pat)
}

// ---------------------------------------------------------------------------
// Per-item conditional log-likelihood, gradient, and Hessian
// ---------------------------------------------------------------------------

struct ItemDerivs {
    ll: f64,
    /// `(slot_idx, d ll / d psi[slot])`
    grad_slots: Vec<(usize, f64)>,
    /// `d ll / d theta`
    g_theta: f64,
    /// `d^2 ll / d theta^2`
    h_theta: f64,
    /// `(slot_a, slot_b, d^2 ll / d psi[a] d psi[b])` (upper triangle / unordered; we symmetrize)
    hess_ss: Vec<(usize, usize, f64)>,
    /// `(slot_a, d^2 ll / d psi[a] d theta)`
    hess_st: Vec<(usize, f64)>,
}

/// Conditional log-probability `log P(Y = y | theta, psi)` and exact 1st/2nd derivatives
/// w.r.t. `(theta, psi_slots)`.
fn eval_item_derivs(inst: &IrtInstance, y: usize, theta: f64, psi: &[f64], need_derivs: bool) -> ItemDerivs {
    let mut grad_slots = Vec::new();
    let mut hess_ss = Vec::new();
    let mut hess_st = Vec::new();

    match inst.model {
        IrtModelKind::OnePl | IrtModelKind::TwoPl => {
            let sa = inst.alpha_slots[0];
            let sb = inst.beta_slots[0];
            let a = psi[sa];
            let b = psi[sb];
            let eta = a * theta + b;
            let y_f = y as f64;
            let ll = y_f * eta - softplus(eta);
            if !need_derivs {
                return ItemDerivs { ll, grad_slots, g_theta: 0.0, h_theta: 0.0, hess_ss, hess_st };
            }
            let p = sigmoid(eta);
            let g_eta = y_f - p;
            let h_eta = -p * (1.0 - p);
            grad_slots.push((sa, g_eta * theta));
            grad_slots.push((sb, g_eta));
            let g_theta = g_eta * a;
            let h_theta = h_eta * a * a;
            hess_ss.push((sa, sa, h_eta * theta * theta));
            hess_ss.push((sa, sb, h_eta * theta));
            hess_ss.push((sb, sb, h_eta));
            hess_st.push((sa, h_eta * theta * a + g_eta));
            hess_st.push((sb, h_eta * a));
            ItemDerivs { ll, grad_slots, g_theta, h_theta, hess_ss, hess_st }
        }
        IrtModelKind::ThreePl => {
            let sa = inst.alpha_slots[0];
            let sb = inst.beta_slots[0];
            let sg = inst.gamma_slot.unwrap();
            let a = psi[sa];
            let b = psi[sb];
            let gam = psi[sg];
            let eta = a * theta + b;
            let q = sigmoid(eta);
            let c = sigmoid(gam);
            if y == 0 {
                let ll = log_sigmoid(-gam) + log_sigmoid(-eta);
                if !need_derivs {
                    return ItemDerivs { ll, grad_slots, g_theta: 0.0, h_theta: 0.0, hess_ss, hess_st };
                }
                let g_eta = -q;
                let h_eta = -q * (1.0 - q);
                let g_gam = -c;
                let h_gam = -c * (1.0 - c);
                grad_slots.push((sa, g_eta * theta));
                grad_slots.push((sb, g_eta));
                grad_slots.push((sg, g_gam));
                let g_theta = g_eta * a;
                let h_theta = h_eta * a * a;
                hess_ss.push((sa, sa, h_eta * theta * theta));
                hess_ss.push((sa, sb, h_eta * theta));
                hess_ss.push((sb, sb, h_eta));
                hess_ss.push((sg, sg, h_gam));
                hess_st.push((sa, h_eta * theta * a + g_eta));
                hess_st.push((sb, h_eta * a));
                ItemDerivs { ll, grad_slots, g_theta, h_theta, hess_ss, hess_st }
            } else {
                let p1 = (c + (1.0 - c) * q).max(1e-300);
                let ll = p1.ln();
                if !need_derivs {
                    return ItemDerivs { ll, grad_slots, g_theta: 0.0, h_theta: 0.0, hess_ss, hess_st };
                }
                let rq = (1.0 - c) * q * (1.0 - q) / p1;
                let rc = c * (1.0 - c) * (1.0 - q) / p1;
                let g_eta = rq;
                let g_gam = rc;
                let h_ee = rq * (1.0 - 2.0 * q - rq);
                let h_gg = rc * (1.0 - 2.0 * c - rc);
                let h_eg = -rq * (c + rc);
                grad_slots.push((sa, g_eta * theta));
                grad_slots.push((sb, g_eta));
                grad_slots.push((sg, g_gam));
                let g_theta = g_eta * a;
                let h_theta = h_ee * a * a;
                hess_ss.push((sa, sa, h_ee * theta * theta));
                hess_ss.push((sa, sb, h_ee * theta));
                hess_ss.push((sb, sb, h_ee));
                hess_ss.push((sa, sg, h_eg * theta));
                hess_ss.push((sb, sg, h_eg));
                hess_ss.push((sg, sg, h_gg));
                hess_st.push((sa, h_ee * theta * a + g_eta));
                hess_st.push((sb, h_ee * a));
                hess_st.push((sg, h_eg * a));
                ItemDerivs { ll, grad_slots, g_theta, h_theta, hess_ss, hess_st }
            }
        }
        IrtModelKind::Grm => {
            let sa = inst.alpha_slots[0];
            let a = psi[sa];
            let n_cuts = inst.beta_slots.len(); // K - 1
            let has_lo = y > 0;
            let has_hi = y < n_cuts;
            let (f_lo, s_lo) = if has_lo {
                let s = inst.beta_slots[y - 1];
                (sigmoid(a * theta - psi[s]), Some(s))
            } else {
                (1.0, None)
            };
            let (f_hi, s_hi) = if has_hi {
                let s = inst.beta_slots[y];
                (sigmoid(a * theta - psi[s]), Some(s))
            } else {
                (0.0, None)
            };
            let p_raw = f_lo - f_hi;
            let p = p_raw.max(1e-300);
            let ll = p.ln();
            if !need_derivs {
                return ItemDerivs { ll, grad_slots, g_theta: 0.0, h_theta: 0.0, hess_ss, hess_st };
            }
            let d1_lo = if has_lo { f_lo * (1.0 - f_lo) } else { 0.0 };
            let d1_hi = if has_hi { f_hi * (1.0 - f_hi) } else { 0.0 };
            let d2_lo = if has_lo { d1_lo * (1.0 - 2.0 * f_lo) } else { 0.0 };
            let d2_hi = if has_hi { d1_hi * (1.0 - 2.0 * f_hi) } else { 0.0 };

            let dp_deta_lo = d1_lo;
            let dp_deta_hi = -d1_hi;
            let g_lo = dp_deta_lo / p;
            let g_hi = dp_deta_hi / p;
            let h_ll = d2_lo / p - g_lo * g_lo;
            let h_hh = -d2_hi / p - g_hi * g_hi;
            let h_lh = -g_lo * g_hi;

            // eta_k = a*theta - beta_k
            let g_at = g_lo + g_hi;
            let h_at_at = h_ll + 2.0 * h_lh + h_hh;
            grad_slots.push((sa, g_at * theta));
            if let Some(sl) = s_lo {
                grad_slots.push((sl, -g_lo));
                hess_ss.push((sl, sl, h_ll));
                hess_ss.push((sa, sl, -(h_ll + h_lh) * theta));
                hess_st.push((sl, -(h_ll + h_lh) * a));
            }
            if let Some(sh) = s_hi {
                grad_slots.push((sh, -g_hi));
                hess_ss.push((sh, sh, h_hh));
                hess_ss.push((sa, sh, -(h_lh + h_hh) * theta));
                hess_st.push((sh, -(h_lh + h_hh) * a));
            }
            if let (Some(sl), Some(sh)) = (s_lo, s_hi) {
                hess_ss.push((sl, sh, h_lh));
            }
            let g_theta = g_at * a;
            let h_theta = h_at_at * a * a;
            hess_ss.push((sa, sa, h_at_at * theta * theta));
            hess_st.push((sa, h_at_at * theta * a + g_at));
            ItemDerivs { ll, grad_slots, g_theta, h_theta, hess_ss, hess_st }
        }
        IrtModelKind::Nrm | IrtModelKind::Pcm | IrtModelKind::Gpcm | IrtModelKind::Rsm => {
            let k_cats = inst.n_cats;
            let mut etas = vec![0.0; k_cats];
            match inst.model {
                IrtModelKind::Nrm => {
                    for k in 1..k_cats {
                        etas[k] = psi[inst.alpha_slots[k - 1]] * theta + psi[inst.beta_slots[k - 1]];
                    }
                }
                IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                    let a = psi[inst.alpha_slots[0]];
                    for k in 1..k_cats {
                        etas[k] = (k as f64) * a * theta + psi[inst.beta_slots[k - 1]];
                    }
                }
                IrtModelKind::Rsm => {
                    let a = psi[inst.alpha_slots[0]];
                    let bi = psi[inst.beta_slots[0]];
                    for k in 1..k_cats {
                        let dk = if k < k_cats - 1 { psi[inst.beta_slots[k]] } else { 0.0 };
                        etas[k] = (k as f64) * (a * theta + bi) + dk;
                    }
                }
                _ => unreachable!(),
            }
            let lse = logsumexp(&etas);
            let ll = etas[y] - lse;
            if !need_derivs {
                return ItemDerivs { ll, grad_slots, g_theta: 0.0, h_theta: 0.0, hess_ss, hess_st };
            }
            let probs: Vec<f64> = etas.iter().map(|&e| (e - lse).exp()).collect();
            // Linear map: eta_k = sum_m c_{k,m} * p_m + d_k * theta (where d_k may depend linearly on alpha_slot)
            // Build per-k gradient & Hessian w.r.t. eta, then push through Jacobian.
            let mut g_eta = vec![0.0; k_cats];
            for k in 0..k_cats {
                g_eta[k] = if k == y { 1.0 } else { 0.0 } - probs[k];
            }
            // d^2 ll / d eta_k d eta_m = -(p_k delta_km - p_k p_m)
            // Let v_k = d eta_k / d theta
            // Compute exact slot derivatives using:
            //   d ll / d s = sum_k g_eta[k] * J[k, s]
            //   d^2 ll / d s d t = -sum_k p_k J[k,s] J[k,t] + (sum_k p_k J[k,s])(sum_k p_k J[k,t]) + sum_k g_eta[k] * d2eta[k,s,t]
            struct SlotCol {
                slot: usize,
                j: Vec<f64>,
                j_theta: Vec<f64>, // d^2 eta_k / d slot d theta
            }
            let mut cols: Vec<SlotCol> = Vec::new();
            let mut j_th = vec![0.0; k_cats];
            match inst.model {
                IrtModelKind::Nrm => {
                    for k in 1..k_cats {
                        let mut ja = vec![0.0; k_cats];
                        let mut jt = vec![0.0; k_cats];
                        ja[k] = theta;
                        jt[k] = 1.0;
                        cols.push(SlotCol { slot: inst.alpha_slots[k - 1], j: ja, j_theta: jt });
                        let mut jb = vec![0.0; k_cats];
                        jb[k] = 1.0;
                        cols.push(SlotCol { slot: inst.beta_slots[k - 1], j: jb, j_theta: vec![0.0; k_cats] });
                        j_th[k] = psi[inst.alpha_slots[k - 1]];
                    }
                }
                IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                    let a = psi[inst.alpha_slots[0]];
                    let mut ja = vec![0.0; k_cats];
                    let mut jt = vec![0.0; k_cats];
                    for k in 1..k_cats {
                        ja[k] = (k as f64) * theta;
                        jt[k] = k as f64;
                        j_th[k] = (k as f64) * a;
                    }
                    cols.push(SlotCol { slot: inst.alpha_slots[0], j: ja, j_theta: jt });
                    for k in 1..k_cats {
                        let mut jb = vec![0.0; k_cats];
                        jb[k] = 1.0;
                        cols.push(SlotCol { slot: inst.beta_slots[k - 1], j: jb, j_theta: vec![0.0; k_cats] });
                    }
                }
                IrtModelKind::Rsm => {
                    let a = psi[inst.alpha_slots[0]];
                    let mut ja = vec![0.0; k_cats];
                    let mut jt = vec![0.0; k_cats];
                    let mut jbi = vec![0.0; k_cats];
                    for k in 1..k_cats {
                        ja[k] = (k as f64) * theta;
                        jt[k] = k as f64;
                        jbi[k] = k as f64;
                        j_th[k] = (k as f64) * a;
                    }
                    cols.push(SlotCol { slot: inst.alpha_slots[0], j: ja, j_theta: jt });
                    cols.push(SlotCol { slot: inst.beta_slots[0], j: jbi, j_theta: vec![0.0; k_cats] });
                    for k in 1..k_cats - 1 {
                        let mut jd = vec![0.0; k_cats];
                        jd[k] = 1.0;
                        cols.push(SlotCol { slot: inst.beta_slots[k], j: jd, j_theta: vec![0.0; k_cats] });
                    }
                }
                _ => unreachable!(),
            }
            let e_th: f64 = (0..k_cats).map(|k| probs[k] * j_th[k]).sum();
            let g_theta: f64 = (0..k_cats).map(|k| g_eta[k] * j_th[k]).sum();
            let h_theta: f64 = e_th * e_th - (0..k_cats).map(|k| probs[k] * j_th[k] * j_th[k]).sum::<f64>();
            let e_cols: Vec<f64> = cols
                .iter()
                .map(|c| (0..k_cats).map(|k| probs[k] * c.j[k]).sum())
                .collect();
            for (ci, c) in cols.iter().enumerate() {
                let g_c: f64 = (0..k_cats).map(|k| g_eta[k] * c.j[k]).sum();
                grad_slots.push((c.slot, g_c));
                let cross_th: f64 = (0..k_cats).map(|k| probs[k] * c.j[k] * j_th[k]).sum();
                let d2_th: f64 = (0..k_cats).map(|k| g_eta[k] * c.j_theta[k]).sum();
                hess_st.push((c.slot, e_cols[ci] * e_th - cross_th + d2_th));
                for (cj, d) in cols.iter().enumerate().skip(ci) {
                    let cross: f64 = (0..k_cats).map(|k| probs[k] * c.j[k] * d.j[k]).sum();
                    hess_ss.push((c.slot, d.slot, e_cols[ci] * e_cols[cj] - cross));
                }
            }
            ItemDerivs { ll, grad_slots, g_theta, h_theta, hess_ss, hess_st }
        }
    }
}

/// Evaluate sum of item log-likelihoods `h(theta) = sum_{i in pat} log p_i(y_i | theta)`
/// and optionally its 1st/2nd derivatives w.r.t. `theta`.
fn eval_pattern_theta(
    pat: &UniquePattern,
    instances: &[IrtInstance],
    psi: &[f64],
    theta: f64,
    need_theta_derivs: bool,
) -> (f64, f64, f64) {
    let mut ll = 0.0;
    let mut g = 0.0;
    let mut h = 0.0;
    for &(inst_idx, y) in &pat.obs_items {
        let d = eval_item_derivs(&instances[inst_idx], y, theta, psi, need_theta_derivs);
        ll += d.ll;
        g += d.g_theta;
        h += d.h_theta;
    }
    (ll, g, h)
}

/// Update adaptive quadrature parameters `(adapt_mu, adapt_sd)` for all patterns.
#[allow(clippy::too_many_arguments)]
fn adapt_patterns(
    patterns: &mut [UniquePattern],
    instances: &[IrtInstance],
    psi: &[f64],
    group_mean_slots: &[usize],
    group_lnvar_slots: &[usize],
    gh_x: &[f64],
    gh_w: &[f64],
    intmethod: IrtIntMethod,
) {
    if intmethod == IrtIntMethod::GHermite {
        for pat in patterns.iter_mut() {
            pat.adapt_mu = 0.0;
            pat.adapt_sd = 1.0;
        }
        return;
    }
    let q = gh_x.len();
    let log_w: Vec<f64> = gh_w.iter().map(|&w| w.max(1e-300).ln()).collect();
    let mut lterms = vec![0.0; q];
    for pat in patterns.iter_mut() {
        let g = pat.group_idx;
        let mu_g = psi[group_mean_slots[g]];
        let sd_g = (0.5 * psi[group_lnvar_slots[g]]).exp();
        if pat.obs_items.is_empty() {
            pat.adapt_mu = 0.0;
            pat.adapt_sd = 1.0;
            continue;
        }
        match intmethod {
            IrtIntMethod::McagHermite => {
                // Maximize log p(y | mu_g + sd_g * z) - 0.5 * z^2 over z.
                let mut z = pat.adapt_mu.clamp(-8.0, 8.0);
                for _ in 0..25 {
                    let th = mu_g + sd_g * z;
                    let (_, g_th, h_th) = eval_pattern_theta(pat, instances, psi, th, true);
                    let gz = sd_g * g_th - z;
                    let hz = sd_g * sd_g * h_th - 1.0;
                    let denom = (-hz).max(1e-4);
                    let step = (gz / denom).clamp(-2.0, 2.0);
                    z = (z + step).clamp(-10.0, 10.0);
                    if step.abs() < 1e-9 {
                        break;
                    }
                }
                let th = mu_g + sd_g * z;
                let (_, _, h_th) = eval_pattern_theta(pat, instances, psi, th, true);
                let neg_hz = (1.0 - sd_g * sd_g * h_th).max(1e-4);
                pat.adapt_mu = z;
                pat.adapt_sd = (1.0 / neg_hz).sqrt().clamp(0.05, 5.0);
            }
            IrtIntMethod::MvagHermite => {
                // Warm-start from previous (adapt_mu, adapt_sd), falling back to (0, 1) if non-finite.
                let mut amu = if pat.adapt_mu.is_finite() {
                    pat.adapt_mu.clamp(-10.0, 10.0)
                } else {
                    0.0
                };
                let mut asd = if pat.adapt_sd.is_finite() && (0.05..=5.0).contains(&pat.adapt_sd) {
                    pat.adapt_sd
                } else {
                    1.0
                };
                let mut did_reset = false;
                for _ in 0..30 {
                    for k in 0..q {
                        let xk = gh_x[k];
                        let z = amu + asd * xk;
                        let th = mu_g + sd_g * z;
                        let (ll_k, _, _) = eval_pattern_theta(pat, instances, psi, th, false);
                        lterms[k] = log_w[k] + asd.ln() + 0.5 * xk * xk - 0.5 * z * z + ll_k;
                    }
                    let lse = logsumexp(&lterms);
                    let mut nmu = 0.0;
                    let mut nvar = 0.0;
                    for k in 0..q {
                        let wk = (lterms[k] - lse).exp();
                        let z = amu + asd * gh_x[k];
                        nmu += wk * z;
                    }
                    for k in 0..q {
                        let wk = (lterms[k] - lse).exp();
                        let z = amu + asd * gh_x[k];
                        let dz = z - nmu;
                        nvar += wk * dz * dz;
                    }
                    if !lse.is_finite() || !nmu.is_finite() || !nvar.is_finite() {
                        amu = 0.0;
                        asd = 1.0;
                        if !did_reset {
                            did_reset = true;
                            continue;
                        }
                        break;
                    }
                    let nsd = nvar.max(1e-6).sqrt().clamp(0.05, 5.0);
                    let diff = (nmu - amu).abs() + (nsd - asd).abs();
                    amu = nmu.clamp(-10.0, 10.0);
                    asd = nsd;
                    if diff < 1e-9 {
                        break;
                    }
                }
                pat.adapt_mu = amu;
                pat.adapt_sd = asd;
            }
            IrtIntMethod::GHermite => unreachable!(),
        }
    }
}

/// Evaluate total log-likelihood and optionally free-parameter gradient and exact Louis Hessian.
#[allow(clippy::too_many_arguments)]
fn eval_objective(
    patterns: &[UniquePattern],
    instances: &[IrtInstance],
    slots: &[IrtParamSlot],
    n_free: usize,
    psi: &[f64],
    group_mean_slots: &[usize],
    group_lnvar_slots: &[usize],
    gh_x: &[f64],
    gh_w: &[f64],
    need_grad: bool,
    need_hess: bool,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let q = gh_x.len();
    let log_w: Vec<f64> = gh_w.iter().map(|&w| w.max(1e-300).ln()).collect();
    let mut total_ll = 0.0;
    let mut grad = if need_grad { vec![0.0; n_free] } else { Vec::new() };
    let mut hess = if need_hess { vec![vec![0.0; n_free]; n_free] } else { Vec::new() };

    let mut lterms = vec![0.0; q];
    let mut gq_list: Vec<Vec<(usize, f64)>> = if need_grad {
        (0..q).map(|_| Vec::new()).collect()
    } else {
        Vec::new()
    };
    let mut hq_list: Vec<Vec<(usize, usize, f64)>> = if need_grad && need_hess {
        (0..q).map(|_| Vec::new()).collect()
    } else {
        Vec::new()
    };
    let mut slot_pos: Vec<usize> = vec![usize::MAX; n_free];
    let mut touched_idx: Vec<usize> = Vec::with_capacity(n_free);
    let mut eg: Vec<f64> = vec![0.0; n_free];
    let mut g_node: Vec<f64> = Vec::with_capacity(n_free);

    for pat in patterns {
        if pat.weight == 0.0 || pat.obs_items.is_empty() {
            continue;
        }
        let g = pat.group_idx;
        let smu = group_mean_slots[g];
        let slv = group_lnvar_slots[g];
        let mu_free = match slots[smu].state {
            SlotState::Free(d) => Some(d),
            SlotState::Fixed(_) => None,
        };
        let lv_free = match slots[slv].state {
            SlotState::Free(d) => Some(d),
            SlotState::Fixed(_) => None,
        };
        let mu_g = psi[smu];
        let sd_g = (0.5 * psi[slv]).exp();
        let amu = pat.adapt_mu;
        let asd = pat.adapt_sd;
        let log_asd = asd.ln();

        touched_idx.clear();

        for k in 0..q {
            let xk = gh_x[k];
            let z = amu + asd * xk;
            let th = mu_g + sd_g * z;
            let mut ll_k = 0.0;
            if !need_grad {
                for &(inst_idx, y) in &pat.obs_items {
                    ll_k += eval_item_derivs(&instances[inst_idx], y, th, psi, false).ll;
                }
            } else {
                let g_map = &mut gq_list[k];
                g_map.clear();
                let mut g_th_sum = 0.0;
                let mut h_th_sum = 0.0;
                let dth_dlv = 0.5 * sd_g * z;
                let d2th_dlv2 = 0.25 * sd_g * z;
                if need_hess {
                    hq_list[k].clear();
                }
                for &(inst_idx, y) in &pat.obs_items {
                    let dr = eval_item_derivs(&instances[inst_idx], y, th, psi, true);
                    ll_k += dr.ll;
                    g_th_sum += dr.g_theta;
                    h_th_sum += dr.h_theta;
                    for &(sl, val) in &dr.grad_slots {
                        if let SlotState::Free(d) = slots[sl].state {
                            g_map.push((d, val));
                            if slot_pos[d] == usize::MAX {
                                slot_pos[d] = touched_idx.len();
                                touched_idx.push(d);
                            }
                        }
                    }
                    if need_hess {
                        let h_map = &mut hq_list[k];
                        for &(sa, sb, val) in &dr.hess_ss {
                            if let (SlotState::Free(da), SlotState::Free(db)) =
                                (slots[sa].state, slots[sb].state)
                            {
                                h_map.push((da, db, val));
                            }
                        }
                        for &(sa, val) in &dr.hess_st {
                            if let SlotState::Free(da) = slots[sa].state {
                                if let Some(dmu) = mu_free {
                                    h_map.push((da, dmu, val));
                                }
                                if let Some(dlv) = lv_free {
                                    h_map.push((da, dlv, val * dth_dlv));
                                }
                            }
                        }
                    }
                }
                if let Some(dmu) = mu_free {
                    g_map.push((dmu, g_th_sum));
                    if slot_pos[dmu] == usize::MAX {
                        slot_pos[dmu] = touched_idx.len();
                        touched_idx.push(dmu);
                    }
                    if need_hess {
                        hq_list[k].push((dmu, dmu, h_th_sum));
                    }
                }
                if let Some(dlv) = lv_free {
                    g_map.push((dlv, g_th_sum * dth_dlv));
                    if slot_pos[dlv] == usize::MAX {
                        slot_pos[dlv] = touched_idx.len();
                        touched_idx.push(dlv);
                    }
                    if need_hess {
                        hq_list[k].push((dlv, dlv, h_th_sum * dth_dlv * dth_dlv + g_th_sum * d2th_dlv2));
                        if let Some(dmu) = mu_free {
                            hq_list[k].push((dmu, dlv, h_th_sum * dth_dlv));
                        }
                    }
                }
            }
            lterms[k] = log_w[k] + log_asd + 0.5 * xk * xk - 0.5 * z * z + ll_k;
        }

        let lse = logsumexp(&lterms);
        total_ll += pat.weight * lse;

        if need_grad {
            for &d in &touched_idx {
                eg[d] = 0.0;
            }
            for k in 0..q {
                let wk = (lterms[k] - lse).exp();
                for &(d, val) in &gq_list[k] {
                    eg[d] += wk * val;
                }
            }
            for &d in &touched_idx {
                grad[d] += pat.weight * eg[d];
            }
            if need_hess {
                // Louis identity: H_u = E[H_q] + E[g_q g_q^T] - E[g_q] E[g_q]^T
                let w_pat = pat.weight;
                let n_touched = touched_idx.len();
                for k in 0..q {
                    let wk = (lterms[k] - lse).exp();
                    let w_k = w_pat * wk;
                    g_node.clear();
                    g_node.resize(n_touched, 0.0);
                    for &(d, val) in &gq_list[k] {
                        let pos = slot_pos[d];
                        if pos != usize::MAX {
                            g_node[pos] += val;
                        }
                    }
                    for i in 0..n_touched {
                        let di = touched_idx[i];
                        let gi = g_node[i];
                        if gi == 0.0 {
                            continue;
                        }
                        for j in i..n_touched {
                            let dj = touched_idx[j];
                            let gj = g_node[j];
                            if gj == 0.0 {
                                continue;
                            }
                            let inc = w_k * gi * gj;
                            hess[di][dj] += inc;
                            if di != dj {
                                hess[dj][di] += inc;
                            }
                        }
                    }
                    for &(da, db, val) in &hq_list[k] {
                        let inc = w_k * val;
                        hess[da][db] += inc;
                        if da != db {
                            hess[db][da] += inc;
                        }
                    }
                }
                for i in 0..n_touched {
                    let di = touched_idx[i];
                    let egi = eg[di];
                    for j in i..n_touched {
                        let dj = touched_idx[j];
                        let egj = eg[dj];
                        let dec = w_pat * egi * egj;
                        hess[di][dj] -= dec;
                        if di != dj {
                            hess[dj][di] -= dec;
                        }
                    }
                }
            }
            for &d in &touched_idx {
                slot_pos[d] = usize::MAX;
            }
        }
    }
    (total_ll, grad, hess)
}

/// Evaluate unweighted per-observation free-parameter score vectors (`n_rows x n_free`) at optimum.
#[allow(clippy::too_many_arguments)]
fn eval_obs_scores(
    obs_group: &[usize],
    obs_to_pat: &[usize],
    patterns: &[UniquePattern],
    instances: &[IrtInstance],
    slots: &[IrtParamSlot],
    n_free: usize,
    psi: &[f64],
    group_mean_slots: &[usize],
    group_lnvar_slots: &[usize],
    gh_x: &[f64],
    gh_w: &[f64],
) -> Vec<Vec<f64>> {
    // Compute unweighted score per unique pattern, then scatter to observations.
    let q = gh_x.len();
    let log_w: Vec<f64> = gh_w.iter().map(|&w| w.max(1e-300).ln()).collect();
    let mut pat_scores: Vec<Vec<f64>> = Vec::with_capacity(patterns.len());
    let mut lterms = vec![0.0; q];
    let mut gq_list: Vec<Vec<(usize, f64)>> = (0..q).map(|_| Vec::new()).collect();

    for pat in patterns {
        let mut sc = vec![0.0; n_free];
        if pat.obs_items.is_empty() {
            pat_scores.push(sc);
            continue;
        }
        let g = pat.group_idx;
        let smu = group_mean_slots[g];
        let slv = group_lnvar_slots[g];
        let mu_free = match slots[smu].state {
            SlotState::Free(d) => Some(d),
            SlotState::Fixed(_) => None,
        };
        let lv_free = match slots[slv].state {
            SlotState::Free(d) => Some(d),
            SlotState::Fixed(_) => None,
        };
        let mu_g = psi[smu];
        let sd_g = (0.5 * psi[slv]).exp();
        let amu = pat.adapt_mu;
        let asd = pat.adapt_sd;
        let log_asd = asd.ln();
        for k in 0..q {
            let xk = gh_x[k];
            let z = amu + asd * xk;
            let th = mu_g + sd_g * z;
            let mut ll_k = 0.0;
            let g_map = &mut gq_list[k];
            g_map.clear();
            let mut g_th_sum = 0.0;
            for &(inst_idx, y) in &pat.obs_items {
                let dr = eval_item_derivs(&instances[inst_idx], y, th, psi, true);
                ll_k += dr.ll;
                g_th_sum += dr.g_theta;
                for &(sl, val) in &dr.grad_slots {
                    if let SlotState::Free(d) = slots[sl].state {
                        g_map.push((d, val));
                    }
                }
            }
            if let Some(dmu) = mu_free {
                g_map.push((dmu, g_th_sum));
            }
            if let Some(dlv) = lv_free {
                g_map.push((dlv, g_th_sum * 0.5 * sd_g * z));
            }
            lterms[k] = log_w[k] + log_asd + 0.5 * xk * xk - 0.5 * z * z + ll_k;
        }
        let lse = logsumexp(&lterms);
        for k in 0..q {
            let wk = (lterms[k] - lse).exp();
            for &(d, val) in &gq_list[k] {
                sc[d] += wk * val;
            }
        }
        pat_scores.push(sc);
    }

    (0..obs_group.len())
        .map(|r| pat_scores[obs_to_pat[r]].clone())
        .collect()
}

fn fill_psi_from_free(slots: &[IrtParamSlot], phi: &[f64], psi: &mut [f64]) {
    for (s, sl) in slots.iter().enumerate() {
        psi[s] = match sl.state {
            SlotState::Fixed(v) => v,
            SlotState::Free(d) => phi[d],
        };
    }
}

fn extract_free_from_psi(slots: &[IrtParamSlot], psi: &[f64], n_free: usize) -> Vec<f64> {
    let mut phi = vec![0.0; n_free];
    for (s, sl) in slots.iter().enumerate() {
        if let SlotState::Free(d) = sl.state {
            phi[d] = psi[s];
        }
    }
    phi
}

fn check_grm_ordered(instances: &[IrtInstance], psi: &[f64]) -> bool {
    for inst in instances {
        if inst.model == IrtModelKind::Grm {
            for w in inst.beta_slots.windows(2) {
                if psi[w[1]] <= psi[w[0]] + 1e-6 {
                    return false;
                }
            }
        }
    }
    true
}

fn clamp_free_bounds(slots: &[IrtParamSlot], instances: &[IrtInstance], phi: &mut [f64]) {
    // Soft bounds for numerical stability: ln_var in [-10, 10], 3PL gamma in [-22, 10],
    // slopes/intercepts in [-40, 40].
    let mut is_gamma = vec![false; slots.len()];
    for inst in instances {
        if let Some(sg) = inst.gamma_slot {
            is_gamma[sg] = true;
        }
    }
    for (s, sl) in slots.iter().enumerate() {
        if let SlotState::Free(d) = sl.state {
            if sl.is_ln_var {
                phi[d] = phi[d].clamp(-10.0, 10.0);
            } else if is_gamma[s] {
                phi[d] = phi[d].clamp(-22.0, 8.0);
            } else {
                phi[d] = phi[d].clamp(-20.0, 20.0);
            }
        }
    }
}

fn invert_neg_hessian_safe(neg_h: &[Vec<f64>]) -> (Vec<Vec<f64>>, usize) {
    let n = neg_h.len();
    if n == 0 {
        return (Vec::new(), 0);
    }
    if let Ok(inv) = invert_matrix(neg_h) {
        if inv.iter().flatten().all(|v| v.is_finite()) {
            let mut sym = inv;
            for i in 0..n {
                for j in i + 1..n {
                    let avg = 0.5 * (sym[i][j] + sym[j][i]);
                    sym[i][j] = avg;
                    sym[j][i] = avg;
                }
            }
            return (sym, n);
        }
    }
    // Symmetric eigendecomposition pseudo-inverse for boundary-flat parameters (e.g. 3PL c -> 0).
    let mut a = neg_h.to_vec();
    for i in 0..n {
        for j in i + 1..n {
            let avg = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = avg;
            a[j][i] = avg;
        }
    }
    let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(&a);
    let max_ev = evals.iter().copied().fold(0.0_f64, f64::max).max(1.0);
    let tol = 1e-11 * max_ev;
    let mut rank = 0usize;
    let mut inv = vec![vec![0.0; n]; n];
    for (k, &ev) in evals.iter().enumerate() {
        if ev > tol {
            rank += 1;
            let inv_ev = 1.0 / ev;
            for i in 0..n {
                let vi = evecs[i][k] * inv_ev;
                for j in i..n {
                    let add = vi * evecs[j][k];
                    inv[i][j] += add;
                    if i != j {
                        inv[j][i] += add;
                    }
                }
            }
        }
    }
    (inv, rank)
}

/// Union-Find for symbolic parameter constraints.
struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect() }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            self.parent[rb] = ra;
        }
    }
}

/// Parse constraint parameter token like `a`, `a1`, `a2`, `b`, `b1`, `c`, `alpha`, `beta`.
fn parse_cns_param(raw: &str) -> Result<(String, usize), String> {
    let low = raw.trim().to_ascii_lowercase();
    if low == "alpha" || low == "beta" || low == "a" || low == "b" || low == "c" {
        return Ok((low, 1));
    }
    if let Some(rest) = low.strip_prefix('a') {
        if let Ok(k) = rest.parse::<usize>() {
            if k >= 1 {
                return Ok(("a".to_string(), k));
            }
        }
    }
    if let Some(rest) = low.strip_prefix('b') {
        if let Ok(k) = rest.parse::<usize>() {
            if k >= 1 {
                return Ok(("b".to_string(), k));
            }
        }
    }
    if let Some(rest) = low.strip_prefix("alpha") {
        if let Ok(k) = rest.parse::<usize>() {
            if k >= 1 {
                return Ok(("alpha".to_string(), k));
            }
        }
    }
    if let Some(rest) = low.strip_prefix("beta") {
        if let Ok(k) = rest.parse::<usize>() {
            if k >= 1 {
                return Ok(("beta".to_string(), k));
            }
        }
    }
    Err(format!("invalid IRT constraint parameter '{raw}'"))
}

// ---------------------------------------------------------------------------
// Main fitting entrypoint
// ---------------------------------------------------------------------------

pub fn fit_irt(opts: &IrtFitOptions) -> Result<IrtFittedModel, String> {
    let n_rows = opts.obs_rows.len();
    if n_rows == 0 {
        return Err("no observations".to_string());
    }
    let is_fw = opts.wtype == "fweight";
    let n_obs: usize = if is_fw {
        opts.weights.iter().sum::<f64>().round() as usize
    } else {
        n_rows
    };
    let n_groups = opts.group_values.len().max(1);
    let n_items = opts.item_names.len();
    if n_items == 0 {
        return Err("no item variables specified".to_string());
    }

    // 1. Collect sorted categories and response counts for each item.
    let mut items: Vec<IrtItemMeta> = Vec::with_capacity(n_items);
    let mut obs_resp: Vec<Vec<Option<usize>>> = vec![vec![None; n_items]; n_rows];
    for i in 0..n_items {
        let mut uniq = Vec::new();
        let mut count_w = 0.0_f64;
        for r in 0..n_rows {
            if let Some(v) = opts.raw_responses[r][i] {
                count_w += if is_fw { opts.weights[r] } else { 1.0 };
                if !uniq.iter().any(|&u: &f64| (u - v).abs() < 1e-12) {
                    uniq.push(v);
                }
            }
        }
        uniq.sort_by(|a, b| a.total_cmp(b));
        if uniq.len() < 2 {
            return Err(format!(
                "variable {} has fewer than 2 distinct outcomes",
                opts.item_names[i]
            ));
        }
        for r in 0..n_rows {
            if let Some(v) = opts.raw_responses[r][i] {
                if let Some(k) = uniq.iter().position(|&u| (u - v).abs() < 1e-12) {
                    obs_resp[r][i] = Some(k);
                }
            }
        }
        items.push(IrtItemMeta {
            name: opts.item_names[i].clone(),
            categories: uniq,
            n_obs: count_w.round() as usize,
        });
    }

    // Validate binary items and RSM equal category counts.
    for eq in &opts.equations {
        if eq.model.is_binary() {
            for nm in &eq.items {
                if let Some(idx) = items.iter().position(|it| it.name == *nm) {
                    if items[idx].categories.len() != 2 {
                        return Err(format!(
                            "variable {nm} is not binary (has {} outcomes)",
                            items[idx].categories.len()
                        ));
                    }
                    // Map values to 0/1 strictly
                    let c0 = items[idx].categories[0];
                    let c1 = items[idx].categories[1];
                    if (c0 - 0.0).abs() > 1e-12 || (c1 - 1.0).abs() > 1e-12 {
                        return Err(format!("binary item {nm} must take values 0 and 1"));
                    }
                }
            }
        }
        if eq.model == IrtModelKind::Rsm {
            let mut k_ref: Option<usize> = None;
            for nm in &eq.items {
                if let Some(idx) = items.iter().position(|it| it.name == *nm) {
                    let kc = items[idx].categories.len();
                    if let Some(kr) = k_ref {
                        if kc != kr {
                            return Err("all items in an rsm model must have the same number of categories".to_string());
                        }
                    } else {
                        k_ref = Some(kc);
                    }
                }
            }
        }
    }

    // Group observation counts
    let mut n_group_obs_f = vec![0.0_f64; n_groups];
    for (r, &g) in opts.obs_group.iter().enumerate() {
        if g < n_groups {
            n_group_obs_f[g] += if is_fw { opts.weights[r] } else { 1.0 };
        }
    }
    let n_group_obs: Vec<usize> = n_group_obs_f.into_iter().map(|v| v.round() as usize).collect();

    // 2. Build parameter slots & instances.
    let mut slots: Vec<IrtParamSlot> = Vec::new();
    let mut instances: Vec<IrtInstance> = Vec::new();
    let mut inst_lookup: HashMap<(usize, usize), usize> = HashMap::new();
    let mut eq_models = Vec::new();
    let mut eq_items = Vec::new();
    let mut eq_sepguess = Vec::new();
    let mut eq_group = Vec::new();

    // Helper: create a slot
    let push_slot = |slots: &mut Vec<IrtParamSlot>,
                     eq: String,
                     name: String,
                     is_ln_var: bool,
                     pclass: u8,
                     group_idx: Option<usize>,
                     item_idx: Option<usize>|
     -> usize {
        let id = slots.len();
        slots.push(IrtParamSlot {
            eq,
            name,
            state: SlotState::Free(0), // assigned later via UF
            is_ln_var,
            pclass,
            group_idx,
            item_idx,
        });
        id
    };

    // Track internal structural ties (1pl shared a, 3pl shared c, rsm shared delta, unprefixed cross-group ties)
    let mut raw_ties: Vec<(usize, usize)> = Vec::new();
    let mut fixed_values: HashMap<usize, f64> = HashMap::new();
    let mut symbol_anchors: HashMap<String, usize> = HashMap::new();
    let mut constraint_descs: Vec<String> = Vec::new();

    // First, detect which items appear in ANY group-prefixed equation (to handle overriding/ordering)
    let gv_label = |g: usize| -> String {
        let v = opts.group_values[g];
        let vstr = if (v - v.round()).abs() < 1e-12 {
            format!("{}", v.round() as i64)
        } else {
            format!("{v}")
        };
        if g == 0 {
            format!("{vstr}bn.{}", opts.groupvar.as_deref().unwrap_or("group"))
        } else {
            format!("{vstr}.{}", opts.groupvar.as_deref().unwrap_or("group"))
        }
    };

    for (eq_idx, eq) in opts.equations.iter().enumerate() {
        if eq.gsepguessing && opts.groupvar.is_none() {
            return Err(rc_err(198, "option gsepguessing is allowed only with group()"));
        }
        eq_models.push(eq.model);
        eq_items.push(eq.items.clone());
        eq_sepguess.push(eq.sepguessing);
        let target_groups: Vec<usize> = if let Some(gv) = eq.group_value {
            let gpos = opts
                .group_values
                .iter()
                .position(|&x| (x - gv).abs() < 1e-12)
                .ok_or_else(|| format!("group value {gv} not found in {}", opts.groupvar.as_deref().unwrap_or("group")))?;
            eq_group.push(Some(gpos));
            vec![gpos]
        } else {
            eq_group.push(None);
            (0..n_groups).collect()
        };

        let is_multi_g = opts.groupvar.is_some();

        // Track equation-level shared slots per group (and across groups if unprefixed)
        let mut eq_shared_a: Vec<Option<usize>> = vec![None; n_groups];
        let mut eq_shared_c: Vec<Option<usize>> = vec![None; n_groups];
        let mut eq_shared_deltas: Vec<Option<Vec<usize>>> = vec![None; n_groups];

        for nm in &eq.items {
            let item_idx = items
                .iter()
                .position(|it| it.name == *nm)
                .ok_or_else(|| format!("variable {nm} not found"))?;
            let k_cats = items[item_idx].categories.len();
            let mut item_group_insts: Vec<usize> = Vec::new();

            for &g in &target_groups {
                if inst_lookup.contains_key(&(g, item_idx)) {
                    // Already assigned to an earlier equation for this group (ignore duplicate silently)
                    continue;
                }
                let g_pref = if is_multi_g {
                    format!("{}#", gv_label(g))
                } else {
                    String::new()
                };
                let cons_name = if is_multi_g { gv_label(g) } else { "_cons".to_string() };
                let theta_name = if is_multi_g { format!("{g_pref}c.Theta") } else { "Theta".to_string() };

                let mut alpha_slots = Vec::new();
                let mut beta_slots = Vec::new();
                let mut gamma_slot = None;

                match eq.model {
                    IrtModelKind::OnePl | IrtModelKind::TwoPl => {
                        let sa = push_slot(&mut slots, nm.clone(), theta_name, false, 0, Some(g), Some(item_idx));
                        let sb = push_slot(&mut slots, nm.clone(), cons_name, false, 0, Some(g), Some(item_idx));
                        alpha_slots.push(sa);
                        beta_slots.push(sb);
                        if eq.model == IrtModelKind::OnePl {
                            if let Some(anchor) = eq_shared_a[g] {
                                raw_ties.push((anchor, sa));
                            } else {
                                eq_shared_a[g] = Some(sa);
                            }
                        }
                    }
                    IrtModelKind::ThreePl => {
                        let sa = push_slot(&mut slots, nm.clone(), theta_name, false, 0, Some(g), Some(item_idx));
                        let sb = push_slot(&mut slots, nm.clone(), cons_name, false, 0, Some(g), Some(item_idx));
                        let c_base = if eq.sepguessing {
                            format!("{nm}_c")
                        } else {
                            "c".to_string()
                        };
                        let c_name = if is_multi_g {
                            format!("{c_base}#{}", gv_label(g))
                        } else {
                            c_base
                        };
                        let sg = push_slot(&mut slots, "/".to_string(), c_name, false, 1, Some(g), Some(item_idx));
                        alpha_slots.push(sa);
                        beta_slots.push(sb);
                        gamma_slot = Some(sg);
                        if !eq.sepguessing {
                            if let Some(anchor) = eq_shared_c[g] {
                                raw_ties.push((anchor, sg));
                            } else {
                                eq_shared_c[g] = Some(sg);
                            }
                        }
                    }
                    IrtModelKind::Grm => {
                        let sa = push_slot(&mut slots, nm.clone(), theta_name, false, 0, Some(g), Some(item_idx));
                        alpha_slots.push(sa);
                        for k in 1..k_cats {
                            let c_name = if is_multi_g {
                                format!("cut{k}#{}", gv_label(g))
                            } else {
                                format!("cut{k}")
                            };
                            let sb = push_slot(&mut slots, "/".to_string(), format!("{nm}:{c_name}"), false, 1, Some(g), Some(item_idx));
                            beta_slots.push(sb);
                        }
                    }
                    IrtModelKind::Nrm => {
                        for k in 1..k_cats {
                            let cat_lbl = format_cat(items[item_idx].categories[k]);
                            let eq_lbl = format!("{cat_lbl}.{nm}");
                            let sa = push_slot(&mut slots, eq_lbl.clone(), theta_name.clone(), false, 0, Some(g), Some(item_idx));
                            let sb = push_slot(&mut slots, eq_lbl, cons_name.clone(), false, 0, Some(g), Some(item_idx));
                            alpha_slots.push(sa);
                            beta_slots.push(sb);
                        }
                    }
                    IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                        let sa = push_slot(&mut slots, nm.clone(), theta_name, false, 0, Some(g), Some(item_idx));
                        alpha_slots.push(sa);
                        for k in 1..k_cats {
                            let cat_lbl = format_cat(items[item_idx].categories[k]);
                            let eq_lbl = format!("{cat_lbl}.{nm}");
                            let sb = push_slot(&mut slots, eq_lbl, cons_name.clone(), false, 0, Some(g), Some(item_idx));
                            beta_slots.push(sb);
                        }
                        if eq.model == IrtModelKind::Pcm {
                            if let Some(anchor) = eq_shared_a[g] {
                                raw_ties.push((anchor, sa));
                            } else {
                                eq_shared_a[g] = Some(sa);
                            }
                        }
                    }
                    IrtModelKind::Rsm => {
                        let sa = push_slot(&mut slots, nm.clone(), theta_name, false, 0, Some(g), Some(item_idx));
                        let sb = push_slot(&mut slots, nm.clone(), cons_name.clone(), false, 0, Some(g), Some(item_idx));
                        alpha_slots.push(sa);
                        beta_slots.push(sb);
                        if let Some(anchor) = eq_shared_a[g] {
                            raw_ties.push((anchor, sa));
                        } else {
                            eq_shared_a[g] = Some(sa);
                        }
                        // Shared thresholds delta_1..delta_{K-2} (delta_0 = 0, delta_{K-1} = 0)
                        if let Some(ref ds) = eq_shared_deltas[g] {
                            for &dslot in ds {
                                beta_slots.push(dslot);
                            }
                        } else {
                            let mut ds = Vec::new();
                            for k in 1..k_cats.saturating_sub(1) {
                                let dslot = push_slot(&mut slots, "/".to_string(), format!("rsm_d{k}"), false, 1, Some(g), None);
                                ds.push(dslot);
                                beta_slots.push(dslot);
                            }
                            eq_shared_deltas[g] = Some(ds);
                        }
                    }
                }

                let inst_idx = instances.len();
                instances.push(IrtInstance {
                    eq_idx,
                    group_idx: g,
                    item_idx,
                    model: eq.model,
                    n_cats: k_cats,
                    alpha_slots,
                    beta_slots,
                    gamma_slot,
                    from_group_eq: eq.group_value.is_some(),
                    sepguessing: eq.sepguessing,
                });
                inst_lookup.insert((g, item_idx), inst_idx);
                item_group_insts.push(inst_idx);
            }

            // Tie unprefixed cross-group parameters for this item.
            if eq.group_value.is_none() && item_group_insts.len() > 1 {
                let first = &instances[item_group_insts[0]];
                let a0 = first.alpha_slots.clone();
                let b0 = first.beta_slots.clone();
                let g0 = first.gamma_slot;
                for &oid in &item_group_insts[1..] {
                    let other = &instances[oid];
                    // Emit Stata-style constraint lines matching `irt, estmetric`
                    let g_a = gv_label(first.group_idx);
                    let g_b = gv_label(other.group_idx);
                    for (k, (&s0, &s1)) in b0.iter().zip(other.beta_slots.iter()).enumerate() {
                        if s0 != s1 {
                            raw_ties.push((s0, s1));
                            if eq.model.is_binary() && k == 0 {
                                constraint_descs.push(format!("[{nm}]{g_a} - [{nm}]{g_b} = 0"));
                            }
                        }
                    }
                    for (k, (&s0, &s1)) in a0.iter().zip(other.alpha_slots.iter()).enumerate() {
                        raw_ties.push((s0, s1));
                        if eq.model.is_binary() && k == 0 {
                            constraint_descs.push(format!("[{nm}]{g_a}#c.Theta - [{nm}]{g_b}#c.Theta = 0"));
                        }
                    }
                    if let (Some(sg0), Some(sg1)) = (g0, other.gamma_slot) {
                        if !eq.gsepguessing {
                            raw_ties.push((sg0, sg1));
                        }
                    }
                }
            }

            // Apply user constraints from `eq.constraints` to all instances of this item in this eq.
            if !eq.constraints.is_empty() {
                // Collect fixed a, b, c constraints first for validation and b -> beta conversion
                let mut fixed_a_map: HashMap<usize, f64> = HashMap::new();
                let mut fixed_b_map: HashMap<usize, f64> = HashMap::new();
                let mut fixed_c: Option<f64> = None;
                for c in &eq.constraints {
                    match c {
                        IrtConstraint::Fixed { param, value } => {
                            let (kind, idx) = parse_cns_param(param)?;
                            match kind.as_str() {
                                "a" => { fixed_a_map.insert(idx, *value); }
                                "b" => { fixed_b_map.insert(idx, *value); }
                                "c" => { fixed_c = Some(*value); }
                                "alpha" | "beta" => {
                                    // Applied directly below
                                }
                                _ => return Err(format!("cannot fix parameter '{param}'")),
                            }
                        }
                        IrtConstraint::Symbolic { .. } => {}
                    }
                }
                for &iid in &item_group_insts {
                    let inst = &instances[iid];
                    // Validate fixed a indices
                    for &k in fixed_a_map.keys() {
                        if k < 1 || k > inst.alpha_slots.len() {
                            return Err(rc_err(
                                198,
                                format!("invalid constraint target 'a{k}' for item {nm}"),
                            ));
                        }
                    }
                    // Validate fixed b indices and requirements
                    if !fixed_b_map.is_empty() {
                        match inst.model {
                            IrtModelKind::OnePl | IrtModelKind::TwoPl | IrtModelKind::ThreePl => {
                                for &k in fixed_b_map.keys() {
                                    if k != 1 {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target 'b{k}' for item {nm}"),
                                        ));
                                    }
                                }
                                if !fixed_a_map.contains_key(&1) {
                                    return Err(rc_err(
                                        198,
                                        format!("constraint on b requires fixing a for item {nm}"),
                                    ));
                                }
                            }
                            IrtModelKind::Nrm => {
                                for &k in fixed_b_map.keys() {
                                    if k < 1 || k > inst.beta_slots.len() {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target 'b{k}' for item {nm}"),
                                        ));
                                    }
                                    if !fixed_a_map.contains_key(&k) {
                                        return Err(rc_err(
                                            198,
                                            format!("constraint on b{k} requires fixing a{k} for item {nm}"),
                                        ));
                                    }
                                }
                            }
                            IrtModelKind::Rsm => {
                                for &k in fixed_b_map.keys() {
                                    if k < 1 || k >= inst.n_cats {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target 'b{k}' for item {nm}"),
                                        ));
                                    }
                                }
                                if !fixed_a_map.contains_key(&1) {
                                    return Err(rc_err(
                                        198,
                                        format!("constraint on b requires fixing a for item {nm}"),
                                    ));
                                }
                                for k in 1..inst.n_cats {
                                    if !fixed_b_map.contains_key(&k) {
                                        return Err(rc_err(
                                            198,
                                            format!(
                                                "rsm constraint on b requires fixing all b1..b{} for item {nm}",
                                                inst.n_cats - 1
                                            ),
                                        ));
                                    }
                                }
                            }
                            IrtModelKind::Grm => {
                                for &k in fixed_b_map.keys() {
                                    if k < 1 || k > inst.beta_slots.len() {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target 'b{k}' for item {nm}"),
                                        ));
                                    }
                                }
                                if !fixed_a_map.contains_key(&1) {
                                    return Err(rc_err(
                                        198,
                                        format!("constraint on b requires fixing a for item {nm}"),
                                    ));
                                }
                            }
                            IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                                for &k in fixed_b_map.keys() {
                                    if k < 1 || k > inst.beta_slots.len() {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target 'b{k}' for item {nm}"),
                                        ));
                                    }
                                    for j in 1..k {
                                        if !fixed_b_map.contains_key(&j) {
                                            return Err(rc_err(
                                                198,
                                                format!(
                                                    "constraint on b{k} requires fixing b1..b{k} for item {nm}"
                                                ),
                                            ));
                                        }
                                    }
                                }
                                if !fixed_a_map.contains_key(&1) {
                                    return Err(rc_err(
                                        198,
                                        format!("constraint on b requires fixing a for item {nm}"),
                                    ));
                                }
                            }
                        }
                    }
                    // Validate fixed c
                    if let Some(cv) = fixed_c {
                        if inst.gamma_slot.is_none() {
                            return Err(rc_err(
                                198,
                                format!("constraint on c is only allowed in 3pl models (item {nm})"),
                            ));
                        }
                        if !cv.is_finite() || !(0.0..1.0).contains(&cv) {
                            return Err(rc_err(
                                198,
                                format!("guessing parameter constraint c@{cv} must be in [0, 1)"),
                            ));
                        }
                    }
                    // Apply fixed a
                    for (&k, &v) in &fixed_a_map {
                        fixed_values.insert(inst.alpha_slots[k - 1], v);
                    }
                    // Apply fixed b
                    match inst.model {
                        IrtModelKind::OnePl | IrtModelKind::TwoPl | IrtModelKind::ThreePl => {
                            if let Some(&bv) = fixed_b_map.get(&1) {
                                let av = fixed_a_map[&1];
                                fixed_values.insert(inst.beta_slots[0], -av * bv);
                            }
                        }
                        IrtModelKind::Grm => {
                            let av = fixed_a_map.get(&1).copied();
                            for (&k, &bv) in &fixed_b_map {
                                if let Some(av) = av {
                                    fixed_values.insert(inst.beta_slots[k - 1], av * bv);
                                }
                            }
                        }
                        IrtModelKind::Nrm => {
                            for (&k, &bv) in &fixed_b_map {
                                if let Some(&av) = fixed_a_map.get(&k) {
                                    fixed_values.insert(inst.beta_slots[k - 1], -av * bv);
                                }
                            }
                        }
                        IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                            if let Some(&av) = fixed_a_map.get(&1) {
                                let mut prev = 0.0;
                                for k in 1..inst.n_cats {
                                    if let Some(&bv) = fixed_b_map.get(&k) {
                                        let cur = prev - av * bv;
                                        fixed_values.insert(inst.beta_slots[k - 1], cur);
                                        prev = cur;
                                    } else {
                                        break;
                                    }
                                }
                            }
                        }
                        IrtModelKind::Rsm => {
                            if let Some(&av) = fixed_a_map.get(&1) {
                                if (1..inst.n_cats).all(|k| fixed_b_map.contains_key(&k)) {
                                    let m = (inst.n_cats - 1) as f64;
                                    let sum_b: f64 = (1..inst.n_cats).map(|k| fixed_b_map[&k]).sum();
                                    let bi = -av * (sum_b / m);
                                    fixed_values.insert(inst.beta_slots[0], bi);
                                    let mut prev_d = 0.0;
                                    for k in 1..inst.n_cats - 1 {
                                        let dk = prev_d - av * fixed_b_map[&k] - bi;
                                        fixed_values.insert(inst.beta_slots[k], dk);
                                        prev_d = dk;
                                    }
                                }
                            }
                        }
                    }
                    // Apply fixed c
                    if let (Some(cv), Some(sg)) = (fixed_c, inst.gamma_slot) {
                        let gval = if cv == 0.0 { -25.0 } else { logit(cv) };
                        fixed_values.insert(sg, gval);
                    }
                    // Apply fixed alpha/beta and symbolic constraints
                    for c in &eq.constraints {
                        match c {
                            IrtConstraint::Fixed { param, value } => {
                                let (kind, idx) = parse_cns_param(param)?;
                                if kind == "alpha" {
                                    if idx < 1 || idx > inst.alpha_slots.len() {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target '{param}' for item {nm}"),
                                        ));
                                    }
                                    fixed_values.insert(inst.alpha_slots[idx - 1], *value);
                                } else if kind == "beta" {
                                    let max_beta = if inst.model == IrtModelKind::Rsm {
                                        1
                                    } else {
                                        inst.beta_slots.len()
                                    };
                                    if idx < 1 || idx > max_beta {
                                        return Err(rc_err(
                                            198,
                                            format!("invalid constraint target '{param}' for item {nm}"),
                                        ));
                                    }
                                    fixed_values.insert(inst.beta_slots[idx - 1], *value);
                                }
                            }
                            IrtConstraint::Symbolic { param, symbol } => {
                                let (kind, idx) = parse_cns_param(param)?;
                                if kind == "b" {
                                    return Err(rc_err(
                                        198,
                                        format!(
                                            "symbolic constraint '{param}@{symbol}' is not allowed on difficulty b; use beta@{symbol} for intercepts or fix both a and b"
                                        ),
                                    ));
                                }
                                let target_slot = match kind.as_str() {
                                    "a" | "alpha" => inst.alpha_slots.get(idx - 1).copied(),
                                    "beta" => {
                                        if inst.model == IrtModelKind::Rsm && idx != 1 {
                                            None
                                        } else {
                                            inst.beta_slots.get(idx - 1).copied()
                                        }
                                    }
                                    "c" if idx == 1 => inst.gamma_slot,
                                    _ => None,
                                }
                                .ok_or_else(|| {
                                    rc_err(
                                        198,
                                        format!("invalid constraint target '{param}' for item {nm}"),
                                    )
                                })?;
                                if let Some(&anchor) = symbol_anchors.get(symbol) {
                                    raw_ties.push((anchor, target_slot));
                                    if is_multi_g && slots[anchor].group_idx != Some(inst.group_idx) {
                                        let g_a = gv_label(slots[anchor].group_idx.unwrap_or(0));
                                        let g_b = gv_label(inst.group_idx);
                                        if kind == "beta" {
                                            constraint_descs.push(format!("[{nm}]{g_a} - [{nm}]{g_b} = 0"));
                                        }
                                    }
                                } else {
                                    symbol_anchors.insert(symbol.clone(), target_slot);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Add latent mean & ln_var slots for each group.
    let mut group_mean_slots = Vec::with_capacity(n_groups);
    let mut group_lnvar_slots = Vec::with_capacity(n_groups);
    for g in 0..n_groups {
        let m_name = if opts.groupvar.is_some() {
            format!("mean(Theta)#{}", gv_label(g))
        } else {
            "mean(Theta)".to_string()
        };
        let v_name = if opts.groupvar.is_some() {
            format!("var(Theta)#{}", gv_label(g))
        } else {
            "var(Theta)".to_string()
        };
        let sm = push_slot(&mut slots, "/".to_string(), m_name.clone(), false, 1, Some(g), None);
        let sv = push_slot(&mut slots, "/".to_string(), v_name.clone(), true, 1, Some(g), None);
        group_mean_slots.push(sm);
        group_lnvar_slots.push(sv);
        if g == 0 {
            fixed_values.insert(sm, 0.0);
            fixed_values.insert(sv, 0.0); // ln(1) = 0
            if opts.groupvar.is_some() {
                constraint_descs.push(format!("[/]{m_name} = 0"));
                constraint_descs.push(format!("[/]{v_name} = 1"));
            }
        }
    }

    // Deduplicate constraint description lines while keeping order.
    let mut dedup_cns = Vec::new();
    for line in constraint_descs {
        if !dedup_cns.contains(&line) {
            dedup_cns.push(line);
        }
    }
    let constraint_lines = dedup_cns;

    // 3. Resolve ties & fixed constraints via Union-Find.
    let p_total = slots.len();
    let mut uf = UnionFind::new(p_total);
    for &(a, b) in &raw_ties {
        uf.union(a, b);
    }
    let mut root_fixed: HashMap<usize, f64> = HashMap::new();
    for (&sl, &val) in &fixed_values {
        let r = uf.find(sl);
        if let Some(&prev) = root_fixed.get(&r) {
            if (prev - val).abs() > 1e-8 {
                return Err(format!("conflicting constraints ({prev} vs {val})"));
            }
        } else {
            root_fixed.insert(r, val);
        }
    }
    let mut root_free: HashMap<usize, usize> = HashMap::new();
    let mut n_free = 0usize;
    for s in 0..p_total {
        let r = uf.find(s);
        if let Some(&val) = root_fixed.get(&r) {
            slots[s].state = SlotState::Fixed(val);
        } else {
            let d = *root_free.entry(r).or_insert_with(|| {
                let id = n_free;
                n_free += 1;
                id
            });
            slots[s].state = SlotState::Free(d);
        }
    }

    // Build constraint matrix `e(Cns)` (each row: coeffs on 0..P-1, rhs at P).
    let mut cns_rows: Vec<Vec<f64>> = Vec::new();
    for s in 0..p_total {
        let r = uf.find(s);
        if let Some(&val) = root_fixed.get(&r) {
            let mut row = vec![0.0; p_total + 1];
            row[s] = 1.0;
            row[p_total] = if slots[s].is_ln_var { val.exp() } else { val };
            cns_rows.push(row);
        } else if r != s {
            let mut row = vec![0.0; p_total + 1];
            row[s] = 1.0;
            row[r] = -1.0;
            row[p_total] = 0.0;
            cns_rows.push(row);
        }
    }

    // Build unique response patterns & quadrature nodes.
    let (mut patterns, obs_to_pat) =
        build_unique_patterns(&opts.obs_group, &obs_resp, &opts.weights, &inst_lookup);
    let (gh_x, gh_w) = gauss_hermite_standard_normal(opts.intpoints);
    let tot_w: f64 = opts.weights.iter().sum::<f64>().max(1.0);

    // 4. Starting values.
    let mut psi = vec![0.0; p_total];
    for (s, sl) in slots.iter().enumerate() {
        if let SlotState::Fixed(v) = sl.state {
            psi[s] = v;
        }
    }
    let mut fe_ilog: Vec<(f64, bool)> = Vec::new();

    match opts.startvalues {
        IrtStartValues::Zero => {}
        IrtStartValues::ConstantOnly | IrtStartValues::FixedOnly { .. } | IrtStartValues::IvLoadings { .. } => {
            // Compute empirical proportions per instance
            for inst in &instances {
                let mut counts = vec![0.0; inst.n_cats];
                let mut total_w = 0.0;
                for r in 0..n_rows {
                    if opts.obs_group[r] == inst.group_idx {
                        if let Some(y) = obs_resp[r][inst.item_idx] {
                            counts[y] += opts.weights[r];
                            total_w += opts.weights[r];
                        }
                    }
                }
                let denom = total_w.max(1.0);
                let props: Vec<f64> = counts.iter().map(|&c| ((c + 0.5) / (denom + 0.5 * inst.n_cats as f64)).clamp(1e-5, 1.0 - 1e-5)).collect();
                match inst.model {
                    IrtModelKind::OnePl | IrtModelKind::TwoPl => {
                        let b0 = logit(props[1]);
                        if matches!(slots[inst.beta_slots[0]].state, SlotState::Free(_)) {
                            psi[inst.beta_slots[0]] = b0;
                        }
                    }
                    IrtModelKind::ThreePl => {
                        let c0 = 0.10;
                        if let Some(sg) = inst.gamma_slot {
                            if matches!(slots[sg].state, SlotState::Free(_)) {
                                psi[sg] = logit(c0);
                            }
                        }
                        let c_use = inst.gamma_slot.map(|sg| sigmoid(psi[sg])).unwrap_or(c0);
                        let p_adj = ((props[1] - c_use) / (1.0 - c_use)).clamp(0.02, 0.98);
                        if matches!(slots[inst.beta_slots[0]].state, SlotState::Free(_)) {
                            psi[inst.beta_slots[0]] = logit(p_adj);
                        }
                    }
                    IrtModelKind::Grm => {
                        let mut cum = 1.0;
                        let mut prev_k = -1e9;
                        for k in 1..inst.n_cats {
                            cum = (cum - props[k - 1]).clamp(1e-5, 1.0 - 1e-5);
                            let kappa = (-logit(cum)).max(prev_k + 0.25);
                            if matches!(slots[inst.beta_slots[k - 1]].state, SlotState::Free(_)) {
                                psi[inst.beta_slots[k - 1]] = kappa;
                            }
                            prev_k = psi[inst.beta_slots[k - 1]];
                        }
                    }
                    IrtModelKind::Nrm | IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                        let p0 = props[0].max(1e-6);
                        for k in 1..inst.n_cats {
                            if matches!(slots[inst.beta_slots[k - 1]].state, SlotState::Free(_)) {
                                psi[inst.beta_slots[k - 1]] = (props[k] / p0).ln();
                            }
                        }
                    }
                    IrtModelKind::Rsm => {
                        // Mean adjacent log-ratio for item intercept
                        let mut sum_r = 0.0;
                        for k in 1..inst.n_cats {
                            sum_r += (props[k] / props[k - 1]).ln();
                        }
                        if matches!(slots[inst.beta_slots[0]].state, SlotState::Free(_)) {
                            psi[inst.beta_slots[0]] = sum_r / ((inst.n_cats - 1) as f64);
                        }
                    }
                }
            }

            // Re-sync tied free parameters by averaging
            let mut free_sum = vec![0.0; n_free];
            let mut free_cnt = vec![0usize; n_free];
            for (s, sl) in slots.iter().enumerate() {
                if let SlotState::Free(d) = sl.state {
                    free_sum[d] += psi[s];
                    free_cnt[d] += 1;
                }
            }
            let mut phi_init = vec![0.0; n_free];
            for d in 0..n_free {
                if free_cnt[d] > 0 {
                    phi_init[d] = free_sum[d] / (free_cnt[d] as f64);
                }
            }
            fill_psi_from_free(&slots, &phi_init, &mut psi);

            // For FixedOnly / IvLoadings, fit the intercept-only model (all alpha & mean/lnvar fixed at 0)
            let sv_iter_limit = match opts.startvalues {
                IrtStartValues::FixedOnly { iterate } | IrtStartValues::IvLoadings { iterate } => Some(iterate.unwrap_or(50)),
                _ => None,
            };
            if let Some(max_fe_it) = sv_iter_limit {
                // Temporarily freeze all alpha slots (at 0) and group mean/lnvar slots
                let mut fe_slots = slots.clone();
                for inst in &instances {
                    for &sa in &inst.alpha_slots {
                        if matches!(fe_slots[sa].state, SlotState::Free(_)) {
                            fe_slots[sa].state = SlotState::Fixed(0.0);
                            psi[sa] = 0.0;
                        }
                    }
                    if let Some(sg) = inst.gamma_slot {
                        if matches!(fe_slots[sg].state, SlotState::Free(_)) {
                            fe_slots[sg].state = SlotState::Fixed(psi[sg]);
                        }
                    }
                }
                for &sm in &group_mean_slots {
                    fe_slots[sm].state = SlotState::Fixed(0.0);
                    psi[sm] = 0.0;
                }
                for &sv in &group_lnvar_slots {
                    fe_slots[sv].state = SlotState::Fixed(0.0);
                    psi[sv] = 0.0;
                }
                // Compact free indices for FE fit
                let mut remap = vec![None; n_free];
                let mut n_fe = 0usize;
                for sl in &mut fe_slots {
                    if let SlotState::Free(d) = sl.state {
                        let nd = *remap[d].get_or_insert_with(|| {
                            let id = n_fe;
                            n_fe += 1;
                            id
                        });
                        sl.state = SlotState::Free(nd);
                    }
                }
                // Single-node GHQ at theta=0 is exact for fixed-effects model
                let gh0_x = [0.0];
                let gh0_w = [1.0];
                let mut fe_phi = extract_free_from_psi(&fe_slots, &psi, n_fe);
                if opts.log && !opts.quiet {
                    println!("Fitting fixed-effects model:");
                }
                let (mut cur_ll, mut cur_g, mut cur_h) = eval_objective(
                    &patterns, &instances, &fe_slots, n_fe, &psi,
                    &group_mean_slots, &group_lnvar_slots, &gh0_x, &gh0_w, true, true,
                );
                fe_ilog.push((cur_ll, false));
                if opts.log && !opts.quiet {
                    println!("Iteration 0:   Log likelihood = {:>10.4}", cur_ll);
                }
                for it in 1..=max_fe_it {
                    let gnorm = cur_g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                    if gnorm / tot_w < 1e-8 {
                        break;
                    }
                    let mut neg_h = vec![vec![0.0; n_fe]; n_fe];
                    for i in 0..n_fe {
                        for j in 0..n_fe {
                            neg_h[i][j] = -cur_h[i][j];
                        }
                    }
                    let mut damp = 0.0_f64;
                    let mut not_concave = false;
                    let step = loop {
                        let mut m = neg_h.clone();
                        if damp > 0.0 {
                            for (i, row) in m.iter_mut().enumerate() {
                                row[i] += damp * row[i].abs().max(1.0);
                            }
                        }
                        if let Ok(s) = solve_linear_system(&m, &cur_g) {
                            let dir_d: f64 = s.iter().zip(cur_g.iter()).map(|(a, b)| a * b).sum();
                            if dir_d > 0.0 && s.iter().all(|v| v.is_finite()) {
                                break s;
                            }
                        }
                        not_concave = true;
                        damp = if damp == 0.0 { 1e-3 } else { (damp * 10.0).min(1e8) };
                        if damp >= 1e8 {
                            break cur_g.iter().map(|&v| v * 0.05).collect();
                        }
                    };
                    let mut alpha_ls = 1.0;
                    let mut accepted = false;
                    let mut trial_psi = psi.clone();
                    let mut best_ll = cur_ll;
                    let mut best_phi = fe_phi.clone();
                    let mut best_psi = psi.clone();
                    for _ in 0..20 {
                        let mut tp: Vec<f64> = fe_phi.iter().zip(step.iter()).map(|(p, s)| p + alpha_ls * s).collect();
                        clamp_free_bounds(&fe_slots, &instances, &mut tp);
                        fill_psi_from_free(&fe_slots, &tp, &mut trial_psi);
                        if !check_grm_ordered(&instances, &trial_psi) {
                            alpha_ls *= 0.5;
                            continue;
                        }
                        let (tll, _, _) = eval_objective(
                            &patterns, &instances, &fe_slots, n_fe, &trial_psi,
                            &group_mean_slots, &group_lnvar_slots, &gh0_x, &gh0_w, false, false,
                        );
                        if tll.is_finite() && tll >= cur_ll - 1e-11 * (1.0 + cur_ll.abs()) {
                            best_ll = tll;
                            best_phi = tp;
                            best_psi = trial_psi.clone();
                            accepted = true;
                            break;
                        }
                        alpha_ls *= 0.5;
                    }
                    if !accepted {
                        break;
                    }
                    let dll = (best_ll - cur_ll).abs();
                    fe_phi = best_phi;
                    psi = best_psi;
                    let (nll, ng, nh) = eval_objective(
                        &patterns, &instances, &fe_slots, n_fe, &psi,
                        &group_mean_slots, &group_lnvar_slots, &gh0_x, &gh0_w, true, true,
                    );
                    cur_ll = nll;
                    cur_g = ng;
                    cur_h = nh;
                    fe_ilog.push((cur_ll, not_concave));
                    if opts.log && !opts.quiet {
                        let nc = if not_concave { "  (not concave)" } else { "" };
                        println!("Iteration {it}:   Log likelihood = {:>10.4}{nc}", cur_ll);
                    }
                    if dll < 1e-6 * (1.0 + cur_ll.abs()) {
                        break;
                    }
                }
            }

            // Initialize slopes (`alpha_slots`) via standardized total-score covariance (ivloadings).
            if matches!(opts.startvalues, IrtStartValues::IvLoadings { .. }) {
                let has_nrm = instances.iter().any(|inst| inst.model == IrtModelKind::Nrm);
                let z_scores: Vec<f64> = if !has_nrm {
                    let mut scores = vec![0.0; n_rows];
                    for r in 0..n_rows {
                        let mut s = 0.0;
                        let mut c = 0.0;
                        for i in 0..n_items {
                            if let Some(y) = obs_resp[r][i] {
                                let max_y = (items[i].categories.len() - 1).max(1) as f64;
                                s += (y as f64) / max_y;
                                c += 1.0;
                            }
                        }
                        scores[r] = if c > 0.0 { s / c } else { 0.0 };
                    }
                    let mean_s: f64 = scores.iter().zip(opts.weights.iter()).map(|(s, w)| s * w).sum::<f64>() / tot_w;
                    let sd_s: f64 = (scores.iter().zip(opts.weights.iter()).map(|(s, w)| w * (s - mean_s).powi(2)).sum::<f64>() / tot_w).sqrt().max(1e-6);
                    scores.iter().map(|&s| (s - mean_s) / sd_s).collect()
                } else {
                    // Indicator-PCA initialization for NRM and hybrid NRM models:
                    // unordered nominal categories cancel when summed as raw integers.
                    let mut x_cols: Vec<Vec<f64>> = Vec::new();
                    for (i, item) in items.iter().enumerate() {
                        let is_item_nrm = instances.iter().any(|inst| inst.item_idx == i && inst.model == IrtModelKind::Nrm);
                        if is_item_nrm {
                            let k_cats = item.categories.len();
                            for k in 1..k_cats {
                                let mut col = vec![0.0; n_rows];
                                let mut sw = 0.0;
                                let mut sum_x = 0.0;
                                for r in 0..n_rows {
                                    if let Some(y) = obs_resp[r][i] {
                                        let w = opts.weights[r];
                                        let xv = if y == k { 1.0 } else { 0.0 };
                                        sw += w;
                                        sum_x += w * xv;
                                        col[r] = xv;
                                    }
                                }
                                if sw <= 0.0 {
                                    continue;
                                }
                                let mu = sum_x / sw;
                                let mut var = 0.0;
                                for r in 0..n_rows {
                                    if obs_resp[r][i].is_some() {
                                        let d = col[r] - mu;
                                        var += opts.weights[r] * d * d;
                                    }
                                }
                                let sd = (var / sw).sqrt();
                                if sd < 1e-8 {
                                    continue;
                                }
                                for r in 0..n_rows {
                                    if obs_resp[r][i].is_some() {
                                        col[r] = (col[r] - mu) / sd;
                                    } else {
                                        col[r] = 0.0;
                                    }
                                }
                                x_cols.push(col);
                            }
                        } else {
                            let mut col = vec![0.0; n_rows];
                            let mut sw = 0.0;
                            let mut sum_x = 0.0;
                            for r in 0..n_rows {
                                if let Some(y) = obs_resp[r][i] {
                                    let w = opts.weights[r];
                                    let xv = y as f64;
                                    sw += w;
                                    sum_x += w * xv;
                                    col[r] = xv;
                                }
                            }
                            if sw <= 0.0 {
                                continue;
                            }
                            let mu = sum_x / sw;
                            let mut var = 0.0;
                            for r in 0..n_rows {
                                if obs_resp[r][i].is_some() {
                                    let d = col[r] - mu;
                                    var += opts.weights[r] * d * d;
                                }
                            }
                            let sd = (var / sw).sqrt();
                            if sd < 1e-8 {
                                continue;
                            }
                            for r in 0..n_rows {
                                if obs_resp[r][i].is_some() {
                                    col[r] = (col[r] - mu) / sd;
                                } else {
                                    col[r] = 0.0;
                                }
                            }
                            x_cols.push(col);
                        }
                    }
                    let m = x_cols.len();
                    let mut z = vec![0.0; n_rows];
                    if m > 0 {
                        let mut c_mat = vec![vec![0.0; m]; m];
                        for a in 0..m {
                            for b in a..m {
                                let mut s = 0.0;
                                for r in 0..n_rows {
                                    s += opts.weights[r] * x_cols[a][r] * x_cols[b][r];
                                }
                                let v = s / tot_w;
                                c_mat[a][b] = v;
                                c_mat[b][a] = v;
                            }
                        }
                        let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(&c_mat);
                        let mut best_k = 0usize;
                        for k in 1..evals.len() {
                            if evals[k] > evals[best_k] {
                                best_k = k;
                            }
                        }
                        let mut scores = vec![0.0; n_rows];
                        for r in 0..n_rows {
                            let mut acc = 0.0;
                            for a in 0..m {
                                acc += x_cols[a][r] * evecs[a][best_k];
                            }
                            scores[r] = acc;
                        }
                        let mean_s: f64 = scores.iter().zip(opts.weights.iter()).map(|(s, w)| s * w).sum::<f64>() / tot_w;
                        let sd_s: f64 = (scores.iter().zip(opts.weights.iter()).map(|(s, w)| w * (s - mean_s).powi(2)).sum::<f64>() / tot_w).sqrt().max(1e-6);
                        for r in 0..n_rows {
                            z[r] = (scores[r] - mean_s) / sd_s;
                        }
                        let has_non_nrm = instances.iter().any(|inst| inst.model != IrtModelKind::Nrm);
                        let orient = if has_non_nrm {
                            let mut cov_sum = 0.0;
                            for inst in &instances {
                                if inst.model != IrtModelKind::Nrm {
                                    let mut sw = 0.0;
                                    let mut sy = 0.0;
                                    let mut syz = 0.0;
                                    for r in 0..n_rows {
                                        if opts.obs_group[r] == inst.group_idx {
                                            if let Some(y) = obs_resp[r][inst.item_idx] {
                                                let w = opts.weights[r];
                                                let yf = y as f64;
                                                sw += w;
                                                sy += w * yf;
                                                syz += w * yf * z[r];
                                            }
                                        }
                                    }
                                    if sw > 0.0 {
                                        cov_sum += syz / sw;
                                        let _ = sy;
                                    }
                                }
                            }
                            cov_sum
                        } else {
                            let mut o_sum = 0.0;
                            for inst in &instances {
                                let mut m_z = vec![0.0; inst.n_cats];
                                let mut w_c = vec![0.0; inst.n_cats];
                                for r in 0..n_rows {
                                    if opts.obs_group[r] == inst.group_idx {
                                        if let Some(y) = obs_resp[r][inst.item_idx] {
                                            m_z[y] += opts.weights[r] * z[r];
                                            w_c[y] += opts.weights[r];
                                        }
                                    }
                                }
                                let mean0 = if w_c[0] > 0.0 { m_z[0] / w_c[0] } else { 0.0 };
                                for k in 1..inst.n_cats {
                                    let meank = if w_c[k] > 0.0 { m_z[k] / w_c[k] } else { 0.0 };
                                    o_sum += (k as f64) * (meank - mean0);
                                }
                            }
                            o_sum
                        };
                        if orient < 0.0 {
                            for v in &mut z {
                                *v = -*v;
                            }
                        }
                    }
                    z
                };

                let mut free_a_sum = vec![0.0; n_free];
                let mut free_a_cnt = vec![0usize; n_free];
                for inst in &instances {
                    if inst.model == IrtModelKind::Nrm {
                        // Estimate per-category log-odds slope vs base category 0 using weighted correlation with z_scores
                        let mut m_z = vec![0.0; inst.n_cats];
                        let mut w_c = vec![0.0; inst.n_cats];
                        for r in 0..n_rows {
                            if opts.obs_group[r] == inst.group_idx {
                                if let Some(y) = obs_resp[r][inst.item_idx] {
                                    m_z[y] += opts.weights[r] * z_scores[r];
                                    w_c[y] += opts.weights[r];
                                }
                            }
                        }
                        let mean0 = if w_c[0] > 0.0 { m_z[0] / w_c[0] } else { 0.0 };
                        for k in 1..inst.n_cats {
                            let meank = if w_c[k] > 0.0 { m_z[k] / w_c[k] } else { 0.0 };
                            let sa = inst.alpha_slots[k - 1];
                            if let SlotState::Free(d) = slots[sa].state {
                                free_a_sum[d] += (meank - mean0).clamp(-1.2, 1.2);
                                free_a_cnt[d] += 1;
                            }
                        }
                    } else {
                        // Compute correlation between item score and standardized rest score
                        let mut sw = 0.0;
                        let mut sy = 0.0;
                        let mut sz = 0.0;
                        let mut syz = 0.0;
                        let mut syy = 0.0;
                        let mut szz = 0.0;
                        for r in 0..n_rows {
                            if opts.obs_group[r] == inst.group_idx {
                                if let Some(y) = obs_resp[r][inst.item_idx] {
                                    let w = opts.weights[r];
                                    let yf = y as f64;
                                    let zf = z_scores[r];
                                    sw += w;
                                    sy += w * yf;
                                    sz += w * zf;
                                    syz += w * yf * zf;
                                    syy += w * yf * yf;
                                    szz += w * zf * zf;
                                }
                            }
                        }
                        let cov = if sw > 0.0 { syz / sw - (sy / sw) * (sz / sw) } else { 0.0 };
                        let vy = if sw > 0.0 { (syy / sw - (sy / sw).powi(2)).max(1e-6) } else { 1.0 };
                        let vz = if sw > 0.0 { (szz / sw - (sz / sw).powi(2)).max(1e-6) } else { 1.0 };
                        let corr = (cov / (vy * vz).sqrt()).clamp(0.15, 0.90);
                        let raw_a = corr / (1.0 - corr * corr).sqrt();
                        let a_est = if matches!(inst.model, IrtModelKind::Pcm | IrtModelKind::Gpcm | IrtModelKind::Rsm) && inst.n_cats > 2 {
                            (raw_a / ((inst.n_cats - 1) as f64).sqrt()).clamp(0.3, 1.0)
                        } else {
                            raw_a.clamp(0.4, 2.0)
                        };
                        let sa = inst.alpha_slots[0];
                        if let SlotState::Free(d) = slots[sa].state {
                            free_a_sum[d] += a_est;
                            free_a_cnt[d] += 1;
                        }
                    }
                }
                for (s, sl) in slots.iter().enumerate() {
                    if let SlotState::Free(d) = sl.state {
                        if free_a_cnt[d] > 0 {
                            psi[s] = free_a_sum[d] / (free_a_cnt[d] as f64);
                        }
                    }
                }
            }
        }
    }

    // Apply `from()` overrides if provided.
    if let Some(ref fvec) = opts.from_vec {
        for (s, &v) in fvec.iter().enumerate().take(p_total) {
            if matches!(slots[s].state, SlotState::Free(_)) && v.is_finite() {
                psi[s] = if slots[s].is_ln_var { v.max(1e-6).ln() } else { v };
            }
        }
    }
    for (s, sl) in slots.iter().enumerate() {
        if matches!(sl.state, SlotState::Free(_)) {
            if let Some(&v) = opts.from_overrides.get(&(sl.eq.clone(), sl.name.clone())) {
                psi[s] = if sl.is_ln_var { v.max(1e-6).ln() } else { v };
            }
        }
    }
    // Sync tied slots after from()
    let mut phi = extract_free_from_psi(&slots, &psi, n_free);
    clamp_free_bounds(&slots, &instances, &mut phi);
    fill_psi_from_free(&slots, &phi, &mut psi);

    // 5. Full model optimization (skip if `noestimate`).
    let mut full_ilog: Vec<(f64, bool)> = Vec::new();
    let mut converged = true;
    let mut ic = 0usize;
    let mut cur_ll;
    let mut cur_grad = vec![0.0; n_free];
    let mut cur_hess = vec![vec![0.0; n_free]; n_free];

    if opts.groupvar.is_some() && opts.log && !opts.quiet && !opts.noestimate {
        for lbl in &opts.group_labels {
            println!("Group: {lbl}");
        }
    }

    if !opts.noestimate {
        if opts.log && !opts.quiet {
            println!("Fitting full model:");
        }
        adapt_patterns(&mut patterns, &instances, &psi, &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.intmethod);
        let (ll0, g0, h0) = eval_with_mode(
            &patterns, &instances, &slots, n_free, &psi,
            &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.dnumerical, true, true,
        );
        cur_ll = ll0;
        cur_grad = g0;
        cur_hess = h0;
        full_ilog.push((cur_ll, false));
        if opts.log && !opts.quiet {
            println!("Iteration 0:   Log likelihood = {:>10.4}", cur_ll);
        }

        let mut is_gamma_free = vec![false; n_free];
        for inst in &instances {
            if let Some(sg) = inst.gamma_slot {
                if let SlotState::Free(d) = slots[sg].state {
                    is_gamma_free[d] = true;
                }
            }
        }

        converged = false;
        let max_it = opts.maxiter.max(1);
        for it in 1..=max_it {
            ic = it;
            let mut neg_h = vec![vec![0.0; n_free]; n_free];
            for i in 0..n_free {
                for j in 0..n_free {
                    neg_h[i][j] = -cur_hess[i][j];
                }
            }
            // Diagonal scaling for better conditioning (especially 3PL sepguessing & large NRM)
            let scale: Vec<f64> = (0..n_free)
                .map(|i| neg_h[i][i].abs().sqrt().max(1e-2))
                .collect();
            let mut sh = vec![vec![0.0; n_free]; n_free];
            let mut sg = vec![0.0; n_free];
            for i in 0..n_free {
                sg[i] = cur_grad[i] / scale[i];
                for j in 0..n_free {
                    sh[i][j] = neg_h[i][j] / (scale[i] * scale[j]);
                }
            }

            let mut damp = 0.0_f64;
            let mut not_concave = false;
            let mut step = loop {
                let mut m = sh.clone();
                if damp > 0.0 {
                    for (i, row) in m.iter_mut().enumerate() {
                        row[i] += damp;
                    }
                }
                if let Ok(ss) = solve_linear_system(&m, &sg) {
                    let dir_d: f64 = ss.iter().zip(sg.iter()).map(|(a, b)| a * b).sum();
                    if dir_d > 0.0 && ss.iter().all(|v| v.is_finite()) {
                        let raw: Vec<f64> = ss.iter().zip(scale.iter()).map(|(v, sc)| v / sc).collect();
                        let max_raw = raw.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                        let cap_lim = if not_concave { 1.0 } else { 2.0 };
                        let cap = if max_raw > cap_lim { cap_lim / max_raw } else { 1.0 };
                        break raw.into_iter().map(|v| v * cap).collect::<Vec<f64>>();
                    }
                }
                not_concave = true;
                damp = if damp == 0.0 { 1e-4 } else { (damp * 10.0).min(1e8) };
                if damp >= 1e8 {
                    let raw: Vec<f64> = sg.iter().zip(scale.iter()).map(|(v, sc)| v / sc).collect();
                    let gnorm = raw.iter().map(|v| v * v).sum::<f64>().sqrt().max(1.0);
                    break raw.into_iter().map(|v| v / gnorm).collect::<Vec<f64>>();
                }
            };
            // Cap individual 3PL logit-guessing steps so a single non-concave step never kills c -> 0.
            let mut gamma_scale = 1.0_f64;
            for (d, &s) in step.iter().enumerate() {
                if is_gamma_free[d] && s.abs() > 1.5 {
                    gamma_scale = gamma_scale.min(1.5 / s.abs());
                }
            }
            if gamma_scale < 1.0 {
                for s in &mut step {
                    *s *= gamma_scale;
                }
            }

            let newton_dec: f64 = step.iter().zip(cur_grad.iter()).map(|(s, g)| s * g).sum();
            let g_inf = cur_grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

            let mut alpha_ls = 1.0_f64;
            let mut accepted = false;
            let mut trial_psi = psi.clone();
            let mut best_phi = phi.clone();
            let mut best_psi = psi.clone();
            let mut best_patterns = patterns.clone();
            let mut best_ll = cur_ll;

            // Backtracking line search with MVAGHQ re-adaptation for true monotonicity
            for _ in 0..25 {
                let mut tp: Vec<f64> = phi.iter().zip(step.iter()).map(|(p, s)| p + alpha_ls * s).collect();
                clamp_free_bounds(&slots, &instances, &mut tp);
                fill_psi_from_free(&slots, &tp, &mut trial_psi);
                if !check_grm_ordered(&instances, &trial_psi) {
                    alpha_ls *= 0.5;
                    continue;
                }
                let mut trial_patterns = patterns.clone();
                adapt_patterns(&mut trial_patterns, &instances, &trial_psi, &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.intmethod);
                let (tll, _, _) = eval_objective(
                    &trial_patterns, &instances, &slots, n_free, &trial_psi,
                    &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, false, false,
                );
                if tll.is_finite() && tll >= cur_ll - 1e-10 * (1.0 + cur_ll.abs()) {
                    best_ll = tll;
                    best_phi = tp;
                    best_psi = trial_psi.clone();
                    best_patterns = trial_patterns;
                    accepted = true;
                    break;
                }
                alpha_ls *= 0.5;
            }

            if !accepted {
                // Near stationarity, MVAGHQ re-adaptation noise can reject tiny steps.
                // Try a frozen-node backtracking pass and accept if re-adapted LL holds.
                let mut f_alpha = 1.0_f64;
                for _ in 0..10 {
                    let mut tp: Vec<f64> = phi.iter().zip(step.iter()).map(|(p, s)| p + f_alpha * s).collect();
                    clamp_free_bounds(&slots, &instances, &mut tp);
                    fill_psi_from_free(&slots, &tp, &mut trial_psi);
                    if !check_grm_ordered(&instances, &trial_psi) {
                        f_alpha *= 0.5;
                        continue;
                    }
                    let (fll, _, _) = eval_objective(
                        &patterns, &instances, &slots, n_free, &trial_psi,
                        &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, false, false,
                    );
                    if fll.is_finite() && fll > cur_ll {
                        let mut trial_patterns = patterns.clone();
                        adapt_patterns(&mut trial_patterns, &instances, &trial_psi, &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.intmethod);
                        let (tll_re, _, _) = eval_objective(
                            &trial_patterns, &instances, &slots, n_free, &trial_psi,
                            &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, false, false,
                        );
                        if tll_re.is_finite() && tll_re >= cur_ll - 1e-7 * (1.0 + cur_ll.abs()) {
                            best_ll = tll_re;
                            best_phi = tp;
                            best_psi = trial_psi.clone();
                            best_patterns = trial_patterns;
                            accepted = true;
                            break;
                        }
                    }
                    f_alpha *= 0.5;
                }
            }

            if !accepted {
                // If already very close to stationary point (scale-invariant), treat as converged.
                if (g_inf / tot_w) < 1e-6 || (newton_dec.abs() / tot_w) < 1e-7 || g_inf < 1e-3 || newton_dec.abs() < 1e-4 {
                    converged = true;
                }
                break;
            }

            let step_rel = best_phi
                .iter()
                .zip(phi.iter())
                .map(|(a, b)| (a - b).abs() / (1.0 + b.abs()))
                .fold(0.0_f64, f64::max);
            let dll_rel = (best_ll - cur_ll).abs() / (1.0 + cur_ll.abs());
            phi = best_phi;
            psi = best_psi;
            patterns = best_patterns;

            let (nll, ng, nh) = eval_with_mode(
                &patterns, &instances, &slots, n_free, &psi,
                &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.dnumerical, true, true,
            );
            cur_ll = nll;
            cur_grad = ng;
            cur_hess = nh;
            full_ilog.push((cur_ll, not_concave));
            if opts.log && !opts.quiet {
                let nc = if not_concave { "  (not concave)" } else { "" };
                println!("Iteration {it}:   Log likelihood = {:>10.4}{nc}", cur_ll);
            }

            let ng_inf = cur_grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            let ng_scaled = ng_inf / tot_w;
            let nr_scaled = newton_dec.abs() / tot_w;
            if (step_rel <= opts.tolerance && dll_rel <= opts.ltolerance)
                || (dll_rel <= 1e-10 && ng_scaled <= 1e-7)
                || (!not_concave
                    && (nr_scaled <= opts.nrtolerance * 1e-3 || newton_dec.abs() <= opts.nrtolerance)
                    && ng_scaled <= 1e-6)
            {
                // One final MVAGHQ re-adaptation polish to ensure stationary fixed point
                adapt_patterns(&mut patterns, &instances, &psi, &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.intmethod);
                let (pll, pg, ph) = eval_with_mode(
                    &patterns, &instances, &slots, n_free, &psi,
                    &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.dnumerical, true, true,
                );
                cur_ll = pll;
                cur_grad = pg;
                cur_hess = ph;
                converged = true;
                break;
            }
        }
    } else {
        adapt_patterns(&mut patterns, &instances, &psi, &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.intmethod);
        let (ll0, g0, h0) = eval_with_mode(
            &patterns, &instances, &slots, n_free, &psi,
            &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, false, true, true,
        );
        cur_ll = ll0;
        cur_grad = g0;
        cur_hess = h0;
    }

    // Canonical orientation for unconstrained single-group pure NRM (theta -> -theta symmetry).
    if !opts.noestimate
        && n_groups == 1
        && opts.from_vec.is_none()
        && opts.from_overrides.is_empty()
        && instances.iter().all(|inst| {
            inst.model == IrtModelKind::Nrm
                && inst.alpha_slots.iter().all(|&sa| !matches!(slots[sa].state, SlotState::Fixed(_)))
        })
    {
        let orient: f64 = instances
            .iter()
            .map(|inst| (1..inst.n_cats).map(|k| (k as f64) * psi[inst.alpha_slots[k - 1]]).sum::<f64>())
            .sum();
        if orient < 0.0 {
            let mut flipped = vec![false; p_total];
            for inst in &instances {
                for &sa in &inst.alpha_slots {
                    if !flipped[sa] {
                        psi[sa] = -psi[sa];
                        flipped[sa] = true;
                    }
                }
            }
            adapt_patterns(&mut patterns, &instances, &psi, &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.intmethod);
            let (nll, ng, nh) = eval_with_mode(
                &patterns, &instances, &slots, n_free, &psi,
                &group_mean_slots, &group_lnvar_slots, &gh_x, &gh_w, opts.dnumerical, true, true,
            );
            cur_ll = nll;
            cur_grad = ng;
            cur_hess = nh;
        }
    }

    // 6. Compute free-parameter VCE and expand to P x P full slope-intercept metric.
    let mut neg_h = vec![vec![0.0; n_free]; n_free];
    for i in 0..n_free {
        for j in 0..n_free {
            neg_h[i][j] = -cur_hess[i][j];
        }
    }
    let (v_free_oim, rank) = if opts.noestimate {
        (vec![vec![0.0; n_free]; n_free], n_free)
    } else {
        invert_neg_hessian_safe(&neg_h)
    };

    let mut n_clust_out: Option<usize> = None;
    let mut svy_n_strata: Option<usize> = None;
    let mut svy_n_psu: Option<usize> = None;
    let mut svy_df_r: Option<usize> = None;
    let v_free = if opts.noestimate || opts.vce_mode == "oim" {
        v_free_oim.clone()
    } else {
        let scores = eval_obs_scores(
            &opts.obs_group,
            &obs_to_pat,
            &patterns,
            &instances,
            &slots,
            n_free,
            &psi,
            &group_mean_slots,
            &group_lnvar_slots,
            &gh_x,
            &gh_w,
        );
        let mut meat = vec![vec![0.0; n_free]; n_free];
        match opts.vce_mode.as_str() {
            "robust" => {
                if is_fw {
                    // Frequency weights represent w_r independent identical observations:
                    // meat = sum_r w_r g_r g_r^T with scale N_f / (N_f - 1).
                    for (r, gr) in scores.iter().enumerate() {
                        let w = opts.weights[r];
                        for i in 0..n_free {
                            let wi = w * gr[i];
                            for j in i..n_free {
                                let add = wi * gr[j];
                                meat[i][j] += add;
                                if i != j {
                                    meat[j][i] += add;
                                }
                            }
                        }
                    }
                    let scale = if n_obs > 1 { (n_obs as f64) / ((n_obs - 1) as f64) } else { 1.0 };
                    sandwich_matrix(&v_free_oim, &meat, scale)
                } else {
                    for (r, gr) in scores.iter().enumerate() {
                        let w = opts.weights[r];
                        for i in 0..n_free {
                            let si = w * gr[i];
                            for j in i..n_free {
                                let sj = w * gr[j];
                                let add = si * sj;
                                meat[i][j] += add;
                                if i != j {
                                    meat[j][i] += add;
                                }
                            }
                        }
                    }
                    let scale = if n_rows > 1 { (n_rows as f64) / ((n_rows - 1) as f64) } else { 1.0 };
                    sandwich_matrix(&v_free_oim, &meat, scale)
                }
            }
            "cluster" => {
                let cids = opts.cluster_ids.as_deref().unwrap_or(&[]);
                let mut sums: HashMap<i64, Vec<f64>> = HashMap::new();
                for (r, gr) in scores.iter().enumerate() {
                    let w = opts.weights[r];
                    let cid = cids.get(r).copied().unwrap_or(r as i64);
                    let entry = sums.entry(cid).or_insert_with(|| vec![0.0; n_free]);
                    for d in 0..n_free {
                        entry[d] += w * gr[d];
                    }
                }
                let g_cnt = sums.len();
                n_clust_out = Some(g_cnt);
                for cs in sums.values() {
                    for i in 0..n_free {
                        for j in i..n_free {
                            let add = cs[i] * cs[j];
                            meat[i][j] += add;
                            if i != j {
                                meat[j][i] += add;
                            }
                        }
                    }
                }
                let scale = if g_cnt > 1 { (g_cnt as f64) / ((g_cnt - 1) as f64) } else { 1.0 };
                sandwich_matrix(&v_free_oim, &meat, scale)
            }
            "svy" => {
                let strata_opt = opts.svy.as_ref().and_then(|s| s.strata.as_deref());
                let psu_opt = opts.svy.as_ref().and_then(|s| s.psu.as_deref());
                // Group scores by (stratum, psu), pre-seeding all design PSUs so zero-subpop PSUs stay in m_h.
                let mut by_strata: BTreeMap<i64, HashMap<i64, Vec<f64>>> = BTreeMap::new();
                if let Some(design_psus) = opts.svy.as_ref().and_then(|s| s.design_psus.as_deref()) {
                    for &(st, pu) in design_psus {
                        by_strata
                            .entry(st)
                            .or_default()
                            .entry(pu)
                            .or_insert_with(|| vec![0.0; n_free]);
                    }
                }
                for (r, gr) in scores.iter().enumerate() {
                    let w = opts.weights[r];
                    let st = strata_opt.and_then(|v| v.get(r).copied()).unwrap_or(1);
                    let pu = psu_opt.and_then(|v| v.get(r).copied()).unwrap_or(r as i64);
                    let psu_map = by_strata.entry(st).or_default();
                    let entry = psu_map.entry(pu).or_insert_with(|| vec![0.0; n_free]);
                    for d in 0..n_free {
                        entry[d] += w * gr[d];
                    }
                }
                let n_st = by_strata.len();
                let n_pu: usize = by_strata.values().map(|m| m.len()).sum();
                svy_n_strata = Some(n_st);
                svy_n_psu = Some(n_pu);
                svy_df_r = Some(n_pu.saturating_sub(n_st).max(1));
                for psu_map in by_strata.values() {
                    let mh = psu_map.len();
                    if mh <= 1 {
                        continue;
                    }
                    let mut mean = vec![0.0; n_free];
                    for ps in psu_map.values() {
                        for d in 0..n_free {
                            mean[d] += ps[d];
                        }
                    }
                    for v in &mut mean {
                        *v /= mh as f64;
                    }
                    let fac = (mh as f64) / ((mh - 1) as f64);
                    for ps in psu_map.values() {
                        for i in 0..n_free {
                            let di = ps[i] - mean[i];
                            for j in i..n_free {
                                let dj = ps[j] - mean[j];
                                let add = fac * di * dj;
                                meat[i][j] += add;
                                if i != j {
                                    meat[j][i] += add;
                                }
                            }
                        }
                    }
                }
                sandwich_matrix(&v_free_oim, &meat, 1.0)
            }
            _ => v_free_oim.clone(),
        }
    };

    // Expand V_free -> V_psi (P x P)
    let expand_v = |vf: &[Vec<f64>]| -> Vec<f64> {
        let mut vp = vec![0.0; p_total * p_total];
        for i in 0..p_total {
            if let SlotState::Free(di) = slots[i].state {
                for j in 0..p_total {
                    if let SlotState::Free(dj) = slots[j].state {
                        vp[i * p_total + j] = vf[di][dj];
                    }
                }
            }
        }
        vp
    };
    let v_psi = expand_v(&v_free);
    let v_psi_modelbased = expand_v(&v_free_oim);

    // Exposed e(b) and e(V): transform ln_var -> exp(ln_var)
    let mut eb = psi.clone();
    let mut var_jac = vec![1.0; p_total];
    for s in 0..p_total {
        if slots[s].is_ln_var {
            let v = psi[s].exp();
            eb[s] = v;
            var_jac[s] = v;
        }
    }
    let scale_v = |vp: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; p_total * p_total];
        for i in 0..p_total {
            for j in 0..p_total {
                out[i * p_total + j] = var_jac[i] * var_jac[j] * vp[i * p_total + j];
            }
        }
        out
    };
    let ev = scale_v(&v_psi);
    let ev_modelbased = scale_v(&v_psi_modelbased);

    // 7. Build IRT-metric parameters & Delta-method VCE.
    let (irt_names, irt_b, irt_v, irt_pclass, irt_rows) = build_irt_report(
        &instances,
        &items,
        &slots,
        &psi,
        &v_psi,
        &group_mean_slots,
        &group_lnvar_slots,
        opts.groupvar.is_some(),
        &opts.group_values,
        &opts.group_labels,
    );

    let title = if opts.is_hybrid || opts.equations.len() > 1 {
        "Hybrid IRT model".to_string()
    } else {
        opts.equations[0].model.title().to_string()
    };

    let mut sample_mask = vec![false; opts.total_rows];
    for &orig_r in &opts.obs_rows {
        if orig_r < opts.total_rows {
            sample_mask[orig_r] = true;
        }
    }

    let ilog: Vec<f64> = full_ilog.iter().map(|&(v, _)| v).collect();

    Ok(IrtFittedModel {
        cmdline: opts.cmdline.clone(),
        is_hybrid: opts.is_hybrid || opts.equations.len() > 1,
        title,
        eq_models,
        eq_items,
        eq_sepguess,
        eq_group,
        items,
        groupvar: opts.groupvar.clone(),
        group_values: opts.group_values.clone(),
        group_labels: opts.group_labels.clone(),
        instances,
        inst_lookup,
        group_mean_slots,
        group_lnvar_slots,
        slots,
        n_free,
        psi,
        v_psi,
        v_psi_modelbased,
        eb,
        ev,
        ev_modelbased,
        gradient_free: cur_grad,
        cns_rows,
        constraint_lines,
        irt_names,
        irt_b,
        irt_v,
        irt_pclass,
        irt_rows,
        ll: cur_ll,
        n_obs,
        n_groups,
        n_group_obs,
        n_quad: opts.intpoints,
        intmethod: opts.intmethod,
        vce_mode: opts.vce_mode.clone(),
        clustvar: opts.clustvar.clone(),
        n_clust: n_clust_out,
        n_strata: svy_n_strata,
        n_psu: svy_n_psu,
        df_r: svy_df_r,
        wtype: opts.wtype.clone(),
        wexp: opts.wexp.clone(),
        rank,
        ic,
        converged,
        ilog,
        fe_ilog,
        full_ilog,
        sample_mask,
        obs_rows: opts.obs_rows.clone(),
        obs_group: opts.obs_group.clone(),
        obs_resp,
        obs_weights: opts.weights.clone(),
        level: opts.level,
        noestimate: opts.noestimate,
    })
}

#[allow(clippy::too_many_arguments)]
fn eval_with_mode(
    patterns: &[UniquePattern],
    instances: &[IrtInstance],
    slots: &[IrtParamSlot],
    n_free: usize,
    psi: &[f64],
    group_mean_slots: &[usize],
    group_lnvar_slots: &[usize],
    gh_x: &[f64],
    gh_w: &[f64],
    dnumerical: bool,
    need_grad: bool,
    need_hess: bool,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    if !dnumerical || (!need_grad && !need_hess) {
        return eval_objective(
            patterns, instances, slots, n_free, psi,
            group_mean_slots, group_lnvar_slots, gh_x, gh_w, need_grad, need_hess,
        );
    }
    let f_eval = |phi: &[f64]| -> f64 {
        let mut p = psi.to_vec();
        fill_psi_from_free(slots, phi, &mut p);
        eval_objective(
            patterns, instances, slots, n_free, &p,
            group_mean_slots, group_lnvar_slots, gh_x, gh_w, false, false,
        )
        .0
    };
    let phi = extract_free_from_psi(slots, psi, n_free);
    let f0 = f_eval(&phi);
    let mut g = vec![0.0; n_free];
    let eps = 1e-5;
    for i in 0..n_free {
        let h = eps * phi[i].abs().max(1.0);
        let mut pp = phi.clone(); pp[i] += h;
        let mut pm = phi.clone(); pm[i] -= h;
        g[i] = (f_eval(&pp) - f_eval(&pm)) / (2.0 * h);
    }
    let mut hess = vec![vec![0.0; n_free]; n_free];
    if need_hess {
        for i in 0..n_free {
            let hi = eps * phi[i].abs().max(1.0);
            let mut pp = phi.clone(); pp[i] += hi;
            let mut pm = phi.clone(); pm[i] -= hi;
            hess[i][i] = (f_eval(&pp) - 2.0 * f0 + f_eval(&pm)) / (hi * hi);
            for j in i + 1..n_free {
                let hj = eps * phi[j].abs().max(1.0);
                let mut f_pp = phi.clone(); f_pp[i] += hi; f_pp[j] += hj;
                let mut f_pm = phi.clone(); f_pm[i] += hi; f_pm[j] -= hj;
                let mut f_mp = phi.clone(); f_mp[i] -= hi; f_mp[j] += hj;
                let mut f_mm = phi.clone(); f_mm[i] -= hi; f_mm[j] -= hj;
                let val = (f_eval(&f_pp) - f_eval(&f_pm) - f_eval(&f_mp) + f_eval(&f_mm)) / (4.0 * hi * hj);
                hess[i][j] = val;
                hess[j][i] = val;
            }
        }
    }
    (f0, g, hess)
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn build_irt_report(
    instances: &[IrtInstance],
    items: &[IrtItemMeta],
    slots: &[IrtParamSlot],
    psi: &[f64],
    v_psi: &[f64],
    group_mean_slots: &[usize],
    group_lnvar_slots: &[usize],
    is_multi_g: bool,
    group_values: &[f64],
    _group_labels: &[String],
) -> (Vec<(String, String)>, Vec<f64>, Vec<f64>, Vec<u8>, Vec<IrtReportRow>) {
    let p_total = slots.len();
    // Each row stores `(val, sparse_jacobian_row, row_template)`
    let mut rows: Vec<IrtReportRow> = Vec::new();
    let mut jac_rows: Vec<Vec<(usize, f64)>> = Vec::new();
    let mut irt_b: Vec<f64> = Vec::new();
    let mut irt_names: Vec<(String, String)> = Vec::new();
    let mut irt_pclass: Vec<u8> = Vec::new();

    let n_groups = group_mean_slots.len();
    let is_fixed = |s: usize| matches!(slots[s].state, SlotState::Fixed(_));

    for g in 0..n_groups {
        for inst in instances.iter().filter(|x| x.group_idx == g) {
            let item = &items[inst.item_idx];
            let nm = item.name.clone();
            let eq_lbl = if is_multi_g {
                format!("{}.{nm}", format_cat(group_values[g]))
            } else {
                nm.clone()
            };
            let k_cats = inst.n_cats;
            match inst.model {
                IrtModelKind::OnePl | IrtModelKind::TwoPl | IrtModelKind::ThreePl => {
                    let sa = inst.alpha_slots[0];
                    let sb = inst.beta_slots[0];
                    let a = psi[sa];
                    let b_int = psi[sb];
                    let b_irt = if a.abs() > 1e-12 { -b_int / a } else { f64::NAN };
                    let c_irt = inst.gamma_slot.map(|sg| sigmoid(psi[sg])).unwrap_or(f64::NAN);

                    // Discrim row
                    let idx_a = irt_b.len();
                    irt_b.push(a);
                    irt_names.push((eq_lbl.clone(), "Discrim".to_string()));
                    irt_pclass.push(0);
                    jac_rows.push(vec![(sa, 1.0)]);
                    rows.push(IrtReportRow {
                        eq_idx: inst.eq_idx,
                        group_idx: g,
                        item_idx: Some(inst.item_idx),
                        item_name: nm.clone(),
                        model: Some(inst.model),
                        param_kind: IrtParamKind::Discrim,
                        cat_idx: None,
                        label: "Discrim".to_string(),
                        coef_eq: eq_lbl.clone(),
                        coef_name: "Discrim".to_string(),
                        value: a,
                        se: 0.0,
                        omit_z: false,
                        is_constrained: is_fixed(sa),
                        is_omitted: false,
                        is_shared: inst.model == IrtModelKind::OnePl,
                        is_var: false,
                        sort_a: a,
                        sort_b: b_irt,
                        sort_c: c_irt,
                        irt_idx: idx_a,
                    });

                    // Diff row: b = -beta / alpha
                    let idx_b = irt_b.len();
                    irt_b.push(b_irt);
                    irt_names.push((eq_lbl.clone(), "Diff".to_string()));
                    irt_pclass.push(0);
                    if a.abs() > 1e-12 {
                        jac_rows.push(vec![(sa, b_int / (a * a)), (sb, -1.0 / a)]);
                    } else {
                        jac_rows.push(Vec::new());
                    }
                    rows.push(IrtReportRow {
                        eq_idx: inst.eq_idx,
                        group_idx: g,
                        item_idx: Some(inst.item_idx),
                        item_name: nm.clone(),
                        model: Some(inst.model),
                        param_kind: IrtParamKind::Diff,
                        cat_idx: None,
                        label: "Diff".to_string(),
                        coef_eq: eq_lbl.clone(),
                        coef_name: "Diff".to_string(),
                        value: b_irt,
                        se: 0.0,
                        omit_z: false,
                        is_constrained: is_fixed(sa) && is_fixed(sb),
                        is_omitted: false,
                        is_shared: false,
                        is_var: false,
                        sort_a: a,
                        sort_b: b_irt,
                        sort_c: c_irt,
                        irt_idx: idx_b,
                    });

                    // Guess row for 3PL
                    if let Some(sg) = inst.gamma_slot {
                        let c = sigmoid(psi[sg]);
                        let idx_c = irt_b.len();
                        irt_b.push(c);
                        irt_names.push((eq_lbl.clone(), "Guess".to_string()));
                        irt_pclass.push(1);
                        jac_rows.push(vec![(sg, c * (1.0 - c))]);
                        rows.push(IrtReportRow {
                            eq_idx: inst.eq_idx,
                            group_idx: g,
                            item_idx: Some(inst.item_idx),
                            item_name: nm.clone(),
                            model: Some(inst.model),
                            param_kind: IrtParamKind::Guess,
                            cat_idx: None,
                            label: "Guess".to_string(),
                            coef_eq: eq_lbl.clone(),
                            coef_name: "Guess".to_string(),
                            value: c,
                            se: 0.0,
                            omit_z: true,
                            is_constrained: is_fixed(sg),
                            is_omitted: false,
                            is_shared: !inst.sepguessing,
                            is_var: false,
                            sort_a: a,
                            sort_b: b_irt,
                            sort_c: c,
                            irt_idx: idx_c,
                        });
                    }
                }
                IrtModelKind::Grm => {
                    let sa = inst.alpha_slots[0];
                    let a = psi[sa];
                    let b1 = if a.abs() > 1e-12 { psi[inst.beta_slots[0]] / a } else { f64::NAN };
                    let idx_a = irt_b.len();
                    irt_b.push(a);
                    irt_names.push((eq_lbl.clone(), "Discrim".to_string()));
                    irt_pclass.push(0);
                    jac_rows.push(vec![(sa, 1.0)]);
                    rows.push(IrtReportRow {
                        eq_idx: inst.eq_idx,
                        group_idx: g,
                        item_idx: Some(inst.item_idx),
                        item_name: nm.clone(),
                        model: Some(inst.model),
                        param_kind: IrtParamKind::Discrim,
                        cat_idx: None,
                        label: "Discrim".to_string(),
                        coef_eq: eq_lbl.clone(),
                        coef_name: "Discrim".to_string(),
                        value: a,
                        se: 0.0,
                        omit_z: false,
                        is_constrained: is_fixed(sa),
                        is_omitted: false,
                        is_shared: false,
                        is_var: false,
                        sort_a: a,
                        sort_b: b1,
                        sort_c: f64::NAN,
                        irt_idx: idx_a,
                    });
                    for k in 1..k_cats {
                        let sb = inst.beta_slots[k - 1];
                        let bk = psi[sb];
                        let b_irt = if a.abs() > 1e-12 { bk / a } else { f64::NAN };
                        let cat_lbl = format_cat(item.categories[k]);
                        let lbl = if k == k_cats - 1 {
                            format!("={cat_lbl}")
                        } else {
                            format!(">={cat_lbl}")
                        };
                        let idx_b = irt_b.len();
                        irt_b.push(b_irt);
                        irt_names.push((eq_lbl.clone(), lbl.clone()));
                        irt_pclass.push(1);
                        if a.abs() > 1e-12 {
                            jac_rows.push(vec![(sa, -bk / (a * a)), (sb, 1.0 / a)]);
                        } else {
                            jac_rows.push(Vec::new());
                        }
                        rows.push(IrtReportRow {
                            eq_idx: inst.eq_idx,
                            group_idx: g,
                            item_idx: Some(inst.item_idx),
                            item_name: nm.clone(),
                            model: Some(inst.model),
                            param_kind: IrtParamKind::Diff,
                            cat_idx: Some(k),
                            label: lbl.clone(),
                            coef_eq: eq_lbl.clone(),
                            coef_name: lbl,
                            value: b_irt,
                            se: 0.0,
                            omit_z: true,
                            is_constrained: is_fixed(sa) && is_fixed(sb),
                            is_omitted: false,
                            is_shared: false,
                            is_var: false,
                            sort_a: a,
                            sort_b: b1,
                            sort_c: f64::NAN,
                            irt_idx: idx_b,
                        });
                    }
                }
                IrtModelKind::Nrm => {
                    let base_lbl = format_cat(item.categories[0]);
                    let a1 = psi[inst.alpha_slots[0]];
                    let b1 = if a1.abs() > 1e-12 { -psi[inst.beta_slots[0]] / a1 } else { f64::NAN };
                    for k in 1..k_cats {
                        let sa = inst.alpha_slots[k - 1];
                        let ak = psi[sa];
                        let cat_lbl = format_cat(item.categories[k]);
                        let lbl = format!("{cat_lbl} vs {base_lbl}");
                        let idx_a = irt_b.len();
                        irt_b.push(ak);
                        irt_names.push((eq_lbl.clone(), format!("Discrim:{lbl}")));
                        irt_pclass.push(0);
                        jac_rows.push(vec![(sa, 1.0)]);
                        rows.push(IrtReportRow {
                            eq_idx: inst.eq_idx,
                            group_idx: g,
                            item_idx: Some(inst.item_idx),
                            item_name: nm.clone(),
                            model: Some(inst.model),
                            param_kind: IrtParamKind::Discrim,
                            cat_idx: Some(k),
                            label: lbl,
                            coef_eq: eq_lbl.clone(),
                            coef_name: format!("a{k}"),
                            value: ak,
                            se: 0.0,
                            omit_z: false,
                            is_constrained: is_fixed(sa),
                            is_omitted: false,
                            is_shared: false,
                            is_var: false,
                            sort_a: a1,
                            sort_b: b1,
                            sort_c: f64::NAN,
                            irt_idx: idx_a,
                        });
                    }
                    for k in 1..k_cats {
                        let sa = inst.alpha_slots[k - 1];
                        let sb = inst.beta_slots[k - 1];
                        let ak = psi[sa];
                        let bk = psi[sb];
                        let b_irt = if ak.abs() > 1e-12 { -bk / ak } else { f64::NAN };
                        let cat_lbl = format_cat(item.categories[k]);
                        let lbl = format!("{cat_lbl} vs {base_lbl}");
                        let idx_b = irt_b.len();
                        irt_b.push(b_irt);
                        irt_names.push((eq_lbl.clone(), format!("Diff:{lbl}")));
                        irt_pclass.push(0);
                        if ak.abs() > 1e-12 {
                            jac_rows.push(vec![(sa, bk / (ak * ak)), (sb, -1.0 / ak)]);
                        } else {
                            jac_rows.push(Vec::new());
                        }
                        rows.push(IrtReportRow {
                            eq_idx: inst.eq_idx,
                            group_idx: g,
                            item_idx: Some(inst.item_idx),
                            item_name: nm.clone(),
                            model: Some(inst.model),
                            param_kind: IrtParamKind::Diff,
                            cat_idx: Some(k),
                            label: lbl,
                            coef_eq: eq_lbl.clone(),
                            coef_name: format!("b{k}"),
                            value: b_irt,
                            se: 0.0,
                            omit_z: false,
                            is_constrained: is_fixed(sa) && is_fixed(sb),
                            is_omitted: false,
                            is_shared: false,
                            is_var: false,
                            sort_a: a1,
                            sort_b: b1,
                            sort_c: f64::NAN,
                            irt_idx: idx_b,
                        });
                    }
                }
                IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                    let sa = inst.alpha_slots[0];
                    let a = psi[sa];
                    let b1 = if a.abs() > 1e-12 { -psi[inst.beta_slots[0]] / a } else { f64::NAN };
                    let idx_a = irt_b.len();
                    irt_b.push(a);
                    irt_names.push((eq_lbl.clone(), "Discrim".to_string()));
                    irt_pclass.push(0);
                    jac_rows.push(vec![(sa, 1.0)]);
                    rows.push(IrtReportRow {
                        eq_idx: inst.eq_idx,
                        group_idx: g,
                        item_idx: Some(inst.item_idx),
                        item_name: nm.clone(),
                        model: Some(inst.model),
                        param_kind: IrtParamKind::Discrim,
                        cat_idx: None,
                        label: "Discrim".to_string(),
                        coef_eq: eq_lbl.clone(),
                        coef_name: "Discrim".to_string(),
                        value: a,
                        se: 0.0,
                        omit_z: false,
                        is_constrained: is_fixed(sa),
                        is_omitted: false,
                        is_shared: inst.model == IrtModelKind::Pcm,
                        is_var: false,
                        sort_a: a,
                        sort_b: b1,
                        sort_c: f64::NAN,
                        irt_idx: idx_a,
                    });
                    for k in 1..k_cats {
                        let sb = inst.beta_slots[k - 1];
                        let bk = psi[sb];
                        let bprev = if k > 1 { psi[inst.beta_slots[k - 2]] } else { 0.0 };
                        let b_irt = if a.abs() > 1e-12 { -(bk - bprev) / a } else { f64::NAN };
                        let lbl = format!("{} vs {}", format_cat(item.categories[k]), format_cat(item.categories[k - 1]));
                        let idx_b = irt_b.len();
                        irt_b.push(b_irt);
                        irt_names.push((eq_lbl.clone(), lbl.clone()));
                        irt_pclass.push(0);
                        let mut jr = Vec::new();
                        if a.abs() > 1e-12 {
                            jr.push((sa, (bk - bprev) / (a * a)));
                            jr.push((sb, -1.0 / a));
                            if k > 1 {
                                jr.push((inst.beta_slots[k - 2], 1.0 / a));
                            }
                        }
                        jac_rows.push(jr);
                        rows.push(IrtReportRow {
                            eq_idx: inst.eq_idx,
                            group_idx: g,
                            item_idx: Some(inst.item_idx),
                            item_name: nm.clone(),
                            model: Some(inst.model),
                            param_kind: IrtParamKind::Diff,
                            cat_idx: Some(k),
                            label: lbl.clone(),
                            coef_eq: eq_lbl.clone(),
                            coef_name: format!("b{k}"),
                            value: b_irt,
                            se: 0.0,
                            omit_z: false,
                            is_constrained: is_fixed(sa) && is_fixed(sb) && (k == 1 || is_fixed(inst.beta_slots[k - 2])),
                            is_omitted: false,
                            is_shared: false,
                            is_var: false,
                            sort_a: a,
                            sort_b: b1,
                            sort_c: f64::NAN,
                            irt_idx: idx_b,
                        });
                    }
                }
                IrtModelKind::Rsm => {
                    let sa = inst.alpha_slots[0];
                    let sbi = inst.beta_slots[0];
                    let a = psi[sa];
                    let bi = psi[sbi];
                    let d1 = if k_cats > 2 { psi[inst.beta_slots[1]] } else { 0.0 };
                    let b1 = if a.abs() > 1e-12 { -(bi + d1) / a } else { f64::NAN };
                    let idx_a = irt_b.len();
                    irt_b.push(a);
                    irt_names.push((eq_lbl.clone(), "Discrim".to_string()));
                    irt_pclass.push(0);
                    jac_rows.push(vec![(sa, 1.0)]);
                    rows.push(IrtReportRow {
                        eq_idx: inst.eq_idx,
                        group_idx: g,
                        item_idx: Some(inst.item_idx),
                        item_name: nm.clone(),
                        model: Some(inst.model),
                        param_kind: IrtParamKind::Discrim,
                        cat_idx: None,
                        label: "Discrim".to_string(),
                        coef_eq: eq_lbl.clone(),
                        coef_name: "Discrim".to_string(),
                        value: a,
                        se: 0.0,
                        omit_z: false,
                        is_constrained: is_fixed(sa),
                        is_omitted: false,
                        is_shared: true,
                        is_var: false,
                        sort_a: a,
                        sort_b: b1,
                        sort_c: f64::NAN,
                        irt_idx: idx_a,
                    });
                    for k in 1..k_cats {
                        let dk = if k < k_cats - 1 { psi[inst.beta_slots[k]] } else { 0.0 };
                        let dp = if k > 1 { psi[inst.beta_slots[k - 1]] } else { 0.0 };
                        let num = bi + dk - dp;
                        let b_irt = if a.abs() > 1e-12 { -num / a } else { f64::NAN };
                        let lbl = format!("{} vs {}", format_cat(item.categories[k]), format_cat(item.categories[k - 1]));
                        let idx_b = irt_b.len();
                        irt_b.push(b_irt);
                        irt_names.push((eq_lbl.clone(), lbl.clone()));
                        irt_pclass.push(0);
                        let mut jr = Vec::new();
                        if a.abs() > 1e-12 {
                            jr.push((sa, num / (a * a)));
                            jr.push((sbi, -1.0 / a));
                            if k < k_cats - 1 {
                                jr.push((inst.beta_slots[k], -1.0 / a));
                            }
                            if k > 1 {
                                jr.push((inst.beta_slots[k - 1], 1.0 / a));
                            }
                        }
                        jac_rows.push(jr);
                        rows.push(IrtReportRow {
                            eq_idx: inst.eq_idx,
                            group_idx: g,
                            item_idx: Some(inst.item_idx),
                            item_name: nm.clone(),
                            model: Some(inst.model),
                            param_kind: IrtParamKind::Diff,
                            cat_idx: Some(k),
                            label: lbl.clone(),
                            coef_eq: eq_lbl.clone(),
                            coef_name: format!("b{k}"),
                            value: b_irt,
                            se: 0.0,
                            omit_z: false,
                            is_constrained: is_fixed(sa) && is_fixed(sbi) && (k >= k_cats - 1 || is_fixed(inst.beta_slots[k])) && (k == 1 || is_fixed(inst.beta_slots[k - 1])),
                            is_omitted: false,
                            is_shared: false,
                            is_var: false,
                            sort_a: a,
                            sort_b: b1,
                            sort_c: f64::NAN,
                            irt_idx: idx_b,
                        });
                    }
                }
            }
        }

        if is_multi_g {
            let sm = group_mean_slots[g];
            let sv = group_lnvar_slots[g];
            let mv = psi[sm];
            let vv = psi[sv].exp();
            let idx_m = irt_b.len();
            irt_b.push(mv);
            irt_names.push(("/".to_string(), format!("mean(Theta)#{g}")));
            irt_pclass.push(0);
            jac_rows.push(if g == 0 { Vec::new() } else { vec![(sm, 1.0)] });
            rows.push(IrtReportRow {
                eq_idx: usize::MAX,
                group_idx: g,
                item_idx: None,
                item_name: String::new(),
                model: None,
                param_kind: IrtParamKind::MeanTheta,
                cat_idx: None,
                label: "mean(Theta)".to_string(),
                coef_eq: "/".to_string(),
                coef_name: format!("mean(Theta)#{g}"),
                value: mv,
                se: 0.0,
                omit_z: g == 0,
                is_constrained: false,
                is_omitted: g == 0,
                is_shared: false,
                is_var: false,
                sort_a: f64::NAN,
                sort_b: f64::NAN,
                sort_c: f64::NAN,
                irt_idx: idx_m,
            });
            let idx_v = irt_b.len();
            irt_b.push(vv);
            irt_names.push(("/".to_string(), format!("var(Theta)#{g}")));
            irt_pclass.push(1);
            jac_rows.push(if g == 0 { Vec::new() } else { vec![(sv, vv)] });
            rows.push(IrtReportRow {
                eq_idx: usize::MAX,
                group_idx: g,
                item_idx: None,
                item_name: String::new(),
                model: None,
                param_kind: IrtParamKind::VarTheta,
                cat_idx: None,
                label: "var(Theta)".to_string(),
                coef_eq: "/".to_string(),
                coef_name: format!("var(Theta)#{g}"),
                value: vv,
                se: 0.0,
                omit_z: true,
                is_constrained: g == 0,
                is_omitted: false,
                is_shared: false,
                is_var: true,
                sort_a: f64::NAN,
                sort_b: f64::NAN,
                sort_c: f64::NAN,
                irt_idx: idx_v,
            });
        }
    }

    // Delta-method V_IRT = J * V_psi * J^T (sparse row multiplication is super fast!)
    let m = irt_b.len();
    let mut irt_v = vec![0.0; m * m];
    for i in 0..m {
        if jac_rows[i].is_empty() {
            continue;
        }
        for j in i..m {
            if jac_rows[j].is_empty() {
                continue;
            }
            let mut acc = 0.0;
            for &(sa, ja) in &jac_rows[i] {
                for &(sb, jb) in &jac_rows[j] {
                    acc += ja * jb * v_psi[sa * p_total + sb];
                }
            }
            irt_v[i * m + j] = acc;
            irt_v[j * m + i] = acc;
        }
        let diag = irt_v[i * m + i];
        rows[i].se = if diag > 0.0 && diag.is_finite() { diag.sqrt() } else { 0.0 };
    }

    (irt_names, irt_b, irt_v, irt_pclass, rows)
}

pub fn format_cat(v: f64) -> String {
    if (v - v.round()).abs() < 1e-12 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

// ---------------------------------------------------------------------------
// Postestimation: Empirical Bayes latent traits, pr, xb, scores
// ---------------------------------------------------------------------------

pub struct LatentPred {
    pub theta: Vec<f64>,
    pub se: Vec<f64>,
}

#[allow(dead_code)]
pub fn predict_latent(
    model: &IrtFittedModel,
    ebmodes: bool,
    intpoints: Option<usize>,
    maxiter: usize,
    tol: f64,
) -> LatentPred {
    predict_latent_for_data(
        model,
        &model.obs_group,
        &model.obs_resp,
        ebmodes,
        intpoints,
        maxiter,
        tol,
    )
}

pub fn predict_latent_for_data(
    model: &IrtFittedModel,
    obs_group: &[usize],
    obs_resp: &[Vec<Option<usize>>],
    ebmodes: bool,
    intpoints: Option<usize>,
    maxiter: usize,
    tol: f64,
) -> LatentPred {
    if obs_group.is_empty() {
        return LatentPred {
            theta: Vec::new(),
            se: Vec::new(),
        };
    }
    let q = intpoints.unwrap_or(model.n_quad).max(1);
    let (gh_x, gh_w) = gauss_hermite_standard_normal(q);
    let log_w: Vec<f64> = gh_w.iter().map(|&w| w.max(1e-300).ln()).collect();
    let unit_w = vec![1.0; obs_group.len()];
    let (mut patterns, obs_to_pat) =
        build_unique_patterns(obs_group, obs_resp, &unit_w, &model.inst_lookup);
    if !ebmodes {
        adapt_patterns(
            &mut patterns, &model.instances, &model.psi,
            &model.group_mean_slots, &model.group_lnvar_slots, &gh_x, &gh_w, IrtIntMethod::MvagHermite,
        );
    }
    let mut pat_th = vec![0.0; patterns.len()];
    let mut pat_se = vec![0.0; patterns.len()];
    let mut lterms = vec![0.0; q];

    for (pid, pat) in patterns.iter().enumerate() {
        let g = pat.group_idx;
        let mu_g = model.psi[model.group_mean_slots[g]];
        let sd_g = (0.5 * model.psi[model.group_lnvar_slots[g]]).exp();
        if pat.obs_items.is_empty() {
            pat_th[pid] = mu_g;
            pat_se[pid] = sd_g;
            continue;
        }
        if ebmodes {
            let mut z = 0.0;
            for _ in 0..maxiter.max(50) {
                let th = mu_g + sd_g * z;
                let (_, g_th, h_th) = eval_pattern_theta(pat, &model.instances, &model.psi, th, true);
                let gz = sd_g * g_th - z;
                let hz = (1.0 - sd_g * sd_g * h_th).max(1e-4);
                let step = (gz / hz).clamp(-2.0, 2.0);
                z = (z + step).clamp(-10.0, 10.0);
                if step.abs() < tol {
                    break;
                }
            }
            let th = mu_g + sd_g * z;
            let (_, _, h_th) = eval_pattern_theta(pat, &model.instances, &model.psi, th, true);
            pat_th[pid] = th;
            pat_se[pid] = (sd_g / (1.0 - sd_g * sd_g * h_th).max(1e-4).sqrt()).max(0.0);
        } else {
            let amu = pat.adapt_mu;
            let asd = pat.adapt_sd;
            for k in 0..q {
                let xk = gh_x[k];
                let z = amu + asd * xk;
                let th = mu_g + sd_g * z;
                let (ll_k, _, _) = eval_pattern_theta(pat, &model.instances, &model.psi, th, false);
                lterms[k] = log_w[k] + asd.ln() + 0.5 * xk * xk - 0.5 * z * z + ll_k;
            }
            let lse = logsumexp(&lterms);
            let mut mean_z = 0.0;
            for k in 0..q {
                let wk = (lterms[k] - lse).exp();
                mean_z += wk * (amu + asd * gh_x[k]);
            }
            let mut var_z = 0.0;
            for k in 0..q {
                let wk = (lterms[k] - lse).exp();
                let dz = (amu + asd * gh_x[k]) - mean_z;
                var_z += wk * dz * dz;
            }
            pat_th[pid] = mu_g + sd_g * mean_z;
            pat_se[pid] = sd_g * var_z.max(0.0).sqrt();
        }
    }

    let theta = obs_to_pat.iter().map(|&pid| pat_th[pid]).collect();
    let se = obs_to_pat.iter().map(|&pid| pat_se[pid]).collect();
    LatentPred { theta, se }
}

/// Evaluate category probability `P(Y = cat | theta)` for a single item instance.
pub fn eval_instance_prob(inst: &IrtInstance, cat: usize, theta: f64, psi: &[f64]) -> f64 {
    match inst.model {
        IrtModelKind::OnePl | IrtModelKind::TwoPl => {
            let p1 = sigmoid(psi[inst.alpha_slots[0]] * theta + psi[inst.beta_slots[0]]);
            if cat == 0 { 1.0 - p1 } else { p1 }
        }
        IrtModelKind::ThreePl => {
            let c = sigmoid(psi[inst.gamma_slot.unwrap()]);
            let p1 = c + (1.0 - c) * sigmoid(psi[inst.alpha_slots[0]] * theta + psi[inst.beta_slots[0]]);
            if cat == 0 { 1.0 - p1 } else { p1 }
        }
        IrtModelKind::Grm => {
            let a = psi[inst.alpha_slots[0]];
            let n_cuts = inst.beta_slots.len();
            let f_lo = if cat == 0 { 1.0 } else { sigmoid(a * theta - psi[inst.beta_slots[cat - 1]]) };
            let f_hi = if cat >= n_cuts { 0.0 } else { sigmoid(a * theta - psi[inst.beta_slots[cat]]) };
            (f_lo - f_hi).clamp(0.0, 1.0)
        }
        IrtModelKind::Nrm | IrtModelKind::Pcm | IrtModelKind::Gpcm | IrtModelKind::Rsm => {
            let k_cats = inst.n_cats;
            let mut etas = vec![0.0; k_cats];
            match inst.model {
                IrtModelKind::Nrm => {
                    for k in 1..k_cats {
                        etas[k] = psi[inst.alpha_slots[k - 1]] * theta + psi[inst.beta_slots[k - 1]];
                    }
                }
                IrtModelKind::Pcm | IrtModelKind::Gpcm => {
                    let a = psi[inst.alpha_slots[0]];
                    for k in 1..k_cats {
                        etas[k] = (k as f64) * a * theta + psi[inst.beta_slots[k - 1]];
                    }
                }
                IrtModelKind::Rsm => {
                    let a = psi[inst.alpha_slots[0]];
                    let bi = psi[inst.beta_slots[0]];
                    for k in 1..k_cats {
                        let dk = if k < k_cats - 1 { psi[inst.beta_slots[k]] } else { 0.0 };
                        etas[k] = (k as f64) * (a * theta + bi) + dk;
                    }
                }
                _ => unreachable!(),
            }
            let lse = logsumexp(&etas);
            (etas[cat] - lse).exp()
        }
    }
}

/// Evaluate boundary cumulative probability `P(Y >= cat | theta)` (for `bcc`).
pub fn eval_instance_bcc(inst: &IrtInstance, cat: usize, theta: f64, psi: &[f64]) -> f64 {
    if cat == 0 {
        return 1.0;
    }
    if inst.model == IrtModelKind::Grm {
        return sigmoid(psi[inst.alpha_slots[0]] * theta - psi[inst.beta_slots[cat - 1]]);
    }
    (cat..inst.n_cats).map(|c| eval_instance_prob(inst, c, theta, psi)).sum()
}

/// Evaluate linear predictor `xb` per Stata `[IRT] * postestimation` methods & formulas.
pub fn eval_instance_xb(inst: &IrtInstance, cat: usize, theta: f64, psi: &[f64], fixed_only: bool) -> f64 {
    let th = if fixed_only { 0.0 } else { theta };
    match inst.model {
        IrtModelKind::OnePl | IrtModelKind::TwoPl | IrtModelKind::ThreePl => {
            psi[inst.alpha_slots[0]] * th + psi[inst.beta_slots[0]]
        }
        IrtModelKind::Grm => {
            // Per Stata irt grm postestimation: xb = alpha * theta (0 for fixedonly/marginal)
            psi[inst.alpha_slots[0]] * th
        }
        IrtModelKind::Nrm => {
            if cat == 0 { 0.0 } else { psi[inst.alpha_slots[cat - 1]] * th + psi[inst.beta_slots[cat - 1]] }
        }
        IrtModelKind::Pcm | IrtModelKind::Gpcm => {
            if cat == 0 { 0.0 } else { (cat as f64) * psi[inst.alpha_slots[0]] * th + psi[inst.beta_slots[cat - 1]] }
        }
        IrtModelKind::Rsm => {
            if cat == 0 {
                0.0
            } else {
                let dk = if cat < inst.n_cats - 1 { psi[inst.beta_slots[cat]] } else { 0.0 };
                (cat as f64) * (psi[inst.alpha_slots[0]] * th + psi[inst.beta_slots[0]]) + dk
            }
        }
    }
}

/// Item information function `I_i(theta) = sum_k [ -d^2 log p_k(theta) / d theta^2 ] p_k(theta)`.
pub fn eval_instance_info(inst: &IrtInstance, theta: f64, psi: &[f64]) -> f64 {
    let mut info = 0.0;
    for k in 0..inst.n_cats {
        let p = eval_instance_prob(inst, k, theta, psi);
        if p > 1e-15 {
            let dr = eval_item_derivs(inst, k, theta, psi, true);
            info += (-dr.h_theta) * p;
        }
    }
    info.max(0.0)
}

/// Expected score on item `i` at `theta`: `sum_k category_value[k] * P(Y_i = k | theta)`.
pub fn eval_instance_expected_score(
    inst: &IrtInstance,
    categories: &[f64],
    theta: f64,
    psi: &[f64],
) -> f64 {
    let mut s = 0.0;
    for (k, &val) in categories.iter().enumerate() {
        s += val * eval_instance_prob(inst, k, theta, psi);
    }
    s
}

/// Solve `TCC_g(theta) = target_score` via bracketed bisection on `[-20, 20]`.
pub fn solve_tcc_theta(
    model: &IrtFittedModel,
    group_idx: usize,
    target: f64,
) -> Option<f64> {
    let f = |th: f64| -> f64 {
        let mut s = 0.0;
        for inst in model.instances.iter().filter(|x| x.group_idx == group_idx) {
            s += eval_instance_expected_score(inst, &model.items[inst.item_idx].categories, th, &model.psi);
        }
        s - target
    };
    let mut lo = -20.0;
    let mut hi = 20.0;
    let flo = f(lo);
    let fhi = f(hi);
    if flo * fhi > 0.0 {
        return None;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let fm = f(mid);
        if fm.abs() < 1e-10 || (hi - lo) < 1e-10 {
            return Some(mid);
        }
        if (flo <= 0.0 && fm < 0.0) || (flo > 0.0 && fm > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Compute unweighted per-observation parameter scores (`n_rows x P` matching `e(b)` columns).
#[allow(dead_code)]
pub fn predict_scores(model: &IrtFittedModel) -> Vec<Vec<f64>> {
    predict_scores_for_data(model, &model.obs_group, &model.obs_resp)
}

/// Compute unweighted per-observation per-slot parameter scores (`n_rows x P` matching `e(b)` columns).
/// For `var(Theta)` slots (`is_ln_var == true`), applies chain rule `d ell / d sigma^2 = (1 / sigma^2) * d ell / d ln(sigma^2)`.
pub fn predict_scores_for_data(
    model: &IrtFittedModel,
    obs_group: &[usize],
    obs_resp: &[Vec<Option<usize>>],
) -> Vec<Vec<f64>> {
    let p_total = model.slots.len();
    if obs_group.is_empty() {
        return Vec::new();
    }
    let unit_w = vec![1.0; obs_group.len()];
    let (mut patterns, obs_to_pat) =
        build_unique_patterns(obs_group, obs_resp, &unit_w, &model.inst_lookup);
    let q = model.n_quad.max(1);
    let (gh_x, gh_w) = gauss_hermite_standard_normal(q);
    let log_w: Vec<f64> = gh_w.iter().map(|&w| w.max(1e-300).ln()).collect();
    adapt_patterns(
        &mut patterns, &model.instances, &model.psi,
        &model.group_mean_slots, &model.group_lnvar_slots, &gh_x, &gh_w, model.intmethod,
    );

    let mut pat_scores: Vec<Vec<f64>> = Vec::with_capacity(patterns.len());
    let mut lterms = vec![0.0; q];
    let mut gq_slots: Vec<Vec<(usize, f64)>> = (0..q).map(|_| Vec::new()).collect();

    for pat in &patterns {
        let mut sc_slot = vec![0.0; p_total];
        if pat.obs_items.is_empty() {
            pat_scores.push(sc_slot);
            continue;
        }
        let g = pat.group_idx;
        let smu = model.group_mean_slots[g];
        let slv = model.group_lnvar_slots[g];
        let mu_g = model.psi[smu];
        let sd_g = (0.5 * model.psi[slv]).exp();
        let amu = pat.adapt_mu;
        let asd = pat.adapt_sd;
        let log_asd = asd.ln();
        for k in 0..q {
            let xk = gh_x[k];
            let z = amu + asd * xk;
            let th = mu_g + sd_g * z;
            let mut ll_k = 0.0;
            let g_map = &mut gq_slots[k];
            g_map.clear();
            let mut g_th_sum = 0.0;
            for &(inst_idx, y) in &pat.obs_items {
                let dr = eval_item_derivs(&model.instances[inst_idx], y, th, &model.psi, true);
                ll_k += dr.ll;
                g_th_sum += dr.g_theta;
                for &(sl, val) in &dr.grad_slots {
                    g_map.push((sl, val));
                }
            }
            // Group latent mean and variance (chain rule from ln(sigma_g^2) to sigma_g^2):
            // d ell / d sigma_g^2 = (1 / sigma_g^2) * (g_th_sum * 0.5 * sd_g * z) = g_th_sum * 0.5 * z / sd_g
            g_map.push((smu, g_th_sum));
            g_map.push((slv, g_th_sum * 0.5 * z / sd_g.max(1e-12)));
            lterms[k] = log_w[k] + log_asd + 0.5 * xk * xk - 0.5 * z * z + ll_k;
        }
        let lse = logsumexp(&lterms);
        for k in 0..q {
            let wk = (lterms[k] - lse).exp();
            for &(sl, val) in &gq_slots[k] {
                sc_slot[sl] += wk * val;
            }
        }
        pat_scores.push(sc_slot);
    }

    (0..obs_group.len())
        .map(|r| pat_scores[obs_to_pat[r]].clone())
        .collect()
}

// ---------------------------------------------------------------------------
// DIF engines: diflogistic & difmh
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct DifResult {
    pub is_mh: bool,
    pub cmdline: String,
    pub groupvar: String,
    pub totalvar: Option<String>,
    pub wtype: String,
    pub wexp: String,
    pub item_names: Vec<String>,
    /// Per item: `[nu_chi2, nu_p, u_chi2, u_p]` for diflogistic,
    /// or `[chi2, p, or, ci_lo, ci_hi]` for difmh.
    pub rows: Vec<Vec<f64>>,
    /// Per item: sample size `r(_N)`.
    pub n_per_item: Vec<usize>,
    /// Per item: variance of log(OR) (difmh only).
    pub sigma2: Vec<f64>,
    pub n_total: usize,
    pub level: f64,
    pub yates: bool,
}

/// Weighted binary logistic regression via Newton-Raphson IRLS; returns converged log-likelihood.
fn fit_binary_logit_ll(x: &[Vec<f64>], y: &[f64], w: &[f64]) -> Result<f64, String> {
    let n = y.len();
    let p = x[0].len();
    let mut beta = vec![0.0; p];
    let mut ll_prev = f64::NEG_INFINITY;
    for _ in 0..100 {
        let mut g = vec![0.0; p];
        let mut neg_h = vec![vec![0.0; p]; p];
        let mut ll = 0.0;
        for r in 0..n {
            let mut eta = 0.0;
            for j in 0..p {
                eta += x[r][j] * beta[j];
            }
            let pr = sigmoid(eta);
            ll += w[r] * (y[r] * eta - softplus(eta));
            let diff = w[r] * (y[r] - pr);
            let wt = w[r] * pr * (1.0 - pr);
            for j in 0..p {
                g[j] += diff * x[r][j];
                for k in j..p {
                    let add = wt * x[r][j] * x[r][k];
                    neg_h[j][k] += add;
                    if j != k {
                        neg_h[k][j] += add;
                    }
                }
            }
        }
        // Gentle ridge if nearly separated
        for (j, row) in neg_h.iter_mut().enumerate() {
            row[j] += 1e-12;
        }
        let step = solve_linear_system(&neg_h, &g)?;
        let mut alpha = 1.0;
        let mut accepted = false;
        while alpha > 1e-6 {
            let tb: Vec<f64> = beta.iter().zip(step.iter()).map(|(b, s)| b + alpha * s).collect();
            let mut tll = 0.0;
            for r in 0..n {
                let mut eta = 0.0;
                for j in 0..p {
                    eta += x[r][j] * tb[j];
                }
                tll += w[r] * (y[r] * eta - softplus(eta));
            }
            if tll.is_finite() && tll >= ll - 1e-10 {
                beta = tb;
                ll_prev = tll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || (ll_prev - ll).abs() < 1e-11 * (1.0 + ll.abs()) {
            return Ok(ll_prev.max(ll));
        }
    }
    Ok(ll_prev)
}

fn validate_dif_binary(
    item_names: &[String],
    y_cols: &[Vec<f64>],
    grp: &[f64],
    item_valid_masks: &[Vec<bool>],
) -> Result<(), String> {
    let mut has_0 = false;
    let mut has_1 = false;
    for &g in grp {
        if (g - 0.0).abs() <= 1e-12 {
            has_0 = true;
        } else if (g - 1.0).abs() <= 1e-12 {
            has_1 = true;
        } else {
            return Err("group variable must take values 0 and 1".to_string());
        }
    }
    if !(has_0 && has_1) {
        return Err("group variable must contain both 0 and 1".to_string());
    }
    for (i, nm) in item_names.iter().enumerate() {
        for r in 0..grp.len() {
            if item_valid_masks[i][r] {
                let y = y_cols[i][r];
                if (y - 0.0).abs() > 1e-12 && (y - 1.0).abs() > 1e-12 {
                    return Err(format!("item variable {nm} must take values 0 and 1"));
                }
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn run_diflogistic(
    cmdline: String,
    groupvar: String,
    totalvar: Option<String>,
    wtype: String,
    wexp: String,
    item_names: Vec<String>,
    y_cols: &[Vec<f64>],
    tot: &[f64],
    grp: &[f64],
    weights: &[f64],
    item_valid_masks: &[Vec<bool>],
    n_total: usize,
) -> Result<DifResult, String> {
    validate_dif_binary(&item_names, y_cols, grp, item_valid_masks)?;
    let mut rows = Vec::with_capacity(item_names.len());
    let mut n_per_item = Vec::with_capacity(item_names.len());
    for i in 0..item_names.len() {
        let mut x1 = Vec::new();
        let mut x2 = Vec::new();
        let mut x3 = Vec::new();
        let mut yv = Vec::new();
        let mut wv = Vec::new();
        let mut n_w = 0.0;
        for r in 0..grp.len() {
            if !item_valid_masks[i][r] {
                continue;
            }
            let t = tot[r];
            let g = grp[r];
            x1.push(vec![1.0, t, g, t * g]);
            x2.push(vec![1.0, t, g]);
            x3.push(vec![1.0, t]);
            yv.push(y_cols[i][r]);
            wv.push(weights[r]);
            n_w += weights[r];
        }
        n_per_item.push(n_w.round() as usize);
        if yv.len() < 4 {
            rows.push(vec![f64::NAN; 4]);
            continue;
        }
        let ll1 = fit_binary_logit_ll(&x1, &yv, &wv)?;
        let ll2 = fit_binary_logit_ll(&x2, &yv, &wv)?;
        let ll3 = fit_binary_logit_ll(&x3, &yv, &wv)?;
        let lr1 = (2.0 * (ll1 - ll2)).max(0.0);
        let lr2 = (2.0 * (ll2 - ll3)).max(0.0);
        rows.push(vec![lr1, chi2_sf(lr1, 1.0), lr2, chi2_sf(lr2, 1.0)]);
    }
    Ok(DifResult {
        is_mh: false,
        cmdline,
        groupvar,
        totalvar,
        wtype,
        wexp,
        item_names,
        rows,
        n_per_item,
        sigma2: Vec::new(),
        n_total,
        level: 95.0,
        yates: false,
    })
}

#[allow(clippy::too_many_arguments)]
pub fn run_difmh(
    cmdline: String,
    groupvar: String,
    totalvar: Option<String>,
    wtype: String,
    wexp: String,
    item_names: Vec<String>,
    y_cols: &[Vec<f64>],
    tot: &[f64],
    grp: &[f64],
    weights: &[f64],
    item_valid_masks: &[Vec<bool>],
    n_total: usize,
    yates: bool,
    level: f64,
) -> Result<DifResult, String> {
    validate_dif_binary(&item_names, y_cols, grp, item_valid_masks)?;
    let alpha = (1.0 - level / 100.0).clamp(1e-6, 0.999999);
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let mut rows = Vec::with_capacity(item_names.len());
    let mut n_per_item = Vec::with_capacity(item_names.len());
    let mut sigma2_vec = Vec::with_capacity(item_names.len());

    for i in 0..item_names.len() {
        // Strata keyed by exact rounded score key (scaled to support decimals if custom total())
        let mut strata: BTreeMap<i64, [f64; 4]> = BTreeMap::new(); // [n11, n12, n21, n22] (row 1 = focal g==1)
        let mut n_w = 0.0;
        for r in 0..grp.len() {
            if !item_valid_masks[i][r] {
                continue;
            }
            let key = (tot[r] * 1_000_000.0).round() as i64;
            let cell = strata.entry(key).or_insert([0.0; 4]);
            let w = weights[r];
            n_w += w;
            let is_focal = grp[r] != 0.0;
            let is_correct = y_cols[i][r] != 0.0;
            match (is_focal, is_correct) {
                (true, true) => cell[0] += w,
                (true, false) => cell[1] += w,
                (false, true) => cell[2] += w,
                (false, false) => cell[3] += w,
            }
        }
        n_per_item.push(n_w.round() as usize);

        let mut complete = 0usize;
        let mut sum_n11 = 0.0;
        let mut sum_e11 = 0.0;
        let mut sum_v11 = 0.0;
        let mut r_sum = 0.0;
        let mut s_sum = 0.0;
        let mut p_sum = 0.0;
        let mut q_sum = 0.0;
        let mut u_sum = 0.0;

        for &[n11, n12, n21, n22] in strata.values() {
            let n1_ = n11 + n12;
            let n2_ = n21 + n22;
            let n_1 = n11 + n21;
            let n_2 = n12 + n22;
            let nk = n1_ + n2_;
            if n1_ <= 0.0 || n2_ <= 0.0 || n_1 <= 0.0 || n_2 <= 0.0 || nk <= 1.0 {
                continue;
            }
            complete += 1;
            sum_n11 += n11;
            sum_e11 += (n1_ * n_1) / nk;
            sum_v11 += (n1_ * n2_ * n_1 * n_2) / (nk * nk * (nk - 1.0));
            r_sum += (n11 * n22) / nk;
            s_sum += (n12 * n21) / nk;
            let nk2 = nk * nk;
            p_sum += ((n11 + n22) * (n11 * n22)) / nk2;
            q_sum += ((n11 + n22) * (n12 * n21) + (n12 + n21) * (n11 * n22)) / nk2;
            u_sum += ((n12 + n21) * (n12 * n21)) / nk2;
        }

        if complete < 2 || sum_v11 <= 0.0 {
            rows.push(vec![f64::NAN; 5]);
            sigma2_vec.push(f64::NAN);
            continue;
        }
        let c = if yates { 0.5 } else { 0.0 };
        let num = ((sum_n11 - sum_e11).abs() - c).max(0.0);
        let chi2 = (num * num) / sum_v11;
        let pval = chi2_sf(chi2, 1.0);
        let (or_mh, sig2, lo, hi) = if r_sum > 0.0 && s_sum > 0.0 {
            let or_v = r_sum / s_sum;
            let s2 = p_sum / (2.0 * r_sum * r_sum)
                + q_sum / (2.0 * r_sum * s_sum)
                + u_sum / (2.0 * s_sum * s_sum);
            let se = s2.max(0.0).sqrt();
            (or_v, s2, or_v * (-z_crit * se).exp(), or_v * (z_crit * se).exp())
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };
        rows.push(vec![chi2, pval, or_mh, lo, hi]);
        sigma2_vec.push(sig2);
    }

    Ok(DifResult {
        is_mh: true,
        cmdline,
        groupvar,
        totalvar,
        wtype,
        wexp,
        item_names,
        rows,
        n_per_item,
        sigma2: sigma2_vec,
        n_total,
        level,
        yates,
    })
}

/// Helper to build Stata 9-row `r(table)` matrix (`b, se, z|t, pvalue, ll, ul, df, crit, eform`).
pub fn build_r_table_data(
    coefs: &[f64],
    ses: &[f64],
    omit_z: &[bool],
    is_var: &[bool],
    level: f64,
    df_r: Option<f64>,
) -> Vec<f64> {
    let k = coefs.len();
    let alpha = (1.0 - level / 100.0).clamp(1e-6, 0.999999);
    let use_t = df_r.filter(|&df| df > 0.0 && df.is_finite());
    let crit = match use_t {
        Some(df) => t_inv_cdf(1.0 - alpha / 2.0, df),
        None => normal_inv_cdf(1.0 - alpha / 2.0),
    };
    let mut data = vec![f64::NAN; 9 * k];
    for j in 0..k {
        let b = coefs[j];
        let se = ses[j];
        data[j] = b;
        data[k + j] = if se > 0.0 { se } else { f64::NAN };
        if !omit_z[j] && se > 0.0 && b.is_finite() {
            let stat = b / se;
            data[2 * k + j] = stat;
            data[3 * k + j] = match use_t {
                Some(df) => t_two_sided_p(stat.abs(), df),
                None => 2.0 * (1.0 - normal_cdf(stat.abs())),
            };
        }
        if se > 0.0 && b.is_finite() {
            if is_var[j] && b > 0.0 {
                let s = se / b;
                data[4 * k + j] = b * (-crit * s).exp();
                data[5 * k + j] = b * (crit * s).exp();
            } else {
                data[4 * k + j] = b - crit * se;
                data[5 * k + j] = b + crit * se;
            }
        }
        data[6 * k + j] = use_t.unwrap_or(f64::NAN);
        data[7 * k + j] = crit;
        data[8 * k + j] = 0.0;
    }
    data
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_hermite_moments() {
        let (x, w) = gauss_hermite_standard_normal(7);
        let wsum: f64 = w.iter().sum();
        let m1: f64 = x.iter().zip(&w).map(|(a, b)| a * b).sum();
        let m2: f64 = x.iter().zip(&w).map(|(a, b)| a * a * b).sum();
        let m4: f64 = x.iter().zip(&w).map(|(a, b)| a.powi(4) * b).sum();
        assert!((wsum - 1.0).abs() < 1e-12);
        assert!(m1.abs() < 1e-12);
        assert!((m2 - 1.0).abs() < 1e-12);
        assert!((m4 - 3.0).abs() < 1e-11);
    }

    #[test]
    fn item_derivs_match_finite_diff_all_models() {
        let eps = 1e-6;
        let models = [
            (IrtModelKind::TwoPl, 2, vec![1.1, -0.4], vec![0], vec![1], None),
            (IrtModelKind::ThreePl, 2, vec![1.3, -0.2, -2.0], vec![0], vec![1], Some(2)),
            (IrtModelKind::Grm, 4, vec![1.2, -1.5, 0.3, 1.8], vec![0], vec![1, 2, 3], None),
            (IrtModelKind::Nrm, 4, vec![0.4, -0.5, 0.8, 0.2, -0.6, 0.1], vec![0, 1, 2], vec![3, 4, 5], None),
            (IrtModelKind::Gpcm, 4, vec![0.9, -0.5, 0.2, 0.7], vec![0], vec![1, 2, 3], None),
            (IrtModelKind::Rsm, 4, vec![0.85, -0.3, 0.4, -0.2], vec![0], vec![1, 2, 3], None),
        ];
        let th = 0.65;
        for (kind, k_cats, psi, a_sl, b_sl, g_sl) in models {
            let inst = IrtInstance {
                eq_idx: 0,
                group_idx: 0,
                item_idx: 0,
                model: kind,
                n_cats: k_cats,
                alpha_slots: a_sl,
                beta_slots: b_sl,
                gamma_slot: g_sl,
                from_group_eq: false,
                sepguessing: false,
            };
            for y in 0..k_cats {
                let dr = eval_item_derivs(&inst, y, th, &psi, true);
                let lp = eval_item_derivs(&inst, y, th + eps, &psi, false).ll;
                let lm = eval_item_derivs(&inst, y, th - eps, &psi, false).ll;
                let eps2 = 1e-4;
                let lp2 = eval_item_derivs(&inst, y, th + eps2, &psi, false).ll;
                let lm2 = eval_item_derivs(&inst, y, th - eps2, &psi, false).ll;
                let fd_gt = (lp - lm) / (2.0 * eps);
                let fd_ht = (lp2 - 2.0 * dr.ll + lm2) / (eps2 * eps2);
                assert!((dr.g_theta - fd_gt).abs() < 1e-6, "{kind:?} y={y} g_theta {} vs {fd_gt}", dr.g_theta);
                assert!((dr.h_theta - fd_ht).abs() < 1e-6, "{kind:?} y={y} h_theta {} vs {fd_ht}", dr.h_theta);
                for &(sl, gval) in &dr.grad_slots {
                    let mut pp = psi.clone(); pp[sl] += eps;
                    let mut pm = psi.clone(); pm[sl] -= eps;
                    let fd = (eval_item_derivs(&inst, y, th, &pp, false).ll
                        - eval_item_derivs(&inst, y, th, &pm, false).ll) / (2.0 * eps);
                    assert!((gval - fd).abs() < 1e-6, "{kind:?} y={y} slot={sl} g={gval} vs {fd}");
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn make_synthetic_opts(
        model: IrtModelKind,
        groupvar: Option<String>,
        group_values: Vec<f64>,
        obs_group: Vec<usize>,
        raw_responses: Vec<Vec<Option<f64>>>,
        weights: Vec<f64>,
        wtype: &str,
        vce_mode: &str,
    ) -> IrtFitOptions {
        let n_rows = raw_responses.len();
        let n_items = raw_responses[0].len();
        let item_names: Vec<String> = (1..=n_items).map(|i| format!("q{i}")).collect();
        let group_labels = if groupvar.is_some() {
            group_values.iter().map(|v| format!("g{v}")).collect()
        } else {
            vec![String::new()]
        };
        IrtFitOptions {
            is_hybrid: false,
            equations: vec![IrtEquationSpec {
                group_value: None,
                model,
                items: item_names.clone(),
                constraints: Vec::new(),
                sepguessing: false,
                gsepguessing: false,
            }],
            groupvar,
            group_values,
            group_labels,
            obs_group,
            listwise: false,
            intmethod: IrtIntMethod::MvagHermite,
            intpoints: 11,
            startvalues: IrtStartValues::IvLoadings { iterate: None },
            noestimate: false,
            dnumerical: false,
            maxiter: 100,
            tolerance: 1e-7,
            ltolerance: 1e-8,
            nrtolerance: 1e-6,
            log: false,
            vce_mode: vce_mode.to_string(),
            cluster_ids: None,
            clustvar: None,
            svy: None,
            weights,
            wtype: wtype.to_string(),
            wexp: String::new(),
            from_overrides: HashMap::new(),
            from_vec: None,
            item_names,
            raw_responses,
            obs_rows: (0..n_rows).collect(),
            total_rows: n_rows,
            level: 95.0,
            quiet: true,
            cmdline: String::new(),
        }
    }

    fn synthetic_binary_patterns() -> (Vec<Vec<Option<f64>>>, Vec<usize>, Vec<f64>) {
        // 16 distinct 4-item response patterns across 2 groups with varied frequencies
        let mut resp = Vec::new();
        let mut grp = Vec::new();
        let mut fw = Vec::new();
        let freqs: [f64; 16] = [
            6.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 5.0,
            4.0, 1.0, 2.0, 3.0, 2.0, 3.0, 4.0, 7.0,
        ];
        for (idx, &f) in freqs.iter().enumerate() {
            let r: Vec<Option<f64>> = (0..4)
                .map(|b| Some(((idx >> b) & 1) as f64))
                .collect();
            resp.push(r.clone());
            grp.push(0);
            fw.push(f);
            resp.push(r);
            grp.push(1);
            fw.push((freqs[(idx + 5) % 16] + 1.0).max(1.0));
        }
        (resp, grp, fw)
    }

    #[test]
    fn predict_scores_matches_finite_diff_1pl_and_multigroup() {
        let (resp_all, grp_all, fw_all) = synthetic_binary_patterns();
        // Single-group 1PL: verify per-item slope scores are distinct and match per-slot FD
        let resp_1g: Vec<_> = resp_all.iter().step_by(2).cloned().collect();
        let grp_1g = vec![0usize; resp_1g.len()];
        let fw_1g: Vec<_> = fw_all.iter().step_by(2).copied().collect();
        let opts_1pl = make_synthetic_opts(
            IrtModelKind::OnePl, None, vec![0.0], grp_1g, resp_1g, fw_1g.clone(), "fweight", "oim",
        );
        let m1 = fit_irt(&opts_1pl).expect("1PL fit");
        let sc1 = predict_scores_for_data(&m1, &m1.obs_group, &m1.obs_resp);
        let (gh_x, gh_w) = gauss_hermite_standard_normal(m1.n_quad);
        let (mut pats, obs_to_pat) = build_unique_patterns(
            &m1.obs_group, &m1.obs_resp, &vec![1.0; m1.obs_group.len()], &m1.inst_lookup,
        );
        adapt_patterns(&mut pats, &m1.instances, &m1.psi, &m1.group_mean_slots, &m1.group_lnvar_slots, &gh_x, &gh_w, m1.intmethod);
        let log_w: Vec<f64> = gh_w.iter().map(|&w| w.max(1e-300).ln()).collect();
        let obs_ll_at = |pid: usize, psi: &[f64]| -> f64 {
            let pat = &pats[pid];
            let g = pat.group_idx;
            let mu_g = psi[m1.group_mean_slots[g]];
            let sd_g = (0.5 * psi[m1.group_lnvar_slots[g]]).exp();
            let mut lterms = vec![0.0; gh_x.len()];
            for k in 0..gh_x.len() {
                let xk = gh_x[k];
                let z = pat.adapt_mu + pat.adapt_sd * xk;
                let th = mu_g + sd_g * z;
                let (ll_k, _, _) = eval_pattern_theta(pat, &m1.instances, psi, th, false);
                lterms[k] = log_w[k] + pat.adapt_sd.ln() + 0.5 * xk * xk - 0.5 * z * z + ll_k;
            }
            logsumexp(&lterms)
        };
        let eps = 1e-6;
        // Pick row 0 (0,0,0,0) and row 15 (1,1,1,1): alpha slots must match FD and differ across items
        let a_slots: Vec<usize> = m1.instances.iter().map(|x| x.alpha_slots[0]).collect();
        let mut weighted_a_sum = 0.0;
        for (r, sc) in sc1.iter().enumerate() {
            for &sa in &a_slots {
                weighted_a_sum += fw_1g[r] * sc[sa];
            }
        }
        assert!(weighted_a_sum.abs() < 1e-3, "1PL weighted slope score sum = {weighted_a_sum}");
        let mut saw_distinct = false;
        for r in [1usize, 3usize] {
            let pid = obs_to_pat[r];
            let vals: Vec<f64> = a_slots.iter().map(|&sa| sc1[r][sa]).collect();
            if vals.iter().any(|&v| (v - vals[0]).abs() > 1e-4) {
                saw_distinct = true;
            }
            for s in 0..m1.slots.len() {
                if m1.slots[s].is_ln_var {
                    continue;
                }
                let mut pp = m1.psi.clone(); pp[s] += eps;
                let mut pm = m1.psi.clone(); pm[s] -= eps;
                let fd = (obs_ll_at(pid, &pp) - obs_ll_at(pid, &pm)) / (2.0 * eps);
                assert!((sc1[r][s] - fd).abs() < 1e-5, "1PL r={r} slot={s}: {} vs fd={fd}", sc1[r][s]);
            }
        }
        assert!(saw_distinct, "1PL per-item slope scores should not all be identical");

        // Multi-group 2PL: verify focal var(Theta) score matches FD wrt sigma_1^2 (chain rule!)
        let opts_mg = make_synthetic_opts(
            IrtModelKind::TwoPl, Some("grp".to_string()), vec![0.0, 1.0], grp_all, resp_all, fw_all, "fweight", "oim",
        );
        let mg = fit_irt(&opts_mg).expect("MG 2PL fit");
        let sc_mg = predict_scores_for_data(&mg, &mg.obs_group, &mg.obs_resp);
        let (mut pats_g, obs_to_pat_g) = build_unique_patterns(
            &mg.obs_group, &mg.obs_resp, &vec![1.0; mg.obs_group.len()], &mg.inst_lookup,
        );
        adapt_patterns(&mut pats_g, &mg.instances, &mg.psi, &mg.group_mean_slots, &mg.group_lnvar_slots, &gh_x, &gh_w, mg.intmethod);
        let slv1 = mg.group_lnvar_slots[1];
        let var1 = mg.psi[slv1].exp();
        let r_focal = mg.obs_group.iter().position(|&g| g == 1).unwrap();
        let pid_g = obs_to_pat_g[r_focal];
        let eval_var = |v: f64| -> f64 {
            let mut psi = mg.psi.clone();
            psi[slv1] = v.ln();
            let pat = &pats_g[pid_g];
            let mu_g = psi[mg.group_mean_slots[1]];
            let sd_g = (0.5 * psi[slv1]).exp();
            let mut lterms = vec![0.0; gh_x.len()];
            for k in 0..gh_x.len() {
                let xk = gh_x[k];
                let z = pat.adapt_mu + pat.adapt_sd * xk;
                let th = mu_g + sd_g * z;
                let (ll_k, _, _) = eval_pattern_theta(pat, &mg.instances, &psi, th, false);
                lterms[k] = log_w[k] + pat.adapt_sd.ln() + 0.5 * xk * xk - 0.5 * z * z + ll_k;
            }
            logsumexp(&lterms)
        };
        let eps_v = 1e-6 * var1.max(1.0);
        let fd_v = (eval_var(var1 + eps_v) - eval_var(var1 - eps_v)) / (2.0 * eps_v);
        assert!(
            (sc_mg[r_focal][slv1] - fd_v).abs() < 1e-5,
            "MG var(Theta) score {} vs fd_v={fd_v} (var1={var1})",
            sc_mg[r_focal][slv1]
        );
    }

    #[test]
    fn fweight_replication_equivalence() {
        let (resp_all, _, fw_all) = synthetic_binary_patterns();
        let resp_fw: Vec<_> = resp_all.iter().step_by(2).cloned().collect();
        let fw: Vec<_> = fw_all.iter().step_by(2).copied().collect();
        let grp_fw = vec![0usize; resp_fw.len()];

        // Expanded unweighted dataset
        let mut resp_exp = Vec::new();
        let mut grp_exp = Vec::new();
        let mut w_exp = Vec::new();
        for (r, &f) in fw.iter().enumerate() {
            for _ in 0..(f.round() as usize) {
                resp_exp.push(resp_fw[r].clone());
                grp_exp.push(0);
                w_exp.push(1.0);
            }
        }
        let expected_n = resp_exp.len();

        for vce in ["oim", "robust"] {
            let m_fw = fit_irt(&make_synthetic_opts(
                IrtModelKind::TwoPl, None, vec![0.0], grp_fw.clone(), resp_fw.clone(), fw.clone(), "fweight", vce,
            )).expect("fw fit");
            let m_ex = fit_irt(&make_synthetic_opts(
                IrtModelKind::TwoPl, None, vec![0.0], grp_exp.clone(), resp_exp.clone(), w_exp.clone(), "", vce,
            )).expect("expanded fit");
            assert_eq!(m_fw.n_obs, expected_n);
            assert_eq!(m_ex.n_obs, expected_n);
            assert_eq!(m_fw.n_group_obs, vec![expected_n]);
            for i in 0..4 {
                assert_eq!(m_fw.items[i].n_obs, expected_n);
            }
            assert!((m_fw.ll - m_ex.ll).abs() < 1e-6, "vce={vce} ll {} vs {}", m_fw.ll, m_ex.ll);
            for s in 0..m_fw.eb.len() {
                assert!((m_fw.eb[s] - m_ex.eb[s]).abs() < 1e-5, "vce={vce} eb[{s}] {} vs {}", m_fw.eb[s], m_ex.eb[s]);
            }
            for s in 0..m_fw.ev.len() {
                assert!((m_fw.ev[s] - m_ex.ev[s]).abs() < 1e-5, "vce={vce} ev[{s}] {} vs {}", m_fw.ev[s], m_ex.ev[s]);
            }
        }
    }
}
