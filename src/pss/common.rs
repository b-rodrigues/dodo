//! Shared option handling for power/ciwidth methods.

use std::collections::HashSet;

use crate::pss::math::SolverOpts;
use crate::pss::parse::{find_opt, find_opt_spec, opt_matches, parse_numlist, Opt};
use crate::pss::result::PssResult;

#[derive(Clone, Debug)]
pub struct Common {
    pub alpha: Vec<f64>,
    pub power: Vec<f64>,
    pub power_given: bool,
    pub beta_given: bool,
    pub n: Option<Vec<f64>>,
    pub n1: Option<Vec<f64>>,
    pub n2: Option<Vec<f64>>,
    pub nratio: Vec<f64>,
    pub nratio_given: bool,
    pub compute: Option<String>,
    pub nfractional: bool,
    pub onesided: bool,
    pub direction: String,
    pub direction_given: bool,
    pub parallel: bool,
    pub graph: bool,
    pub graph_opts: String,
    pub table: bool,
    pub notable: bool,
    pub table_opt: Option<String>,
    pub cluster: bool,
    pub init: Option<f64>,
    pub iterate: f64,
    pub tolerance: f64,
    pub ftolerance: f64,
}

impl Common {
    pub fn parse(opts: &[Opt], default_direction_lower: bool) -> Result<Self, String> {
        let mut c = Common {
            alpha: vec![0.05],
            power: vec![0.8],
            power_given: false,
            beta_given: false,
            n: None,
            n1: None,
            n2: None,
            nratio: vec![1.0],
            nratio_given: false,
            compute: None,
            nfractional: false,
            onesided: false,
            direction: if default_direction_lower {
                "lower".into()
            } else {
                "upper".into()
            },
            direction_given: false,
            parallel: false,
            graph: false,
            graph_opts: String::new(),
            table: false,
            notable: false,
            table_opt: None,
            cluster: false,
            init: None,
            iterate: 500.0,
            tolerance: 1e-12,
            ftolerance: 1e-12,
        };
        let mut power_opt_given = false;
        let mut beta_opt_given = false;
        for opt in opts {
            let n = opt.name.as_str();
            if opt_matches(n, "alpha", 1) {
                let vals = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                for &v in &vals {
                    if !(v > 0.0 && v < 1.0) {
                        return Err(format!("alpha() must be between 0 and 1, got {v}"));
                    }
                }
                c.alpha = vals;
            } else if opt_matches(n, "power", 1) && n != "pcorr" {
                let vals = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                for &v in &vals {
                    if !(v > 0.0 && v < 1.0) {
                        return Err(format!("power() must be between 0 and 1, got {v}"));
                    }
                }
                c.power = vals;
                power_opt_given = true;
                c.power_given = true;
            } else if opt_matches(n, "beta", 3) {
                let b = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                for &v in &b {
                    if !(v > 0.0 && v < 1.0) {
                        return Err(format!("beta() must be between 0 and 1, got {v}"));
                    }
                }
                c.power = b.into_iter().map(|x| 1.0 - x).collect();
                beta_opt_given = true;
                c.beta_given = true;
                c.power_given = true;
            } else if n == "n" {
                c.n = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?);
            } else if n == "n1" {
                c.n1 = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?);
            } else if n == "n2" {
                c.n2 = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?);
            } else if opt_matches(n, "nratio", 4) {
                let vals = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                for &v in &vals {
                    if !(v > 0.0 && v.is_finite()) {
                        return Err(format!("nratio() must be positive, got {v}"));
                    }
                }
                c.nratio = vals;
                c.nratio_given = true;
            } else if opt_matches(n, "compute", 5) {
                let inner = opt.inner.as_deref().unwrap_or("").trim().to_ascii_lowercase();
                if matches!(inner.as_str(), "n1" | "n2" | "k1" | "k2") {
                    c.compute = Some(inner);
                } else {
                    return Err(format!("invalid compute({inner})"));
                }
            } else if opt_matches(n, "nfractional", 5) {
                c.nfractional = true;
            } else if opt_matches(n, "onesided", 3) {
                c.onesided = true;
            } else if opt_matches(n, "direction", 3) {
                let inner = opt.inner.as_deref().unwrap_or("").trim().to_ascii_lowercase();
                if inner == "upper" || inner == "lower" {
                    c.direction = inner;
                    c.direction_given = true;
                } else {
                    return Err(format!("invalid direction({inner})"));
                }
            } else if opt_matches(n, "parallel", 3) {
                c.parallel = true;
            } else if opt_matches(n, "graph", 3) {
                c.graph = true;
                c.graph_opts = opt.inner.clone().unwrap_or_default();
            } else if n == "table" || opt_matches(n, "table", 3) {
                c.table = true;
                c.table_opt = opt.inner.clone();
            } else if opt_matches(n, "notable", 4) {
                c.notable = true;
            } else if opt_matches(n, "saving", 3) {
                return Err("option saving() is not yet supported".into());
            } else if opt_matches(n, "cluster", 4) {
                c.cluster = true;
            } else if opt_matches(n, "init", 4) {
                c.init = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0]);
            } else if opt_matches(n, "iterate", 4) {
                c.iterate = parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0];
            } else if opt_matches(n, "ftolerance", 4) {
                c.ftolerance = parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0];
            } else if opt_matches(n, "tolerance", 3) {
                c.tolerance = parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0];
            }
        }
        if power_opt_given && beta_opt_given {
            return Err("options power() and beta() may not be combined".into());
        }
        Ok(c)
    }

    pub fn solver_opts(&self) -> SolverOpts {
        SolverOpts {
            max_iter: (self.iterate.round().max(1.0) as usize).min(100_000),
            tol: self.tolerance.max(1e-15),
            ftol: self.ftolerance.max(1e-15),
            init: self.init,
        }
    }

    pub fn apply_common(&self, res: &mut PssResult) {
        res.graph = self.graph;
        res.graph_opts = self.graph_opts.clone();
        res.table_requested = self.table;
        res.notable = self.notable;
        res.table_opt = self.table_opt.clone();
        res.nfractional = self.nfractional;
        res.onesided = self.onesided;
        if res.direction.is_empty() || self.direction_given {
            res.direction = self.direction.clone();
        }
        res.macros.push(("direction".into(), res.direction.clone()));
        res.macros.push(("type".into(), res.typ.clone()));
        res.macros.push(("method".into(), res.method.clone()));
        if self.cluster {
            res.crd = true;
            res.macros.push(("design".into(), "CRD".into()));
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct DirectionTracker {
    pub seen_upper: bool,
    pub seen_lower: bool,
}

impl DirectionTracker {
    pub fn record(&mut self, dir_upper: bool) {
        if dir_upper {
            self.seen_upper = true;
        } else {
            self.seen_lower = true;
        }
    }

    pub fn apply(
        &self,
        res: &mut PssResult,
        c: &Common,
        hyp_two: &str,
        hyp_upper: &str,
        hyp_lower: &str,
    ) {
        if !c.onesided {
            res.hypothesis = hyp_two.to_string();
            res.direction = if c.direction_given {
                c.direction.clone()
            } else if self.seen_lower && !self.seen_upper {
                "lower".into()
            } else {
                "upper".into()
            };
        } else if c.direction_given {
            res.direction = c.direction.clone();
            res.hypothesis = if c.direction == "lower" {
                hyp_lower.to_string()
            } else {
                hyp_upper.to_string()
            };
        } else if self.seen_lower && !self.seen_upper {
            res.direction = "lower".into();
            res.hypothesis = hyp_lower.to_string();
        } else if self.seen_upper && !self.seen_lower {
            res.direction = "upper".into();
            res.hypothesis = hyp_upper.to_string();
        } else {
            // Mixed-sign multi-scenario one-sided run: keep a neutral header.
            res.direction = "upper".into();
            res.hypothesis = hyp_two.to_string();
        }
    }
}

pub fn opt_f64_list(opts: &[Opt], names: &[&str]) -> Result<Option<Vec<f64>>, String> {
    if let Some(opt) = find_opt(opts, names) {
        Ok(Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?))
    } else {
        Ok(None)
    }
}

pub fn opt_f64_list_spec(opts: &[Opt], specs: &[(&str, usize)]) -> Result<Option<Vec<f64>>, String> {
    if let Some(opt) = find_opt_spec(opts, specs) {
        Ok(Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?))
    } else {
        Ok(None)
    }
}

pub fn opt_str(opts: &[Opt], names: &[&str]) -> Option<String> {
    find_opt(opts, names).map(|o| {
        o.inner
            .as_deref()
            .unwrap_or("")
            .trim()
            .to_ascii_lowercase()
    })
}

pub fn opt_str_spec(opts: &[Opt], specs: &[(&str, usize)]) -> Option<String> {
    find_opt_spec(opts, specs).map(|o| {
        o.inner
            .as_deref()
            .unwrap_or("")
            .trim()
            .to_ascii_lowercase()
    })
}

pub fn has_opt(opts: &[Opt], names: &[&str]) -> bool {
    find_opt(opts, names).is_some()
}

pub fn has_opt_spec(opts: &[Opt], specs: &[(&str, usize)]) -> bool {
    find_opt_spec(opts, specs).is_some()
}

pub fn has_opt_in(opts: &[Opt], names: &[&str]) -> bool {
    find_opt(opts, names).is_some()
}

pub fn parse_positional(args: &str) -> Vec<String> {
    crate::pss::parse::split_words_balanced(args)
}

/// Build a simple single-row result with standard study/result fields.
pub fn base_result(title: &str, subtitle: &str, hypothesis: &str, method: &str) -> PssResult {
    PssResult {
        title: title.to_string(),
        subtitle: subtitle.to_string(),
        hypothesis: hypothesis.to_string(),
        method: method.to_string(),
        int_cols: [
            "N", "N1", "N2", "K", "K1", "K2", "M", "M1", "M2", "N_g", "N_r", "N_c", "N_rep",
            "ntested", "ncontrol", "ngroups", "nrepeated",
        ]
        .into_iter()
        .map(|s| s.to_string())
        .collect::<HashSet<_>>(),
        ..Default::default()
    }
}
