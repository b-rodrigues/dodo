//! Shared option handling for power/ciwidth methods.

use std::collections::{HashMap, HashSet};

use crate::pss::parse::{find_opt, parse_numlist, prefix_match, split_main_opts, split_opts, Opt};
use crate::pss::result::{CustomTable, PssResult, PssRow};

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
    pub saving: Option<String>,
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
            saving: None,
            cluster: false,
            init: None,
            iterate: 500.0,
            tolerance: 1e-12,
            ftolerance: 1e-12,
        };
        for opt in opts {
            let n = opt.name.as_str();
            if prefix_match(n, "alpha") || n == "a" {
                c.alpha = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
            } else if prefix_match(n, "power") || n == "p" {
                c.power = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                c.power_given = true;
            } else if prefix_match(n, "beta") {
                let b = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                c.power = b.into_iter().map(|x| 1.0 - x).collect();
                c.beta_given = true;
                c.power_given = true;
            } else if n == "n" || prefix_match(n, "n(") {
                c.n = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?);
            } else if n == "n1" {
                c.n1 = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?);
            } else if n == "n2" {
                c.n2 = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?);
            } else if prefix_match(n, "nratio") {
                c.nratio = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
                c.nratio_given = true;
            } else if prefix_match(n, "compute") {
                let inner = opt.inner.as_deref().unwrap_or("").trim().to_ascii_lowercase();
                if inner == "n1" || inner == "n2" || inner == "k1" || inner == "k2" {
                    c.compute = Some(inner);
                } else {
                    return Err(format!("invalid compute({inner})"));
                }
            } else if prefix_match(n, "nfractional") {
                c.nfractional = true;
            } else if prefix_match(n, "onesided") || n == "one" {
                c.onesided = true;
            } else if prefix_match(n, "direction") {
                let inner = opt.inner.as_deref().unwrap_or("").trim().to_ascii_lowercase();
                if inner == "upper" || inner == "lower" {
                    c.direction = inner;
                    c.direction_given = true;
                } else {
                    return Err(format!("invalid direction({inner})"));
                }
            } else if prefix_match(n, "parallel") {
                c.parallel = true;
            } else if prefix_match(n, "graph") {
                c.graph = true;
                c.graph_opts = opt.inner.clone().unwrap_or_default();
            } else if n == "table" {
                c.table = true;
                c.table_opt = opt.inner.clone();
            } else if prefix_match(n, "notable") {
                c.notable = true;
            } else if prefix_match(n, "saving") {
                c.saving = Some(opt.inner.clone().unwrap_or_default());
            } else if prefix_match(n, "cluster") {
                c.cluster = true;
            } else if prefix_match(n, "init") {
                c.init = Some(parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0]);
            } else if prefix_match(n, "iterate") {
                c.iterate = parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0];
            } else if prefix_match(n, "tolerance") && !prefix_match(n, "ftolerance") {
                c.tolerance = parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0];
            } else if prefix_match(n, "ftolerance") {
                c.ftolerance = parse_numlist(opt.inner.as_deref().unwrap_or(""))?[0];
            }
        }
        Ok(c)
    }

    pub fn direction_two_sided(&self) -> bool {
        !self.onesided
    }

    pub fn apply_common(&self, res: &mut PssResult) {
        res.graph = self.graph;
        res.graph_opts = self.graph_opts.clone();
        res.table_requested = self.table;
        res.notable = self.notable;
        res.table_opt = self.table_opt.clone();
        res.nfractional = self.nfractional;
        res.onesided = self.onesided;
        res.direction = self.direction.clone();
        res.macros.push(("direction".into(), self.direction.clone()));
        res.macros.push(("type".into(), res.typ.clone()));
        res.macros.push(("method".into(), res.method.clone()));
        if self.cluster {
            res.crd = true;
            res.macros.push(("design".into(), "CRD".into()));
        }
    }
}

pub fn opt_f64(opts: &[Opt], names: &[&str], default: f64) -> Result<f64, String> {
    if let Some(opt) = find_opt(opts, names) {
        let vals = parse_numlist(opt.inner.as_deref().unwrap_or(""))?;
        Ok(*vals.last().unwrap_or(&default))
    } else {
        Ok(default)
    }
}

pub fn opt_f64_list(opts: &[Opt], names: &[&str]) -> Result<Option<Vec<f64>>, String> {
    if let Some(opt) = find_opt(opts, names) {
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

pub fn has_opt(opts: &[Opt], names: &[&str]) -> bool {
    find_opt(opts, names).is_some()
}

pub fn parse_args_numlists(args: &str) -> Result<Vec<(String, Vec<f64>)>, String> {
    // Parenthesized command arguments can be numlists; arguments may also be matrices
    // or expressions. Return numeric numlists for those that parse.
    let mut out = Vec::new();
    for (i, tok) in crate::pss::parse::split_words_balanced(args).into_iter().enumerate() {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        let vals = parse_numlist(t)?;
        out.push((format!("arg{}", i), vals));
    }
    Ok(out)
}

pub fn parse_positional(args: &str) -> Vec<String> {
    crate::pss::parse::split_words_balanced(args)
}

/// Build a simple single-row result with standard study/result fields.
pub fn base_result(title: &str, subtitle: &str, hypothesis: &str, method: &str) -> PssResult {
    let mut r = PssResult::default();
    r.title = title.to_string();
    r.subtitle = subtitle.to_string();
    r.hypothesis = hypothesis.to_string();
    r.method = method.to_string();
    r.int_cols = [
        "N", "N1", "N2", "K", "K1", "K2", "M", "M1", "M2", "N_g", "N_r", "N_c", "N_rep",
        "ntested", "ncontrol", "ngroups", "nrepeated",
    ]
    .into_iter()
    .map(|s| s.to_string())
    .collect::<HashSet<_>>();
    r
}

pub fn add_common_cols(row: &mut PssRow, alpha: f64, power: f64) {
    row.put("alpha", alpha);
    row.put("power", power);
    row.put("beta", 1.0 - power);
}

pub fn result_kind_title(prefix: &str, suffix: &str) -> String {
    format!("{prefix} {suffix}")
}

pub fn heading_for(mode: &str, ci: bool) -> (&'static str, &'static str) {
    if ci {
        match mode {
            "sample" => ("Study parameters:", "Estimated sample size:"),
            "probwidth" => ("Study parameters:", "Estimated probability of CI width:"),
            "width" => ("Study parameters:", "Estimated CI width:"),
            _ => ("Study parameters:", "Estimate:"),
        }
    } else {
        match mode {
            "sample" => ("Study parameters:", "Estimated sample size:"),
            "power" => ("Study parameters:", "Estimated power:"),
            "effect" => ("Study parameters:", "Estimated effect size:"),
            _ => ("Study parameters:", "Estimate:"),
        }
    }
}

pub fn has_opt_in(opts: &[Opt], names: &[&str]) -> bool {
    find_opt(opts, names).is_some()
}

pub fn opt_inner(opts: &[Opt], names: &[&str]) -> Option<String> {
    find_opt(opts, names).and_then(|o| o.inner.clone())
}
