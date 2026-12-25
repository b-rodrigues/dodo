use super::*;

/// Policy controlling which `vce(...)` modes a command accepts when parsed via
/// [`ParsedOptions::parse_vce`].
#[derive(Debug, Clone, Copy)]
pub(super) struct VcePolicy {
    pub(super) allow_ols: bool,
    pub(super) allow_oim: bool,
    pub(super) allow_cluster: bool,
    pub(super) allow_hc: bool,
    pub(super) allow_bootstrap: bool,
}

impl VcePolicy {
    pub(super) const OLS_ROBUST: Self = Self {
        allow_ols: true,
        allow_oim: false,
        allow_cluster: false,
        allow_hc: false,
        allow_bootstrap: false,
    };
    pub(super) const OLS: Self = Self {
        allow_ols: true,
        allow_oim: false,
        allow_cluster: true,
        allow_hc: false,
        allow_bootstrap: false,
    };
    pub(super) const OLS_HC: Self = Self {
        allow_ols: true,
        allow_oim: false,
        allow_cluster: true,
        allow_hc: true,
        allow_bootstrap: false,
    };
    pub(super) const OLS_HC_BOOT: Self = Self {
        allow_ols: true,
        allow_oim: false,
        allow_cluster: true,
        allow_hc: true,
        allow_bootstrap: true,
    };
    pub(super) const MLE: Self = Self {
        allow_ols: false,
        allow_oim: true,
        allow_cluster: true,
        allow_hc: false,
        allow_bootstrap: false,
    };
}

pub(super) const NOCONSTANT_ALIASES: &[&str] = &[
    "noconstant",
    "noconstan",
    "noconsta",
    "noconst",
    "nocons",
    "nocon",
    "noco",
    "noc",
];

pub(super) fn is_noconstant_opt(tok: &str) -> bool {
    NOCONSTANT_ALIASES
        .iter()
        .any(|a| tok.eq_ignore_ascii_case(a))
}

/// Shared Stata option parser that tracks which tokens have been consumed and
/// rejects any unconsumed option loudly via [`ParsedOptions::finish`] (rc 198).
///
/// Using a single parser ensures option aliases (`or`, `nocons`, `robust`/`r`,
/// `cluster`/`cl`, `vce(...)`, `level`/`l`) behave consistently across commands
/// instead of drifting between duplicated per-command loops.
pub(super) struct ParsedOptions {
    cmd: String,
    tokens: Vec<String>,
    consumed: Vec<bool>,
}

impl ParsedOptions {
    pub(super) fn parse(cmd: &str, raw_options: &str) -> Self {
        let tokens = split_option_tokens(raw_options);
        let consumed = vec![false; tokens.len()];
        Self {
            cmd: cmd.to_string(),
            tokens,
            consumed,
        }
    }

    /// Consume a bare flag matching any name in `names` (case-insensitive).
    /// Returns `true` if at least one matching token was present.
    pub(super) fn flag(&mut self, names: &[&str]) -> bool {
        let mut found = false;
        for (i, tok) in self.tokens.iter().enumerate() {
            if !self.consumed[i] && names.iter().any(|n| tok.eq_ignore_ascii_case(n)) {
                self.consumed[i] = true;
                found = true;
            }
        }
        found
    }

    /// Explicitly accept a display/no-op compatibility flag without changing
    /// estimation results (e.g., `nolog`, `coef`).
    pub(super) fn accept_flag(&mut self, names: &[&str]) {
        let _ = self.flag(names);
    }

    /// Consume a parenthesised option `name(inner)` matching any alias in `names`.
    /// Returns the last matching inner value (trimmed by `parse_paren_option`).
    pub(super) fn value(&mut self, names: &[&str]) -> Option<String> {
        let mut last = None;
        for (i, tok) in self.tokens.iter().enumerate() {
            if !self.consumed[i] {
                if let Some(inner) = parse_paren_option(tok, names) {
                    self.consumed[i] = true;
                    last = Some(inner);
                }
            }
        }
        last
    }

    /// Explicitly accept a parenthesised option handled elsewhere (e.g., `level(#)`
    /// validated centrally in `Interpreter::exec_command`).
    pub(super) fn accept_value(&mut self, names: &[&str]) {
        let _ = self.value(names);
    }

    /// Consume and parse `value(names)` as `f64`, returning rc 198 on parse error.
    pub(super) fn value_f64(&mut self, names: &[&str]) -> Result<Option<f64>, String> {
        match self.value(names) {
            None => Ok(None),
            Some(inner) => inner
                .trim()
                .parse::<f64>()
                .map(Some)
                .map_err(|_| rc_err(198, format!("invalid {}({inner})", names[0]))),
        }
    }

    /// Consume and parse `value(names)` as `usize`, returning rc 198 on parse error.
    pub(super) fn value_usize(&mut self, names: &[&str]) -> Result<Option<usize>, String> {
        match self.value(names) {
            None => Ok(None),
            Some(inner) => inner
                .trim()
                .parse::<usize>()
                .map(Some)
                .map_err(|_| rc_err(198, format!("invalid {}({inner})", names[0]))),
        }
    }

    /// Parse `robust`/`r`, `cluster(var)`/`cl(var)`, and `vce(...)` according to
    /// `policy`. Returns `(Some(mode), None)`, `(None, Some(bootstrap_opts))`,
    /// or `(None, None)` when no VCE option was supplied.
    pub(super) fn parse_vce_ex(
        &mut self,
        policy: VcePolicy,
    ) -> Result<(Option<VceMode>, Option<String>), String> {
        let mut vce: Option<VceMode> = None;
        let mut boot_opts: Option<String> = None;
        for (i, tok) in self.tokens.iter().enumerate() {
            if self.consumed[i] {
                continue;
            }
            if tok.eq_ignore_ascii_case("robust") || tok.eq_ignore_ascii_case("r") {
                self.consumed[i] = true;
                vce = Some(VceMode::Robust);
            } else if let Some(inner) = parse_paren_option(tok, &["cluster", "cl"]) {
                if !policy.allow_cluster {
                    return Err(rc_err(
                        198,
                        format!("{} cluster() is not implemented", self.cmd),
                    ));
                }
                self.consumed[i] = true;
                let cvar = inner.trim();
                if cvar.is_empty() {
                    return Err(rc_err(198, "cluster() requires a cluster variable name"));
                }
                vce = Some(VceMode::Cluster(cvar.to_string()));
            } else if let Some(inner) = parse_paren_option(tok, &["vce"]) {
                self.consumed[i] = true;
                let (vtype_raw, vrest) = split_word(inner.trim());
                let vtype = vtype_raw.trim_end_matches(',').to_ascii_lowercase();
                let vrest_clean = vrest.trim().trim_start_matches(',').trim();
                match vtype.as_str() {
                    "ols" | "conventional" | "unadjusted" if policy.allow_ols => {
                        vce = Some(VceMode::Ols);
                    }
                    "oim" | "eim" if policy.allow_oim => {
                        vce = Some(VceMode::Oim);
                    }
                    "robust" | "r" => {
                        vce = Some(VceMode::Robust);
                    }
                    "hc1" if policy.allow_hc => {
                        vce = Some(VceMode::Robust);
                    }
                    "hc2" if policy.allow_hc => {
                        vce = Some(VceMode::Hc2);
                    }
                    "hc3" if policy.allow_hc => {
                        vce = Some(VceMode::Hc3);
                    }
                    "bootstrap" | "boot" | "bs" if policy.allow_bootstrap => {
                        boot_opts = Some(vrest_clean.to_string());
                    }
                    "cluster" | "cl" if policy.allow_cluster => {
                        if vrest_clean.is_empty() {
                            return Err(rc_err(198, "vce(cluster) requires a cluster variable name"));
                        }
                        vce = Some(VceMode::Cluster(vrest_clean.to_string()));
                    }
                    other => {
                        return Err(rc_err(
                            198,
                            format!("{} vce({other}) is not implemented", self.cmd),
                        ));
                    }
                }
            }
        }
        Ok((vce, boot_opts))
    }

    /// Convenience wrapper for commands that do not accept `vce(bootstrap)`.
    pub(super) fn parse_vce(&mut self, policy: VcePolicy) -> Result<Option<VceMode>, String> {
        let (vce, _) = self.parse_vce_ex(policy)?;
        Ok(vce)
    }

    /// Fail loudly (rc 198) if any option token was not consumed.
    pub(super) fn finish(self) -> Result<(), String> {
        for (tok, used) in self.tokens.into_iter().zip(self.consumed) {
            if !used {
                return Err(rc_err(
                    198,
                    format!("{} option is not implemented: {tok}", self.cmd),
                ));
            }
        }
        Ok(())
    }
}
