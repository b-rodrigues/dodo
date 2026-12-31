use super::*;
use crate::mi::rubin::{
    compute_mcerror, mi_wald_test, rubin_full, MiEstCache, RubinFull, SterEst, SterFile,
};
use crate::output::println;

fn resolve_ster_path(cwd: &std::path::Path, raw: &str) -> std::path::PathBuf {
    let cleaned = raw.trim().trim_matches('"').trim_matches('\'');
    let p = std::path::PathBuf::from(cleaned);
    let p = if p.is_absolute() { p } else { cwd.join(p) };
    if p.extension().is_none() {
        p.with_extension("ster")
    } else {
        p
    }
}

fn kind_to_label(k: ModelKind) -> (&'static str, &'static str, &'static str) {
    match k {
        ModelKind::Ols => ("regress", "Linear regression", "OLS"),
        ModelKind::Areg => ("areg", "Linear regression, absorbing indicators", "OLS"),
        ModelKind::Logit => ("logit", "Logistic regression", "OIM"),
        ModelKind::Probit => ("probit", "Probit regression", "OIM"),
        ModelKind::Cloglog => ("cloglog", "Complementary log-log regression", "OIM"),
        ModelKind::Poisson => ("poisson", "Poisson regression", "OIM"),
        ModelKind::Nbreg => ("nbreg", "Negative binomial regression", "OIM"),
        ModelKind::Ologit => ("ologit", "Ordered logistic regression", "OIM"),
        ModelKind::Oprobit => ("oprobit", "Ordered probit regression", "OIM"),
        ModelKind::Mlogit => ("mlogit", "Multinomial logistic regression", "OIM"),
        ModelKind::Stcox => ("stcox", "Cox regression: Breslow method for ties", "OIM"),
        ModelKind::Tobit => ("tobit", "Tobit regression", "OIM"),
        ModelKind::Heckman => ("heckman", "Heckman selection model", "OIM"),
        ModelKind::Mixed => ("mixed", "Mixed-effects ML regression", "OIM"),
        ModelKind::Clogit => ("clogit", "Conditional (fixed-effects) logistic", "OIM"),
        ModelKind::IvRegress => ("ivregress", "Instrumental variables regression", "OLS"),
        ModelKind::Rreg => ("rreg", "Robust regression", "OLS"),
        ModelKind::Qreg => ("qreg", "Quantile regression", "OIM"),
    }
}

/// Parse leading parenthesized transformation specs: `(name: expr) (expr2)`.
fn parse_transform_specs(raw: &str) -> (Vec<(String, String)>, String) {
    let mut specs = Vec::new();
    let bytes = raw.as_bytes();
    let mut i = 0usize;
    let mut auto_idx = 1usize;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'(' {
            break;
        }
        let start = i + 1;
        let mut depth = 1usize;
        i += 1;
        while i < bytes.len() && depth > 0 {
            if bytes[i] == b'(' {
                depth += 1;
            } else if bytes[i] == b')' {
                depth -= 1;
            }
            i += 1;
        }
        let inner = raw[start..i.saturating_sub(1)].trim();
        if let Some((nm, ex)) = inner.split_once(':') {
            let name = nm.trim().to_string();
            let expr = ex.trim().to_string();
            if !name.is_empty() && !expr.is_empty() {
                specs.push((name, expr));
            }
        } else if !inner.is_empty() {
            specs.push((format!("_nl_{auto_idx}"), inner.to_string()));
            auto_idx += 1;
        }
    }
    (specs, raw[i..].trim().to_string())
}

/// Substitute `_b[name]`, `_b[eq:name]`, and `[eq]_b[name]` references in `expr` using parameter slice `b`.
/// Exact full-name matches take precedence; bare names without `:` fall back to the first equation match.
pub(super) fn substitute_coef_refs(
    expr: &str,
    param_names: &[String],
    b: &[f64],
) -> Result<String, String> {
    let mut out = String::with_capacity(expr.len() + 32);
    let bytes = expr.as_bytes();
    let mut i = 0usize;
    let mut in_q = false;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            in_q = !in_q;
            out.push('"');
            i += 1;
            continue;
        }
        if !in_q {
            // Optional `[eq]_b[name]` syntax
            let (eq_prefix, b_start) = if bytes[i] == b'[' {
                if let Some(close_rel) = expr[i + 1..].find(']') {
                    let after_br = i + 1 + close_rel + 1;
                    if expr[after_br..].starts_with("_b[") {
                        let eq = expr[i + 1..i + 1 + close_rel].trim();
                        (Some(eq), Some(after_br))
                    } else {
                        (None, None)
                    }
                } else {
                    (None, None)
                }
            } else if expr[i..].starts_with("_b[") {
                (None, Some(i))
            } else {
                (None, None)
            };

            if let Some(bs) = b_start {
                let start = bs + 3;
                let Some(end_rel) = expr[start..].find(']') else {
                    return Err(format!("unclosed _b[ in expression: {expr}"));
                };
                let raw_key = expr[start..start + end_rel].trim();
                let full_key = if let Some(eq) = eq_prefix {
                    if !eq.is_empty() && !raw_key.contains(':') {
                        format!("{eq}:{raw_key}")
                    } else {
                        raw_key.to_string()
                    }
                } else {
                    raw_key.to_string()
                };
                let idx = param_names
                    .iter()
                    .position(|n| n == &full_key)
                    .or_else(|| {
                        if !full_key.contains(':') {
                            let suffix = format!(":{full_key}");
                            param_names.iter().position(|n| n.ends_with(&suffix))
                        } else {
                            None
                        }
                    })
                    .ok_or_else(|| {
                        format!("parameter '{full_key}' not found in estimation results")
                    })?;
                let val = b[idx];
                if val < 0.0 {
                    out.push_str(&format!("({val:.16e})"));
                } else {
                    out.push_str(&format!("{val:.16e}"));
                }
                i = start + end_rel + 1;
                continue;
            }
        }
        let ch = expr[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    Ok(out)
}

/// Evaluate a scalar coefficient expression containing `_b[name]` / `[eq]_b[name]` references.
fn eval_coef_expr(expr: &str, param_names: &[String], b: &[f64]) -> Result<f64, String> {
    let out = substitute_coef_refs(expr, param_names, b)?;
    let env = crate::expression::EvalEnv::scalar("", std::path::Path::new("."));
    crate::expression::evaluate(&out, &env)?
        .as_number()
        .ok_or_else(|| format!("expression did not evaluate to a finite number: {expr}"))
}

/// Evaluate named transformations and delta-method variance matrix `U_m = J V_m J'` for one imputation.
#[allow(clippy::needless_range_loop)]
fn eval_transforms_delta(
    exprs: &[(String, String)],
    param_names: &[String],
    b: &[f64],
    vcov: &[Vec<f64>],
) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let k_q = exprs.len();
    let k_p = param_names.len();
    let mut q_vals = Vec::with_capacity(k_q);
    let mut jac = vec![vec![0.0; k_p]; k_q];

    for (qi, (_, ex)) in exprs.iter().enumerate() {
        let f0 = eval_coef_expr(ex, param_names, b)?;
        q_vals.push(f0);
        for j in 0..k_p {
            let h = 1e-6 * b[j].abs().max(1.0);
            let mut bp = b.to_vec();
            let mut bm = b.to_vec();
            bp[j] += h;
            bm[j] -= h;
            let fp = eval_coef_expr(ex, param_names, &bp)?;
            let fm = eval_coef_expr(ex, param_names, &bm)?;
            jac[qi][j] = (fp - fm) / (2.0 * h);
        }
    }
    let mut u_q = vec![vec![0.0; k_q]; k_q];
    for i in 0..k_q {
        for j in 0..k_q {
            let mut s = 0.0;
            for a in 0..k_p {
                if jac[i][a] == 0.0 {
                    continue;
                }
                for c in 0..k_p {
                    if jac[j][c] == 0.0 {
                        continue;
                    }
                    s += jac[i][a] * vcov[a][c] * jac[j][c];
                }
            }
            u_q[i][j] = s;
        }
    }
    Ok((q_vals, u_q))
}

#[derive(Debug, Default)]
struct MiEstOpts {
    post: bool,
    nosmall: Option<bool>,
    ufmitest: Option<bool>,
    mcerror: bool,
    citable: bool,
    nocitable: bool,
    dftable: bool,
    vartable: bool,
    nocoef: bool,
    notrcoef: bool,
    noheader: bool,
    notable: bool,
    nolegend: bool,
    cmdlegend: bool,
    dots: bool,
    noisily: bool,
    errorok: bool,
    esampvaryok: bool,
    noupdate: bool,
    showimputations: bool,
    level: Option<f64>,
    df_override: Option<f64>,
    nimp_opt: Option<usize>,
    imp_list: Option<Vec<usize>>,
    est_list: Option<Vec<usize>>,
    saving: Option<(String, bool)>,
    esample_var: Option<String>,
    eform_label: Option<Option<String>>,
}

fn parse_mi_est_opts(options: &str, max_m: usize) -> Result<MiEstOpts, String> {
    let mut o = MiEstOpts::default();
    for opt in split_option_tokens(options) {
        if opt.eq_ignore_ascii_case("post") {
            o.post = true;
        } else if opt.eq_ignore_ascii_case("nosmall") {
            o.nosmall = Some(true);
        } else if opt.eq_ignore_ascii_case("ufmitest") {
            o.ufmitest = Some(true);
        } else if opt.eq_ignore_ascii_case("mcerror") || opt.eq_ignore_ascii_case("mce") {
            o.mcerror = true;
        } else if opt.eq_ignore_ascii_case("citable") {
            o.citable = true;
        } else if opt.eq_ignore_ascii_case("nocitable") || opt.eq_ignore_ascii_case("nocit") {
            o.nocitable = true;
        } else if opt.eq_ignore_ascii_case("dftable") || opt.eq_ignore_ascii_case("dft") {
            o.dftable = true;
        } else if opt.eq_ignore_ascii_case("vartable") || opt.eq_ignore_ascii_case("vart") {
            o.vartable = true;
        } else if opt.eq_ignore_ascii_case("nocoef") {
            o.nocoef = true;
        } else if opt.eq_ignore_ascii_case("notrcoef") {
            o.notrcoef = true;
        } else if opt.eq_ignore_ascii_case("noheader") {
            o.noheader = true;
        } else if opt.eq_ignore_ascii_case("notable") {
            o.notable = true;
        } else if opt.eq_ignore_ascii_case("nolegend") || opt.eq_ignore_ascii_case("nocmdlegend") {
            o.nolegend = true;
        } else if opt.eq_ignore_ascii_case("cmdlegend") {
            o.cmdlegend = true;
        } else if opt.eq_ignore_ascii_case("dots") {
            o.dots = true;
        } else if opt.eq_ignore_ascii_case("noisily") || opt.eq_ignore_ascii_case("noi") {
            o.noisily = true;
        } else if opt.eq_ignore_ascii_case("errorok") {
            o.errorok = true;
        } else if opt.eq_ignore_ascii_case("esampvaryok") {
            o.esampvaryok = true;
        } else if opt.eq_ignore_ascii_case("showimputations") {
            o.showimputations = true;
        } else if opt.eq_ignore_ascii_case("or") {
            o.eform_label = Some(Some("Odds ratio".to_string()));
        } else if opt.eq_ignore_ascii_case("hr") {
            o.eform_label = Some(Some("Haz. ratio".to_string()));
        } else if opt.eq_ignore_ascii_case("nohr") {
            o.eform_label = Some(None);
        } else if opt.eq_ignore_ascii_case("irr") {
            o.eform_label = Some(Some("IRR".to_string()));
        } else if opt.eq_ignore_ascii_case("rrr") {
            o.eform_label = Some(Some("RRR".to_string()));
        } else if opt.eq_ignore_ascii_case("eform") {
            o.eform_label = Some(Some("exp(b)".to_string()));
        } else if let Some(inner) = parse_paren_option(&opt, &["nimputations", "nimp", "ni"]) {
            o.nimp_opt = Some(
                inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid nimputations(): {inner}")))?,
            );
        } else if let Some(inner) = parse_paren_option(&opt, &["imputations", "imp"]) {
            o.imp_list = Some(parse_mi_numlist(&inner, max_m)?);
        } else if let Some(inner) = parse_paren_option(&opt, &["estimations", "est"]) {
            o.est_list = Some(parse_mi_numlist(&inner, max_m)?);
        } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
            let lv = inner
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid level(): {inner}")))?;
            o.level = Some(lv);
        } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
            let dfv = inner
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid df(): {inner}")))?;
            o.df_override = Some(dfv);
        } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
            let (fn_part, fo) = split_comma(&inner);
            let rep = split_option_tokens(fo)
                .iter()
                .any(|x| x.eq_ignore_ascii_case("replace"));
            o.saving = Some((fn_part.trim().trim_matches('"').to_string(), rep));
        } else if let Some(inner) = parse_paren_option(&opt, &["esample"]) {
            o.esample_var = Some(inner.trim().to_string());
        } else if opt.eq_ignore_ascii_case("noupdate") || opt.eq_ignore_ascii_case("noup") {
            o.noupdate = true;
        } else if opt.eq_ignore_ascii_case("cmdok")
            || opt.eq_ignore_ascii_case("nowarning")
            || opt.eq_ignore_ascii_case("noerrnotes")
            || opt.eq_ignore_ascii_case("variance")
            || opt.eq_ignore_ascii_case("stddeviations")
            || opt.eq_ignore_ascii_case("coeflegend")
            || opt.eq_ignore_ascii_case("nocnsreport")
            || opt.eq_ignore_ascii_case("nogroup")
        {
            // accepted display/compatibility options
        } else if !opt.trim().is_empty() {
            return Err(rc_err(
                198,
                format!("mi estimate option not implemented: {opt}"),
            ));
        }
    }
    Ok(o)
}

fn print_mi_est_header(
    title: &str,
    wvce: &str,
    dep_or_note: &str,
    m: usize,
    n_obs: usize,
    df_c: Option<f64>,
    nosmall: bool,
    ufmitest: bool,
    rubin: &RubinFull,
    wald: Option<&crate::mi::rubin::MiWaldResult>,
    is_transform: bool,
) {
    if is_transform {
        println!(
            "{:<42} Average RVI   = {:>10.4}",
            "Transformations", rubin.rvi_avg
        );
    } else {
        println!(
            "{:<42} Imputations   = {:>10}",
            "Multiple-imputation estimates", m
        );
        println!("{:<42} Number of obs = {:>10}", title, n_obs);
        println!("{:<42} Average RVI   = {:>10.4}", "", rubin.rvi_avg);
    }
    println!("{:<42} Largest FMI   = {:>10.4}", "", rubin.fmi_max);
    let df_adj = if !nosmall && df_c.is_some() {
        "Small sample"
    } else {
        "Large sample"
    };
    if let Some(dfc) = df_c.filter(|_| !nosmall) {
        println!("{:<42} Complete DF   = {:>10.0}", "", dfc);
    }
    println!(
        "DF adjustment: {:<27} DF:     min   = {:>10.2}",
        df_adj, rubin.df_min
    );
    println!("{:<42}         avg   = {:>10.2}", "", rubin.df_avg);
    println!("{:<42}         max   = {:>10.2}", "", rubin.df_max);
    if !is_transform {
        if let Some(w) = wald {
            let mt = if ufmitest {
                "Unrestricted FMI"
            } else {
                "Equal FMI"
            };
            println!(
                "Model F test:  {:<27} F({:>3},{:>7.1}) = {:>10.2}",
                mt, w.df_m, w.df_r, w.f_stat
            );
            println!(
                "Within VCE type: {:<25} Prob > F      = {:>10.4}",
                wvce, w.p_val
            );
        } else {
            println!("Within VCE type: {wvce}");
        }
    } else {
        println!("Within VCE type: {wvce}");
    }
    if !dep_or_note.is_empty() {
        println!("{dep_or_note}");
    }
}

fn is_excluded_from_modeltest(name: &str) -> bool {
    if name == "_cons" || name.ends_with(":_cons") || name.starts_with('/') {
        return true;
    }
    let bare = name.rsplit_once(':').map_or(name, |(_, b)| b);
    if bare == "_cons"
        || matches!(
            bare,
            "lnsigma" | "sigma" | "lnalpha" | "alpha" | "lndelta" | "delta" | "athrho" | "lnphi"
        )
    {
        return true;
    }
    if let Some(rest) = bare
        .strip_prefix("_cut")
        .or_else(|| bare.strip_prefix("cut"))
    {
        if !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()) {
            return true;
        }
    }
    false
}

fn print_mi_tables(
    depvar: &str,
    rubin: &RubinFull,
    mce: Option<&crate::mi::rubin::MiMcError>,
    opts: &MiEstOpts,
    level: f64,
    eform_label: Option<&str>,
) {
    if opts.notable {
        return;
    }
    let show_ci = !(opts.dftable && !opts.citable || opts.nocitable);
    let show_var = opts.vartable;
    let show_df = opts.dftable;

    if show_ci {
        let coef_hdr = eform_label.unwrap_or("Coefficient");
        println!("------------------------------------------------------------------------------");
        println!(
            "{:>12} | {:>11} {:>10} {:>7} {:>7}    [{:.0}% conf. interval]",
            depvar, coef_hdr, "Std. err.", "t", "P>|t|", level
        );
        println!("-------------+----------------------------------------------------------------");
        for (i, name) in rubin.base.param_names.iter().enumerate() {
            let (b_disp, se_disp, lo_disp, hi_disp) = if eform_label.is_some() {
                let eb = rubin.base.b_mi[i].exp();
                (
                    eb,
                    eb * rubin.base.se_mi[i],
                    rubin.ci_lo[i].exp(),
                    rubin.ci_hi[i].exp(),
                )
            } else {
                (
                    rubin.base.b_mi[i],
                    rubin.base.se_mi[i],
                    rubin.ci_lo[i],
                    rubin.ci_hi[i],
                )
            };
            println!(
                "{name:>12} | {:>11.7} {:>10.7} {:>7.2} {:>7.3}  {:>11.7} {:>11.7}",
                b_disp, se_disp, rubin.t_mi[i], rubin.p_mi[i], lo_disp, hi_disp
            );
            if let Some(m) = mce {
                println!(
                    "{:>12} | {:>11.7} {:>10.7} {:>7.2} {:>7.3}  {:>11.7} {:>11.7}",
                    "", m.b[i], m.se[i], m.t[i], m.p[i], m.ci_lo[i], m.ci_hi[i]
                );
            }
        }
        println!("------------------------------------------------------------------------------");
        if mce.is_some() {
            println!("Note: Values displayed beneath estimates are Monte Carlo error estimates.");
        }
    }

    if show_df {
        let coef_hdr = eform_label.unwrap_or("Coefficient");
        println!("------------------------------------------------------------------------------");
        println!(
            "{:>12} | {:>11} {:>10} {:>7} {:>7} {:>10} {:>12}",
            depvar, coef_hdr, "Std. err.", "t", "P>|t|", "df", "% inc. se"
        );
        println!("-------------+----------------------------------------------------------------");
        for (i, name) in rubin.base.param_names.iter().enumerate() {
            let (b_disp, se_disp) = if eform_label.is_some() {
                let eb = rubin.base.b_mi[i].exp();
                (eb, eb * rubin.base.se_mi[i])
            } else {
                (rubin.base.b_mi[i], rubin.base.se_mi[i])
            };
            println!(
                "{name:>12} | {:>11.7} {:>10.7} {:>7.2} {:>7.3} {:>10.1} {:>12.2}",
                b_disp,
                se_disp,
                rubin.t_mi[i],
                rubin.p_mi[i],
                rubin.base.df_mi[i],
                rubin.pise_mi[i]
            );
            if let Some(m) = mce {
                println!(
                    "{:>12} | {:>11.7} {:>10.7} {:>7.2} {:>7.3} {:>10.1} {:>12.2}",
                    "", m.b[i], m.se[i], m.t[i], m.p[i], m.df[i], m.pise[i]
                );
            }
        }
        println!("------------------------------------------------------------------------------");
        if mce.is_some() {
            println!("Note: Values displayed beneath estimates are Monte Carlo error estimates.");
        }
    }

    if show_var {
        println!("Variance information");
        println!("------------------------------------------------------------------------------");
        println!(
            "{:>12} | {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
            "", "Within", "Between", "Total", "RVI", "FMI", "Rel. eff."
        );
        println!("-------------+----------------------------------------------------------------");
        for (i, name) in rubin.base.param_names.iter().enumerate() {
            println!(
                "{name:>12} | {:>10.6} {:>10.6} {:>10.6} {:>10.6} {:>10.6} {:>10.6}",
                rubin.base.w_mi[i][i],
                rubin.base.b_var_mi[i][i],
                rubin.base.v_mi[i][i],
                rubin.base.rvi_mi[i],
                rubin.base.fmi_mi[i],
                rubin.base.re_mi[i]
            );
            if let Some(m) = mce {
                println!(
                    "{:>12} | {:>10.6} {:>10.6} {:>10.6} {:>10.6} {:>10.6} {:>10.6}",
                    "", m.w[i], m.b_var[i], m.v[i], m.rvi[i], m.fmi[i], m.re[i]
                );
            }
        }
        println!("------------------------------------------------------------------------------");
        if mce.is_some() {
            println!("Note: Values displayed beneath estimates are Monte Carlo error estimates.");
        }
    }
}

impl Interpreter {
    pub(super) fn exec_mi_estimate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();

        // Case 1: `mi estimate [(exprs)] : est_cmd`
        if let Some(colon_pos) = find_top_level_char(trimmed, ':') {
            let _ = self.assert_mi_set()?;
            let prefix = trimmed[..colon_pos].trim();
            let est_cmd = trimmed[colon_pos + 1..].trim();
            let (exprs, after_exprs) = parse_transform_specs(prefix);
            let (_, opt_str) = split_comma(&after_exprs);
            let pre_opts = parse_mi_est_opts(opt_str, usize::MAX)?;
            if pre_opts.est_list.is_some() {
                return Err(rc_err(
                    198,
                    "estimations() is allowed only with mi estimate using",
                ));
            }
            if usize::from(pre_opts.imp_list.is_some())
                + usize::from(pre_opts.nimp_opt.is_some())
                > 1
            {
                return Err(rc_err(
                    198,
                    "only one of imputations() or nimputations() may be specified",
                ));
            }
            self.maybe_auto_update(pre_opts.noupdate, quiet)?;
            let total_m = self.detect_mi_m_count();
            if total_m < 2 {
                return Err(rc_err(198, "mi estimate requires at least 2 imputations"));
            }
            let opts = parse_mi_est_opts(opt_str, total_m)?;
            if let Some(ref evar) = opts.esample_var {
                if !matches!(self.mi.style, Some(MiStyle::Flong | MiStyle::Flongsep(_))) {
                    return Err(rc_err(198, "esample() requires flong or flongsep style"));
                }
                if is_mi_system_var(evar) {
                    return Err(rc_err(
                        198,
                        format!("esample() variable '{evar}' cannot be an MI system variable"),
                    ));
                }
                if self
                    .dataset
                    .as_ref()
                    .is_some_and(|ds| ds.variable_index(evar).is_some())
                {
                    return Err(rc_err(110, format!("variable {evar} already defined")));
                }
            }
            if let Some((ref sname, rep)) = opts.saving {
                let spath = resolve_ster_path(&self.cwd, sname);
                if spath.exists() && !rep {
                    return Err(rc_err(
                        602,
                        format!("file {} already exists", spath.display()),
                    ));
                }
            }
            let selected_m: Vec<usize> = if let Some(ref list) = opts.imp_list {
                list.clone()
            } else if let Some(ni) = opts.nimp_opt {
                (1..=ni.min(total_m)).collect()
            } else {
                (1..=total_m).collect()
            };
            if selected_m.len() < 2 {
                return Err(rc_err(198, "mi estimate requires at least 2 imputations"));
            }

            let saved_dataset = self.dataset.clone();
            let saved_mi = self.mi.clone();
            let style = self.mi.style.clone();
            let mut ests = Vec::with_capacity(selected_m.len());
            let mut df_c_min: Option<f64> = None;
            let mut cmd_name = String::new();
            let mut depvar = String::new();
            let mut title = String::new();
            let mut wvce = String::new();
            let mut prev_sample: Option<Vec<bool>> = None;
            let mut esampvary = false;
            let mut esamp_by_m: HashMap<usize, HashMap<i64, bool>> = HashMap::new();
            let mut last_fit_template: Option<FittedRegression> = None;

            if !quiet && opts.dots {
                println!("Imputations ({}):", selected_m.len());
            }
            for &m_num in &selected_m {
                self.dataset = saved_dataset.clone();
                let comp_ds = self.build_completed_dataset(m_num)?;
                let comp_id_col = comp_ds.variable_index("_mi_id");
                let comp_ids: Vec<i64> = (0..comp_ds.row_count())
                    .map(|r| {
                        comp_id_col
                            .and_then(|c| comp_ds.rows[r][c].as_number())
                            .map(|v| v.round() as i64)
                            .unwrap_or((r + 1) as i64)
                    })
                    .collect();
                self.dataset = Some(comp_ds);
                // Clear stale estimation state before each completed-data fit.
                self.last_regression = None;
                self.e_results.clear();
                self.e_matrices.clear();
                self.e_sample = None;
                let run_res = self.exec_command(est_cmd, !opts.noisily);
                if let Err(err) = run_res {
                    if opts.errorok {
                        ests.push(SterEst {
                            m_id: m_num,
                            n_obs: 0,
                            df_r: 0,
                            noconstant: false,
                            kind_name: String::new(),
                            param_names: Vec::new(),
                            terms: Vec::new(),
                            coefs: Vec::new(),
                            vcov: Vec::new(),
                            rc: crate::errors::error_to_rc(&err),
                            df_r_posted: None,
                            categories: Vec::new(),
                            base_outcome: None,
                            offset_col: None,
                            offset_is_log: false,
                            var_names: Vec::new(),
                            missing_offset_var: None,
                        });
                        continue;
                    }
                    self.dataset = saved_dataset;
                    self.mi = saved_mi;
                    return Err(err);
                }
                let reg = match self.active_regression_or_eclass() {
                    Ok(r) => r,
                    Err(_) => {
                        if opts.errorok {
                            ests.push(SterEst {
                                m_id: m_num,
                                n_obs: 0,
                                df_r: 0,
                                noconstant: false,
                                kind_name: String::new(),
                                param_names: Vec::new(),
                                terms: Vec::new(),
                                coefs: Vec::new(),
                                vcov: Vec::new(),
                                rc: 301,
                                df_r_posted: None,
                                categories: Vec::new(),
                                base_outcome: None,
                                offset_col: None,
                                offset_is_log: false,
                                var_names: Vec::new(),
                                missing_offset_var: None,
                            });
                            continue;
                        }
                        self.dataset = saved_dataset;
                        self.mi = saved_mi;
                        return Err(rc_err(
                            301,
                            "mi estimate: command did not produce estimation results",
                        ));
                    }
                };
                if cmd_name.is_empty() {
                    let (cn, ti, wv) = kind_to_label(reg.kind);
                    cmd_name = cn.to_string();
                    title = ti.to_string();
                    wvce = wv.to_string();
                    depvar = reg.depvar_name.clone();
                }
                if let Some(ref ps) = prev_sample {
                    if ps != &reg.sample_mask {
                        esampvary = true;
                        if !opts.esampvaryok {
                            self.dataset = saved_dataset;
                            self.mi = saved_mi;
                            return Err(rc_err(
                                459,
                                format!("estimation sample varies across imputations (at m={m_num}); specify esampvaryok"),
                            ));
                        }
                    }
                } else {
                    prev_sample = Some(reg.sample_mask.clone());
                }
                let mut m_esamp_map = HashMap::with_capacity(comp_ids.len());
                for (r, &id) in comp_ids.iter().enumerate() {
                    let in_s = reg.sample_mask.get(r).copied().unwrap_or(false);
                    m_esamp_map.insert(id, in_s);
                }
                esamp_by_m.insert(m_num, m_esamp_map);
                let df_r_posted = self
                    .e_results
                    .get("df_r")
                    .and_then(Cell::as_number)
                    .filter(|x| x.is_finite() && *x > 0.0);
                if let Some(df_f) = df_r_posted {
                    df_c_min = Some(match df_c_min {
                        Some(p) => p.min(df_f),
                        None => df_f,
                    });
                }
                let var_names: Vec<String> = self
                    .dataset
                    .as_ref()
                    .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                    .unwrap_or_default();
                ests.push(SterEst {
                    m_id: m_num,
                    n_obs: reg.n_obs,
                    df_r: reg.df_r,
                    noconstant: reg.noconstant,
                    kind_name: kind_to_label(reg.kind).0.to_string(),
                    param_names: reg.param_names(),
                    terms: reg.terms.clone(),
                    coefs: reg.coefs.clone(),
                    vcov: reg.vcov.clone(),
                    rc: 0,
                    df_r_posted,
                    categories: reg.categories.clone(),
                    base_outcome: reg.base_outcome,
                    offset_col: reg.offset_col,
                    offset_is_log: reg.offset_is_log,
                    var_names,
                    missing_offset_var: None,
                });
                last_fit_template = Some(reg);
            }
            self.dataset = saved_dataset;
            self.mi = saved_mi;

            let valid_count = ests.iter().filter(|e| e.rc == 0).count();
            if valid_count < 2 {
                return Err(rc_err(
                    198,
                    "mi estimate requires at least 2 valid imputations",
                ));
            }

            // Write esample(newvar) if requested in flong / flongsep
            if let Some(ref evar) = opts.esample_var {
                match style {
                    Some(MiStyle::Flong) => {
                        if let Some(ds) = self.dataset.as_mut() {
                            let m_col = ds.column_index("_mi_m")?;
                            let id_col = ds.column_index("_mi_id")?;
                            let mut vals = vec![Cell::Number(0.0); ds.row_count()];
                            for (r_idx, row) in ds.rows.iter().enumerate() {
                                let mv = row[m_col].as_number().unwrap_or(0.0).round() as usize;
                                if mv > 0 {
                                    if let Some(mask_map) = esamp_by_m.get(&mv) {
                                        let id =
                                            row[id_col].as_number().unwrap_or(0.0).round() as i64;
                                        if let Some(&in_s) = mask_map.get(&id) {
                                            vals[r_idx] = Cell::Number(if in_s { 1.0 } else { 0.0 });
                                        }
                                    }
                                }
                            }
                            if let Some(ec) = ds.variable_index(evar) {
                                for (r, c) in vals.into_iter().enumerate() {
                                    ds.rows[r][ec] = c;
                                }
                            } else {
                                ds.add_variable(evar.clone(), VariableType::Byte, vals)?;
                            }
                        }
                    }
                    Some(MiStyle::Flongsep(ref fs_name)) => {
                        let fs_name = fs_name.clone();
                        if let Some(ds) = self.dataset.as_mut() {
                            let vals = vec![Cell::Number(0.0); ds.row_count()];
                            if let Some(ec) = ds.variable_index(evar) {
                                for (r, c) in vals.into_iter().enumerate() {
                                    ds.rows[r][ec] = c;
                                }
                            } else {
                                ds.add_variable(evar.clone(), VariableType::Byte, vals)?;
                            }
                        }
                        self.save_flongsep_m0(&fs_name)?;
                        for m_num in 1..=total_m {
                            let mut sub = self.read_flongsep_sub(&fs_name, m_num)?;
                            let id_col = sub.variable_index("_mi_id");
                            let vals: Vec<Cell> = (0..sub.row_count())
                                .map(|sr| {
                                    let id = id_col
                                        .and_then(|c| sub.rows[sr][c].as_number())
                                        .map(|v| v.round() as i64)
                                        .unwrap_or((sr + 1) as i64);
                                    esamp_by_m
                                        .get(&m_num)
                                        .and_then(|mp| mp.get(&id))
                                        .map(|&in_s| Cell::Number(if in_s { 1.0 } else { 0.0 }))
                                        .unwrap_or(Cell::Number(0.0))
                                })
                                .collect();
                            if let Some(ec) = sub.variable_index(evar) {
                                for (r, c) in vals.into_iter().enumerate() {
                                    sub.rows[r][ec] = c;
                                }
                            } else {
                                sub.add_variable(evar.clone(), VariableType::Byte, vals)?;
                            }
                            self.write_flongsep_sub(&fs_name, m_num, sub)?;
                        }
                    }
                    _ => {
                        return Err(rc_err(198, "esample() requires flong or flongsep style"));
                    }
                }
            }

            let ster = SterFile {
                cmd: cmd_name,
                cmdline: format!("mi estimate : {est_cmd}"),
                depvar,
                title,
                wvce,
                ests,
            };
            if let Some((ref sname, _)) = opts.saving {
                let spath = resolve_ster_path(&self.cwd, sname);
                ster.save(&spath)?;
            }
            let df_c = opts.df_override.or(df_c_min);
            return self.finalize_mi_estimate(
                ster,
                exprs,
                df_c,
                &opts,
                None,
                esampvary,
                last_fit_template,
                quiet,
            );
        }

        // Case 2: `mi estimate [(exprs)] using miestfile [, opts]`
        let (exprs, after_exprs) = parse_transform_specs(trimmed);
        let (main_part, opt_str) = split_comma(&after_exprs);
        let (w1, w1_rest) = split_word(main_part.trim());
        if w1.eq_ignore_ascii_case("using") {
            let spath = resolve_ster_path(&self.cwd, w1_rest.trim());
            let ster = SterFile::load(&spath)?;
            let max_m = ster
                .ests
                .iter()
                .map(|e| e.m_id)
                .max()
                .unwrap_or(ster.ests.len());
            let opts = parse_mi_est_opts(opt_str, max_m.max(ster.ests.len()))?;
            if usize::from(opts.imp_list.is_some())
                + usize::from(opts.est_list.is_some())
                + usize::from(opts.nimp_opt.is_some())
                > 1
            {
                return Err(rc_err(
                    198,
                    "only one of imputations(), nimputations(), or estimations() may be specified",
                ));
            }
            let chosen: Vec<SterEst> = if let Some(ref imps) = opts.imp_list {
                ster.ests
                    .iter()
                    .filter(|e| imps.contains(&e.m_id))
                    .cloned()
                    .collect()
            } else if let Some(ref elist) = opts.est_list {
                elist
                    .iter()
                    .filter_map(|&idx| ster.ests.get(idx.saturating_sub(1)).cloned())
                    .collect()
            } else if let Some(ni) = opts.nimp_opt {
                ster.ests.iter().take(ni).cloned().collect()
            } else {
                ster.ests.clone()
            };
            if chosen.len() < 2 {
                return Err(rc_err(
                    198,
                    "mi estimate using requires at least 2 imputations",
                ));
            }
            let mut df_c_min: Option<f64> = None;
            for e in &chosen {
                if e.rc != 0 {
                    continue;
                }
                let posted = e.df_r_posted.or(
                    if matches!(ster.cmd.as_str(), "regress" | "areg" | "rreg") && e.df_r > 0 {
                        Some(e.df_r as f64)
                    } else {
                        None
                    },
                );
                if let Some(d) = posted {
                    df_c_min = Some(match df_c_min {
                        Some(p) => p.min(d),
                        None => d,
                    });
                }
            }
            let sub_ster = SterFile {
                cmd: ster.cmd,
                cmdline: ster.cmdline,
                depvar: ster.depvar,
                title: ster.title,
                wvce: ster.wvce,
                ests: chosen,
            };
            let df_c = opts.df_override.or(df_c_min);
            return self.finalize_mi_estimate(
                sub_ster, exprs, df_c, &opts, None, false, None, quiet,
            );
        }

        // Case 3: Replay `mi estimate [, opts]`
        if self.e_results.get("mi") != Some(&Cell::String("mi".to_string())) {
            self.mi_est_cache = None;
            return Err(rc_err(301, "last estimates not found"));
        }
        let Some(cache) = self.mi_est_cache.clone() else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let (_, opt_str) = split_comma(trimmed);
        let opts = parse_mi_est_opts(opt_str, cache.ster.ests.len().max(1000))?;
        let df_c = opts.df_override.or(cache.df_c);
        let exprs_use = if exprs.is_empty() {
            cache.exprs.clone()
        } else {
            exprs
        };
        self.finalize_mi_estimate(
            cache.ster.clone(),
            exprs_use,
            df_c,
            &opts,
            Some(&cache),
            cache.esampvary,
            None,
            quiet,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn finalize_mi_estimate(
        &mut self,
        ster: SterFile,
        exprs: Vec<(String, String)>,
        df_c: Option<f64>,
        opts: &MiEstOpts,
        replay_cache: Option<&MiEstCache>,
        esampvary: bool,
        last_fit_template: Option<FittedRegression>,
        quiet: bool,
    ) -> Result<(), String> {
        let nosmall = opts
            .nosmall
            .unwrap_or_else(|| replay_cache.is_some_and(|c| c.nosmall));
        let ufmitest = opts
            .ufmitest
            .unwrap_or_else(|| replay_cache.is_some_and(|c| c.ufmitest));
        let level = opts
            .level
            .unwrap_or_else(|| replay_cache.map(|c| c.level).unwrap_or(95.0));
        let eform_label = opts
            .eform_label
            .clone()
            .unwrap_or_else(|| replay_cache.and_then(|c| c.eform_label.clone()));
        let errorok = opts.errorok || replay_cache.is_some_and(|c| c.errorok);

        if !errorok {
            if let Some(failed) = ster.ests.iter().find(|e| e.rc != 0) {
                return Err(rc_err(
                    failed.rc,
                    format!(
                        "estimation failed in imputation m={}; specify errorok to ignore",
                        failed.m_id
                    ),
                ));
            }
        }
        let valid_ests: Vec<&SterEst> = ster.ests.iter().filter(|e| e.rc == 0).collect();
        if valid_ests.len() < 2 {
            return Err(rc_err(
                198,
                "mi estimate requires at least 2 valid imputations",
            ));
        }
        let param_names = valid_ests[0].param_names.clone();
        let base_omitted: Vec<bool> = (0..param_names.len())
            .map(|j| {
                valid_ests[0].coefs.get(j).copied().unwrap_or(0.0) == 0.0
                    && valid_ests[0]
                        .vcov
                        .get(j)
                        .and_then(|r| r.get(j))
                        .copied()
                        .unwrap_or(0.0)
                        == 0.0
            })
            .collect();
        for e in &valid_ests[1..] {
            if e.param_names != param_names
                || e.coefs.len() != param_names.len()
                || e.vcov.len() != param_names.len()
                || e.vcov.iter().any(|r| r.len() != param_names.len())
            {
                return Err(rc_err(
                    459,
                    format!(
                        "estimation parameters vary across imputations (at m={})",
                        e.m_id
                    ),
                ));
            }
            let e_omitted: Vec<bool> = (0..param_names.len())
                .map(|j| e.coefs[j] == 0.0 && e.vcov[j][j] == 0.0)
                .collect();
            if e_omitted != base_omitted {
                return Err(rc_err(
                    459,
                    format!(
                        "estimation parameters vary across imputations (at m={})",
                        e.m_id
                    ),
                ));
            }
        }
        let q_list: Vec<Vec<f64>> = valid_ests.iter().map(|e| e.coefs.clone()).collect();
        let u_list: Vec<Vec<Vec<f64>>> = valid_ests.iter().map(|e| e.vcov.clone()).collect();
        let n_list: Vec<usize> = valid_ests.iter().map(|e| e.n_obs).collect();
        let rubin = rubin_full(
            param_names.clone(),
            &q_list,
            &u_list,
            &n_list,
            df_c,
            nosmall,
            level,
        )?;

        // Overall model F-test across active, non-constant, non-ancillary parameters
        let modeltest_idx: Vec<usize> = param_names
            .iter()
            .enumerate()
            .filter(|(i, n)| !base_omitted[*i] && !is_excluded_from_modeltest(n))
            .map(|(i, _)| i)
            .collect();
        let wald = if !modeltest_idx.is_empty() {
            let k_t = modeltest_idx.len();
            let p_all = param_names.len();
            let q_sub: Vec<f64> = modeltest_idx.iter().map(|&i| rubin.base.b_mi[i]).collect();
            let mut w_sub = vec![vec![0.0; k_t]; k_t];
            let mut b_sub = vec![vec![0.0; k_t]; k_t];
            for (ii, &ri) in modeltest_idx.iter().enumerate() {
                for (jj, &cj) in modeltest_idx.iter().enumerate() {
                    w_sub[ii][jj] = rubin.base.w_mi[ri][cj];
                    b_sub[ii][jj] = rubin.base.b_var_mi[ri][cj];
                }
            }
            let _ = p_all;
            mi_wald_test(
                &q_sub,
                &w_sub,
                &b_sub,
                rubin.base.m,
                df_c,
                nosmall,
                ufmitest,
            )
            .ok()
        } else {
            None
        };

        let mce = if opts.mcerror {
            Some(compute_mcerror(
                &param_names,
                &q_list,
                &u_list,
                &n_list,
                df_c,
                nosmall,
                level,
                eform_label.is_some(),
            )?)
        } else {
            None
        };

        // Optional transformed coefficients
        let (q_rubin, q_mce) = if !exprs.is_empty() {
            let mut t_qs = Vec::with_capacity(valid_ests.len());
            let mut t_us = Vec::with_capacity(valid_ests.len());
            for e in &valid_ests {
                let (qv, uv) = eval_transforms_delta(&exprs, &e.param_names, &e.coefs, &e.vcov)?;
                t_qs.push(qv);
                t_us.push(uv);
            }
            let q_names: Vec<String> = exprs.iter().map(|(n, _)| n.clone()).collect();
            let qr = rubin_full(
                q_names.clone(),
                &t_qs,
                &t_us,
                &n_list,
                df_c,
                nosmall,
                level,
            )?;
            let qm = if opts.mcerror {
                Some(compute_mcerror(
                    &q_names, &t_qs, &t_us, &n_list, df_c, nosmall, level, false,
                )?)
            } else {
                None
            };
            (Some(qr), qm)
        } else {
            (None, None)
        };

        // Store e() results
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_sample = None;
        self.e_results
            .insert("mi".to_string(), Cell::String("mi".to_string()));
        self.e_results.insert(
            "prefix_mi".to_string(),
            Cell::String("mi estimate".to_string()),
        );
        self.e_results
            .insert("cmd_mi".to_string(), Cell::String(ster.cmd.clone()));
        self.e_results.insert(
            "cmd".to_string(),
            Cell::String(if opts.post {
                ster.cmd.clone()
            } else {
                "mi estimate".to_string()
            }),
        );
        self.e_results
            .insert("cmdline_mi".to_string(), Cell::String(ster.cmdline.clone()));
        self.e_results.insert(
            "title_mi".to_string(),
            Cell::String("Multiple-imputation estimates".to_string()),
        );
        self.e_results
            .insert("wvce_mi".to_string(), Cell::String(ster.wvce.clone()));
        self.e_results
            .insert("M_mi".to_string(), Cell::Number(rubin.base.m as f64));
        self.e_results
            .insert("N_mi".to_string(), Cell::Number(rubin.base.n_min as f64));
        self.e_results.insert(
            "N_min_mi".to_string(),
            Cell::Number(rubin.base.n_min as f64),
        );
        self.e_results.insert(
            "N_max_mi".to_string(),
            Cell::Number(rubin.base.n_max as f64),
        );
        self.e_results.insert(
            "esampvary_mi".to_string(),
            Cell::Number(if esampvary { 1.0 } else { 0.0 }),
        );
        self.e_results
            .insert("cilevel_mi".to_string(), Cell::Number(level));
        self.e_results.insert(
            "ufmi_mi".to_string(),
            Cell::Number(if ufmitest { 1.0 } else { 0.0 }),
        );
        self.e_results
            .insert("k_exp_mi".to_string(), Cell::Number(exprs.len() as f64));
        if let Some(dfc) = df_c.filter(|_| !nosmall) {
            self.e_results
                .insert("df_c_mi".to_string(), Cell::Number(dfc));
        }
        self.e_results
            .insert("rvi_avg_mi".to_string(), Cell::Number(rubin.rvi_avg));
        self.e_results
            .insert("fmi_max_mi".to_string(), Cell::Number(rubin.fmi_max));
        self.e_results
            .insert("df_min_mi".to_string(), Cell::Number(rubin.df_min));
        self.e_results
            .insert("df_avg_mi".to_string(), Cell::Number(rubin.df_avg));
        self.e_results
            .insert("df_max_mi".to_string(), Cell::Number(rubin.df_max));
        if let Some(ref w) = wald {
            self.e_results
                .insert("F_mi".to_string(), Cell::Number(w.f_stat));
            self.e_results
                .insert("df_m_mi".to_string(), Cell::Number(w.df_m as f64));
            self.e_results
                .insert("df_r_mi".to_string(), Cell::Number(w.df_r));
            self.e_results
                .insert("p_mi".to_string(), Cell::Number(w.p_val));
            self.e_results
                .insert("rvi_avg_F_mi".to_string(), Cell::Number(w.rvi));
        }
        let m_ids_str = valid_ests
            .iter()
            .map(|e| e.m_id.to_string())
            .collect::<Vec<_>>()
            .join(" ");
        self.e_results
            .insert("m_est_mi".to_string(), Cell::String(m_ids_str.clone()));
        self.e_results
            .insert("m_mi".to_string(), Cell::String(m_ids_str));

        let b_mat = vec_to_row_matrix(&rubin.base.b_mi, &param_names);
        let v_mat = sq_to_matrix(&rubin.base.v_mi, &param_names);
        self.e_matrices.insert("b_mi".to_string(), b_mat.clone());
        self.e_matrices.insert("V_mi".to_string(), v_mat.clone());
        self.e_matrices.insert(
            "W_mi".to_string(),
            sq_to_matrix(&rubin.base.w_mi, &param_names),
        );
        self.e_matrices.insert(
            "B_mi".to_string(),
            sq_to_matrix(&rubin.base.b_var_mi, &param_names),
        );
        self.e_matrices.insert(
            "df_mi".to_string(),
            vec_to_row_matrix(&rubin.base.df_mi, &param_names),
        );
        self.e_matrices.insert(
            "rvi_mi".to_string(),
            vec_to_row_matrix(&rubin.base.rvi_mi, &param_names),
        );
        self.e_matrices.insert(
            "fmi_mi".to_string(),
            vec_to_row_matrix(&rubin.base.fmi_mi, &param_names),
        );
        self.e_matrices.insert(
            "re_mi".to_string(),
            vec_to_row_matrix(&rubin.base.re_mi, &param_names),
        );
        self.e_matrices.insert(
            "pise_mi".to_string(),
            vec_to_row_matrix(&rubin.pise_mi, &param_names),
        );

        if let Some(ref qr) = q_rubin {
            let qn = &qr.base.param_names;
            self.e_results
                .insert("expnames_mi".to_string(), Cell::String(qn.join(" ")));
            for (idx, (_, ex)) in exprs.iter().enumerate() {
                self.e_results
                    .insert(format!("exp{}_mi", idx + 1), Cell::String(ex.clone()));
            }
            self.e_results
                .insert("rvi_avg_Q_mi".to_string(), Cell::Number(qr.rvi_avg));
            self.e_results
                .insert("fmi_max_Q_mi".to_string(), Cell::Number(qr.fmi_max));
            self.e_results
                .insert("df_min_Q_mi".to_string(), Cell::Number(qr.df_min));
            self.e_results
                .insert("df_avg_Q_mi".to_string(), Cell::Number(qr.df_avg));
            self.e_results
                .insert("df_max_Q_mi".to_string(), Cell::Number(qr.df_max));
            self.e_matrices
                .insert("b_Q_mi".to_string(), vec_to_row_matrix(&qr.base.b_mi, qn));
            self.e_matrices
                .insert("V_Q_mi".to_string(), sq_to_matrix(&qr.base.v_mi, qn));
            self.e_matrices
                .insert("W_Q_mi".to_string(), sq_to_matrix(&qr.base.w_mi, qn));
            self.e_matrices
                .insert("B_Q_mi".to_string(), sq_to_matrix(&qr.base.b_var_mi, qn));
            self.e_matrices
                .insert("df_Q_mi".to_string(), vec_to_row_matrix(&qr.base.df_mi, qn));
            self.e_matrices.insert(
                "rvi_Q_mi".to_string(),
                vec_to_row_matrix(&qr.base.rvi_mi, qn),
            );
            self.e_matrices.insert(
                "fmi_Q_mi".to_string(),
                vec_to_row_matrix(&qr.base.fmi_mi, qn),
            );
            self.e_matrices
                .insert("re_Q_mi".to_string(), vec_to_row_matrix(&qr.base.re_mi, qn));
            self.e_matrices
                .insert("pise_Q_mi".to_string(), vec_to_row_matrix(&qr.pise_mi, qn));
        }

        if opts.post {
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
        }

        // Update b_coefs / se_coefs so _b[] / _se[] and postestimation lincom/test work after post
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (i, name) in param_names.iter().enumerate() {
            b_map.insert(name.clone(), rubin.base.b_mi[i]);
            se_map.insert(name.clone(), rubin.base.se_mi[i]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        if let Some(mut tmpl) = last_fit_template {
            tmpl.coefs = rubin.base.b_mi.clone();
            tmpl.ses = rubin.base.se_mi.clone();
            tmpl.vcov = rubin.base.v_mi.clone();
            self.last_regression = Some(tmpl);
        } else if let Some(ref mut tmpl) = self.last_regression {
            if tmpl.param_names() == param_names {
                tmpl.coefs = rubin.base.b_mi.clone();
                tmpl.ses = rubin.base.se_mi.clone();
                tmpl.vcov = rubin.base.v_mi.clone();
            }
        }

        // Cache for replay
        self.mi_est_cache = Some(MiEstCache {
            ster: ster.clone(),
            df_c,
            nosmall,
            ufmitest,
            level,
            eform_label: eform_label.clone(),
            exprs: exprs.clone(),
            esampvary,
            errorok,
            modeltest_idx,
        });

        // Print output
        if !quiet {
            if !opts.noheader && !opts.nocoef {
                let extra = if opts.cmdlegend {
                    format!("  command: {}", ster.cmdline)
                } else {
                    String::new()
                };
                print_mi_est_header(
                    &ster.title,
                    &ster.wvce,
                    &extra,
                    rubin.base.m,
                    rubin.base.n_min,
                    df_c,
                    nosmall,
                    ufmitest,
                    &rubin,
                    wald.as_ref(),
                    false,
                );
            }
            if !opts.nocoef {
                print_mi_tables(
                    &ster.depvar,
                    &rubin,
                    mce.as_ref(),
                    opts,
                    level,
                    eform_label.as_deref(),
                );
            }
            if let Some(ref qr) = q_rubin {
                if !opts.notrcoef {
                    if !opts.noheader {
                        let legend: Vec<String> = exprs
                            .iter()
                            .map(|(n, e)| format!("  {n:>12}: {e}"))
                            .collect();
                        print_mi_est_header(
                            &ster.title,
                            &ster.wvce,
                            &legend.join("\n"),
                            qr.base.m,
                            qr.base.n_min,
                            df_c,
                            nosmall,
                            ufmitest,
                            qr,
                            None,
                            true,
                        );
                    }
                    print_mi_tables(&ster.depvar, qr, q_mce.as_ref(), opts, level, None);
                }
            }
        }
        Ok(())
    }
}
